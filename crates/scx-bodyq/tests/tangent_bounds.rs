// Written for solidcorex. Apache-2.0.
//! `tangent_all_along`'s bound and its work, against closed forms (81 §32): the bound is never
//! under the true angle anywhere on the edge, a small angle's bound is tight to it, a set stop
//! cancels even a decision of one piece, and edges a hair inside the angle asked are decided
//! in few units. The pin proved these on its own interpolation bounds; here they are asked of
//! the public verdicts, judged by each construction's dihedral angle.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

mod along_common;

use std::f64::consts::{FRAC_PI_2, PI};

use along_common::{between, deg, doc, extrude_polygon, span_of, tangency, tilted_sheet};
use scx_bodyq::{BodyqError, Tangency, tangent_all_along};
use scx_brep::{Brep, EdgeId, EdgeShape};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_testkit::bodies::made::{block, cone, cylinder};

/// The verdict at `angle` and the budget units it took.
fn costed(body: &Brep, e: EdgeId, angle: f64) -> (Tangency, u64) {
    let mut b = Budget::unlimited();
    let t = tangent_all_along(body, e, angle, &mut b, &Stop::new()).unwrap();
    (t, b.used())
}

/// The angle between the oriented normals of `tilted_sheet(tilt, r)`'s floor and wall at the
/// rim's point of abscissa `x`. The rim is `(a cos t, r sin t, 0)`, `a = r / cos tilt`. The
/// floor's normal is `+z` (the plane's sense) and the wall's the outward radial direction
/// `(cos t cos tilt, sin t, -cos t sin tilt)` off the axis `(sin tilt, 0, cos tilt)` (the
/// cylinder's); their uses run the rim opposite ways, so neither is turned and the angle is
/// `acos(-sin tilt cos t)` with `cos t = x / a`: `pi/2 + tilt` at `x = a`, `pi/2 - tilt` at
/// `x = -a`. (The helper's doc gives the dihedral inside the scoop, the supplement.)
fn rim_angle(tilt: f64, r: f64, x: f64) -> f64 {
    let a = r / fmath::cos(tilt);
    fmath::acos(-fmath::sin(tilt) * (x / a).clamp(-1.0, 1.0))
}

/// The rim's point at the edge curve's own parameter (the body may hold the ellipse reversed,
/// so the parameter is not the ellipse's `t`), as its abscissa.
fn rim_x(body: &Brep, rim: EdgeId, at: f64) -> f64 {
    match body.edge(rim).unwrap().shape() {
        EdgeShape::Curve { curve, .. } => curve.point(at).x,
        EdgeShape::Collapsed => panic!("collapsed"),
    }
}

/// The pin's `no_point_of_a_piece_is_over_its_bound`, asked of the verdicts: on tilted walls
/// whose angle peaks inside the edge (at `t = 0` of the ellipse), at angles asked across the whole range and
/// a hair either side of the peak, a `Tangent` bound is never under the closed-form angle at
/// any of 257 points of the edge (the peak among them) nor over the angle asked; a
/// `NotTangent` witness's bracket holds the closed form at its parameter, which is over the
/// angle asked; an `Undecided`'s bracket holds both the closed form and the angle asked.
#[test]
fn no_point_of_an_edge_is_over_its_bound() {
    let (mut tangent, mut not, mut open) = (0, 0, 0);
    for tilt in [deg(3.0), deg(17.0), deg(30.0), deg(44.0), deg(61.0)] {
        for r in [0.5, 2.0, 7.0] {
            let (body, rim) = tilted_sheet(tilt, r);
            let (t0, t1) = span_of(&body, rim);
            let peak = FRAC_PI_2 + tilt;
            // the angle at 257 points of the edge, the peak (`x = a`) among them
            let samples: Vec<f64> = (0..=256)
                .map(|i| rim_x(&body, rim, t0 + (t1 - t0) * f64::from(i) / 256.0))
                .chain([r / fmath::cos(tilt)])
                .map(|x| rim_angle(tilt, r, x))
                .collect();
            let mut asked: Vec<f64> = (1..40)
                .map(|i| (FRAC_PI_2 - tilt - 0.6) + (2.0 * tilt + 1.2) * f64::from(i) / 40.0)
                .collect();
            asked.extend(
                [1e-3, 1e-6, 1e-9]
                    .iter()
                    .flat_map(|&d| [peak - d, peak + d]),
            );
            for theta in asked {
                if !(0.0..PI).contains(&theta) {
                    continue;
                }
                match tangency(&body, rim, theta) {
                    Tangency::Tangent { bound } => {
                        tangent += 1;
                        assert!(bound <= theta, "{tilt} {r} {theta}: {bound}");
                        for &a in &samples {
                            assert!(a <= bound + 1e-12, "{tilt} {r} {theta}: {a} over {bound}");
                        }
                    }
                    Tangency::NotTangent { at, angle } => {
                        not += 1;
                        assert!(at >= t0 && at <= t1, "{at}");
                        let a = rim_angle(tilt, r, rim_x(&body, rim, at));
                        assert!(
                            angle.lo - 1e-12 <= a && a <= angle.hi + 1e-12,
                            "{tilt} {r} {theta}: {a} at {at} outside {angle:?}"
                        );
                        assert!(angle.lo > theta && a > theta - 1e-12, "{theta} {angle:?}");
                    }
                    Tangency::Undecided { at, angle } => {
                        // sound, not complete: the bracket at `at` straddles the angle asked
                        // (see `an_angle_reached_at_a_middle_and_passed_elsewhere_is_refuted`)
                        open += 1;
                        let a = rim_angle(tilt, r, rim_x(&body, rim, at));
                        assert!(angle.lo - 1e-12 <= a && a <= angle.hi + 1e-12);
                        assert!(angle.lo <= theta && theta <= angle.hi, "{angle:?}");
                    }
                }
            }
        }
    }
    // not vacuous: both verdicts on every wall
    assert!(tangent > 200 && not > 200, "{tangent} {not} {open}");
}

/// The pin's `the_sine_form_bounds_a_small_angle_linearly`: two walls `k` apart (the polygon
/// turns by `k` at one corner) are `Tangent` at `2k` with a bound within a millionth of `k`,
/// linear in the angle and not its square root, and `NotTangent` a millionth under `k`.
#[test]
fn a_small_kink_is_bounded_by_its_own_angle() {
    for k in [1e-2, 1e-3, 1e-4] {
        let (body, f) = extrude_polygon(
            &[
                [0.0, 0.0],
                [10.0, 0.0],
                [20.0, 10.0 * fmath::tan(k)],
                [20.0, 10.0],
                [0.0, 10.0],
            ],
            2.0,
        );
        let es = between(&body, f.walls[0][0], f.walls[0][1]);
        assert_eq!(es.len(), 1);
        let e = es[0];
        match tangency(&body, e, 2.0 * k) {
            Tangency::Tangent { bound } => {
                assert!(
                    bound >= k * (1.0 - 1e-9) && bound <= k * (1.0 + 1e-6),
                    "{k}: {bound}"
                );
            }
            other => panic!("{k}: {other:?}"),
        }
        match tangency(&body, e, k * (1.0 - 1e-6)) {
            Tangency::NotTangent { angle, .. } => {
                assert!(
                    angle.lo <= k && k <= angle.hi * (1.0 + 1e-12),
                    "{k}: {angle:?}"
                );
            }
            other => panic!("{k}: {other:?}"),
        }
    }
}

/// The pin's `a_cancelled_decision_returns_cancelled`: a box edge is refuted in two units (one
/// piece's enclosure, one bracket), and a set stop still cancels it (the stop is read before
/// the first unit).
#[test]
fn a_set_stop_cancels_a_box_edge_refuted_at_once() {
    let m = block(
        &Frame::WORLD,
        [
            Length::from_mm(2.0),
            Length::from_mm(3.0),
            Length::from_mm(4.0),
        ],
        &doc(),
    )
    .unwrap();
    let e = m.body.edges().next().unwrap().id();
    let (verdict, used) = costed(&m.body, e, 0.01);
    assert!(
        matches!(verdict, Tangency::NotTangent { .. }),
        "{verdict:?}"
    );
    assert!(used <= 2, "{used}");
    let stop = Stop::new();
    stop.set();
    assert_eq!(
        tangent_all_along(&m.body, e, 0.01, &mut Budget::unlimited(), &stop),
        Err(BodyqError::Cancelled)
    );
}

/// The pin's `an_edge_past_square_is_decided_in_few_points`: a cylinder's cap circles (square
/// all along) and a frustum's base (`acos(-3/5)` all along) are `Tangent` a hair over their
/// angle, from 1e-9 to 1e-2 over, in a few dozen units (a few hundred within 1e-5), and
/// `NotTangent` 1e-9 under it.
#[test]
fn an_edge_past_square_is_decided_in_few_units() {
    let cyl = cylinder(
        &Frame::WORLD,
        Length::from_mm(3.0),
        Length::from_mm(7.0),
        &doc(),
    )
    .unwrap();
    let fru = cone(
        &Frame::WORLD,
        [Length::from_mm(5.0), Length::from_mm(2.0)],
        Length::from_mm(4.0),
        &doc(),
    )
    .unwrap();
    let mut rows: Vec<(&Brep, EdgeId, f64, [f64; 3])> = Vec::new();
    for cap in [cyl.faces.bottom, cyl.faces.top] {
        for e in between(&cyl.body, cyl.faces.wall, cap) {
            rows.push((&cyl.body, e, FRAC_PI_2, [1e-9, 1e-6, 1e-3]));
        }
    }
    for e in between(&fru.body, fru.faces.wall, fru.faces.bottom.unwrap()) {
        rows.push((&fru.body, e, fmath::acos(-0.6), [1e-6, 1e-4, 1e-2]));
    }
    assert!(rows.len() >= 3);
    for (body, e, want, overs) in rows {
        assert!(matches!(
            tangency(body, e, want - 1e-9),
            Tangency::NotTangent { .. }
        ));
        for over in overs {
            let (verdict, used) = costed(body, e, want + over);
            assert!(
                matches!(verdict, Tangency::Tangent { .. }),
                "{e} {want} + {over}: {verdict:?}"
            );
            // the pin's share: a tenth of a piece's budget within 1e-5, a hundredth past it
            let most = if over < 1e-5 { 4 * WORK } else { WORK };
            assert!(used <= most, "{e} {want} + {over}: {used} units");
        }
    }
}

/// The pin's `an_edge_under_the_angle_asked_is_decided_in_few_points`: a frustum's top circle,
/// its side and top `a = atan(h / 3)` apart all along it, is `Tangent` at half a degree for
/// `a` from 0.25 to 0.499 degrees, and at `acos(3/5)` asked 1e-1 to 1e-4 over, each in a few
/// dozen units; and never `Tangent` a billionth under `a`.
#[test]
fn an_edge_under_the_angle_asked_is_decided_in_few_units() {
    let half = deg(0.5);
    let steep = fmath::acos(0.6);
    let mut rows: Vec<(f64, f64)> = [0.25, 0.3, 0.4, 0.49, 0.499]
        .map(|d| (deg(d), half))
        .to_vec();
    rows.extend([1e-1, 1e-2, 1e-4].map(|over| (steep, steep + over)));
    for (a, asked) in rows {
        let h = 3.0 * fmath::tan(a);
        let m = cone(
            &Frame::WORLD,
            [Length::from_mm(5.0), Length::from_mm(2.0)],
            Length::from_mm(h),
            &doc(),
        )
        .unwrap();
        let es = between(&m.body, m.faces.wall, m.faces.top.unwrap());
        assert!(!es.is_empty());
        for e in es {
            let (verdict, used) = costed(&m.body, e, asked);
            match verdict {
                Tangency::Tangent { bound } => assert!(bound >= a * (1.0 - 1e-12), "{a}: {bound}"),
                other => panic!("{a} asked {asked}: {other:?}"),
            }
            assert!(used <= WORK, "{a} asked {asked}: {used} units");
            assert!(
                matches!(
                    tangency(&m.body, e, a * (1.0 - 1e-9)),
                    Tangency::NotTangent { .. }
                ),
                "{a}"
            );
        }
    }
}

/// The most units a circle a hair inside its angle may take (measured 10 to 94 from 1e-6 to
/// 1e-2 over, 190 at 1e-9; 74 §25.4 has 10 to 22 at a degree over).
const WORK: u64 = 64;

/// The tilted wall at 3 degrees, radius 0.5, asked a right angle: the rim's angle is exactly
/// pi/2 at `t = pi/2`, the middle of its interval `[-0.5, pi + 0.5]`, and up to 93 degrees
/// past it, so the truth is `NotTangent`. The driver does not split a piece whose middle
/// straddles the angle asked (74 §25.1), so the whole rim is one piece and the answer is
/// `Undecided` at `pi/2`: sound, but the witness past the middle is never looked for.
#[test]
#[ignore = "tangent_all_along does not split a piece whose middle straddles the angle asked, \
            so a rim reaching the angle at its middle and passing it elsewhere is Undecided \
            (81 §32)"]
fn an_angle_reached_at_a_middle_and_passed_elsewhere_is_refuted() {
    let tilt = deg(3.0);
    let (body, rim) = tilted_sheet(tilt, 0.5);
    match tangency(&body, rim, FRAC_PI_2) {
        Tangency::NotTangent { at, angle } => {
            assert!(rim_angle(tilt, 0.5, rim_x(&body, rim, at)) > FRAC_PI_2);
            assert!(angle.lo > FRAC_PI_2);
        }
        other => panic!("{other:?}"),
    }
}
