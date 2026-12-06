// Written for solidcorex. Apache-2.0.
//! Cliff joins beyond row `BL12`'s plane cliff (88 row `PT17`, `scx_blend`'s `cliff`), against
//! closed forms.
//!
//! **A shoulder between tangent walls.** A boss of radius `R = 3`, 17 high, on a plate
//! `22 x 6 x 9` (`|x| <= 11`, `|y| <= R`, `-9 <= z <= 0`): both plate sides `y = +-R` touch
//! the boss's foot circle, at `(0, +-R, 0)`, so the shoulder is a chain of edges through two
//! vertices that are cliff joins. An equal chamfer `d` follows the whole shoulder and is cut
//! by both sides. At height `z` the chamfer's section is the disk `rho <= R + d - z` clipped
//! to the strip `|y| <= R`, of area `A(r) = 2 (R q + r^2 asin(R / r))`, `q = sqrt(r^2 - R^2)`;
//! the body gains `int_R^(R+d) A(r) dr - pi R^2 d = F(R + d) - F(R) - pi R^2 d`, with
//! `F(r) = (2/3)(2 R r q + r^3 asin(R / r) - R^3 ln((r + q) / R))`.
//!
//! **A concave line through a turned notch.** Six cubes of 10: three below `z = 0` without the
//! quadrant `x, y < 0`, three above without the quadrant `x, y > 0`. The line `x = y = 0` is a
//! concave edge of each part, one tangent chain through the origin, where each part's notch
//! ends on the other part's face `z = 0`. An equal chamfer `d` (or a round `r`) of both edges
//! fills each notch's corner along 10 and is cut square by `z = 0`: `V = 6000 + 2 * 10 * a`,
//! `a = d^2 / 2` for the chamfer and `r^2 (1 - pi / 4)` for the round.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{
    BlendAsk, BlendOptions, Blended, Chamfer, CornerKind, CornerRoute, InsertError, JoinKind, Size,
    blend, classify, plan,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const R: f64 = 3.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn prism(segs: Vec<Segment>, z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(z0), mm(z1)), &doc)
        .unwrap()
        .body
}

fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect()
}

fn union(a: &Brep, b: &Brep) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Union, &mut cx).unwrap().body
}

fn shoulder() -> Brep {
    let plate = prism(
        polygon(&[[-11.0, -R], [11.0, -R], [11.0, R], [-11.0, R]]),
        -9.0,
        0.0,
    );
    let boss = prism(
        vec![Segment::circle(Point2::new(0.0, 0.0), R, Sense::Forward)],
        0.0,
        17.0,
    );
    union(&plate, &boss)
}

fn turned_notch() -> Brep {
    let down = prism(
        polygon(&[
            [-10.0, 0.0],
            [0.0, 0.0],
            [0.0, -10.0],
            [10.0, -10.0],
            [10.0, 10.0],
            [-10.0, 10.0],
        ]),
        -10.0,
        0.0,
    );
    let up = prism(
        polygon(&[
            [-10.0, -10.0],
            [10.0, -10.0],
            [10.0, 0.0],
            [0.0, 0.0],
            [0.0, 10.0],
            [-10.0, 10.0],
        ]),
        0.0,
        10.0,
    );
    union(&down, &up)
}

/// The edges whose middles pass `keep`.
fn edges(body: &Brep, keep: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => keep(curve.point(interval.mid())),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The shoulder's chain: every edge on the foot circle.
fn foot(body: &Brep) -> Vec<EdgeId> {
    let found = edges(body, |p| {
        (fmath::hypot(p.x, p.y) - R).abs() < 1e-9 && p.z.abs() < 1e-9
    });
    assert!(found.len() >= 2, "{found:?}");
    found
}

/// The turned notch's two concave edges on `x = y = 0`.
fn axis(body: &Brep) -> Vec<EdgeId> {
    let found = edges(body, |p| p.x.abs() < 1e-9 && p.y.abs() < 1e-9);
    assert_eq!(found.len(), 2);
    found
}

fn ask(edges: Vec<EdgeId>, size: &Size, section: Section) -> [BlendAsk; 1] {
    [BlendAsk {
        edges,
        size: size.clone(),
        section,
    }]
}

fn chamfer(edges: Vec<EdgeId>, d: f64) -> [BlendAsk; 1] {
    ask(edges, &Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord)
}

fn round(edges: Vec<EdgeId>, r: f64) -> [BlendAsk; 1] {
    ask(edges, &Size::Radius(mm(r)), Section::Circle)
}

fn run(body: &Brep, asks: &[BlendAsk]) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, asks, &mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn sound(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

/// The routes of the cliff corners of `asks` on `body`, at least one.
fn cliff_routes(body: &Brep, asks: &[BlendAsk]) -> Vec<CornerRoute> {
    let p = plan(body, asks, mm(1e-7), &mut Budget::unlimited(), &Stop::new()).unwrap();
    let routes: Vec<CornerRoute> = p
        .corners()
        .iter()
        .filter(|c| c.kind() == CornerKind::Join(JoinKind::Cliff))
        .map(|c| classify(body, &p, asks, c, &BlendOptions::default()))
        .collect();
    assert!(!routes.is_empty());
    routes
}

/// What the chamfer `d` of the shoulder adds: its ring clipped to the strip `|y| <= R`.
fn shoulder_added(d: f64) -> f64 {
    let f = |r: f64| {
        let q = (r * r - R * R).sqrt();
        (2.0 / 3.0)
            * (2.0 * R * r * q + fmath::powi(r, 3) * fmath::asin(R / r)
                - fmath::powi(R, 3) * fmath::ln((r + q) / R))
    };
    f(R + d) - f(R) - PI * R * R * d
}

#[test]
fn a_shoulder_touching_two_walls_is_a_tangent_cliff() {
    let body = shoulder();
    let routes = cliff_routes(&body, &chamfer(foot(&body), 0.75));
    assert_eq!(routes.len(), 2);
    assert!(routes.iter().all(|r| matches!(r, CornerRoute::Built(_))));
}

#[test]
fn a_shoulder_chamfer_is_cut_by_both_tangent_walls() {
    let body = shoulder();
    let base = 22.0 * 6.0 * 9.0 + 17.0 * PI * R * R;
    for d in [0.5, 0.75, 1.0] {
        let out = run(&body, &chamfer(foot(&body), d)).unwrap();
        let b = &out.done.body;
        sound(b);
        let v = vol(b);
        let want = base + shoulder_added(d);
        assert!((v - want).abs() <= 1e-9 * want, "d {d}: {v} != {want}");
    }
}

#[test]
fn a_shoulder_chamfer_is_the_same_bytes_twice() {
    let body = shoulder();
    let asks = chamfer(foot(&body), 0.75);
    let (a, b) = (run(&body, &asks).unwrap(), run(&body, &asks).unwrap());
    assert_eq!(
        scx_record::encode(&a.done.body).unwrap(),
        scx_record::encode(&b.done.body).unwrap()
    );
}

/// What the round `r` of the shoulder adds: the spandrel between the boss and the plate,
/// turned about the axis and clipped to the strip `|y| <= R`. With `rho = R + r - r cos phi`
/// the spandrel is `r (1 - sin phi)` high and `r sin phi dphi` wide, and the ring at `rho` is
/// `4 rho asin(R / rho)` long inside the strip (Simpson's rule, smooth in `phi`).
fn shoulder_round_added(r: f64) -> f64 {
    let n = 2000;
    let h = (PI / 2.0) / f64::from(n);
    let f = |phi: f64| {
        let rho = R + r - r * fmath::cos(phi);
        r * (1.0 - fmath::sin(phi)) * 4.0 * rho * fmath::asin(R / rho) * r * fmath::sin(phi)
    };
    let mut sum = f(0.0) + f(PI / 2.0);
    for i in 1..n {
        sum += f(f64::from(i) * h) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    sum * h / 3.0
}

/// The round of the shoulder (the pin's cliff join with a cylinder support, row `PF1303`):
/// each run past a tangent point has its plate rail off the plate and is cut by the wall
/// there, as the pin builds it on the continued supports. The pin's volumes (probe,
/// 303f928276) agree with this closed form to its quadrature (r 0.25 to 2).
#[test]
fn a_shoulder_round_is_cut_by_both_tangent_walls() {
    let body = shoulder();
    let base = 22.0 * 6.0 * 9.0 + 17.0 * PI * R * R;
    for r in [0.5, 1.0, 2.0] {
        let asks = round(foot(&body), r);
        assert!(
            cliff_routes(&body, &asks)
                .iter()
                .all(|c| matches!(c, CornerRoute::Built(_)))
        );
        let out = run(&body, &asks).unwrap_or_else(|e| panic!("r {r}: {e:?}"));
        let b = &out.done.body;
        sound(b);
        let (v, want) = (vol(b), base + shoulder_round_added(r));
        assert!((v - want).abs() <= 1e-9 * want, "r {r}: {v} != {want}");
    }
}

#[test]
fn a_line_through_a_turned_notch_is_two_square_cliffs() {
    let body = turned_notch();
    let routes = cliff_routes(&body, &chamfer(axis(&body), 1.0));
    assert_eq!(routes.len(), 1);
    assert!(matches!(routes[0], CornerRoute::Built(_)));
}

#[test]
fn a_turned_notch_chamfer_is_cut_square_on_both_sides() {
    let body = turned_notch();
    for d in [0.5, 1.0, 2.0] {
        let out = run(&body, &chamfer(axis(&body), d)).unwrap();
        let b = &out.done.body;
        sound(b);
        let (v, want) = (vol(b), 6000.0 + 10.0 * d * d);
        assert!((v - want).abs() <= 1e-9 * want, "d {d}: {v} != {want}");
    }
}

#[test]
fn a_turned_notch_round_is_cut_square_on_both_sides() {
    let body = turned_notch();
    for r in [0.5, 1.0, 2.0] {
        let out = run(&body, &round(axis(&body), r)).unwrap();
        let b = &out.done.body;
        sound(b);
        let (v, want) = (vol(b), 6000.0 + 20.0 * r * r * (1.0 - PI / 4.0));
        assert!((v - want).abs() <= 1e-9 * want, "r {r}: {v} != {want}");
    }
}

/// Unequal chamfers at a tangent cliff join (row `FC12-2`, the pin's `join::unequal_blends` at
/// a `cliff_join`, its test `cliff_join_requires_equal_chord_lengths`): the shoulder's foot
/// split by its two walls, the half `x < 0` chamfered `d0` and the other `d1`. Each chamfer is
/// on its own distance, so no section ends both at the join: the larger is too large and the
/// smaller is the size that builds, as the pin answers (`TooLarge`, size 0.5, kind `Distance`,
/// on the same body; 12-05 probe). Before, the join was refused as a setback join of unequal
/// sizes with no fit. Away from a cliff, unequal chamfers keep that refusal
/// (`cut_bar_chamfer::a_cut_bar_chamfer_with_mismatched_setbacks_is_refused_at_the_join`), as
/// the pin's comparison leaves them alone there.
#[test]
fn unequal_chamfers_at_a_tangent_cliff_join_name_the_smaller_as_the_fit() {
    let body = shoulder();
    let on_foot = |p: Point3| (fmath::hypot(p.x, p.y) - R).abs() < 1e-9 && p.z.abs() < 1e-9;
    let left = edges(&body, |p| on_foot(p) && p.x < 0.0);
    let right = edges(&body, |p| on_foot(p) && p.x > 0.0);
    for (d0, d1) in [(0.5, 1.0), (1.0, 0.5)] {
        let asks = [chamfer(left.clone(), d0), chamfer(right.clone(), d1)].concat();
        let larger = if d0 > d1 { &left } else { &right };
        match run(&body, &asks) {
            Err(InsertError::TooLarge { edge, fits, .. }) => {
                assert!(larger.contains(&edge), "{d0} {d1}: {edge:?}");
                assert!((fits - d0.min(d1)).abs() <= 1e-12, "{d0} {d1}: {fits}");
            }
            other => panic!(
                "{d0} {d1}: {:?}",
                other.map(|b| b.done.body.faces().count())
            ),
        }
    }
    // the fit builds: both halves at the smaller distance are the equal shoulder chamfer
    let asks = [chamfer(left, 0.5), chamfer(right, 0.5)].concat();
    let out = run(&body, &asks).unwrap();
    sound(&out.done.body);
}
