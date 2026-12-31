// Written for solidcorex. Apache-2.0.
//! Two guide rails that pass each other round a loft's sections (#3659, `PF12938`): refused by
//! name, with both fits, on solids and on sheets. Beside them the lofts that must stay: rails that
//! end on their own side, that cross at one point, that pass on the loft's own walls, or that
//! really run the long way round. Volumes and areas are by hand: a prism is its outline's times
//! its height, and rails that lie on a cylinder guide the cylinder.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::{Outcome, PlainCx, Scratch, Warning, WarningKind};
use scx_brep::{Brep, Document};
use scx_make::loft::{
    CurveSection, Loft, LoftError, LoftRefusal, Section, SpaceEnds, loft_rails, loft_rails_space,
};
use scx_make::{MakeError, RailFit};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::Segment;

const HIGH: f64 = 30.0;
const FITS: [RailFit; 2] = [RailFit::Scale, RailFit::Stretch];

fn level(z: f64) -> Frame {
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

/// The square of side 16 about the axis at heights 0 and 30.
fn squares() -> [Section; 2] {
    let p = [(-8.0, -8.0), (8.0, -8.0), (8.0, 8.0), (-8.0, 8.0)].map(|(x, y)| Point2::new(x, y));
    [0.0, HIGH].map(|z| {
        let sides = (0..4).map(|i| Segment::line(p[i], p[(i + 1) % 4]));
        Section::new(level(z), sides.collect())
    })
}

/// The circle of radius 8 about the axis at heights 0 and 30.
fn circles() -> [Section; 2] {
    let round = || Segment::circle(Point2::new(0.0, 0.0), 8.0, Sense::Forward);
    [0.0, HIGH].map(|z| Section::new(level(z), vec![round()]))
}

fn polyline(points: Vec<[f64; 3]>) -> NurbsCurve<3> {
    let last = points.len() - 1;
    let mut knots = vec![0.0];
    knots.extend((0..=last).map(|i| i as f64));
    knots.push(last as f64);
    NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap()
}

/// The straight rail from `a` on the lower section to `b` on the upper.
fn line(a: [f64; 2], b: [f64; 2]) -> NurbsCurve<3> {
    polyline(vec![[a[0], a[1], 0.0], [b[0], b[1], HIGH]])
}

/// The rail whose `x, y` at `f` of the height is `at(f)`, in `n` chords.
fn along(n: u32, at: impl Fn(f64) -> [f64; 2]) -> NurbsCurve<3> {
    let point = |i: u32| {
        let f = f64::from(i) / f64::from(n);
        let [x, y] = at(f);
        [x, y, HIGH * f]
    };
    polyline((0..=n).map(point).collect())
}

/// The helix on the cylinder of radius 8 from `from` degrees by `by`.
fn helix(from: f64, by: f64) -> NurbsCurve<3> {
    along(360, |f| {
        let t = (from + by * f).to_radians();
        [8.0 * fmath::cos(t), 8.0 * fmath::sin(t)]
    })
}

/// The loft's body and what it owes.
fn built(
    sections: &[Section],
    rails: &[NurbsCurve<3>],
    fit: RailFit,
) -> Result<(Brep, Vec<Owed>), LoftError> {
    let doc = Document::with_resolution(Resolution::default());
    let tolerance = Accuracy::new(Length::from_mm(1e-3)).unwrap();
    let made = loft_rails(
        sections,
        &Loft::new(),
        rails,
        fit,
        tolerance,
        &mut PlainCx::new().cx(&doc),
    );
    match made {
        Ok(m) => {
            let sampled = |w: &Warning| match w.kind {
                WarningKind::Sampled { owed } => Some(owed),
                _ => None,
            };
            let owed = m.warnings().iter().filter_map(sampled).collect();
            Ok((m.body, owed))
        }
        Err(MakeError::Loft(e)) => Err(e),
        Err(other) => panic!("{other:?}"),
    }
}

fn volume(body: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap()).with_about(Point3::ORIGIN);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    mass(body, &spec, &mut Scratch::new(), &mut budget, &stop)
        .unwrap()
        .volume
}

fn full_clean(body: &Brep, what: &str) {
    let doc = Document::with_resolution(Resolution::default());
    let full = scx_check::Scope::Full;
    let report = scx_check::check(body, &mut PlainCx::new().cx(&doc), full).unwrap();
    assert!(report.is_clean(), "{what}: {report:?}");
}

/// Both orders of two rails.
fn orders(a: &NurbsCurve<3>, b: &NurbsCurve<3>) -> [[NurbsCurve<3>; 2]; 2] {
    [[a.clone(), b.clone()], [b.clone(), a.clone()]]
}

/// #3659's three lofts. The first rail's place on the outline goes from 0 to `1 + (y + 8) / 16`
/// sides and passes the second's, 1, at the inverse of that. To (8, 8) the rail runs up the
/// diagonal, as near the one way round as the other.
#[test]
fn rails_that_pass_each_other_are_refused_with_both_fits() {
    let fixed = line([8.0, -8.0], [8.0, -8.0]);
    for fit in FITS {
        for y in [-7.9, -4.0, 0.0, 7.9] {
            let passing = line([-8.0, -8.0], [8.0, y]);
            for rails in orders(&passing, &fixed) {
                let e = built(&squares(), &rails, fit).unwrap_err();
                let LoftError::Refused(LoftRefusal::RailsMeetApart {
                    span: 0,
                    at,
                    rails: [0, 1],
                }) = e
                else {
                    panic!("{y}: {e:?}")
                };
                let want = 1.0 / (1.0 + (y + 8.0) / 16.0);
                assert!((at - want).abs() < 1e-9, "{y}: {at}");
                assert!(e.to_string().contains("add a section between"), "{e}");
            }
        }
        // the same seen in a mirror is the same answer
        for (from, to, corner) in [
            ([-8.0, -8.0], [8.0, 8.0], [8.0, -8.0]),
            ([8.0, -8.0], [-8.0, 8.0], [-8.0, -8.0]),
        ] {
            for rails in orders(&line(from, to), &line(corner, corner)) {
                let e = built(&squares(), &rails, fit).unwrap_err();
                assert_eq!(e.name(), "loft_turn_undecided", "{to:?}: {e:?}");
            }
        }
    }
}

/// Short of the other's corner, along one side or a hair apart: the prism, 16 x 16 x 30.
#[test]
fn rails_on_their_own_sides_keep_the_prism() {
    let fixed = line([8.0, -8.0], [8.0, -8.0]);
    let start = [-8.0, -8.0];
    let pairs = [
        (line(start, [0.0, -8.0]), fixed.clone()),
        (line(start, [7.99, -8.0]), fixed),
        (line(start, [0.0, -8.0]), line([-7.99, -8.0], [0.01, -8.0])),
    ];
    for fit in FITS {
        for (k, (a, b)) in pairs.iter().enumerate() {
            for rails in orders(a, b) {
                let (body, _) = built(&squares(), &rails, fit).unwrap();
                let v = volume(&body);
                assert!((v - 7680.0).abs() < 1e-6 * 7680.0, "{k}: {v}");
            }
        }
    }
}

/// Rails that cross where both guide one point: straight along one side, and both bowed out alike,
/// which slides every section sideways as it is. The second bowed alone by 1 passes the first
/// 0.96 away and is refused; bowed by 0.0005, half the tolerance, it is still one point.
#[test]
fn rails_that_cross_at_one_point_keep_the_loft() {
    let bowed = |x0: f64, x1: f64, out: f64| {
        along(64, move |f| {
            [x0 + (x1 - x0) * f, -8.0 - 4.0 * out * f * (1.0 - f)]
        })
    };
    for (a, b, within) in [
        (bowed(-8.0, 8.0, 0.0), bowed(0.0, -4.0, 0.0), 1e-6),
        (bowed(-8.0, 8.0, 0.0), bowed(0.0, -4.0, 5e-4), 1e-3),
        (bowed(-8.0, 8.0, 2.0), bowed(0.0, -4.0, 2.0), 1e-3),
    ] {
        for rails in orders(&a, &b) {
            let (body, _) = built(&squares(), &rails, RailFit::Scale).unwrap();
            full_clean(&body, "crossing");
            let v = volume(&body);
            assert!((v - 7680.0).abs() < within * 7680.0, "{v}");
        }
    }
    for fit in FITS {
        for rails in orders(&bowed(-8.0, 8.0, 0.0), &bowed(0.0, -4.0, 1.0)) {
            let e = built(&squares(), &rails, fit).unwrap_err();
            assert_eq!(e.name(), "loft_rails_meet_apart", "{e:?}");
        }
    }
}

/// Two rails on the walls themselves, the first over by the square of the height. A rail guides the
/// point that lies as far round the outline as the height goes, so the two guide one point 0.4 of
/// the way up while they are 5.44 and 1.6 from the middle of the side: refused, as passing rails
/// are off the walls.
#[test]
fn rails_that_pass_unevenly_on_the_walls_are_refused() {
    let a = along(64, |f| [-8.0 + 16.0 * f * f, -8.0]);
    for rails in orders(&a, &line([0.0, -8.0], [-4.0, -8.0])) {
        let e = built(&squares(), &rails, RailFit::Scale).unwrap_err();
        assert_eq!(e.name(), "loft_rails_meet_apart", "{e:?}");
    }
}

/// A rail that lies on the prism and runs round it at an even pace, past the three corners that the
/// other does not keep to: its shorter way would pass the other. The prism stays, and the longer
/// way is owed.
#[test]
fn a_rail_that_really_runs_round_the_far_sides_is_followed() {
    let corners = [[-8.0, -8.0], [8.0, -8.0], [8.0, 8.0], [-8.0, 8.0]];
    let round = along(600, |f| {
        let u = (-2.5 * f).rem_euclid(4.0);
        let (a, b) = (corners[u as usize % 4], corners[(u as usize + 1) % 4]);
        [0, 1].map(|i| a[i] + (b[i] - a[i]) * u.fract())
    });
    for fit in FITS {
        for rails in orders(&round, &line([8.0, -8.0], [8.0, -8.0])) {
            let (body, owed) = built(&squares(), &rails, fit).unwrap();
            full_clean(&body, "round the far sides");
            let v = volume(&body);
            assert!((v - 7680.0).abs() < 1e-3 * 7680.0, "{v}");
            assert!(owed.contains(&Owed::RailWayRound), "{owed:?}");
        }
    }
}

/// Helices on a cylinder, whose own way round is the answer: a quarter, about half round (one a
/// little more, one a little less), and three quarters round past a rail that stays, on the far
/// side of it, wherever round the cylinder they begin (the loft begins its circles by the rails).
/// Each is the cylinder but for the circle's own pace between its quarters, and only where the
/// rails go the longer way past each other is that owed. Straight rails that pass are refused
/// wherever they begin.
#[test]
fn a_rail_that_really_runs_the_long_way_round_is_followed() {
    let cylinder = core::f64::consts::PI * 64.0 * HIGH;
    for turn in [0.0, 30.0, 35.13, 108.86] {
        for (a, b, longer) in [
            ((0.0, 90.0), (180.0, 90.0), false),
            ((0.0, 175.0), (180.0, 185.0), false),
            ((0.0, 225.0), (270.0, 0.0), true),
            ((0.0, 225.0), (300.0, 20.0), true),
        ] {
            for rails in orders(&helix(turn + a.0, a.1), &helix(turn + b.0, b.1)) {
                let what = format!("{turn}: {a:?} {b:?}");
                let (body, owed) = built(&circles(), &rails, RailFit::Scale).unwrap();
                full_clean(&body, &what);
                let v = volume(&body);
                assert!((v - cylinder).abs() < 1.5e-2 * cylinder, "{what}: {v}");
                assert_eq!(
                    owed.contains(&Owed::RailWayRound),
                    longer,
                    "{what}: {owed:?}"
                );
            }
        }
        let at = |degrees: f64| {
            let t = (turn + degrees).to_radians();
            [8.0 * fmath::cos(t), 8.0 * fmath::sin(t)]
        };
        for rails in orders(&line(at(0.0), at(100.0)), &line(at(90.0), at(90.0))) {
            let e = built(&circles(), &rails, RailFit::Scale).unwrap_err();
            assert_eq!(e.name(), "loft_rails_meet_apart", "{turn}: {e:?}");
        }
    }
}

/// Three sides of the square of side 16 at height `z`, open where the fourth would be.
fn three_sides(z: f64) -> CurveSection {
    CurveSection {
        curve: polyline(vec![
            [-8.0, 8.0, z],
            [-8.0, -8.0, z],
            [8.0, -8.0, z],
            [8.0, 8.0, z],
        ]),
        plane: Some((Point3::new(0.0, 0.0, z), Vec3::Z.normalized().unwrap())),
    }
}

/// The sheet through open sections along `rails`.
fn sheet(
    sections: &[CurveSection],
    rails: &[NurbsCurve<3>],
    fit: RailFit,
) -> Result<Brep, LoftError> {
    let doc = Document::with_resolution(Resolution::default());
    let tolerance = Accuracy::new(Length::from_mm(1e-3)).unwrap();
    let ends = SpaceEnds::Open;
    let mut plain = PlainCx::new();
    match loft_rails_space(sections, rails, fit, tolerance, ends, &mut plain.cx(&doc)) {
        Ok(m) => Ok(m.body),
        Err(MakeError::Loft(e)) => Err(e),
        Err(other) => panic!("{other:?}"),
    }
}

/// Open sections, three sides of the square: a sheet is asked as a solid is.
#[test]
fn rails_that_pass_along_a_sheet_are_refused() {
    let fixed = line([8.0, -8.0], [8.0, -8.0]);
    for fit in FITS {
        for rails in orders(&line([-8.0, -8.0], [8.0, 0.0]), &fixed) {
            let e = sheet(&[0.0, HIGH].map(three_sides), &rails, fit).unwrap_err();
            assert_eq!(e.name(), "loft_rails_meet_apart", "{e:?}");
        }
        for (a, b) in [
            (line([-8.0, -8.0], [0.0, -8.0]), fixed.clone()),
            (
                line([-8.0, -8.0], [8.0, -8.0]),
                line([0.0, -8.0], [-4.0, -8.0]),
            ),
        ] {
            for rails in orders(&a, &b) {
                let made = sheet(&[0.0, HIGH].map(three_sides), &rails, fit).unwrap();
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let accuracy = RelAccuracy::new(1e-9).unwrap();
                let area = scx_mass::area(&made, accuracy, &mut Scratch::new(), &mut budget, &stop);
                assert!((area.unwrap().value - 1440.0).abs() < 1e-3);
            }
        }
    }
}

/// Three sections, the rails on their own sides between two of them and passing between the other
/// two: the refusal says between which, for a solid and for a sheet, with both fits.
#[test]
fn the_refusal_says_between_which_two_sections_the_rails_pass() {
    let levels = [0.0, HIGH, 2.0 * HIGH];
    let square = squares()[0].clone();
    let solids = levels.map(|z| Section::new(level(z), square.segments.clone()));
    let sheets = levels.map(three_sides);
    let up = |[a, b, c]: [[f64; 2]; 3]| {
        polyline(vec![
            [a[0], a[1], levels[0]],
            [b[0], b[1], levels[1]],
            [c[0], c[1], levels[2]],
        ])
    };
    let fixed = up([[8.0, -8.0]; 3]);
    let (start, half, past) = ([-8.0, -8.0], [0.0, -8.0], [8.0, 0.0]);
    for (passing, span) in [(up([start, past, past]), 0), (up([start, half, past]), 1)] {
        for fit in FITS {
            for rails in orders(&passing, &fixed) {
                let solid = built(&solids, &rails, fit).unwrap_err();
                let sheet = sheet(&sheets, &rails, fit).unwrap_err();
                for e in [solid, sheet] {
                    assert!(
                        matches!(
                            e,
                            LoftError::Refused(LoftRefusal::RailsMeetApart { span: s, .. })
                                if s == span
                        ),
                        "{span}: {e:?}"
                    );
                }
            }
        }
    }
}
