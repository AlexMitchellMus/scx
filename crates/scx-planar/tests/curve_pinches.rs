// Written for solidcorex. Apache-2.0.
//! Loops that touch at one point (PF1656): `region_of_curves` keeps them apart as loops of a
//! region with a pinch (`Region::with_pinches`) where the pin joins them into one loop
//! (`p2::join_touching_loops`, WR-405).
//!
//! The pin's own cases (`solidcore-ops/tests/sweep.rs`, #24569 and #9216) are extrusions,
//! ported in `scx-make`'s `profile_pinches`. Truths: areas in closed form, the pinch counts,
//! and each refusal by name.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{
    CurveRegions, CurveRegionsError, PlanarError, Region, RegionBooleanError, RegionOp, Segment,
    boolean, region_of_curves,
};

/// A piece as given, with its closed-form share of Green's area.
#[derive(Clone)]
struct Drawn {
    piece: (Curve, Extent1d),
    green: f64,
}

fn pt(a: [f64; 3]) -> Point3 {
    Point3::new(a[0], a[1], a[2])
}

fn line(a: [f64; 3], b: [f64; 3]) -> Drawn {
    Drawn {
        piece: (
            Curve::Line(Line::through(pt(a), pt(b)).unwrap()),
            Extent1d::new(0.0, 1.0).unwrap(),
        ),
        green: 0.5 * (a[0] * b[1] - a[1] * b[0]),
    }
}

/// The pin's `arc_about`: the arc of `radius` about `center` in the plane z = 0, turning
/// counter-clockwise about `(0, 0, turn)` from angle `start` to `end`, angle 0 along x.
fn arc_about(center: [f64; 2], turn: f64, radius: f64, start: f64, end: f64) -> Drawn {
    let frame = Frame::new(
        Point3::new(center[0], center[1], 0.0),
        Vec3::new(0.0, 0.0, turn),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let at = |t: f64| {
        [
            center[0] + radius * fmath::cos(t),
            center[1] + radius * turn * fmath::sin(t),
        ]
    };
    let (p, q) = (at(start), at(end));
    // half the integral of x dy - y dx: the chord's share about the origin plus the sector
    let chord = [q[0] - p[0], q[1] - p[1]];
    let green = 0.5
        * (center[0] * chord[1] - center[1] * chord[0] + radius * radius * turn * (end - start));
    Drawn {
        piece: (
            Curve::Circle(Circle::new(frame, Length::from_mm(radius), Sense::Forward).unwrap()),
            Extent1d::new(start, end).unwrap(),
        ),
        green,
    }
}

fn res() -> Resolution {
    Resolution::DEFAULT
}

fn found(drawn: &[Drawn]) -> Result<CurveRegions, CurveRegionsError> {
    let pieces: Vec<_> = drawn.iter().map(|d| d.piece.clone()).collect();
    region_of_curves(&pieces, res(), &mut Budget::unlimited(), &Stop::new())
}

/// The area the drawn profile bounds, its holes running clockwise (the pin's
/// `area_bounded`).
fn green(drawn: &[Drawn]) -> f64 {
    drawn.iter().map(|d| d.green).sum()
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

fn seg_line(a: [f64; 2], b: [f64; 2]) -> Segment {
    Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
}

fn poly(pts: &[[f64; 2]]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| seg_line(pts[i], pts[(i + 1) % pts.len()]))
        .collect()
}

/// A triangle hole whose corner touches the square's side at the side's vertex: `new`
/// refuses the touch, `with_pinches` builds it with the one pinch and the area less the
/// hole; `unpinched` refuses it by name.
#[test]
fn a_hole_touching_at_a_vertex_is_a_pinch_only_when_asked() {
    let outer = poly(&[
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 5.0],
        [10.0, 10.0],
        [0.0, 10.0],
    ]);
    let hole = poly(&[[10.0, 5.0], [6.0, 3.0], [6.0, 7.0]]);
    let e = Region::new(outer.clone(), vec![hole.clone()], res()).unwrap_err();
    assert!(matches!(e, PlanarError::Touching { .. }), "{e:?}");
    let r = Region::with_pinches(outer.clone(), vec![hole], res()).unwrap();
    assert_eq!(r.pinches(), &[Point2::new(10.0, 5.0)]);
    assert!(rel(r.area(), 100.0 - 8.0) < 1e-12, "{}", r.area());
    assert_eq!(
        r.unpinched().unwrap_err(),
        PlanarError::Pinched {
            at: Point2::new(10.0, 5.0)
        }
    );
    // with no pinch, with_pinches is new
    let plain = poly(&[[2.0, 2.0], [4.0, 2.0], [3.0, 4.0]]);
    assert_eq!(
        Region::with_pinches(outer.clone(), vec![plain.clone()], res()).unwrap(),
        Region::new(outer, vec![plain], res()).unwrap()
    );
}

/// Two holes meeting at a vertex: a bow tie of two triangles inside a square builds with the
/// pinch; a triangle with a ray into the other's wedge is refused as crossing.
#[test]
fn holes_meeting_at_a_vertex_are_a_pinch_unless_they_cross_there() {
    let outer = poly(&[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]]);
    let left = poly(&[[5.0, 5.0], [2.0, 3.0], [2.0, 7.0]]);
    let right = poly(&[[5.0, 5.0], [8.0, 7.0], [8.0, 3.0]]);
    let r = Region::with_pinches(outer.clone(), vec![left.clone(), right], res()).unwrap();
    assert_eq!(r.pinches().len(), 1);
    assert!(rel(r.area(), 100.0 - 12.0) < 1e-12, "{}", r.area());
    // a hole with one ray into the left triangle's wedge and one out of it
    let across = poly(&[[5.0, 5.0], [1.0, 5.0], [5.0, 9.0]]);
    let e = Region::with_pinches(outer, vec![left, across], res()).unwrap_err();
    assert!(matches!(e, PlanarError::Crossing { .. }), "{e:?}");
}

/// A circle tangent to a side at the side's vertex (its seam there) is a pinch; the same
/// circle with its seam elsewhere touches the side with no shared vertex, and is refused
/// as a touch, as the pin keeps it (it joins loops only at shared starts).
#[test]
fn a_circle_touching_a_side_is_a_pinch_only_at_its_seam() {
    let square_split = |y: f64| {
        poly(&[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, y],
            [10.0, 10.0],
            [0.0, 10.0],
        ])
    };
    let mut p: Vec<Drawn> = square_split(5.0)
        .iter()
        .map(|s| {
            let (a, b) = (s.start(), s.end());
            line([a.x, a.y, 0.0], [b.x, b.y, 0.0])
        })
        .collect();
    p.push(arc_about([7.0, 5.0], -1.0, 3.0, 0.0, TAU));
    let c = found(&p).unwrap();
    assert_eq!(c.regions.len(), 1);
    assert_eq!(c.regions[0].region.pinches().len(), 1);
    // the area in closed form, and by Green's theorem over the pieces as drawn
    assert!(rel(c.regions[0].region.area(), 100.0 - 9.0 * PI) < 1e-12);
    assert!(rel(green(&p), 100.0 - 9.0 * PI) < 1e-12);
    // the seam a quarter turn away
    p.pop();
    p.push(arc_about([7.0, 5.0], -1.0, 3.0, FRAC_PI_2, FRAC_PI_2 + TAU));
    let e = found(&p).unwrap_err();
    assert!(matches!(e, CurveRegionsError::Touching { .. }), "{e:?}");
}

/// The Boolean does not arrange a region with a pinch yet: it refuses it by name.
#[test]
fn the_boolean_refuses_a_pinched_operand() {
    let outer = poly(&[
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 5.0],
        [10.0, 10.0],
        [0.0, 10.0],
    ]);
    let hole = poly(&[[10.0, 5.0], [6.0, 3.0], [6.0, 7.0]]);
    let pinched = Region::with_pinches(outer, vec![hole], res()).unwrap();
    let other = Region::new(
        poly(&[[1.0, 1.0], [3.0, 1.0], [3.0, 3.0], [1.0, 3.0]]),
        vec![],
        res(),
    )
    .unwrap();
    let e = boolean(
        &[&pinched],
        &[&other],
        RegionOp::Union,
        res(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_err();
    assert_eq!(e, RegionBooleanError::Pinched);
}
