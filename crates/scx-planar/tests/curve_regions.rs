// Written for solidcorex. Apache-2.0.
//! `region_of_curves` and `regions_in_frame` (PF1634): loose space curves to the regions they
//! bound. Truths: areas in closed form (polygons, circles, an ellipse `pi a b`, a parabolic
//! segment two thirds of its box), the nesting the pin's planar faces keep (even depth),
//! the frame's normal by the right-hand rule about the first piece, and each refusal by name.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{PI, TAU};

use scx_curve::{Circle, Curve, Ellipse, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{CurveRegions, CurveRegionsError, region_of_curves, regions_in_frame};

type Piece = (Curve, Extent1d);

fn pt(a: [f64; 3]) -> Point3 {
    Point3::new(a[0], a[1], a[2])
}

fn v(a: [f64; 3]) -> Vec3 {
    Vec3::new(a[0], a[1], a[2])
}

fn res() -> Resolution {
    Resolution::DEFAULT
}

fn line(a: [f64; 3], b: [f64; 3]) -> Piece {
    (
        Curve::Line(Line::through(pt(a), pt(b)).unwrap()),
        Extent1d::new(0.0, 1.0).unwrap(),
    )
}

fn polygon(pts: &[[f64; 3]]) -> Vec<Piece> {
    (0..pts.len())
        .map(|i| line(pts[i], pts[(i + 1) % pts.len()]))
        .collect()
}

fn square(x: f64, y: f64, s: f64) -> Vec<Piece> {
    polygon(&[
        [x, y, 0.0],
        [x + s, y, 0.0],
        [x + s, y + s, 0.0],
        [x, y + s, 0.0],
    ])
}

fn circle(c: [f64; 3], axis: [f64; 3], r: f64) -> Piece {
    let frame = Frame::new(pt(c), v(axis), v([1.0, 0.0, 0.0])).unwrap();
    (
        Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap()),
        Extent1d::new(0.0, TAU).unwrap(),
    )
}

fn found(pieces: &[Piece]) -> Result<CurveRegions, CurveRegionsError> {
    region_of_curves(pieces, res(), &mut Budget::unlimited(), &Stop::new())
}

fn areas(c: &CurveRegions) -> Vec<f64> {
    c.regions.iter().map(|r| r.region.area()).collect()
}

fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol * b.abs().max(1.0)
}

#[test]
fn a_square_in_any_order_and_direction_is_one_region() {
    let mut s = square(0.0, 0.0, 10.0);
    s.swap(0, 2);
    let (c, e) = s[1].clone();
    let Curve::Line(l) = c else { panic!() };
    // the second side run backwards
    let back = Line::through(l.point(1.0), l.point(0.0)).unwrap();
    s[1] = (Curve::Line(back), e);
    let r = found(&s).unwrap();
    assert_eq!(r.regions.len(), 1);
    assert!(close(areas(&r)[0], 100.0, 1e-12));
    assert_eq!(r.regions[0].joins, vec![vec![false; 4]]);
}

#[test]
fn ends_missing_by_less_than_the_zone_close() {
    let gap = res().zone().mm() * 0.5;
    let s = vec![
        line([0.0, 0.0, 0.0], [10.0, 0.0, 0.0]),
        line([10.0, gap, 0.0], [10.0, 10.0, 0.0]),
        line([10.0, 10.0, 0.0], [0.0, 10.0, 0.0]),
        line([0.0, 10.0, 0.0], [0.0, gap, 0.0]),
    ];
    let r = found(&s).unwrap();
    assert!(close(areas(&r)[0], 100.0, 1e-6));
}

// A square holding a circle holding a smaller square: the square with its hole, and the
// small square (depth 2) again a region, as the pin keeps faces at even depth.
#[test]
fn loops_nest_at_even_depth() {
    let mut p = square(0.0, 0.0, 20.0);
    p.push(circle([10.0, 10.0, 0.0], [0.0, 0.0, 1.0], 6.0));
    p.extend(square(8.0, 8.0, 4.0));
    let r = found(&p).unwrap();
    assert_eq!(r.regions.len(), 2);
    let a = areas(&r);
    assert!(close(a[0], 400.0 - 36.0 * PI, 1e-9), "{a:?}");
    assert!(close(a[1], 16.0, 1e-12), "{a:?}");
    assert_eq!(r.regions[0].region.holes().len(), 1);
    assert!(r.regions[1].region.holes().is_empty());
}

#[test]
fn two_squares_apart_are_two_regions() {
    let mut p = square(0.0, 0.0, 2.0);
    p.extend(square(5.0, 0.0, 3.0));
    let r = found(&p).unwrap();
    assert_eq!(areas(&r).len(), 2);
    assert!(close(areas(&r)[1], 9.0, 1e-12));
}

// The plane's normal follows the first piece's loop: a clockwise square faces -z.
#[test]
fn the_frame_follows_the_first_piece() {
    let ccw = found(&square(0.0, 0.0, 1.0)).unwrap();
    assert!(ccw.frame.z().as_vec().dot(v([0.0, 0.0, 1.0])) > 1.0 - 1e-12);
    let cw = polygon(&[
        [0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
    ]);
    let r = found(&cw).unwrap();
    assert!(r.frame.z().as_vec().dot(v([0.0, 0.0, -1.0])) > 1.0 - 1e-12);
    assert!(close(areas(&r)[0], 1.0, 1e-12));
}

// A triangle in a tilted plane far from the origin: its area is half the cross product.
#[test]
fn a_tilted_triangle_far_away_keeps_its_area() {
    let (a, b, c) = (
        [1250.0, -2125.0, 600.0],
        [1260.0, -2120.0, 607.0],
        [1251.0, -2110.0, 590.0],
    );
    let r = found(&polygon(&[a, b, c])).unwrap();
    let want = 0.5 * (pt(b) - pt(a)).cross(pt(c) - pt(a)).length();
    assert!(close(areas(&r)[0], want, 1e-10), "{} {want}", areas(&r)[0]);
}

// An ellipse 4 by 2 seen whole: pi a b, exactly (its rational spans).
#[test]
fn a_whole_ellipse_bounds_pi_a_b() {
    let frame = Frame::new(pt([3.0, 1.0, 5.0]), v([0.0, 0.0, 1.0]), v([1.0, 1.0, 0.0])).unwrap();
    let e = Ellipse::new(
        frame,
        Length::from_mm(4.0),
        Length::from_mm(2.0),
        Sense::Forward,
    )
    .unwrap();
    let r = found(&[(Curve::Ellipse(e), Extent1d::new(0.0, TAU).unwrap())]).unwrap();
    assert!(close(areas(&r)[0], 8.0 * PI, 1e-9), "{}", areas(&r)[0]);
}

// A circle seen aslant in its own plane: a whole circle about a tilted axis.
#[test]
fn a_tilted_circle_bounds_its_disc() {
    let r = found(&[circle([1.0, 2.0, 3.0], [1.0, 2.0, 2.0], 3.0)]).unwrap();
    assert!(close(areas(&r)[0], 9.0 * PI, 1e-9), "{}", areas(&r)[0]);
}

/// The parabola y = 4 - x^2 over -2..2 as one quadratic NURBS of two spans (each half a
/// Bezier span, meeting flat at the apex (0, 4)).
fn arch() -> Piece {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]).unwrap();
    let points = vec![
        [-2.0, 0.0, 0.0],
        [-1.0, 4.0, 0.0],
        [1.0, 4.0, 0.0],
        [2.0, 0.0, 0.0],
    ];
    let c = NurbsCurve::new(knots, points, None).unwrap();
    (Curve::from(c), Extent1d::new(0.0, 1.0).unwrap())
}

// The arch over its base: the integral of 4 - x^2 over -2..2, 32 / 3. One NURBS curve of two
// spans: one wall (the second span joined to the first).
#[test]
fn a_nurbs_arch_is_one_wall_of_two_spans() {
    let p = vec![arch(), line([2.0, 0.0, 0.0], [-2.0, 0.0, 0.0])];
    let r = found(&p).unwrap();
    assert!(close(areas(&r)[0], 32.0 / 3.0, 1e-12), "{}", areas(&r)[0]);
    let joins = &r.regions[0].joins[0];
    assert_eq!(joins.len(), 3);
    assert_eq!(joins.iter().filter(|&&j| j).count(), 1, "{joins:?}");
}

#[test]
fn an_open_chain_is_refused() {
    let mut s = square(0.0, 0.0, 10.0);
    s.pop();
    assert!(matches!(
        found(&s),
        Err(CurveRegionsError::Open { piece: 0 })
    ));
}

#[test]
fn crossing_loops_are_refused() {
    let mut p = square(0.0, 0.0, 10.0);
    p.extend(square(5.0, 5.0, 10.0));
    let e = found(&p).unwrap_err();
    assert!(
        matches!(e, CurveRegionsError::Crossing { a: 0, b: 4 }),
        "{e:?}"
    );
}

#[test]
fn a_hole_touching_its_outer_loop_is_refused() {
    let mut p = square(0.0, 0.0, 10.0);
    p.push(circle([5.0, 3.0, 0.0], [0.0, 0.0, 1.0], 3.0));
    let e = found(&p).unwrap_err();
    assert!(
        matches!(e, CurveRegionsError::Touching { a: 0, b: 4 }),
        "{e:?}"
    );
}

#[test]
fn a_figure_eight_is_refused() {
    let p = polygon(&[
        [0.0, 0.0, 0.0],
        [2.0, 2.0, 0.0],
        [2.0, 0.0, 0.0],
        [0.0, 2.0, 0.0],
    ]);
    let e = found(&p).unwrap_err();
    assert!(
        matches!(e, CurveRegionsError::Loop { piece: 0, .. }),
        "{e:?}"
    );
}

#[test]
fn pieces_in_no_plane_are_refused() {
    let p = polygon(&[
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 1.0],
    ]);
    assert_eq!(found(&p).unwrap_err(), CurveRegionsError::NotPlanar);
    let along = vec![
        line([0.0; 3], [1.0, 0.0, 0.0]),
        line([1.0, 0.0, 0.0], [0.0; 3]),
    ];
    assert_eq!(found(&along).unwrap_err(), CurveRegionsError::NotPlanar);
    assert_eq!(found(&[]).unwrap_err(), CurveRegionsError::NoPieces);
}

#[test]
fn a_piece_off_the_callers_plane_is_refused() {
    let lifted = Frame::new(pt([0.0, 0.0, 1.0]), v([0.0, 0.0, 1.0]), v([1.0, 0.0, 0.0])).unwrap();
    let e = regions_in_frame(
        &square(0.0, 0.0, 1.0),
        &lifted,
        res(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_err();
    assert_eq!(e, CurveRegionsError::OffPlane { piece: 0 });
    assert_eq!(e.name(), "curve_regions_off_plane");
}

// In the caller's frame turned over, the region is the mirror image: the same area.
#[test]
fn the_callers_frame_either_way_up() {
    let down = Frame::new(Point3::ORIGIN, v([0.0, 0.0, -1.0]), v([1.0, 0.0, 0.0])).unwrap();
    let r = regions_in_frame(
        &square(0.0, 0.0, 2.0),
        &down,
        res(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(close(r[0].region.area(), 4.0, 1e-12));
}
