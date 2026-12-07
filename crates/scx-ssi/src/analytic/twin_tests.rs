// Written for solidcorex. Apache-2.0.
//! Twin walls (rows PF1560, PF1577): two patches of one procedural record, and revolutions
//! or screws of collinear pieces of one line about one axis, answer their overlap exactly.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::float_cmp,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Closed, Procedural, Revolution, Surface};

use super::{Intersection, Overlap, intersect};

/// The revolution about `z` of the line `o + t d` over `t` in `[0, 1]`, as one motion
/// records a wall: a skew line, so a one-sheet hyperboloid.
fn wall(o: Point3, d: Vec3) -> Surface {
    let rev = Revolution::new(
        &Curve::Line(Line::new(o, d).unwrap()),
        Extent1d::new(0.0, 1.0).unwrap(),
        Point3::new(0.0, 0.0, 0.0),
        Vec3::Z,
    )
    .unwrap();
    Surface::Procedural(Arc::new(Procedural::new(rev).unwrap()))
}

fn ext(u1: f64, v0: f64, v1: f64) -> Extent2d {
    Extent2d::from_bounds(0.0, v0, u1, v1).unwrap()
}

fn ask(a: &Surface, ae: &Extent2d, b: &Surface, be: &Extent2d) -> Closed<Intersection> {
    let acc = Accuracy::new(Length::from_mm(1e-9)).unwrap();
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    intersect(a, ae, b, be, [acc, acc], res)
}

fn pieces(x: Closed<Intersection>) -> Vec<Overlap> {
    match x {
        Closed::Solved(Intersection::Coincident(p)) => p,
        other => panic!("{other:?}"),
    }
}

/// Every vertex of every piece is one point on both surfaces.
fn one_place(a: &Surface, b: &Surface, ps: &[Overlap]) {
    for p in ps {
        for (x, y) in p.on_a.iter().zip(&p.on_b) {
            let d = (a.point(*x) - b.point(*y)).length();
            assert!(d < 1e-9, "{x:?} {y:?} {d}");
        }
    }
}

/// The bar end's twin walls: an edge split where two sub-patches meet stands a wall on each
/// collinear piece, about one axis. They touch along the split point's orbit: one piece of no
/// width, at the first's `v = 0` and the second's `v = 1`, over the shared turn.
#[test]
fn walls_on_collinear_pieces_of_a_line_touch_along_the_split_points_orbit() {
    let (o, d) = (Point3::new(13.0, 0.0, 1.8), Vec3::new(-0.1, 1.3, 0.04));
    let a = wall(o, d);
    let b = wall(o - d * 1.4, d * 1.4);
    let e = ext(0.78, 0.0, 1.0);
    let ps = pieces(ask(&a, &e, &b, &e));
    assert_eq!(ps.len(), 1);
    let p = &ps[0];
    assert!(p.on_a.iter().all(|q| q.y == 0.0), "{p:?}");
    assert!(p.on_b.iter().all(|q| q.y == 1.0), "{p:?}");
    let us: Vec<f64> = p.on_a.iter().map(|q| q.x).collect();
    assert_eq!(us.iter().copied().fold(f64::INFINITY, f64::min), 0.0);
    assert_eq!(us.iter().copied().fold(0.0, f64::max), 0.78);
    one_place(&a, &b, &ps);
    // swapped: the same touch, seen from the other side
    let back = pieces(ask(&b, &e, &a, &e));
    assert!(back[0].on_a.iter().all(|q| q.y == 1.0), "{back:?}");
}

/// Collinear pieces that overlap, the second run the other way along the line: one
/// rectangle with width, its `v` carried by the affine map between the two lines'
/// parameters, every corner one point on both.
#[test]
fn walls_on_overlapping_collinear_pieces_share_a_rectangle() {
    let (o, d) = (Point3::new(13.0, 0.0, 1.8), Vec3::new(-0.1, 1.3, 0.04));
    let a = wall(o, d);
    // the second from a's t = 1.5 back to t = 0.5
    let b = wall(o + d * 1.5, d * -1.0);
    let ps = pieces(ask(&a, &ext(0.5, 0.0, 1.0), &b, &ext(0.7, 0.0, 1.0)));
    assert_eq!(ps.len(), 1);
    let vs: Vec<f64> = ps[0].on_a.iter().map(|q| q.y).collect();
    assert!(
        (vs.iter().copied().fold(1.0, f64::min) - 0.5).abs() < 1e-15,
        "{vs:?}"
    );
    assert_eq!(vs.iter().copied().fold(0.0, f64::max), 1.0);
    one_place(&a, &b, &ps);
}

/// Two patches of one record (equal, not one allocation) over the same extent: the whole
/// extent, one rectangle.
#[test]
fn walls_of_one_record_are_one_surface() {
    let (o, d) = (Point3::new(13.0, 0.0, 1.8), Vec3::new(-0.1, 1.3, 0.04));
    let (a, b) = (wall(o, d), wall(o, d));
    let e = ext(0.78, 0.0, 1.0);
    let ps = pieces(ask(&a, &e, &b, &e));
    assert_eq!(ps.len(), 1);
    assert_eq!(ps[0].on_a, ps[0].on_b);
    one_place(&a, &b, &ps);
}

/// A line a thousandth off the other's carrier is another surface: not this answer.
#[test]
fn a_wall_off_the_carrier_is_not_a_twin() {
    let (o, d) = (Point3::new(13.0, 0.0, 1.8), Vec3::new(-0.1, 1.3, 0.04));
    let a = wall(o, d);
    let b = wall(o - d + Vec3::new(0.0, 0.0, 1e-3), d);
    let e = ext(0.78, 0.0, 1.0);
    assert!(
        !matches!(
            ask(&a, &e, &b, &e),
            Closed::Solved(Intersection::Coincident(_))
        ),
        "off by 1e-3 read as one surface"
    );
}

/// The screw about `z` at pitch 6 over two turns, at a resolution of `1e-5`, of the line
/// `o + t d` over `t` in `[0, 1]`: a prism wall as BB2's screwed bar stands one on an edge.
fn screw_wall(o: Point3, d: Vec3) -> Surface {
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let m = scx_surface::Screw::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::Z,
        6.0,
        Extent1d::new(0.0, 4.0 * core::f64::consts::PI).unwrap(),
        None,
        res,
    )
    .unwrap();
    let sweep = scx_surface::Sweep::new(
        &Curve::Line(Line::new(o, d).unwrap()),
        Extent1d::new(0.0, 1.0).unwrap(),
        m,
    )
    .unwrap();
    Surface::Procedural(Arc::new(Procedural::new(sweep).unwrap()))
}

/// PF1577: two screw prisms on neighbouring pieces stand a wall each on the edge the pieces
/// share, the generators run opposite ways: one surface over the whole extent, `v` reversed,
/// every corner one point on both. Overlapping pieces share the rectangle of their common `v`.
#[test]
fn screws_of_one_line_run_either_way_are_one_surface() {
    let (o, d) = (Point3::new(4.0, -8.0, 1.0), Vec3::new(0.0, 8.0, 0.0));
    let a = screw_wall(o, d);
    let b = screw_wall(o + d, d * -1.0);
    let e = ext(4.0 * core::f64::consts::PI, 0.0, 1.0);
    let ps = pieces(ask(&a, &e, &b, &e));
    assert_eq!(ps.len(), 1);
    for (x, y) in ps[0].on_a.iter().zip(&ps[0].on_b) {
        assert_eq!(x.x, y.x);
        assert!((x.y + y.y - 1.0).abs() < 1e-15, "{x:?} {y:?}");
    }
    one_place(&a, &b, &ps);
    // the second from a's t = 1.5 back to t = 0.5: the rectangle over a's v in [0.5, 1]
    let c = screw_wall(o + d * 1.5, d * -1.0);
    let ps = pieces(ask(&a, &e, &c, &ext(2.0, 0.0, 1.0)));
    assert_eq!(ps.len(), 1);
    let vs: Vec<f64> = ps[0].on_a.iter().map(|q| q.y).collect();
    assert!(
        (vs.iter().copied().fold(1.0, f64::min) - 0.5).abs() < 1e-15,
        "{vs:?}"
    );
    assert!(ps[0].on_a.iter().all(|q| q.x <= 2.0));
    one_place(&a, &c, &ps);
}

/// PF1577: a screw of a line off the other's carrier, or by another screw, is not a twin.
#[test]
fn screws_of_another_line_or_screw_are_not_twins() {
    let (o, d) = (Point3::new(4.0, -8.0, 1.0), Vec3::new(0.0, 8.0, 0.0));
    let a = screw_wall(o, d);
    let e = ext(4.0 * core::f64::consts::PI, 0.0, 1.0);
    let off = screw_wall(o + Vec3::new(1e-3, 0.0, 0.0), d);
    assert!(!matches!(
        ask(&a, &e, &off, &e),
        Closed::Solved(Intersection::Coincident(_))
    ));
    let turned = wall(o, d);
    assert!(!matches!(
        ask(&a, &e, &turned, &ext(0.5, 0.0, 1.0)),
        Closed::Solved(Intersection::Coincident(_))
    ));
}

/// PF1577: the walls of two pieces of one split edge meeting end to end share only the helix
/// row their common end sweeps, a curve of no width: no overlap (the general method answers
/// it). Read as a twin of no width, it hung a coil meeting a whole turn
/// (`screw::meeting_turns_end_near_a_whole_turn_half_on_the_axis`).
#[test]
fn screws_of_pieces_meeting_end_to_end_are_not_twins() {
    let a = screw_wall(Point3::new(0.0, -1.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
    let b = screw_wall(Point3::new(1.0, -1.0, 0.0), Vec3::new(3.0, 0.0, 0.0));
    let e = ext(4.0 * core::f64::consts::PI, 0.0, 1.0);
    for r in [ask(&a, &e, &b, &e), ask(&b, &e, &a, &e)] {
        assert!(!matches!(r, Closed::Solved(Intersection::Coincident(_))));
    }
}
