// Written for solidcorex. Apache-2.0.
//! Twin walls (row PF1560): two patches of one procedural record, and revolutions of
//! collinear pieces of one line about one axis, answer their overlap exactly.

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
