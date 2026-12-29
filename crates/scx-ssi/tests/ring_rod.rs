// Written for solidcorex. Apache-2.0.
//! A rod touching a ring from outside (PF5039, `analytic::ring_rod`). The ring has the radii 20
//! and 5 about `z`, the rod the radius 3. Every place here is told by hand: a rod along `x` whose
//! lowest line lies in the plane `z = 5` of the ring's top circle meets the ring where that line
//! meets the circle of radius 20.
#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

mod common;

use common::*;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::analytic::{self, Contact, Intersection};
use scx_surface::Closed;

const BIG: f64 = 20.0;
const RING: f64 = 5.0;
const ROD: f64 = 3.0;
const X: Vec3 = Vec3::X;
const Z: Vec3 = Vec3::Z;

fn ring() -> Side {
    torus(
        frame(p(0.0, 0.0, 0.0), Z, X),
        BIG,
        RING,
        Sense::Forward,
        TURN,
        TURN,
    )
}

/// The rod with its axis through `at` along `d`, from `run[0]` to `run[1]` along it.
fn rod(at: Point3, d: Vec3, run: [f64; 2]) -> Side {
    let d = *d.normalized().unwrap();
    let across = *d.cross(v(0.0, 1.0, 0.0)).normalized().unwrap();
    cylinder(frame(at, d, across), ROD, Sense::Forward, TURN, run)
}

/// The rod along `x` over the ring's top: its lowest line at `y`, `up` over the top's plane.
fn lying(y: f64, up: f64) -> Side {
    rod(p(0.0, y, RING + ROD + up), X, [-40.0, 40.0])
}

fn solve(a: &Side, b: &Side) -> Closed<Intersection> {
    let tol = Length::from_mm(1e-5);
    let acc = Accuracy::new(tol).unwrap();
    analytic::intersect(
        &a.surface,
        &a.extent,
        &b.surface,
        &b.extent,
        [acc, acc],
        Resolution::new(tol).unwrap(),
    )
}

/// The touches of the ring and `rod`, by `x`; both orders tell the same.
fn touches(rod: &Side) -> Vec<Point3> {
    let ring = ring();
    let [one, two] = [(&ring, rod), (rod, &ring)].map(|(a, b)| match solve(a, b) {
        Closed::Solved(Intersection::Empty) => Vec::new(),
        Closed::Solved(Intersection::Pieces { curves, points }) => {
            assert!(curves.is_empty(), "{curves:?}");
            assert!(points.iter().all(|q| q.contact == Contact::Tangent));
            let mut at: Vec<Point3> = points.iter().map(|q| q.point).collect();
            at.sort_by(|p, q| p.x.total_cmp(&q.x));
            at
        }
        other => panic!("{other:?}"),
    });
    assert_eq!(one.len(), two.len());
    assert!(one.iter().zip(&two).all(|(p, q)| (*p - *q).length() < 1e-9));
    one
}

fn general(rod: &Side) -> bool {
    matches!(solve(&ring(), rod), Closed::General)
}

#[test]
fn a_rod_along_the_rings_top_circle_touches_it_once() {
    let at = touches(&lying(BIG, 0.0));
    assert_eq!(at.len(), 1, "{at:?}");
    // The place along the rod is only as sharp as the cube root of the rounding.
    assert!((at[0] - p(0.0, BIG, RING)).length() < 1e-3, "{at:?}");
    assert!((at[0].z - RING).abs() < 1e-12);
}

#[test]
fn a_rods_line_across_the_top_circle_touches_it_at_both_crossings() {
    for y in [BIG - 1e-5, BIG - 1e-3, BIG - 1e-2, 19.0, 10.0, 0.0, -12.5] {
        let at = touches(&lying(y, 0.0));
        let x = ((BIG - y) * (BIG + y)).sqrt();
        assert_eq!(at.len(), 2, "y {y}: {at:?}");
        for (q, x) in at.iter().zip([-x, x]) {
            assert!((*q - p(x, y, RING)).length() < 1e-6, "y {y}: {q:?} for {x}");
        }
    }
}

/// Off the circle outward by `e` the line passes the ring at a height; the walls part by `(sqrt(8^2
/// + e^2) - 8)`, `e^2 / 16`: a touch while that is within `1e-5`, up to `e = 0.0126`.
#[test]
fn a_rod_past_the_top_circle_touches_until_the_gap_is_the_tolerance() {
    for (e, n) in [(1e-5, 1), (1e-3, 1), (0.0126, 1), (0.0127, 0), (0.1, 0)] {
        assert_eq!(touches(&lying(BIG + e, 0.0)).len(), n, "{e}");
    }
}

/// A gap or a depth: thinner than the resolution is one touch; the resolution itself is a crossing
/// where the walls are in each other (D190), and past it they cross or are apart.
#[test]
fn a_touch_is_thinner_than_the_resolution() {
    for y in [BIG, 12.0] {
        let n = if y == BIG { 1 } else { 2 };
        for up in [9e-6, 1e-6, 1e-9, -1e-9, -1e-6, -9e-6] {
            assert_eq!(touches(&lying(y, up)).len(), n, "{y} {up}");
        }
        assert_eq!(touches(&lying(y, 1.1e-5)).len(), 0, "{y}");
        for up in [-1e-5, -1.1e-5, -1e-3, -1.0] {
            assert!(general(&lying(y, up)), "{y} {up}");
        }
    }
}

/// A rod ending before the place it would touch at does not touch; ending past it, it does.
#[test]
fn a_rod_that_ends_before_the_ring_does_not_touch_it() {
    let short = |to: f64| rod(p(0.0, 12.0, RING + ROD), X, [-40.0, to]);
    // the line crosses the circle at x = -16 and 16
    assert_eq!(touches(&short(40.0)).len(), 2);
    assert_eq!(touches(&short(15.9)).len(), 1);
    assert_eq!(touches(&short(-16.1)).len(), 0);
}

/// Leaning along the ring's top, the rod dips into it on one side by `3/4 (6400 a^4)^(1/3)` at the
/// most, for a small lean `a`.
#[test]
fn a_leaning_rod_touches_while_its_dip_is_thinner_than_the_resolution() {
    let lean = |a: f64| {
        let (sn, cs) = fmath::sin_cos(a);
        rod(
            p(-sn * ROD, BIG, RING + cs * ROD),
            v(cs, 0.0, sn),
            [-40.0, 40.0],
        )
    };
    for a in [1e-6, 1e-5] {
        let at = touches(&lean(a));
        assert_eq!(at.len(), 1, "{a}: {at:?}");
        let x = -fmath::cbrt(6400.0 * a);
        assert!((at[0].x - x).abs() < 0.01 * x.abs(), "{a}: {at:?} for {x}");
    }
    assert!(general(&lean(1e-4)));
}

/// In the ring's bore, on the ring's own axis or beside it, the rod's axis stands as far from every
/// place of the centre circle, or nearly so: no place is the touch.
#[test]
fn a_rod_that_fills_the_bore_is_not_a_point_touch() {
    let bore = |x: f64, r: f64| {
        cylinder(
            frame(p(x, 0.0, -10.0), Z, X),
            r,
            Sense::Forward,
            TURN,
            [0.0, 20.0],
        )
    };
    let on = solve(&ring(), &bore(0.0, 15.0));
    let Closed::Solved(Intersection::Pieces { curves, points }) = on else {
        panic!("{on:?}");
    };
    assert_eq!((curves.len(), points.len()), (1, 0));
    // Beside the axis the bore is touched at one place, on the side the rod is moved to.
    let at = touches(&bore(0.5, 14.5));
    assert_eq!(at.len(), 1);
    assert!((at[0] - p(15.0, 0.0, 0.0)).length() < 1e-6, "{at:?}");
}
