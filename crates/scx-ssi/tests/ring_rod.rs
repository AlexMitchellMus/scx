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
use scx_ssi::analytic::{self, Beyond, Contact, Intersection, Places, Rims, ThinLens};
use scx_surface::Closed;

const BIG: f64 = 20.0;
const RING: f64 = 5.0;
const ROD: f64 = 3.0;
const X: Vec3 = Vec3::X;
const Z: Vec3 = Vec3::Z;

fn ring() -> Side {
    ring_at(p(0.0, 0.0, 0.0))
}

fn ring_at(o: Point3) -> Side {
    torus(frame(o, Z, X), BIG, RING, Sense::Forward, TURN, TURN)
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

/// The pair asked as `how`, and whether its answer rests on places asked of a lens. Both orders
/// tell the same.
fn asked(ring: &Side, rod: &Side, how: (ThinLens, Places)) -> (Closed<Intersection>, bool) {
    let tol = Length::from_mm(1e-5);
    let (acc, res) = (
        [Accuracy::new(tol).unwrap(); 2],
        Resolution::new(tol).unwrap(),
    );
    let [one, two] = [(ring, rod), (rod, ring)].map(|(a, b)| {
        let (sa, ea, sb, eb) = (&a.surface, &a.extent, &b.surface, &b.extent);
        let (lens, places) = how;
        let met = analytic::intersect_lens(
            sa,
            ea,
            sb,
            eb,
            acc,
            res,
            Rims::default(),
            lens,
            places,
            Beyond::default(),
        );
        let owed = analytic::ring_rod_sides_sampled(sa, ea, sb, eb, acc, res, how);
        (met, owed)
    });
    assert_eq!(one.1, two.1);
    assert_eq!(
        matches!(one.0, Closed::General),
        matches!(two.0, Closed::General)
    );
    one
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
    assert!((at[0] - p(0.0, BIG, RING)).length() < 1e-12, "{at:?}");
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

/// Two contacts are two however near to one the rod's line is to tangent, and a rod that ends
/// between them keeps its own. Between those at `19.999999` the walls part by no more than `6.3e-14`,
/// and the contacts stand `0.0126` apart.
#[test]
fn two_contacts_are_told_apart_by_where_they_are() {
    for y in [BIG - 1e-5, BIG - 1e-6, BIG - 1e-7, BIG - 1e-8, -BIG + 1e-6] {
        let x = ((BIG - y) * (BIG + y)).sqrt();
        let run = |run| touches(&rod(p(0.0, y, RING + ROD), X, run));
        let near = |at: &[Point3], want: &[f64]| {
            assert_eq!(at.len(), want.len(), "{y}: {at:?}");
            for (q, x) in at.iter().zip(want) {
                assert!((*q - p(*x, y, RING)).length() < 1e-9, "{y}: {q:?} for {x}");
            }
        };
        near(&run([-40.0, 40.0]), &[-x, x]);
        // the face holds what lies within the tolerance past its end
        if x > 1e-3 {
            near(&run([-40.0, -0.001]), &[-x]);
            near(&run([0.001, 40.0]), &[x]);
            near(&run([-0.001, 0.001]), &[]);
        }
    }
    // Tangent: one contact, and a rod that ends before it has none.
    let half = |run| touches(&rod(p(0.0, BIG, RING + ROD), X, run));
    assert_eq!(half([-40.0, 40.0]).len(), 1);
    assert_eq!(half([-40.0, 0.0]).len(), 1);
    assert_eq!(half([-40.0, -0.001]).len(), 0);
    assert_eq!(half([0.001, 40.0]).len(), 0);
}

/// How far out the pair stands says nothing of how it lies: at the contact it touches, a dip the
/// stored numbers hold is a crossing for a caller that keeps lenses, and one the resolution deep or
/// deeper for every caller. A touch read off a lens owes that no side cuts it.
#[test]
fn a_pair_far_out_is_told_as_one_at_the_origin() {
    let far = [0.0, 1e6, 1_073_741_824.0, 4_294_967_296.0];
    for k in far {
        let ring = ring_at(p(k, 0.0, 0.0));
        let told = |y: f64, deep: f64, lens| {
            let rod = rod(p(k, y, RING + ROD - deep), X, [-40.0, 40.0]);
            let (met, owed) = asked(&ring, &rod, (lens, Places::AsStored));
            match met {
                Closed::Solved(Intersection::Pieces { curves, points }) => {
                    assert!(curves.is_empty());
                    let at: Vec<Point3> = points.iter().map(|q| q.point).collect();
                    Some((at, owed))
                }
                Closed::General => {
                    assert!(!owed);
                    None
                }
                other => panic!("{other:?}"),
            }
        };
        for lens in [ThinLens::Touch, ThinLens::Cross] {
            let (at, owed) = told(BIG, 0.0, lens).unwrap();
            assert_eq!((at.len(), owed), (1, false), "{k} {lens:?}");
            assert!((at[0] - p(k, BIG, RING)).length() < 1e-12, "{k}: {at:?}");
            // Two contacts, 32 apart.
            let (at, owed) = told(12.0, 0.0, lens).unwrap();
            assert_eq!((at.len(), owed), (2, false), "{k} {lens:?}");
            for deep in [1e-5, 1.000_001e-5, 2e-5, 1e-3] {
                assert_eq!(told(BIG, deep, lens), None, "{k} {deep} {lens:?}");
                assert_eq!(told(12.0, deep, lens), None, "{k} {deep} {lens:?}");
            }
        }
        // One step of the doubles beside 8 is the thinnest dip there is.
        for deep in [1e-15, 5e-9, 1e-6, 4e-6] {
            for (y, n) in [(BIG, 1), (12.0, 2)] {
                assert_eq!(told(y, deep, ThinLens::Cross), None, "{k} {y} {deep}");
                let (at, owed) = told(y, deep, ThinLens::Touch).unwrap();
                assert_eq!((at.len(), owed), (n, true), "{k} {y} {deep}");
            }
        }
    }
}

/// Where the rod's own origin is stored along its axis does not matter either.
#[test]
fn a_rod_stored_far_along_its_axis_is_told_as_one_beside_the_ring() {
    for along in [0.0, -1e6, 1e9] {
        let told = |deep: f64, lens| {
            let run = [-40.0 - along, 40.0 - along];
            let rod = rod(p(along, BIG, RING + ROD - deep), X, run);
            asked(&ring(), &rod, (lens, Places::AsStored))
        };
        let one = |met: &Closed<Intersection>| {
            matches!(met, Closed::Solved(Intersection::Pieces { points, .. })
                if points.len() == 1 && (points[0].point - p(0.0, BIG, RING)).length() < 1e-5)
        };
        for lens in [ThinLens::Touch, ThinLens::Cross] {
            let (met, owed) = told(0.0, lens);
            assert!(one(&met) && !owed, "{along}: {met:?}");
            assert_eq!(told(2e-5, lens), (Closed::General, false), "{along}");
        }
        assert_eq!(told(5e-9, ThinLens::Cross).0, Closed::General, "{along}");
        let (met, owed) = told(4e-6, ThinLens::Touch);
        assert!(one(&met) && owed, "{along}: {met:?}");
    }
}

/// Moved along the rod the pair keeps its dip to the last bit, so a union far out reads it as it does at
/// the origin. Moved along the way between the walls the stored places round the dip itself, and one no
/// deeper than that is the touch.
#[test]
fn a_union_far_out_reads_a_dip_as_at_the_origin() {
    let how = (
        ThinLens::Cross,
        Places::Rounded {
            capture: Length::from_mm(1e-5),
        },
    );
    let touch = |ring: &Side, rod: &Side| {
        let [one, two] = [asked(ring, rod, how), asked(rod, ring, how)];
        assert_eq!(one.1, two.1);
        let points = [&one.0, &two.0].map(|met| match met {
            Closed::Solved(Intersection::Pieces { points, .. }) => points.len(),
            Closed::General => 0,
            other => panic!("{other:?}"),
        });
        assert_eq!(points[0], points[1]);
        (points[0], one.1)
    };
    for k in [0.0, 1e6, 1_073_741_824.0] {
        let ring = ring_at(p(k, 0.0, 0.0));
        for (deep, told) in [
            (0.0, (1, false)),
            (1e-9, (0, false)),
            (1e-6, (0, false)),
            (5e-6, (0, false)),
        ] {
            let rod = rod(p(k, BIG, RING + ROD - deep), X, [-40.0, 40.0]);
            assert_eq!(touch(&ring, &rod), told, "{k} {deep}");
        }
        // Beside the ring's equator, the way between the walls along `x`: two steps of the doubles at 2^30.
        let deep = 1.0 / 2_097_152.0;
        let at = frame(p(k + BIG + RING + ROD - deep, 0.0, 0.0), Vec3::Y, X);
        let rod = cylinder(at, ROD, Sense::Forward, TURN, [-40.0, 40.0]);
        let told = if k > 1e9 { (1, true) } else { (0, false) };
        assert_eq!(touch(&ring, &rod), told, "{k} beside");
    }
}

/// A caller that asks for the walls as they were placed takes a dip no deeper than the rounding of
/// the touch's coordinates as the touch, and owes that no side cuts it; a deeper one still crosses.
#[test]
fn a_dip_of_the_places_rounding_is_a_touch_where_asked_as_placed() {
    let how = (
        ThinLens::Cross,
        Places::Rounded {
            capture: Length::from_mm(1e-5),
        },
    );
    for (deep, touch, owes) in [
        (0.0, true, false),
        (1e-14, true, true),
        (1e-12, false, false),
        (1e-6, false, false),
    ] {
        let (met, owed) = asked(&ring(), &lying(BIG, -deep), how);
        assert_eq!(matches!(met, Closed::Solved(_)), touch, "{deep}: {met:?}");
        assert_eq!(owed, owes, "{deep}");
    }
}
