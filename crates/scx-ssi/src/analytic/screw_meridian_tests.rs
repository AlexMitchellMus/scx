// Written for solidcorex. Apache-2.0.
//! Two walls of one screw whose profiles are lines in a plane through the axis (PF1572),
//! against the definitions: every curve's points lie on both walls' screw sweeps; the
//! meeting points' radii are the profiles' image crossings `z_a(s) = z_b(s) + j` (pitch 1),
//! worked by hand; profiles ending on the axis meet along it, crossing or tangent by the
//! rays' angle at that phase; parallel images a fraction of a pitch apart do not meet.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::float_cmp,
    clippy::indexing_slicing
)]

use core::f64::consts::{PI, TAU};
use std::sync::Arc;

use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Closed, Procedural, Surface};

use super::{Contact, Intersection, IntersectionCurve, intersect};

/// Three turns of the pitch-1 screw about `z`.
const TURN: f64 = 6.0 * PI;
const LAMBDA: f64 = 1.0 / TAU;

/// The pitch-1 screw sweep about `z` over [`TURN`] of the profile from `(s, z) = a` to `b` in
/// the plane `y = 0`.
fn wall(a: [f64; 2], b: [f64; 2]) -> Surface {
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let m = scx_surface::Screw::new(
        Point3::ORIGIN,
        Vec3::Z,
        1.0,
        Extent1d::new(0.0, TURN).unwrap(),
        None,
        res,
    )
    .unwrap();
    let (o, d) = (
        Point3::new(a[0], 0.0, a[1]),
        Vec3::new(b[0] - a[0], 0.0, b[1] - a[1]),
    );
    let sweep = scx_surface::Sweep::new(
        &Curve::Line(Line::new(o, d).unwrap()),
        Extent1d::new(0.0, 1.0).unwrap(),
        m,
    )
    .unwrap();
    Surface::Procedural(Arc::new(Procedural::new(sweep).unwrap()))
}

fn ask(a: &Surface, b: &Surface) -> Closed<Intersection> {
    let acc = Accuracy::new(Length::from_mm(1e-9)).unwrap();
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let whole = Extent2d::from_bounds(0.0, 0.0, TURN, 1.0).unwrap();
    intersect(a, &whole, b, &whole, [acc, acc], res)
}

fn curves(x: Closed<Intersection>) -> Vec<IntersectionCurve> {
    match x {
        Closed::Solved(Intersection::Pieces { curves, points }) => {
            assert!(points.is_empty());
            curves
        }
        other => panic!("{other:?}"),
    }
}

/// How far `p` is off the definition of the screw sweep of the profile from `a` to `b` (radii
/// `s >= 0`, the meridian `+x` at the turn 0): at `p`'s radius on the profile (and how far
/// past its ends), the height off `z + lambda phi` over the turns `phi` of `p`'s angle in
/// `[0, TURN]`. On the axis any angle is the profile's: the height's distance from the axis
/// end's heights over the turn.
fn off_wall(p: Point3, a: [f64; 2], b: [f64; 2]) -> f64 {
    let rho = fmath::hypot(p.x, p.y);
    let t = (rho - a[0]) / (b[0] - a[0]);
    let held = t.clamp(0.0, 1.0);
    let len = fmath::hypot(b[0] - a[0], b[1] - a[1]);
    let past = (t - held).abs() * len;
    let z = a[1] + (b[1] - a[1]) * held;
    if rho <= 1e-12 {
        let lift = p.z - z;
        let out = (-lift).max(lift - LAMBDA * TURN).max(0.0);
        return fmath::hypot(out, past);
    }
    // Each turn of `p`'s angle, an angle past `[0, TURN]` moving `p` by that times `rho`.
    let phi = fmath::atan2(p.y, p.x).rem_euclid(TAU);
    let h = (-1..=3)
        .map(|k| {
            let theta = phi + TAU * f64::from(k);
            let out = rho * (-theta).max(theta - TURN).max(0.0);
            (p.z - z - LAMBDA * theta).abs() + out
        })
        .fold(f64::INFINITY, f64::min);
    fmath::hypot(h, past)
}

/// Points along `c` (ends and inside).
fn along(c: &IntersectionCurve) -> Vec<Point3> {
    (0..=16)
        .map(|i| {
            c.curve
                .point(c.span.min() + c.span.length() * f64::from(i) / 16.0)
        })
        .collect()
}

/// Each curve's points on both walls (to the nets' bound: a path is a net row), and its radius (the largest over its points).
fn radii(cs: &[IntersectionCurve], a: [[f64; 2]; 2], b: [[f64; 2]; 2]) -> Vec<f64> {
    let mut out: Vec<f64> = cs
        .iter()
        .map(|c| {
            let mut most = 0.0_f64;
            for x in along(c) {
                let off = [off_wall(x, a[0], a[1]), off_wall(x, b[0], b[1])];
                assert!(off.iter().all(|&o| o <= 1e-5), "{x:?} {off:?}");
                most = most.max(fmath::hypot(x.x, x.y));
            }
            most
        })
        .collect();
    out.sort_by(f64::total_cmp);
    out
}

/// `A` from `(1, 0)` to `(4, 1.5)` and `B` from `(1, 1)` to `(4, -0.5)`: `0.5 (s - 1) = 1 -
/// 0.5 (s - 1) + j` at `s = 2 + j`, so the paths of `s` = 1 (the start corners, `B` a turn
/// down), 2, 3 and 4 (the end corners, two turns up), each a transversal crossing.
#[test]
fn two_meridian_lines_meet_along_their_crossings_paths() {
    let (pa, pb) = ([[1.0, 0.0], [4.0, 1.5]], [[1.0, 1.0], [4.0, -0.5]]);
    let cs = curves(ask(&wall(pa[0], pa[1]), &wall(pb[0], pb[1])));
    let r = radii(&cs, pa, pb);
    assert_eq!(r.len(), 4, "{r:?}");
    for (got, want) in r.iter().zip([1.0, 2.0, 3.0, 4.0]) {
        assert!((got - want).abs() <= 1e-9, "{r:?}");
    }
    assert!(cs.iter().all(|c| c.contact == Contact::Transversal));
}

/// `A` from `(0, 0)` to `(4, -1)` and `B` from `(0, 0.25)` to `(4, 1.45)`, both ending on
/// the axis: they meet along it with `B` a quarter turn back (`delta = -0.25 / lambda`),
/// their rays a quarter turn apart there, so they cross. Off it `-s / 4 = 0.25 + 0.3 s + j`
/// at `s = -(0.25 + j) / 0.55`: 15 / 11 and 35 / 11.
#[test]
fn two_profiles_ending_on_the_axis_cross_along_it() {
    let (pa, pb) = ([[0.0, 0.0], [4.0, -1.0]], [[0.0, 0.25], [4.0, 1.45]]);
    let cs = curves(ask(&wall(pa[0], pa[1]), &wall(pb[0], pb[1])));
    let r = radii(&cs, pa, pb);
    assert_eq!(r.len(), 3, "{r:?}");
    for (got, want) in r.iter().zip([0.0, 15.0 / 11.0, 35.0 / 11.0]) {
        assert!((got - want).abs() <= 1e-9, "{r:?}");
    }
    let axis: Vec<_> = cs
        .iter()
        .filter(|c| along(c).iter().all(|x| fmath::hypot(x.x, x.y) <= 1e-9))
        .collect();
    let [c] = axis[..] else { panic!("{axis:?}") };
    assert_eq!(c.contact, Contact::Transversal);
    // Along the axis over the heights both sweep (to the net rows' bound): `B`'s from
    // 0.25, `A`'s to 3.
    let zs: Vec<f64> = along(c).iter().map(|x| x.z).collect();
    let (lo, hi) = (
        zs.iter().copied().fold(f64::INFINITY, f64::min),
        zs.iter().copied().fold(f64::NEG_INFINITY, f64::max),
    );
    assert!(
        (lo - 0.25).abs() <= 1e-5 && (hi - 3.0).abs() <= 1e-5,
        "{lo} {hi}"
    );
    assert!(c.near.mm() > 0.0 && c.near.mm() < 1e-2, "{:?}", c.near);
}

/// `A` from `(0, 0)` to `(4, -1)` and `B` from `(0, 1)` to `(4, 1.5)`: on the axis `B` is a
/// whole turn back (`delta = -tau`), its ray on `A`'s, so the walls leave the axis tangent
/// and part as `3 r^2 / (8 lambda)` (the coordinator's 12-08 ruling: a tangent curve along
/// the axis, its `near` the zone where they lie within the tolerance). Off it `-s / 4 = 1 + s
/// / 8 + j` at `s = 8 / 3` (`j = -2`).
#[test]
fn two_profiles_leaving_the_axis_together_touch_along_it() {
    let (pa, pb) = ([[0.0, 0.0], [4.0, -1.0]], [[0.0, 1.0], [4.0, 1.5]]);
    let cs = curves(ask(&wall(pa[0], pa[1]), &wall(pb[0], pb[1])));
    let r = radii(&cs, pa, pb);
    assert_eq!(r.len(), 2, "{r:?}");
    assert!(r[0] <= 1e-9 && (r[1] - 8.0 / 3.0).abs() <= 1e-9, "{r:?}");
    let c = cs
        .iter()
        .find(|c| along(c).iter().all(|x| fmath::hypot(x.x, x.y) <= 1e-9))
        .unwrap();
    assert_eq!(c.contact, Contact::Tangent);
    // Within the tolerance out to about `sqrt(tol 8 lambda / 3)`, and the zone covers it.
    let zone = (1e-5 * 8.0 * LAMBDA / 3.0).sqrt();
    assert!(
        c.near.mm() >= zone && c.near.mm() < 1e-1,
        "{:?} {zone}",
        c.near
    );
}

/// Parallel images half a pitch apart (`A` from `(1, 0)` to `(4, 0.3)`, `B` the same 0.5
/// higher) never meet: every phase's image is at least 0.5 from `A`'s.
#[test]
fn parallel_images_apart_by_a_fraction_of_the_pitch_do_not_meet() {
    let x = ask(&wall([1.0, 0.0], [4.0, 0.3]), &wall([1.0, 0.5], [4.0, 0.8]));
    assert!(matches!(x, Closed::Solved(Intersection::Empty)), "{x:?}");
}
