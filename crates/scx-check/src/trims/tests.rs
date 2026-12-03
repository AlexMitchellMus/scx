// Written for solidcorex. Apache-2.0.
//! Tests 11 and 13 on UV trims (row `R10K1`): a reading below the tolerance in `(u, v)` is
//! passed over where the image on the surface clears it, and reported where it does not.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::f64::consts::PI;
use std::sync::Arc;

use scx_num::budget::Budget;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Sphere, Surface};

use super::{Fault, faults};
use crate::findings::TrimFault;

/// The bilinear patch over the unit square spanning `x` along u by `y` along v.
fn patch(x: f64, y: f64) -> Surface {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = Net::new(
        2,
        2,
        vec![[0.0, 0.0, 0.0], [0.0, y, 0.0], [x, 0.0, 0.0], [x, y, 0.0]],
    )
    .unwrap();
    Surface::Nurbs(Arc::new(NurbsSurface::new(k(), k(), net, None).unwrap()))
}

fn curve(p: usize, knots: &[f64], pts: &[[f64; 2]]) -> NurbsCurve<2> {
    NurbsCurve::new(
        KnotVector::new(p, knots.to_vec()).unwrap(),
        pts.to_vec(),
        None,
    )
    .unwrap()
}

fn run(trim: &NurbsCurve<2>, s: &Surface) -> Vec<Fault> {
    faults(trim, s, &mut Budget::unlimited()).unwrap()
}

/// A polyline 0.8 along u, then 1e-5 along v, each over half the parameter: the second span
/// moves at 2e-5 in `(u, v)`, below `tol` (8e-5). On a patch whose v is 1e5 long its image
/// moves at 2 there, and the trim is passed; on the unit square it moves at 2e-5 and is slow.
#[test]
fn a_trim_slow_in_uv_is_passed_where_its_image_is_not() {
    let trim = curve(
        1,
        &[0.0, 0.0, 0.5, 1.0, 1.0],
        &[[0.1, 0.5], [0.9, 0.5], [0.9, 0.500_01]],
    );
    assert_eq!(run(&trim, &patch(1.0, 1e5)), []);
    let got = run(&trim, &patch(1.0, 1.0));
    let [f] = &got[..] else { panic!("{got:?}") };
    assert_eq!(f.kind, TrimFault::Slow);
    assert!((0.5..=1.0).contains(&f.at), "{f:?}");
    assert!((f.value - 2e-5).abs() < 1e-12 && f.value < f.tol, "{f:?}");
}

/// A trim that stops at an interior knot (its middle control points coincide) is slow
/// there on any surface: its image stops too.
#[test]
fn a_trim_that_stops_inside_is_slow() {
    let trim = curve(
        2,
        &[0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0],
        &[[0.1, 0.2], [0.5, 0.5], [0.5, 0.5], [0.9, 0.8]],
    );
    let got = run(&trim, &patch(10.0, 10.0));
    let [f] = &got[..] else { panic!("{got:?}") };
    assert_eq!((f.kind, f.at, f.value), (TrimFault::Slow, 0.5, 0.0));
}

/// The r 6 sphere about the origin, its poles on z.
fn sphere() -> (Surface, Sphere) {
    let f = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let s = Sphere::new(f, Length::from_mm(6.0), Sense::Forward).unwrap();
    (Surface::Sphere(s), s)
}

fn lon_lat(s: &Sphere, lon: f64, lat: f64) -> [f64; 2] {
    let p = s.from_step(Point2::new(lon, lat));
    [p.x, p.y]
}

/// Up a meridian and onto a latitude circle 0.01 rad from the pole: sharp in `(u, v)` mapped
/// at the trim's middle, but on the ball the latitude circle's radius is 0.06 and the turn's
/// at least about 7e-3, so the radius is passed. The same with a corner back down a meridian
/// at its end, whose radius on the ball is about 5e-6 at t = 0.97, is sharp: mapped, the
/// corner reads above the tolerance, so (as at the pin's test 13) the reading is the turn at
/// 0.9, whose pass-over is certified over the whole trim and fails at the corner.
#[test]
fn a_turn_near_a_pole_is_passed_and_a_kink_is_sharp() {
    let (surface, s) = sphere();
    let top = 0.5 * PI - 0.01;
    let ll = |lon, lat| lon_lat(&s, lon, lat);
    let turn = curve(
        2,
        &[0.0, 0.0, 0.0, 0.9, 0.95, 1.0, 1.0, 1.0],
        &[
            ll(0.0, 0.0),
            ll(0.0, top - 0.04),
            ll(0.0, top),
            ll(2.0, top),
            ll(2.06, top),
        ],
    );
    let got = run(&turn, &surface);
    assert!(got.iter().all(|f| f.kind != TrimFault::Sharp), "{got:?}");
    let kinked = curve(
        2,
        &[0.0, 0.0, 0.0, 0.9, 0.95, 0.97, 1.0, 1.0, 1.0],
        &[
            ll(0.0, 0.0),
            ll(0.0, top - 0.04),
            ll(0.0, top),
            ll(2.0, top),
            ll(2.06, top),
            ll(2.06, top - 0.3),
        ],
    );
    let got = run(&kinked, &surface);
    assert!(
        got.iter()
            .any(|f| f.kind == TrimFault::Sharp && (0.85..=1.0).contains(&f.at)),
        "{got:?}"
    );
}
