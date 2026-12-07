// Written for solidcorex. Apache-2.0.
//! PF1837: an edge that lies a little off its cone (a cubic bowed out from a circle of the
//! cone, as translators write them) fits a pcurve within an aim between its distance off the
//! cone and that distance over `cos(half_angle)`: the fit is seeded at the edge's feet on the
//! cone, as the pin drops an edge onto its face by the nearest point, not at the cone's
//! points at the edge's heights (which lie the distance over `cos(half_angle)` away, past the
//! aim at every fit). Fitted in a few rounds.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp
)]

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Cone, PcurveAim, Surface, spline_pcurve};

const R: f64 = 10.0;
const HALF: f64 = core::f64::consts::FRAC_PI_4;

/// The cubic of the arc of the cone's circle at height `v` over `[0, turn]` radians, its
/// inner control points pushed out from the axis by `bow`.
fn bowed_arc(v: f64, turn: f64, bow: f64) -> Curve {
    let rho = R + v * fmath::tan(HALF);
    let h = 4.0 / 3.0 * fmath::tan(turn / 4.0) * rho;
    let at = |a: f64| [rho * fmath::cos(a), rho * fmath::sin(a)];
    let along = |a: f64| [-fmath::sin(a), fmath::cos(a)];
    let (p0, p3) = (at(0.0), at(turn));
    let (t0, t3) = (along(0.0), along(turn));
    let p1 = [
        (p0[0] + h * t0[0]) * (1.0 + bow),
        (p0[1] + h * t0[1]) * (1.0 + bow),
    ];
    let p2 = [
        (p3[0] - h * t3[0]) * (1.0 + bow),
        (p3[1] - h * t3[1]) * (1.0 + bow),
    ];
    let pts = [p0, p1, p2, p3].map(|p| [p[0], p[1], v]).to_vec();
    let kv = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::<3>::new(kv, pts, None).unwrap()))
}

#[test]
fn an_edge_a_little_off_a_cone_fits_a_pcurve_seeded_at_its_feet() {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let cone = Surface::Cone(Cone::new(frame, Length::from_mm(R), HALF, Sense::Forward).unwrap());
    let edge = bowed_arc(2.0, 0.5, 2e-6);
    // Its distance off the cone, by the closed form of the cone's normal distance.
    let off = |t: f64| {
        let p = edge.point(t);
        let rho = fmath::hypot(p.x, p.y);
        ((rho - (R + p.z * fmath::tan(HALF))) * fmath::cos(HALF)).abs()
    };
    let d = (0..=1000)
        .map(|i| off(f64::from(i) / 1000.0))
        .fold(0.0, f64::max);
    assert!((1e-5..1e-4).contains(&d), "{d}");
    // Past the cone's point at the edge's height (d / cos), within reach of its foot.
    let within = 1.2 * d;
    assert!(within < d / fmath::cos(HALF));
    let fit = spline_pcurve(
        &edge,
        &cone,
        Extent1d::new(0.0, 1.0).unwrap(),
        PcurveAim::within(within),
        Resolution::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(fit.bound <= within, "{} > {within}", fit.bound);
    assert!(fit.fits <= 8, "{} fits", fit.fits);
}
