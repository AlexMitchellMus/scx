// Written for solidcorex. Apache-2.0.
//! Truth tests for [`IsoCurve`] (research 86 IN3; the pin's `curve::iso_curve`): a NURBS
//! surface's iso curve is the curve its knot insertion extracts, a cylinder's constant-height
//! curve is its circle with the closed-form derivatives, the parameter is clamped into a
//! bounded domain when asked, the knots are the varying direction's, and the curve on the
//! surface (a line uv) gives the same points bit for bit.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic,
    clippy::disallowed_methods,
    clippy::assign_op_pattern
)]

use std::sync::Arc;

use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{Cylinder, IsoCurve, Surface};

/// A bicubic over `[0, 2] x [0, 1]` with an interior knot at `u = 1`, a wavy net.
fn patch() -> NurbsSurface<3> {
    let ku = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0, 2.0]).unwrap();
    let kv = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let mut pts = Vec::new();
    for i in 0..5 {
        for j in 0..4 {
            let (x, y) = (i as f64, j as f64);
            pts.push([x, y, (x * 0.7).sin() + (y * 1.3).cos() * 0.5]);
        }
    }
    NurbsSurface::new(ku, kv, Net::new(5, 4, pts).unwrap(), None).unwrap()
}

#[test]
fn a_nurbs_iso_curve_is_the_extracted_curve() {
    let n = Arc::new(patch());
    let s = Arc::new(Surface::Nurbs(Arc::clone(&n)));
    for (fixed, at) in [
        (ParamAxis::U, 0.6),
        (ParamAxis::V, 0.35),
        (ParamAxis::U, 1.0),
    ] {
        let iso = IsoCurve::new(Arc::clone(&s), fixed, at, Approach::Above, false);
        let exact = n.iso(fixed, at).unwrap();
        let ParamDomain::Bounded(e) = iso.domain() else {
            panic!("{:?}", iso.domain());
        };
        for k in 0..=40 {
            let t = e.evaluate(f64::from(k) / 40.0);
            let p = iso.point(t);
            let q = exact.point(t, Approach::Above).unwrap();
            let gap = (p - Point3::new(q[0], q[1], q[2])).length();
            assert!(gap <= 1e-13, "{fixed:?} {at} {t}: {gap}");
            let on = iso.on_surface().unwrap();
            assert_eq!(on.point(t), p);
        }
    }
}

#[test]
fn a_cylinders_constant_height_curve_is_its_circle() {
    let f = Frame::new(
        Point3::new(1.0, 2.0, 3.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let cyl = Cylinder::new(f, Length::from_mm(4.0), Sense::Forward).unwrap();
    let s = Surface::Cylinder(cyl);
    let iso = IsoCurve::new(s, ParamAxis::V, 2.5, Approach::Above, false);
    let period = iso.domain().period().unwrap();
    for k in 0..32 {
        let t = period * f64::from(k) / 32.0;
        let j = iso.jet::<2>(t, Approach::Above);
        let w = j.point - Point3::new(1.0, 2.0, 3.0);
        assert!((w.z - 2.5).abs() <= 1e-14, "{t}: {w:?}");
        assert!((w.x.hypot(w.y) - 4.0).abs() <= 1e-13, "{t}: {w:?}");
        // The tangent is horizontal and square to the radius; both derivatives agree with
        // central differences.
        let r = Vec3::new(w.x, w.y, 0.0);
        assert!(
            j.d[0].z.abs() <= 1e-14 && j.d[0].dot(r).abs() <= 1e-12,
            "{:?}",
            j.d[0]
        );
        let h2 = 1e-4;
        let fd2 =
            ((iso.point(t + h2) - j.point) - (j.point - iso.point(t - h2))) * (1.0 / (h2 * h2));
        // (Not across a quarter arc's break, where the pin's uv's second derivative jumps.)
        if k % 8 != 0 {
            assert!(
                (fd2 - j.d[1]).length() <= 1e-4 * j.d[1].length().max(1.0),
                "{t}"
            );
        }
        // Finite differences agree with the first derivative.
        let h = 1e-6;
        let fd = (iso.point(t + h) - iso.point(t - h)) * (0.5 / h);
        assert!(
            (fd - j.d[0]).length() <= 1e-6 * j.d[0].length().max(1.0),
            "{t}"
        );
    }
    assert_eq!(iso.knots(None), None);
}

#[test]
fn the_parameter_is_clamped_and_the_knots_are_the_varying_directions() {
    let s = Arc::new(Surface::Nurbs(Arc::new(patch())));
    let below = IsoCurve::new(Arc::clone(&s), ParamAxis::V, -3.0, Approach::Above, true);
    assert_eq!(below.at(), 0.0);
    let above = IsoCurve::new(Arc::clone(&s), ParamAxis::U, 7.0, Approach::Below, true);
    assert_eq!(above.at(), 2.0);
    let kept = IsoCurve::new(Arc::clone(&s), ParamAxis::U, 7.0, Approach::Below, false);
    assert_eq!(kept.at(), 7.0);
    let along_u = IsoCurve::new(Arc::clone(&s), ParamAxis::V, 0.5, Approach::Above, false);
    assert_eq!(
        along_u.knots(None).unwrap(),
        vec![(0.0, 4), (1.0, 1), (2.0, 4)]
    );
    assert_eq!(
        along_u
            .knots(Some(Extent1d::new(0.5, 2.0).unwrap()))
            .unwrap(),
        vec![(1.0, 1), (2.0, 4)]
    );
    let along_v = IsoCurve::new(s, ParamAxis::U, 0.5, Approach::Above, false);
    assert_eq!(along_v.knots(None).unwrap(), vec![(0.0, 4), (1.0, 4)]);
}
