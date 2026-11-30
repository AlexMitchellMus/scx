// Written for solidcorex. Apache-2.0.
//! What the pin's surface validity checks (`AssertValid`) accept and refuse, against what the
//! typed constructors do (TP-surface-c, research 81 §21; 83 §5): a cone a hair from flat or
//! from a cylinder is the cone of its closed form; an extrusion whose `v` range is one value
//! and a revolution of a generator that is a point are refused by name. Each result is read
//! from the closed form (radius `r + v tan a` about the axis at height `v`), never from a pin
//! number.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic,
    clippy::disallowed_methods
)]

use core::f64::consts::FRAC_PI_2;

use scx_curve::{Curve, Line};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use std::sync::Arc;

use scx_curve::{Curve2, Line2};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{
    Cone, CurveOnSurface, Extrusion, Plane, Procedural, ProceduralError, Revolution, Surface,
};

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

/// The cone of radius `r` at `half_angle` holds its closed form at `vs`: the distance from the
/// axis is `r + v tan a`, the height `v`, and the normal is a unit vector square to both
/// partials.
fn holds_closed_form(r: f64, half_angle: f64, vs: &[f64]) {
    let c = Cone::new(Frame::WORLD, Length::from_mm(r), half_angle, Sense::Forward).unwrap();
    let k = half_angle.tan();
    for u in [0.0, 0.7, 2.5, 4.0, 6.0] {
        for &v in vs {
            let p = c.point(Point2::new(u, v));
            let want = r + k * v;
            let scale = want.abs().max(v.abs()).max(1.0);
            assert!(
                (p.x.hypot(p.y) - want.abs()).abs() <= 1e-13 * scale,
                "radius at ({u}, {v}) of {half_angle}: {p:?} against {want}"
            );
            assert!((p.z - v).abs() <= 1e-13 * scale, "height at ({u}, {v})");
            let n = c.normal(Point2::new(u, v)).unwrap();
            assert!(
                (n.length() - 1.0).abs() <= 1e-14,
                "unit normal at ({u}, {v})"
            );
            let j = c.jet::<1>(Point2::new(u, v), [Approach::Above; 2]);
            let (su, sv) = (j.get(1, 0).unwrap(), j.get(0, 1).unwrap());
            for s in [su, sv] {
                let cos = (s.dot(*n)) / s.length();
                assert!(
                    cos.abs() <= 1e-9,
                    "normal square to a partial at ({u}, {v}): {cos}"
                );
            }
        }
    }
}

/// A cone whose half-angle is 1e-6 degrees short of a right angle (a plane in the limit) is
/// still the cone: the radius grows by `tan a = 5.7e7` per unit of height, and every point sits
/// where the closed form puts it.
#[test]
fn a_cone_a_hair_from_flat_is_the_cone_of_its_closed_form() {
    let a = FRAC_PI_2 - 1e-6_f64.to_radians();
    holds_closed_form(1.0, a, &[0.0, 1e-9, 1e-8, -1e-9, 3e-8]);
}

/// A cone whose half-angle is 5e-6 radians (a height of 1.3e-5 over a radius step of 2.65) is
/// still the cone, not a cylinder: the radius grows by `tan a` per unit of height.
#[test]
fn a_cone_a_hair_from_a_cylinder_is_the_cone_of_its_closed_form() {
    let a = 1.3e-5_f64.atan2(2.65);
    holds_closed_form(1.0, a, &[0.0, 1.0, 100.0, -3.0]);
    holds_closed_form(1.0, -a, &[0.0, 1.0, 100.0, 3.0]);
}

/// Both limits stay refused: a half-angle of exactly a right angle is a plane and zero is a
/// cylinder, each its own kind. A hair inside either is a cone (above).
#[test]
fn the_limits_of_the_cone_are_refused_by_name() {
    for a in [FRAC_PI_2, -FRAC_PI_2, 0.0, 2.0, f64::NAN] {
        let e = Cone::new(Frame::WORLD, Length::from_mm(1.0), a, Sense::Forward)
            .map(|_| ())
            .unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Refused, "{a}");
        assert!(
            matches!(e.name(), "size_degenerate" | "size_not_finite"),
            "{a}: {}",
            e.name()
        );
    }
    assert!(
        Cone::new(
            Frame::WORLD,
            Length::from_mm(1.0),
            FRAC_PI_2 - 1e-9,
            Sense::Forward
        )
        .is_ok()
    );
}

/// An extrusion whose `v` range is one value has no extent: refused as a range, and no surface.
#[test]
fn an_extrusion_with_no_extent_is_refused_as_a_range() {
    let l =
        Curve::Line(Line::through(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)).unwrap());
    for v in [ext(1.0, 1.0), ext(0.0, 0.0)] {
        let e = Extrusion::new(&l, ext(0.0, 1.0), Vec3::Z, v).unwrap_err();
        assert!(matches!(e, ProceduralError::Range { .. }), "{e:?}");
        assert_eq!(
            (e.kind(), e.name()),
            (ErrorKind::Refused, "procedural_range")
        );
    }
    assert!(Extrusion::new(&l, ext(0.0, 1.0), Vec3::Z, ext(0.0, 2.0)).is_ok());
}

/// A generator 1e-12 long, beside the axis at 2, is built as the revolution it is: every point
/// of it is on the circle of radius 2 about the axis in the plane of the generator (no surface
/// that is off its closed form, and no refusal: the generator is not on the axis).
#[test]
fn a_revolution_of_a_generator_of_no_length_is_the_circle() {
    let l = Curve::Line(
        Line::through(
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(2.0 + 1e-12, 0.0, 0.0),
        )
        .unwrap(),
    );
    let r = Revolution::new(&l, ext(0.0, 1.0), Point3::ORIGIN, Vec3::Z).unwrap();
    let p = Procedural::new(r).unwrap();
    for u in [0.0, 1.0, 3.0] {
        for v in [0.0, 0.5, 1.0] {
            let q = p.point(Point2::new(u, v));
            assert!((q.x.hypot(q.y) - 2.0).abs() <= 1e-9, "{q:?}");
            assert!(q.z.abs() <= 1e-9, "{q:?}");
        }
    }
}

/// A plane's normal is its frame's z at every uv (the forward sense), and it bends nowhere:
/// the normal curvature along any direction in it, and the largest, are zero.
#[test]
fn a_planes_normal_is_its_frames_z_and_it_bends_nowhere() {
    let f = Frame::new(
        Point3::new(1.0, -2.0, 3.0),
        Vec3::new(0.0, 0.6, 0.8),
        Vec3::X,
    )
    .unwrap();
    let s = Surface::Plane(Plane::new(f));
    let side = [Approach::Above; 2];
    for uv in [
        Point2::new(0.0, 0.0),
        Point2::new(0.3, 0.2),
        Point2::new(-40.0, 17.0),
    ] {
        let n = s.normal(uv, side).unwrap();
        assert!((*n - *f.z()).length() < 1e-14, "{n:?}");
        for d in [*f.x(), *f.y(), *f.x() + *f.y() * 2.0] {
            let b = s.normal_curvature(uv, side, d * 3.0).unwrap();
            assert!(b.along.abs() < 1e-12 && b.largest.abs() < 1e-12, "{b:?}");
        }
    }
}

/// The bilinear patch `(s, r, s (1 + r))` over the unit square: a polynomial, so its
/// continuation past the domain is the same formula.
fn bilinear() -> Surface {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let pts = vec![
        [0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 2.0],
    ];
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(k(), k(), Net::new(2, 2, pts).unwrap(), None).unwrap(),
    ))
}

/// A curve on a surface is the surface at its pcurve's point, whatever the speed of the
/// pcurve's parameter (a thousandth to a thousand times as fast), inside the domain and past
/// it, where the end pieces continue: for the bilinear patch that is its own formula. No fit is
/// made, so no tolerance applies.
#[test]
fn a_curve_on_a_surface_is_the_surface_at_its_pcurve_at_any_speed_and_past_the_domain() {
    let s = bilinear();
    for speed in [1e-3, 1.0, 1e3] {
        // From (0.1, 0.2) towards (1.6, 1.9): leaves the unit square at about a third.
        let (du, dv) = (1.5, 1.7);
        let uv = Line2::new(Point2::new(0.1, 0.2), Vec2::new(du * speed, dv * speed)).unwrap();
        let c = CurveOnSurface::new(Curve2::from(uv), s.clone());
        for t in [0.0, 0.1, 0.3, 0.5, 0.8, 1.0] {
            let at = t / speed;
            let (a, b) = (0.1 + du * t, 0.2 + dv * t);
            let want = Point3::new(a, b, a * (1.0 + b));
            let p = c.point(at);
            assert!(
                (p - want).length() < 1e-12 * (1.0 + a.abs() + b.abs()),
                "{speed} {t}: {p:?}"
            );
        }
    }
}
