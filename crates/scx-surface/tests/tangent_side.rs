// Written for solidcorex. Apache-2.0.
//! A curve lying on a surface and touching a side of the face's uv box from inside: the
//! side's plane meets the curve in a double root, which rounding splits into two roots a
//! hair apart. The curve stays on the face between them, so its span is one piece.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_1_SQRT_2, PI, SQRT_2};

use scx_curve::{Curve, Ellipse};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{
    CurveSurfaceHit, Cylinder, OnSurface, Surface, curve_on_surface, intersect_curve,
};

/// A tube of radius 5 along x through (0, 0, -30), cut by the mitre plane `x = z + 30`:
/// the cut is an ellipse of semi-axes 5√2 and 5. Its lower half runs from (0, -5, -30)
/// through (-5, 0, -35), where it touches the plane `x = -5` that bounds the tube's face,
/// to (0, 5, -30).
fn mitre() -> (Curve, Extent1d, Surface, Extent2d) {
    mitre_from(-5.0)
}

/// As [`mitre`], the face's side at `x = low`.
fn mitre_from(low: f64) -> (Curve, Extent1d, Surface, Extent2d) {
    let origin = Point3::new(0.0, 0.0, -30.0);
    let frame = Frame::from_axes(
        origin,
        Vec3::new(-FRAC_1_SQRT_2, 0.0, -FRAC_1_SQRT_2),
        Vec3::new(FRAC_1_SQRT_2, 0.0, -FRAC_1_SQRT_2),
    )
    .unwrap();
    let len = Length::from_mm;
    let curve = Ellipse::new(frame, len(5.0 * SQRT_2), len(5.0), Sense::Forward)
        .unwrap()
        .into();
    let half = Extent1d::new(1.5 * PI, 2.5 * PI).unwrap();
    let tube = Frame::new(origin, Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
    let surface: Surface = Cylinder::new(tube, len(5.0), Sense::Forward)
        .unwrap()
        .into();
    let ParamDomain::Periodic { period, base, .. } = surface.domain().u else {
        panic!("a cylinder's u is periodic");
    };
    let face = Extent2d::from_bounds(base, low, base + period, 25.0).unwrap();
    (curve, half, surface, face)
}

fn whole(t: &[Extent1d], half: &Extent1d) {
    assert_eq!(t.len(), 1, "one piece, got {t:?}");
    assert!((t[0].min() - half.min()).abs() < 1e-12, "{t:?}");
    assert!((t[0].max() - half.max()).abs() < 1e-12, "{t:?}");
}

/// The half ellipse lies on the tube's face all its length: one span over its whole
/// interval, stated or found.
#[test]
fn a_curve_touching_a_side_from_inside_is_one_span() {
    let (curve, half, surface, face) = mitre();
    for tol in [1e-8, 1e-6, 1e-5] {
        let res = Resolution::new(Length::from_mm(tol)).unwrap();
        let on = curve_on_surface(
            &curve,
            &half,
            &surface,
            &face,
            res,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        match on {
            OnSurface::Proved(t) | OnSurface::Isolated(t) => whole(&t, &half),
            OnSurface::Leaves(h) => panic!("leaves at {tol}: {h:?}"),
        }
        let hits = intersect_curve(
            &curve,
            &half,
            &surface,
            &face,
            res,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let t: Vec<Extent1d> = hits
            .iter()
            .map(|h| match h {
                CurveSurfaceHit::Overlap { t } => *t,
                CurveSurfaceHit::Point { .. } => panic!("a point at {tol}: {hits:?}"),
            })
            .collect();
        whole(&t, &half);
    }
}

/// The side moved `5e-6` into the face: the half ellipse now crosses out past it and back,
/// by at most `5e-6`, under the tolerance `1e-5`. Its point is `x = -5 cos t`, so it is
/// past the side where `cos t > 1 - 1e-6`, within `acos(1 - 1e-6)` of `2 pi`: the span is
/// two pieces with that gap between them, not one (`PR1g` kept the gap as within `tol` of the
/// side, and a bore `5e-6` inside a sphere's clipped rim built a wrong body).
#[test]
fn a_curve_crossing_out_by_under_tol_leaves_a_gap() {
    let (curve, half, surface, face) = mitre_from(-5.0 + 5e-6);
    let gap = fmath::acos(1.0 - 1e-6);
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let hits = intersect_curve(
        &curve,
        &half,
        &surface,
        &face,
        res,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let t: Vec<Extent1d> = hits
        .iter()
        .map(|h| match h {
            CurveSurfaceHit::Overlap { t } => *t,
            CurveSurfaceHit::Point { .. } => panic!("a point: {hits:?}"),
        })
        .collect();
    assert_eq!(t.len(), 2, "two pieces, got {t:?}");
    let near = |a: f64, b: f64| (a - b).abs() < 1e-9;
    assert!(near(t[0].min(), half.min()), "{t:?}");
    assert!(near(t[0].max(), 2.0 * PI - gap), "{t:?}");
    assert!(near(t[1].min(), 2.0 * PI + gap), "{t:?}");
    assert!(near(t[1].max(), half.max()), "{t:?}");
}
