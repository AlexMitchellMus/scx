// Written for solidcorex. Apache-2.0.
//! A net cut to the part of it a face's trim curves use (the pin's `shrink_geometry`), for a net
//! that folds past them: the pin's `shrink_folded_faces`.

use scx_num::extent2d::Extent2d;
use scx_num::math::EFF_ZERO_PARAM;
use scx_num::vector2d::Vec2;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

/// The pin's snap of a shrunk face's domain onto its surface's: an end within this part of
/// the new domain's diagonal of the surface's end is the surface's end (`face::p1::
/// shrink_geometry`, "snapping to the surface domain within a thousandth of the new domain's
/// diagonal").
const SNAP: f64 = 1e-3;

/// `n` cut to the box `uv` of a face's trim curves ([`snapped`]) by knot insertion, keeping its
/// parameters: the face's points, pcurves and edges do not move. `None` when nothing is left.
#[must_use]
pub fn cut_to_trims(n: &NurbsSurface<3>, uv: Extent2d) -> Option<NurbsSurface<3>> {
    n.restrict(&snapped(uv, n)?).ok()
}

/// The face's uv extent `uv` within the surface `n`'s domain, each end within [`SNAP`] of
/// the extent's diagonal of the domain's end taken as that end, and then each end within
/// rounding of a knot (`EFF_ZERO_PARAM * (1 + |t|)`) taken as the knot: the pin's
/// `TrimOptions::snap_roundoff_to_knots` (tangency-labs/solidcore#472), so a trim curve
/// ending a few ulps past a knot cuts no sliver span, whose one-sided tangents the check
/// reads as a crease. The pin's default shrink moves such an end away from the knot
/// instead, leaving a wider sliver; the snap is the more correct of its two rules. `None`
/// when nothing is left.
fn snapped(uv: Extent2d, n: &NurbsSurface<3>) -> Option<Extent2d> {
    let domain = n.domain();
    let snap = SNAP * Vec2::new(uv.x_max() - uv.x_min(), uv.y_max() - uv.y_min()).length();
    let end = |t: f64, axis: ParamAxis, lo: f64, hi: f64| {
        let t = if t - lo <= snap {
            lo
        } else if hi - t <= snap {
            hi
        } else {
            t
        };
        let zero = EFF_ZERO_PARAM * (1.0 + t.abs());
        n.knot_vector(axis)
            .knots()
            .iter()
            .copied()
            .find(|k| (k - t).abs() <= zero)
            .unwrap_or(t)
    };
    let (u0, u1) = (domain.x_min(), domain.x_max());
    let (v0, v1) = (domain.y_min(), domain.y_max());
    Extent2d::from_bounds(
        end(uv.x_min().max(u0), ParamAxis::U, u0, u1),
        end(uv.y_min().max(v0), ParamAxis::V, v0, v1),
        end(uv.x_max().min(u1), ParamAxis::U, u0, u1),
        end(uv.y_max().min(v1), ParamAxis::V, v0, v1),
    )
}
