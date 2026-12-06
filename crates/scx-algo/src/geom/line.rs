// Moved from solidcore `solidcore/crates/solidcore/src/geom/geom_utility/p1.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (verbatim from that file): Upstream: `source/SMLib/src/SmGeomUtility.cpp`,
// `source/SMLib/inc/SmGeomUtility.h`.
// Changes: degenerate and parallel cases, and answers that are not finite, give `None` in
// place of `SolidError`s, NaNs and the pin's silent parameter 0; a direction whose squared
// length overflows is measured scaled; a segment with no answer has parameter NaN; the
// angle to the perpendicular is in radians; out-params are tuples. Results unchanged
// otherwise (the degrees-to-radians change is at the facade).
//! Lines and segments: closest points, distances and plane crossings. The point-to-line and
//! point-to-segment measures live in [`scx_num::line`] (research 95 B6) and are re-exported
//! here.
//!
//! Upstream: `source/SMLib/src/SmGeomUtility.cpp`, `source/SMLib/inc/SmGeomUtility.h`.
//!
//! A line is a point `p` and a direction `v` of any non-zero length; its parameter `t`
//! names the point `p + t v`. A segment runs from `start` (`t = 0`) to `end` (`t = 1`).
//!
//! | Rust | Upstream |
//! |---|---|
//! | [`line_closest_point`] | `smgu_LineClosestPoint` |
//! | [`line_point_distance`] | `smgu_LinePointDistance` (3d) |
//! | [`line_line_closest_point`] | `smgu_LineLineClosestPoint` |
//! | [`line_plane_intersect`] | `smgu_LinePlaneIntersect` (point + normal) |
//! | [`line_plane_intersect_uv`] | `smgu_LinePlaneIntersect` (point + two tangents) |
//! | [`segment_point_distance`] | `smgu_SegmentPointDistance` |
//! | [`segment_point_angle_to_perp`] | `smgu_SegmentPointAngleDegToPerp` |
//!
//! Deviations:
//! - A direction with `|v|² < SM_EFF_ZERO_SQ` has no closest point: [`line_closest_point`]
//!   and [`line_point_distance`] give `None` where upstream returns parameter 0 (the
//!   line's "beginning"). A direction with a component not finite has none either. The
//!   segment functions keep upstream's answer for a segment of zero length (its start),
//!   since a point is a fine segment; with an input not finite, or a parameter past
//!   `f64`'s range, the parameter is NaN (upstream's 0 came from the zero-direction
//!   branch).
//! - A direction whose `|v|²` overflows (components past `1e154`) still has a closest
//!   point: the parameter is taken with `v / max |v_i|`. Upstream divides by the infinite
//!   square and answers 0 or NaN. Likewise a distance or an angle whose squares overflow
//!   is taken scaled (upstream answers infinity or NaN), and a parameter or distance that
//!   is not finite is `None`.
//! - `smgu_LineLineClosestPoint` and `smgu_LinePlaneIntersect` fail with
//!   `SM_ERR_INVALID_INPUT` for a zero direction or normal and `SM_ERR` for parallel
//!   input; both are `None` here: neither is the caller's fault, the question has no
//!   single answer. A crossing that is not finite (input not finite, or past `f64`'s
//!   range) is `None` too, where upstream answers the NaN or infinity.
//! - `smgu_SegmentPointAngleDegToPerp` returns degrees; [`segment_point_angle_to_perp`]
//!   returns radians (`|angle - π/2|`, from the same `AngleBetween`).

use scx_num::math::{EFF_ZERO, EFF_ZERO_SQ, Point3};
use scx_num::vector3d::Vec3;

pub use scx_num::line::{
    line_closest_point, line_point_distance, line_point_distance_2d, segment_point_angle_to_perp,
    segment_point_distance, segment_point_distance_2d,
};

/// The parameters `(t1, t2)` of the closest points of two lines
/// (`smgu_LineLineClosestPoint`); `None` when a direction is zero or the lines are
/// parallel (`|v1 × v2|² < SM_EFF_ZERO_SQ`).
#[must_use]
pub fn line_line_closest_point(
    line_pnt1: Point3,
    line_vec1: Vec3,
    line_pnt2: Point3,
    line_vec2: Vec3,
) -> Option<(f64, f64)> {
    if !(line_vec1.length_squared() >= EFF_ZERO_SQ && line_vec2.length_squared() >= EFF_ZERO_SQ) {
        return None;
    }
    // parallel or coincident lines
    let cross = line_vec1.cross(line_vec2);
    let cross_sq = cross.length_squared();
    if cross_sq.is_nan() || cross_sq < EFF_ZERO_SQ {
        return None;
    }
    // minimum distance vector direction
    let cross = cross.normalized()?;
    // vectors perpendicular to each line and the minimum distance vector
    let plane_v1 = cross.cross(line_vec1).normalized()?;
    let plane_v2 = cross.cross(line_vec2).normalized()?;

    let t1 = line_plane_intersect(line_pnt1, line_vec1, line_pnt2, *plane_v2)?;
    let t2 = line_plane_intersect(line_pnt2, line_vec2, line_pnt1, *plane_v1)?;
    Some((t1, t2))
}

/// The parameter where the line crosses the plane through `plane_pnt` with normal
/// `plane_norm` of any non-zero length (`smgu_LinePlaneIntersect`); `None` for a zero
/// direction or normal, or when `|v · n| < SM_EFF_ZERO · max |v_i| + SM_EFF_ZERO_SQ`
/// (parallel).
#[must_use]
pub fn line_plane_intersect(
    line_pnt: Point3,
    line_vec: Vec3,
    plane_pnt: Point3,
    plane_norm: Vec3,
) -> Option<f64> {
    if !(line_vec.length_squared() >= EFF_ZERO_SQ && plane_norm.length_squared() >= EFF_ZERO_SQ) {
        return None;
    }
    let plane_eq_d = -plane_norm.dot(plane_pnt.to_vec());
    let tol = EFF_ZERO * line_vec.max_dimension() + EFF_ZERO_SQ;
    let denom = line_vec.dot(plane_norm);
    if denom.is_nan() || denom.abs() < tol {
        return None; // parallel
    }
    let t = -(plane_eq_d + line_pnt.to_vec().dot(plane_norm)) / denom;
    t.is_finite().then_some(t)
}

/// The line parameter `t` and plane coordinates `(u, v)` where the line crosses the plane
/// `plane_pt + u su + v sv` (`smgu_LinePlaneIntersect`, Cramer's rule); `None` for a zero
/// vector, tangents with a zero cross product, or a line parallel to the plane.
#[must_use]
pub fn line_plane_intersect_uv(
    line_pt: Point3,
    line_vec: Vec3,
    plane_pt: Point3,
    plane_su: Vec3,
    plane_sv: Vec3,
) -> Option<(f64, f64, f64)> {
    let norm = plane_su.cross(plane_sv);
    if ![line_vec, plane_su, plane_sv, norm]
        .iter()
        .all(|v| v.length_squared() >= EFF_ZERO_SQ)
    {
        return None;
    }
    let tol = EFF_ZERO * line_vec.max_dimension() + EFF_ZERO_SQ;
    let diff = line_pt - plane_pt;
    let denom = line_vec.dot(norm);
    if denom.is_nan() || denom.abs() < tol {
        return None; // parallel
    }
    let numer_u = diff.cross(plane_sv).dot(line_vec);
    let numer_v = plane_su.cross(diff).dot(line_vec);
    let numer_t = -norm.dot(diff);
    let tuv = (numer_t / denom, numer_u / denom, numer_v / denom);
    (tuv.0.is_finite() && tuv.1.is_finite() && tuv.2.is_finite()).then_some(tuv)
}
