// Written for solidcorex. Apache-2.0.
//! Pierce (research 88 `PT26`): where a curve of another sketch crosses this sketch's
//! plane, the point a Pierce constraint holds one of this sketch's points at.
//!
//! The pin's method (`sketch/pierce.rs`, #3599): the other sketch's curve is a polyline in
//! world coordinates and every segment of it is cut against this sketch's plane. A point of
//! the curve within `1e-9` of the curve's reach from the plane's origin (at least 1 mm)
//! counts as on the plane, so a curve ending on the plane pierces there; a vertex on the
//! plane is one crossing, not two; a segment lying in the plane gives none. The crossing
//! comes back in this sketch's coordinates (along the frame's x and y from its origin).
//!
//! In the solve the pierced point is held where it pierces, as the pin does: the crossing
//! is a fact about the two sketches, not something the iteration works out. With
//! [`System`](crate::System) that is a fixed point pair ([`System::fixed_point`](crate::System::fixed_point))
//! at [`pierce_point`]'s answer.

use core::fmt;

use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;

/// How near the plane a curve point counts as on it, as a share of the curve's reach from
/// the plane's origin (the pin's `REL_TOL`).
pub const PIERCE_REL_TOL: f64 = 1e-9;

/// Why a curve gives no pierce point.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum PierceError {
    /// The curve has fewer than two points.
    NoCurve,
    /// A curve point is not finite.
    NotFinite,
    /// The curve never reaches the plane, or lies in it (no single crossing).
    NoCrossing,
}

impl PierceError {
    /// Always [`ErrorKind::Refused`]: the two sketches have no pierce.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NoCurve => "pierce_no_curve",
            Self::NotFinite => "pierce_not_finite",
            Self::NoCrossing => "pierce_no_crossing",
        }
    }
}

impl fmt::Display for PierceError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::NoCurve => "a pierced curve needs two points",
            Self::NotFinite => "a pierced curve's point is not finite",
            Self::NoCrossing => "the curve never crosses the sketch's plane at one point",
        })
    }
}

impl core::error::Error for PierceError {}

/// Every point where the world polyline `curve` crosses `plane`'s xy plane, in `plane`'s
/// coordinates, in the order the curve meets it.
///
/// # Errors
///
/// [`PierceError::NoCurve`] for fewer than two points, [`PierceError::NotFinite`] for a
/// point not finite. A curve that never crosses gives an empty list.
pub fn pierce_points(plane: &Frame, curve: &[Point3]) -> Result<Vec<Point2>, PierceError> {
    if curve.len() < 2 {
        return Err(PierceError::NoCurve);
    }
    if !curve
        .iter()
        .all(|p| p.x.is_finite() && p.y.is_finite() && p.z.is_finite())
    {
        return Err(PierceError::NotFinite);
    }
    let origin = plane.origin();
    let (x, y, z) = (plane.x().as_vec(), plane.y().as_vec(), plane.z().as_vec());
    let reach = curve.iter().fold(0.0_f64, |m, p| m.max(p.distance(origin)));
    let tol = reach.max(1.0) * PIERCE_REL_TOL;
    let mut out: Vec<Point2> = Vec::new();
    for w in curve.windows(2) {
        let [a, b] = *w else { continue };
        let (ha, hb) = (a.distance_along(origin, z), b.distance_along(origin, z));
        let (on_a, on_b) = (ha.abs() <= tol, hb.abs() <= tol);
        let p = if on_a && on_b {
            continue;
        } else if on_a {
            a
        } else if on_b {
            b
        } else if (ha > 0.0) == (hb > 0.0) {
            continue;
        } else {
            a.lerp(b, ha / (ha - hb))
        };
        let local = Point2::new(p.distance_along(origin, x), p.distance_along(origin, y));
        if !out.iter().any(|q| q.distance(local) <= tol) {
            out.push(local);
        }
    }
    Ok(out)
}

/// The first point where `curve` crosses `plane`'s xy plane, in `plane`'s coordinates.
///
/// # Errors
///
/// As [`pierce_points`], and [`PierceError::NoCrossing`] where there is none.
pub fn pierce_point(plane: &Frame, curve: &[Point3]) -> Result<Point2, PierceError> {
    pierce_points(plane, curve)?
        .into_iter()
        .next()
        .ok_or(PierceError::NoCrossing)
}
