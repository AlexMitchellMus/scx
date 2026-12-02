// Written for solidcorex. Apache-2.0.
//! The plane that a set of curve pieces lies in, to a tolerance, proved from their hulls
//! (research 88 PT43). It is ported from the pin's `curve/plane_of.rs`.
//!
//! Every piece lies in the convex hull of its control points
//! ([`Curve::hull_breaks`](crate::Curve::hull_breaks), crate `proximity`). The distance
//! from a plane is affine, so if every hull point lies within the tolerance of the plane,
//! so does every point of every piece.
//!
//! The plane is through the first hull point `c0`. It contains the farthest point from
//! `c0`, and the point farthest from the line between those two. If every point lies within
//! the tolerance of that line, no plane is singled out and the answer is `None`. Each
//! point's distance is bounded with its rounding and with the rounding of the normal.
//!
//! Deviations from the pin: the pin took whole curves from its evaluation module. A circle
//! or ellipse there gave the four corners of its bounding parallelogram, and a traced curve
//! was refused. Here each curve comes with its interval and gives its pieces' hull points,
//! the same hull [`Curve::proved_near`](crate::Curve::proved_near) uses. Every kind has a
//! hull, so none is refused.

use core::fmt;

use scx_num::certified::gamma;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::{Point3, UnitVec3};

use crate::Curve;
use crate::proximity::hull_points;

/// The plane a set of curve pieces lies in ([`plane_of`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PlaneOf {
    /// A point of the plane: the first piece's first hull point.
    pub origin: Point3,
    /// The plane's unit normal.
    pub normal: UnitVec3,
    /// An upper bound of the distance from the plane of every point of every piece, at
    /// most the tolerance asked for.
    pub deviation: f64,
}

/// Why [`plane_of`] cannot answer.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum PlaneError {
    /// No pieces were given.
    NoPieces,
    /// The tolerance is not finite and above zero.
    Tolerance {
        /// The tolerance.
        tol: f64,
    },
    /// A piece has no hull: its interval is not finite, or a weight is not positive.
    NoHull {
        /// The piece's index.
        index: usize,
    },
    /// A size is past the floating range, so the deviation has no bound.
    Overflow,
}

impl PlaneError {
    /// The error's kind: [`ErrorKind::Refused`] for the caller's data.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NoPieces => "plane_no_pieces",
            Self::Tolerance { .. } => "plane_tolerance",
            Self::NoHull { .. } => "plane_no_hull",
            Self::Overflow => "plane_overflow",
        }
    }
}

impl fmt::Display for PlaneError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::NoPieces => f.write_str("no curve pieces were given"),
            Self::Tolerance { tol } => write!(f, "a tolerance of {tol} is not finite and positive"),
            Self::NoHull { index } => write!(f, "piece {index} has no hull"),
            Self::Overflow => f.write_str("a size is past the floating range"),
        }
    }
}

impl std::error::Error for PlaneError {}

/// The plane that every point of the `pieces` lies within `tol` of, proved. Each piece is a
/// curve with an interval. Returns `None` when the hulls do not lie within `tol` of the
/// plane found, or when they lie within `tol` of a line, so that no plane is singled out.
///
/// # Errors
///
/// [`PlaneError::NoPieces`] for no pieces, [`PlaneError::Tolerance`] for a tolerance not
/// finite and positive, [`PlaneError::NoHull`] for a piece without a hull, and
/// [`PlaneError::Overflow`] for sizes past the floating range.
pub fn plane_of(pieces: &[(&Curve, Extent1d)], tol: f64) -> Result<Option<PlaneOf>, PlaneError> {
    if pieces.is_empty() {
        return Err(PlaneError::NoPieces);
    }
    if !(tol.is_finite() && tol > 0.0) {
        return Err(PlaneError::Tolerance { tol });
    }
    let sqrt3 = 3.0_f64.sqrt();
    let mut points: Vec<(Point3, f64)> = Vec::new();
    for (index, (curve, interval)) in pieces.iter().enumerate() {
        let (pts, e) = hull_points(curve, interval.min(), interval.max())
            .ok_or(PlaneError::NoHull { index })?;
        points.extend(pts.into_iter().map(|p| (p, sqrt3 * e)));
    }
    let Some(&(c0, e0)) = points.first() else {
        return Err(PlaneError::NoPieces);
    };
    let far = |a: &&(Point3, f64), b: &&(Point3, f64)| {
        (a.0 - c0).length().total_cmp(&(b.0 - c0).length())
    };
    let Some(&(along, _)) = points.iter().max_by(far) else {
        return Ok(None);
    };
    let chord = along - c0;
    let reach = chord.length();
    if !reach.is_finite() {
        return Err(PlaneError::Overflow);
    }
    if reach <= tol {
        return Ok(None);
    }
    let off = |a: &&(Point3, f64), b: &&(Point3, f64)| {
        chord
            .cross(a.0 - c0)
            .length()
            .total_cmp(&chord.cross(b.0 - c0).length())
    };
    let Some(&(across, _)) = points.iter().max_by(off) else {
        return Ok(None);
    };
    let cross = chord.cross(across - c0);
    if !cross.length().is_finite() {
        return Err(PlaneError::Overflow);
    }
    // every point within tol of the line along the chord: no plane is singled out
    if cross.length() / reach <= tol {
        return Ok(None);
    }
    let Some(normal) = cross.normalized() else {
        return Ok(None);
    };
    let mut deviation = 0.0_f64;
    for &(q, e) in &points {
        let w = q - c0;
        let d = w.dot(normal.as_vec()).abs();
        let bound = (d * (1.0 + gamma(8))
            + 2.0 * (gamma(1) + gamma(3)) * w.length() * (1.0 + gamma(5))
            + 2.0 * (e + e0))
            * (1.0 + gamma(2));
        if !bound.is_finite() {
            return Err(PlaneError::Overflow);
        }
        deviation = deviation.max(bound);
    }
    Ok((deviation <= tol).then_some(PlaneOf {
        origin: c0,
        normal,
        deviation,
    }))
}
