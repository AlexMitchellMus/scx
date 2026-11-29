// Written for solidcorex. Apache-2.0.
//! Holes in a sheet's flat pattern: whether two circles are one hole (ported from the pin's
//! `develop/holes.rs`).
//!
//! | pin | here |
//! |---|---|
//! | `same_circle((Vec2, f64), (Vec2, f64), tol)` | [`same_circle`] over [`Circle`] |
//! | `note_beside` | not ported: where a note stands is the drawing's (research 78) |

use scx_num::vector2d::Point2;

/// A circle in the flat.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Circle {
    /// Its centre.
    pub centre: Point2,
    /// Its radius.
    pub radius: f64,
}

/// Whether `a` and `b` are the same hole: their centres less than `tol` apart and their radii
/// less than `tol` apart. A tolerance, a centre or a radius that is not a number (or a tolerance
/// of nothing) makes no hole the other's.
#[must_use]
pub fn same_circle(a: Circle, b: Circle, tol: f64) -> bool {
    a.centre.distance(b.centre) < tol && (a.radius - b.radius).abs() < tol
}
