// Written for solidcorex. Apache-2.0.
//! [`ordered_nearby_points`]: whether an ordered list of plane points is an older list
//! moved a little, point by point, with no point taken for another (research 86 IN9).
//!
//! A sketch's link rebuild asks this when a linked curve is evaluated again: the new
//! points must be the old ones, in the same order, each moved by less than an allowance,
//! and each new point must be clearly its own old point's match, not a neighbour's. The
//! answer witnesses identity, not unchanged geometry: the caller still stores the new
//! coordinates.
//!
//! Point `i` matches when its move `d_i = |new_i - old_i|` is at most
//! `within * (1 + max(|old_i|, |new_i|))` (the allowance grows with the distance from the
//! origin, as the app's link nearness does) and every other new point `j` is farther from
//! `old_i` than `d_i / 0.75`: the match is unique by a margin of a third. The rivals are
//! found by sorting the new points on each axis once and searching the axis whose window
//! `old_i ± 2 d_i` holds fewer of them, so a sparse list costs `O(n log n)` and a dense one
//! is bounded by the [`Budget`]: one unit per rival examined.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `query::point_identity::ordered_nearby_points(old, new, within, work) -> Result<bool>` | [`ordered_nearby_points`]` -> Result<`[`Identity`]`, `[`PointIdentityError`]`>` |
//! | `false` for a point moved too far, an ambiguous match, an overflow and exhausted work alike | [`Identity::Moved`] and [`Identity::Ambiguous`] name the point (and its rival); exhausted work is [`PointIdentityError::Exhausted`] |
//! | `work: usize`, counted down | `&mut Budget`, one unit per rival examined |
//! | at most 20,000 points | no cap: the budget bounds the search, the sort is `O(n log n)` |
//! | one `invalid_input` for every bad input | [`PointIdentityError`] names the cause |
//! | a rival whose distance overflows makes the match ambiguous | it is farther than any finite move, so no rival |
//! | an allowance that overflows refuses the point, even unmoved | it allows every finite move: an unmoved point near the largest float is [`Identity::Same`] |

use core::fmt;

use scx_num::budget::{Budget, Exhausted};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::vector2d::Point2;

/// What [`ordered_nearby_points`] found.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Identity {
    /// Every new point is its old point moved within the allowance, and clearly nearer to
    /// it than any other new point is.
    Same,
    /// Point `index` moved farther than the allowance (or so far its distance overflows).
    Moved {
        /// The first such point.
        index: usize,
    },
    /// New point `rival` lies within a third more of point `index`'s move from its old
    /// point: the match is not unique (two new points at one place, or a swap).
    Ambiguous {
        /// The point whose match is in doubt, the first found.
        index: usize,
        /// The new point that competes with it.
        rival: usize,
    },
}

/// Why [`ordered_nearby_points`] has no answer.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum PointIdentityError {
    /// The lists differ in length.
    Lengths {
        /// The old list's length.
        old: usize,
        /// The new list's length.
        new: usize,
    },
    /// `within` is not a finite number above zero.
    Within(f64),
    /// A coordinate is not finite: point `index` of the old list, or of the new one.
    NotFinite {
        /// The point.
        index: usize,
        /// In the new list (else the old).
        new: bool,
    },
    /// The budget ran out.
    Exhausted(Exhausted),
}

impl PointIdentityError {
    /// [`ErrorKind::Exhausted`] for a budget that ran out, else [`ErrorKind::Refused`]:
    /// the caller's input.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Exhausted(_) => ErrorKind::Exhausted,
            _ => ErrorKind::Refused,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Lengths { .. } => "point_identity_lengths",
            Self::Within(_) => "point_identity_within",
            Self::NotFinite { .. } => "point_identity_not_finite",
            Self::Exhausted(_) => "budget_exhausted",
        }
    }
}

impl fmt::Display for PointIdentityError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Lengths { old, new } => {
                write!(f, "{old} old points against {new} new ones")
            }
            Self::Within(w) => write!(f, "the allowance {w} is not a finite number above 0"),
            Self::NotFinite { index, new } => write!(
                f,
                "{} point {index} has a coordinate that is not finite",
                if *new { "new" } else { "old" }
            ),
            Self::Exhausted(e) => write!(f, "{e}"),
        }
    }
}

impl core::error::Error for PointIdentityError {}

/// Whether `new` is `old` moved a little, point by point (see the module docs).
///
/// Deterministic: the sort ties break by index, and the first point in order that fails
/// is the one reported.
///
/// # Errors
///
/// [`PointIdentityError::Lengths`], [`PointIdentityError::Within`] and
/// [`PointIdentityError::NotFinite`] for input refused before any work;
/// [`PointIdentityError::Exhausted`] when examining the rivals takes more than the budget.
pub fn ordered_nearby_points(
    old: &[Point2],
    new: &[Point2],
    within: f64,
    budget: &mut Budget,
) -> Result<Identity, PointIdentityError> {
    if old.len() != new.len() {
        return Err(PointIdentityError::Lengths {
            old: old.len(),
            new: new.len(),
        });
    }
    if !(within.is_finite() && within > 0.0) {
        return Err(PointIdentityError::Within(within));
    }
    for (list, is_new) in [(old, false), (new, true)] {
        if let Some(index) = list
            .iter()
            .position(|p| !(p.x.is_finite() && p.y.is_finite()))
        {
            return Err(PointIdentityError::NotFinite { index, new: is_new });
        }
    }
    let mut xs: Vec<(usize, Point2)> = new.iter().copied().enumerate().collect();
    let mut ys = xs.clone();
    xs.sort_by(|a, b| a.1.x.total_cmp(&b.1.x).then(a.0.cmp(&b.0)));
    ys.sort_by(|a, b| a.1.y.total_cmp(&b.1.y).then(a.0.cmp(&b.0)));
    for (index, (p, q)) in old.iter().zip(new).enumerate() {
        let moved = fmath::hypot(p.x - q.x, p.y - q.y);
        let scale = 1.0 + fmath::hypot(p.x, p.y).max(fmath::hypot(q.x, q.y));
        let allowance = within * scale;
        let reach = 2.0 * moved;
        let window = [p.x - reach, p.x + reach, p.y - reach, p.y + reach];
        // A move or window that overflows is past any allowance; an allowance that
        // overflows (a point near the largest float) allows every finite move.
        if !(moved.is_finite() && moved <= allowance && window.iter().all(|v| v.is_finite())) {
            return Ok(Identity::Moved { index });
        }
        let [xlo, xhi, ylo, yhi] = window;
        let xr = xs.partition_point(|(_, r)| r.x < xlo)..xs.partition_point(|(_, r)| r.x <= xhi);
        let yr = ys.partition_point(|(_, r)| r.y < ylo)..ys.partition_point(|(_, r)| r.y <= yhi);
        let rivals = if xr.len() <= yr.len() {
            xs.get(xr)
        } else {
            ys.get(yr)
        }
        .unwrap_or(&[]);
        for &(j, r) in rivals {
            budget.charge(1).map_err(PointIdentityError::Exhausted)?;
            if j == index {
                continue;
            }
            // A distance that overflows is farther than any finite move: no rival.
            let other = fmath::hypot(p.x - r.x, p.y - r.y);
            if moved >= 0.75 * other {
                return Ok(Identity::Ambiguous { index, rival: j });
            }
        }
    }
    Ok(Identity::Same)
}
