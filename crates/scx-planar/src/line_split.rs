// Written for solidcorex. Apache-2.0.
//! [`opposed_segment_splits`]: where a straight segment running the other way along a
//! straight support cuts it (row `PF1387`). For example, a sheet-metal flat pattern cuts a
//! panel's edge where a bend's edge runs back along it.
//!
//! The two segments meet when the mate's ends both lie within `tol` of the support, each
//! measured to its foot on the support clamped to the support's ends. The mate must also run
//! against the support (their directions' dot product is negative). A mate end whose foot is
//! inside the support, more than `tol` from both its ends and from every existing cut, is a
//! cut there. The second end is also kept `tol` from the first end's cut. The answer is
//! `None` when there is nothing to cut.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `line_split::opposed_segment_splits(support, mate, existing, tol) -> Option<OpposedSegmentSplits>` | [`opposed_segment_splits`]` -> Result<Option<`[`OpposedSplits`]`>, `[`LineSplitError`]`>` |
//! | `None` for a `tol` that is not finite and above zero, or for a coordinate that is no number | [`LineSplitError`] names the cause |
//! | `None` for a support no longer than `tol`, a mate running the same way, ends off the support, or no interior cut | `Ok(None)`: nothing to cut |
//!
//! The arithmetic follows the pin's formulas, operation for operation.

use core::fmt;

use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::vector2d::Point2;

/// The mate's ends projected onto the support, and where they cut it
/// ([`opposed_segment_splits`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct OpposedSplits {
    /// Each mate end's foot on the support, clamped to the support's ends, in the mate's
    /// order.
    pub feet: [Point2; 2],
    /// Each mate end's cut, as a fraction `0..1` of the way along the support, where it cuts
    /// the support's interior.
    pub cuts: [Option<f64>; 2],
}

/// Why [`opposed_segment_splits`] has no answer.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum LineSplitError {
    /// `tol` is not a finite number above zero.
    Tolerance(f64),
    /// A point's coordinate or an existing cut is not finite.
    NotFinite,
}

impl LineSplitError {
    /// [`ErrorKind::Refused`]: the caller's input.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Tolerance(_) => "line_split_tolerance",
            Self::NotFinite => "line_split_not_finite",
        }
    }
}

impl fmt::Display for LineSplitError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Tolerance(t) => write!(f, "the tolerance {t} is not a finite number above 0"),
            Self::NotFinite => f.write_str("a point or an existing cut is not finite"),
        }
    }
}

impl core::error::Error for LineSplitError {}

/// Where the ends of `mate`, running against `support`, cut `support` (see the module docs).
/// `existing` holds the support's cuts made so far, as fractions along it.
///
/// # Errors
///
/// [`LineSplitError::Tolerance`] for a `tol` that is not finite and above zero, and
/// [`LineSplitError::NotFinite`] for a coordinate or an existing cut that is not finite.
pub fn opposed_segment_splits(
    support: [Point2; 2],
    mate: [Point2; 2],
    existing: &[f64],
    tol: f64,
) -> Result<Option<OpposedSplits>, LineSplitError> {
    if !(tol > 0.0 && tol.is_finite()) {
        return Err(LineSplitError::Tolerance(tol));
    }
    let finite = |p: &Point2| p.x.is_finite() && p.y.is_finite();
    if !(support.iter().all(finite)
        && mate.iter().all(finite)
        && existing.iter().all(|t| t.is_finite()))
    {
        return Err(LineSplitError::NotFinite);
    }
    let [a, b] = support;
    let (dx, dy) = (b.x - a.x, b.y - a.y);
    let len = fmath::hypot(dx, dy);
    let len2 = dx * dx + dy * dy;
    let [p, q] = mate;
    let orientation = (q.x - p.x) * dx + (q.y - p.y) * dy;
    // A support no longer than `tol` has no interior; a mate running the same way (or
    // square to it) does not run back along it. `len2` overflows only for coordinates near
    // the largest float.
    if !(len > tol && len2.is_finite() && orientation < 0.0) {
        return Ok(None);
    }
    let parameters = mate.map(|m| ((m.x - a.x) * dx + (m.y - a.y) * dy) / len2);
    let feet = parameters.map(|t| {
        let t = t.clamp(0.0, 1.0);
        Point2::new(a.x + dx * t, a.y + dy * t)
    });
    let meets = mate
        .iter()
        .zip(&feet)
        .all(|(m, f)| fmath::hypot(m.x - f.x, m.y - f.y) < tol);
    let mut previous = None;
    let cuts = parameters.map(|t| {
        let clear = existing
            .iter()
            .chain(&previous)
            .all(|old| (*old - t).abs() * len >= tol);
        if t * len > tol && (1.0 - t) * len > tol && clear {
            previous = Some(t);
            Some(t)
        } else {
            None
        }
    });
    Ok((meets && cuts.iter().any(Option::is_some)).then_some(OpposedSplits { feet, cuts }))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn p(x: f64, y: f64) -> Point2 {
        Point2::new(x, y)
    }

    // The pin's `an_opposed_mate_splits_only_interior_ends_on_its_support`
    // (line_split.rs), carried over case for case.
    #[test]
    fn an_opposed_mate_splits_only_interior_ends_on_its_support() {
        let support = [p(0.0, 0.0), p(10.0, 0.0)];
        let tol = 1e-6;
        let mate = [p(10.0, 0.5e-6), p(4.0, 0.5e-6)];
        assert_eq!(
            opposed_segment_splits(support, mate, &[], tol),
            Ok(Some(OpposedSplits {
                feet: [p(10.0, 0.0), p(4.0, 0.0)],
                cuts: [None, Some(0.4)],
            }))
        );
        // the cut is there already
        assert_eq!(opposed_segment_splits(support, mate, &[0.4], tol), Ok(None));
        // running the same way
        assert_eq!(
            opposed_segment_splits(support, [mate[1], mate[0]], &[], tol),
            Ok(None)
        );
        // an end past the support
        assert_eq!(
            opposed_segment_splits(support, [p(11.0, 0.0), p(4.0, 0.0)], &[], tol),
            Ok(None)
        );
        // an end off the support's line
        assert_eq!(
            opposed_segment_splits(support, [p(10.0, 1.5e-6), p(4.0, 0.0)], &[], tol),
            Ok(None)
        );
    }

    #[test]
    fn both_ends_inside_cut_twice_and_close_ends_once() {
        let support = [p(0.0, 0.0), p(10.0, 0.0)];
        let both = opposed_segment_splits(support, [p(8.0, 0.0), p(2.0, 0.0)], &[], 1e-6);
        assert_eq!(
            both,
            Ok(Some(OpposedSplits {
                feet: [p(8.0, 0.0), p(2.0, 0.0)],
                cuts: [Some(0.8), Some(0.2)],
            }))
        );
        // two ends within tol of each other along the support: the first cuts, the second
        // falls on that cut (the mate is shorter than tol but still runs back)
        let close = opposed_segment_splits(support, [p(5.0, 0.0), p(4.95, 0.0)], &[], 0.1);
        assert_eq!(
            close.map(|s| s.map(|s| s.cuts)),
            Ok(Some([Some(0.5), None]))
        );
    }

    #[test]
    fn a_short_support_has_nothing_to_cut() {
        let support = [p(0.0, 0.0), p(1e-7, 0.0)];
        assert_eq!(
            opposed_segment_splits(support, [p(1e-7, 0.0), p(0.0, 0.0)], &[], 1e-6),
            Ok(None)
        );
    }

    #[test]
    fn bad_input_is_refused_by_name() {
        let support = [p(0.0, 0.0), p(10.0, 0.0)];
        let mate = [p(8.0, 0.0), p(2.0, 0.0)];
        for tol in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            let e = opposed_segment_splits(support, mate, &[], tol).unwrap_err();
            assert_eq!(e.name(), "line_split_tolerance");
        }
        assert_eq!(
            opposed_segment_splits(support, [p(f64::NAN, 0.0), p(2.0, 0.0)], &[], 1e-6),
            Err(LineSplitError::NotFinite)
        );
        assert_eq!(
            opposed_segment_splits(support, mate, &[f64::INFINITY], 1e-6),
            Err(LineSplitError::NotFinite)
        );
    }
}
