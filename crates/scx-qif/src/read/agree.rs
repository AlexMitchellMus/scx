// Written for solidcorex. Apache-2.0.
//! Whether two statements of one thing agree.
//!
//! Two numbers bear on that and are kept apart. The *allowance* is how far the two may differ and
//! still be one: an accuracy on record, a body's resolution. The *uncertainty* is how well their
//! difference is known: the doubles' rounding, which is the width of an [`Ivl`], and the digits
//! that are written. Uncertainty never makes an allowance larger. A difference that is within the
//! allowance with all its rounding is [`Fit::Same`]; one beyond it by more than all it is
//! uncertain by is [`Fit::Not`]; and what lies between the document leaves open, which is
//! [`Fit::Open`] and is named.
//!
//! Places are compared by their differences axis by axis, so that a part far from the origin
//! along one says nothing of the others.

use scx_num::interval::{Ivl, round_down, round_up};

use super::document::V3;
use super::model::MAX_ACCURACY;

/// How two statements of one thing agree, from the best.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(super) enum Fit {
    /// They are the same, for certain.
    Same,
    /// They may be: what is written, or the doubles, do not tell.
    Open,
    /// They are not, or could be apart by more than the largest accuracy anything is read with.
    Not,
}

/// Three numbers and how well each is known.
pub(super) type I3 = [Ivl; 3];

/// How the difference `off` (mm) stands to the allowance `allowed`, where the digits written
/// leave another `digits` open. Nothing is open beyond [`MAX_ACCURACY`].
pub(super) fn judge(off: Ivl, allowed: f64, digits: f64) -> Fit {
    if off.mag() <= allowed {
        Fit::Same
    } else if off.mag() <= MAX_ACCURACY && off.mig() <= allowed + digits {
        Fit::Open
    } else {
        // Also what is no number.
        Fit::Not
    }
}

/// `x`, which was read, converted and used in at most a few operations, each rounded.
pub(super) fn known(x: f64) -> Ivl {
    within(Ivl::from(x), 8.0 * f64::EPSILON * x.abs())
}

/// `x`, known to `by` less.
pub(super) fn within(x: Ivl, by: f64) -> Ivl {
    Ivl::new(round_down(x.lo - by), round_up(x.hi + by))
}

/// `a - b` of two places.
pub(super) fn between(a: V3, b: V3) -> I3 {
    let less = |a: f64, b: f64| {
        let d = Ivl::difference(a, b);
        if a == 0.0 && b == 0.0 {
            return d;
        }
        within(d, 8.0 * f64::EPSILON * (a.abs() + b.abs()))
    };
    let ([a, b, c], [x, y, z]) = (a, b);
    [less(a, x), less(b, y), less(c, z)]
}

/// A direction, whose length was made 1.
pub(super) fn unit_known(v: V3) -> I3 {
    v.map(|x| within(Ivl::from(x), 8.0 * f64::EPSILON))
}

pub(super) fn dot([a, b, c]: I3, [x, y, z]: I3) -> Ivl {
    a * x + b * y + c * z
}

pub(super) fn cross([a, b, c]: I3, [x, y, z]: I3) -> I3 {
    [b * z - c * y, c * x - a * z, a * y - b * x]
}

pub(super) fn size([x, y, z]: I3) -> Ivl {
    (x.square() + y.square() + z.square()).sqrt()
}

/// `p + h d`.
pub(super) fn moved([a, b, c]: I3, [x, y, z]: I3, h: Ivl) -> I3 {
    [a + h * x, b + h * y, c + h * z]
}

/// Whether two directions run along one line for certain, either way, as nearly as the writer
/// takes two for one. By their cross product: the cosine of a small angle does not tell it.
pub(super) fn along(a: I3, b: I3) -> bool {
    size(cross(a, b)).mag() <= 1e-6
}

/// Whether two directions are square to each other for certain, but for rounding.
pub(super) fn square(a: V3, b: V3) -> bool {
    dot(unit_known(a), unit_known(b)).mag() <= 1e-9
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn what_is_uncertain_widens_no_allowance() {
        let off = |x: f64, by: f64| within(Ivl::from(x), by);
        assert_eq!(judge(off(0.9e-5, 1e-7), 1e-5, 0.0), Fit::Same);
        assert_eq!(judge(off(1.0e-5, 1e-7), 1e-5, 0.0), Fit::Open);
        assert_eq!(judge(off(0.0, 2e-5), 1e-5, 0.0), Fit::Open);
        assert_eq!(judge(off(1.2e-5, 1e-6), 1e-5, 0.0), Fit::Not);
        assert_eq!(judge(off(-1.2e-5, 1e-6), 1e-5, 2e-6), Fit::Open);
        // Not even where nothing is known.
        assert_eq!(judge(off(0.0, 1.0), 1e-5, 1.0), Fit::Not);
        assert_eq!(judge(Ivl::whole(), 1e-5, 1.0), Fit::Not);
    }

    #[test]
    fn a_place_far_along_one_axis_is_as_well_known_along_the_others() {
        let [x, y, z] = between([1.0, 2.5e-5, 536_870_912.0], [1.0, 0.0, 536_870_912.0]);
        assert!(x.mag() < 1e-14 && (y.mag() - 2.5e-5).abs() < 1e-18);
        assert!(z.mag() > 1e-7 && z.mag() < 1e-5);
    }
}
