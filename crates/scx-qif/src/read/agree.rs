// Written for solidcorex. Apache-2.0.
//! Whether two statements of one thing agree.
//!
//! Three things bear on that and are kept apart. The *allowance* is how far the two may differ and
//! still be one: an accuracy on record, a body's resolution. How well their difference is known in
//! doubles is the width of an [`Ivl`]. And what the *digits* written leave open is each number's
//! own: it may be off by half a unit of its last digit, and no other number can make up for one
//! that is off by more. An [`Off`] is a difference, whole and with the most the digits explain
//! taken off number by number. Neither makes an allowance larger. A difference that is within
//! the allowance with all its rounding is [`Fit::Same`]; one whose rest is beyond it is
//! [`Fit::Not`]; and what lies between the document leaves open, which is [`Fit::Open`] and is
//! named. A difference that could be more than [`MAX_ACCURACY`] is [`Fit::Not`] whatever the
//! allowance. What adds up at one place is one [`Off`], with one allowance.
//!
//! Places are compared by their differences axis by axis, so that a part far from the origin
//! along one says nothing of the others.

use std::ops::{Add, Mul};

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

/// A difference of two statements, mm: how large it is, and what is left of it if every number is
/// as far off as its digits let it be, the way that suits best.
#[derive(Clone, Copy, Debug)]
pub(super) struct Off {
    whole: Ivl,
    left: Ivl,
}

impl Off {
    /// One that no digits explain.
    pub fn sure(x: Ivl) -> Self {
        Self::number(x, 0.0)
    }

    /// Of two numbers, one of which may be `digits` off.
    pub fn number(x: Ivl, digits: f64) -> Self {
        Self {
            whole: short(x, 0.0),
            left: short(x, digits),
        }
    }

    /// Of two places, each number of one of which may be `digits` off.
    pub fn place(d: I3, digits: f64) -> Self {
        Self {
            whole: size(d),
            left: size(d.map(|x| short(x, digits))),
        }
    }

    /// Of a place and a line along the unit vector `way`, whose nearest point is `d` from it and
    /// whose places may each be `digits` off, number by number. The nearest is another then.
    pub fn aside(d: I3, way: V3, digits: f64) -> Self {
        Self {
            whole: size(d),
            left: left_along(d, way, digits),
        }
    }

    /// Of a direction, as the way a point at the distance 1 goes: `a`, whose three numbers may
    /// each be `digits` off, and `b`, either way round.
    pub fn turn(a: V3, b: V3, digits: f64) -> Self {
        let (x, y) = (unit_known(a), unit_known(b));
        let less = size(moved(x, y, Ivl::from(-1.0)));
        Self {
            whole: less.pointwise_min(size(moved(x, y, Ivl::from(1.0)))),
            left: left_along(x, b, digits),
        }
    }

    /// The most it can be.
    pub fn most(self) -> f64 {
        self.whole.mag()
    }

    /// The least that is left of it.
    pub fn least(self) -> f64 {
        self.left.mig()
    }
}

impl Add for Off {
    type Output = Self;

    fn add(self, o: Self) -> Self {
        Self {
            whole: self.whole + o.whole,
            left: self.left + o.left,
        }
    }
}

impl Mul<f64> for Off {
    type Output = Self;

    fn mul(self, by: f64) -> Self {
        let by = known(by);
        Self {
            whole: self.whole * by,
            left: self.left * by,
        }
    }
}

/// How large `x` is, less `digits`.
fn short(x: Ivl, digits: f64) -> Ivl {
    let less = |x: f64, round: fn(f64) -> f64| {
        if digits == 0.0 {
            x
        } else {
            round(x - digits).max(0.0)
        }
    };
    Ivl::new(less(x.mig(), round_down), less(x.mag(), round_up))
}

/// The least that is left of `d` less any multiple of the unit vector `way`, where each number may
/// be `digits` off. What is left is a convex function of the multiple, so thirds find its least.
fn left_along(d: I3, way: V3, digits: f64) -> Ivl {
    let mid = d.map(Ivl::mid);
    let at = |s: f64| -> f64 {
        let each = mid.iter().zip(way);
        let left = each.map(|(x, w)| ((x - s * w).abs() - digits).max(0.0));
        left.map(|x| x * x).sum()
    };
    let mut hi = mid.iter().fold(2.0 * digits, |m, x: &f64| m + x.abs());
    let mut lo = -hi;
    for _ in 0..96 {
        let third = (hi - lo) / 3.0;
        if at(lo + third) <= at(hi - third) {
            hi -= third;
        } else {
            lo += third;
        }
    }
    let there = moved(d, way.map(Ivl::from), Ivl::from(-0.5 * (lo + hi)));
    size(there.map(|x| short(x, digits)))
}

/// How the difference `off` stands to the allowance `allowed`, mm. Nothing is the same or open
/// beyond [`MAX_ACCURACY`].
pub(super) fn judge(off: Off, allowed: f64) -> Fit {
    let most = off.most();
    if most <= MAX_ACCURACY && most <= allowed {
        Fit::Same
    } else if most <= MAX_ACCURACY && off.least() <= allowed {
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
        let off = |x: f64, by: f64| Off::sure(within(Ivl::from(x), by));
        assert_eq!(judge(off(0.9e-5, 1e-7), 1e-5), Fit::Same);
        assert_eq!(judge(off(1.0e-5, 1e-7), 1e-5), Fit::Open);
        assert_eq!(judge(off(0.0, 2e-5), 1e-5), Fit::Open);
        assert_eq!(judge(off(1.2e-5, 1e-6), 1e-5), Fit::Not);
        let digits = |by| Off::number(within(Ivl::from(-1.2e-5), 1e-6), by);
        assert_eq!(judge(digits(2e-6), 1e-5), Fit::Open);
        // Not even where nothing is known, or much is allowed.
        assert_eq!(judge(off(0.0, 1.0), 1e-5), Fit::Not);
        assert_eq!(judge(Off::sure(Ivl::whole()), 1e-5), Fit::Not);
        assert_eq!(judge(off(0.06, 1e-7), 0.1), Fit::Not);
    }

    #[test]
    fn digits_explain_each_number_by_itself() {
        let at = |v: V3| v.map(Ivl::from);
        // 0.01 is not 0 written to two decimals, whatever the others could be off by.
        assert_eq!(
            judge(Off::place(at([0.0, 0.01, 0.0]), 0.005), 2e-5),
            Fit::Not
        );
        let all = at([0.005, -0.005, 0.005]);
        assert_eq!(judge(Off::place(all, 0.005), 2e-5), Fit::Open);
        // Off by half a unit each, seen square to a line that leans, one is by more.
        let way = [1.0, 1.0, 1.0].map(|x| x / 3.0_f64.sqrt());
        let along = Ivl::from(-0.005 / 3.0);
        let d = moved(at([0.005, 0.005, -0.005]), at([1.0; 3]), along);
        assert!(d[2].mig() > 0.006);
        assert_eq!(judge(Off::aside(d, way, 0.005), 2e-5), Fit::Open);
        assert_eq!(judge(Off::aside(d, way, 0.004), 2e-5), Fit::Not);
    }

    #[test]
    fn a_turn_moves_a_rim_by_its_chord() {
        for (degrees, chord) in [(0.0, 0.0), (55.0_f64, 0.055_410), (125.0, 0.055_410)] {
            let (s, c) = scx_num::fmath::sin_cos(degrees.to_radians());
            let off = Off::turn([s, 0.0, c], [0.0, 0.0, 1.0], 0.0) * 0.06;
            assert!((off.most() - chord).abs() < 1e-6, "{degrees}");
        }
    }

    #[test]
    fn a_place_far_along_one_axis_is_as_well_known_along_the_others() {
        let [x, y, z] = between([1.0, 2.5e-5, 536_870_912.0], [1.0, 0.0, 536_870_912.0]);
        assert!(x.mag() < 1e-14 && (y.mag() - 2.5e-5).abs() < 1e-18);
        assert!(z.mag() > 1e-7 && z.mag() < 1e-5);
    }
}
