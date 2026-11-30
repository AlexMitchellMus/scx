// Written for solidcorex. Apache-2.0.
//! [`Scalar`]: the ring the residuals are written over, `f64`, [`Ivl`] and
//! [`Grad`](crate::Grad).

use scx_num::interval::Ivl;
use scx_num::trig::{Elem, Ranged};

/// A residual's scalar: [`Elem`] (the ring and its elementary functions) plus what the
/// residuals' exact decisions and lengths need.
pub trait Scalar: Elem {
    /// Whether the ring carries derivatives (decisions about where a derivative exists apply
    /// only then).
    const DERIVATIVES: bool;

    /// The range of values the scalar stands for: `(v, v)` for a value (`f64`, a
    /// [`Grad`](crate::Grad)'s value), `(lo, hi)` for an interval. A scalar whose ends are
    /// equal is a point, and the residuals decide degeneracy exactly on points.
    fn bounds(self) -> (f64, f64);

    /// The length `sqrt(x^2 + y^2 + z^2)`, without overflow or underflow in its squares.
    #[must_use]
    fn hypot3(x: Self, y: Self, z: Self) -> Self;

    /// Whether the scalar is a finite value with finite derivatives. An interval is always
    /// representable: a non-finite end is an honest enclosure.
    fn representable(self) -> bool;
}

/// `2^600`, the scale of [`hypot3_f64`] outside the safe range.
const BIG: f64 = f64::from_bits((1023 + 600) << 52);
/// `2^-600`.
const SMALL: f64 = f64::from_bits((1023 - 600) << 52);
/// `2^-500` and `2^500`: below and above these a component's square could underflow or
/// overflow.
const SAFE_LO: f64 = f64::from_bits((1023 - 500) << 52);
const SAFE_HI: f64 = f64::from_bits((1023 + 500) << 52);

/// `sqrt((x^2 + y^2) + z^2)`, bit for bit, when the largest magnitude is in
/// `[2^-500, 2^500]` (or zero); outside, the components are scaled by an exact power of two
/// first and the root scaled back, so no square underflows or overflows.
pub(crate) fn hypot3_f64(x: f64, y: f64, z: f64) -> f64 {
    let m = x.abs().max(y.abs()).max(z.abs());
    let naive = |x: f64, y: f64, z: f64| <f64 as Elem>::sqrt(x * x + y * y + z * z);
    if !m.is_finite() || m == 0.0 || (SAFE_LO..=SAFE_HI).contains(&m) {
        return naive(x, y, z);
    }
    let (s, back) = if m > SAFE_HI {
        (SMALL, BIG)
    } else {
        (BIG, SMALL)
    };
    naive(x * s, y * s, z * s) * back
}

impl Scalar for f64 {
    const DERIVATIVES: bool = false;

    fn bounds(self) -> (f64, f64) {
        (self, self)
    }

    fn hypot3(x: Self, y: Self, z: Self) -> Self {
        hypot3_f64(x, y, z)
    }

    fn representable(self) -> bool {
        self.is_finite()
    }
}

impl Scalar for Ivl {
    const DERIVATIVES: bool = false;

    fn bounds(self) -> (f64, f64) {
        (self.lo, self.hi)
    }

    /// `sqrt(x^2 + y^2 + z^2)` in interval arithmetic (each square tight), which encloses
    /// the exact length and the `f64` one's rounded value at points of the box.
    fn hypot3(x: Self, y: Self, z: Self) -> Self {
        (x.sqr() + y.sqr() + z.sqr()).sqrt()
    }

    fn representable(self) -> bool {
        !(self.lo.is_nan() || self.hi.is_nan())
    }
}
