// Written for solidcorex. Apache-2.0.
//! First-order models in two variables over a uv box (row `PF1954`): a function `f` of the
//! box is enclosed as `c + a U + b V + r`, `U` and `V` the parameters' offsets from the box's
//! middle (each `half` each way), `c`, `a`, `b` and `r` intervals. For every point of the
//! box there are numbers in `a` and `b` (the derivative's mean values along the way from
//! the middle) and in `r` that make it `f` there.
//!
//! The sheet's frame (its unit normal and the normal's turns) is a long chain of products
//! of the surface's partials. Over a box taken interval by interval, each product loses the
//! dependence of its factors; on a twisted strip, nearly developable, the cross products
//! `S_uu x S_v + S_u x S_uv` cancel to a tenth of their terms, and the turns came back ten
//! times too wide. Here the first-order terms are carried through each product as numbers
//! at the middle times the derivatives' enclosures, so they cancel as the point values do,
//! and only the second-order terms are bounded as intervals.
//!
//! Every operation encloses the operation on any functions its operands enclose:
//! - **Sum, difference.** Term by term.
//! - **Product.** `(c + L + r)(c' + L' + r') = c c' + c L' + c' L + c r' + c' r +
//!   (L + r)(L' + r')`, the last bounded over the box into the remainder.
//! - **Reciprocal.** About a number `x0` of `c`, the exact identity
//!   `1 / x = 1 / x0 - (x - x0) / x0^2 + (x - x0)^2 / (x x0^2)`, the last bounded over the box
//!   by `x`'s range, which must exclude 0.
//! - **Square root.** About `x0 > 0`, `sqrt(x) = sqrt(x0) + (x - x0) / (2 sqrt(x0)) -
//!   (x - x0)^2 / (2 sqrt(x0) (sqrt(x) + sqrt(x0))^2)`, `x`'s range positive.
//!
//! Every coefficient is an [`Ivl`], rounded outward.

use core::ops::{Add, Mul, Sub};

use scx_num::interval::Ivl;

/// `c + a U + b V + r` over a box (module docs); `half` is the box's `[U, V]`.
#[derive(Clone, Copy, Debug)]
pub(super) struct Lin {
    c: Ivl,
    a: Ivl,
    b: Ivl,
    r: Ivl,
    half: [Ivl; 2],
}

const ZERO: Ivl = Ivl::new(0.0, 0.0);

/// `[0, x^2]` for an `x` of magnitude `m`: a square's bound.
fn square(m: f64) -> Ivl {
    Ivl::new(0.0, (Ivl::from(m) * Ivl::from(m)).hi)
}

impl Lin {
    /// The function with the value `c` at the middle and the derivatives `a` along `u` and
    /// `b` along `v` over the box.
    pub(super) fn new(c: Ivl, a: Ivl, b: Ivl, half: [Ivl; 2]) -> Self {
        Self {
            c,
            a,
            b,
            r: ZERO,
            half,
        }
    }

    /// The values of the model's terms past its middle value.
    fn spread(&self) -> Ivl {
        let [u, v] = self.half;
        self.a * u + self.b * v + self.r
    }

    /// Every value it takes over the box.
    pub(super) fn range(&self) -> Ivl {
        self.c + self.spread()
    }

    /// `x0 + (c - x0) + ...`: the middle value split at a number in it.
    fn about(&self) -> (f64, Self) {
        let x0 = self.c.mid();
        (
            x0,
            Self {
                c: self.c - Ivl::from(x0),
                ..*self
            },
        )
    }

    fn scaled(self, k: Ivl) -> Self {
        Self {
            c: self.c * k,
            a: self.a * k,
            b: self.b * k,
            r: self.r * k,
            half: self.half,
        }
    }

    /// `1 / self`; `None` where its range holds 0.
    pub(super) fn recip(self) -> Option<Self> {
        let x = self.range();
        if !(x.lo > 0.0 || x.hi < 0.0) {
            return None;
        }
        let (x0, d) = self.about();
        let q0 = Ivl::from(1.0) / Ivl::from(x0);
        let q2 = q0 * q0;
        let tail = square(d.range().mag()) / (x * Ivl::from(x0) * Ivl::from(x0));
        let mut out = d.scaled(ZERO - q2);
        out.c = out.c + q0;
        out.r = out.r + tail;
        Some(out)
    }

    /// `sqrt(self)`; `None` where its range is not positive.
    pub(super) fn sqrt(self) -> Option<Self> {
        let x = self.range();
        if x.lo.is_nan() || x.lo <= 0.0 {
            return None;
        }
        let (x0, d) = self.about();
        if x0.is_nan() || x0 <= 0.0 {
            return None;
        }
        let s0 = Ivl::from(x0).sqrt();
        let two_s0 = Ivl::from(2.0) * s0;
        let room = x.sqrt() + s0;
        let tail = square(d.range().mag()) / (two_s0 * room * room);
        let mut out = d.scaled(Ivl::from(1.0) / two_s0);
        out.c = out.c + s0;
        out.r = out.r - tail;
        Some(out)
    }
}

impl Add for Lin {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        Self {
            c: self.c + o.c,
            a: self.a + o.a,
            b: self.b + o.b,
            r: self.r + o.r,
            half: self.half,
        }
    }
}

impl Sub for Lin {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        Self {
            c: self.c - o.c,
            a: self.a - o.a,
            b: self.b - o.b,
            r: self.r - o.r,
            half: self.half,
        }
    }
}

impl Mul for Lin {
    type Output = Self;
    fn mul(self, o: Self) -> Self {
        Self {
            c: self.c * o.c,
            a: self.c * o.a + o.c * self.a,
            b: self.c * o.b + o.c * self.b,
            r: self.c * o.r + o.c * self.r + self.spread() * o.spread(),
            half: self.half,
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    fn holds(x: Ivl, y: f64) -> bool {
        x.lo <= y && y <= x.hi
    }

    /// `f(u, v) = 2 + u v - v` and `1 / f`, `sqrt(f)` over `[-0.2, 0.2] x [-0.3, 0.3]`
    /// about the origin: each model holds the function at every sampled point.
    #[test]
    fn a_model_holds_its_function_over_the_box() {
        let half = [Ivl::new(-0.2, 0.2), Ivl::new(-0.3, 0.3)];
        let u = Lin::new(ZERO, Ivl::from(1.0), ZERO, half);
        let v = Lin::new(ZERO, ZERO, Ivl::from(1.0), half);
        let two = Lin::new(Ivl::from(2.0), ZERO, ZERO, half);
        let f = two + u * v - v;
        let (g, h) = (f.recip().unwrap(), f.sqrt().unwrap());
        for i in 0..=8 {
            for k in 0..=8 {
                let x = -0.2 + 0.4 * f64::from(i) / 8.0;
                let y = -0.3 + 0.6 * f64::from(k) / 8.0;
                let at = 2.0 + x * y - y;
                assert!(holds(f.range(), at));
                assert!(holds(g.range(), 1.0 / at));
                assert!(holds(h.range(), at.sqrt()));
            }
        }
        // the first-order terms cancel: f - f is no wider than its second-order terms
        let z = (f - f).range();
        assert!(z.hi - z.lo <= 4.0 * (f.r.hi - f.r.lo) + 1e-12, "{z:?}");
    }
}
