// Written for solidcorex. Apache-2.0.
//! [`Ser`]: a truncated Taylor series in two variables over `f64`, a [`Trig`] scalar, so an
//! evaluator written over a scalar (an analytic kind's `eval`, a NURBS net's `point_over`, a
//! volume map's `map`) gives the partials of what it computes at a point: forward
//! differentiation to any order up to [`MAX`], the chain rule in every operation.
//!
//! The coefficient `(i, j)` is `F^(i,j) / (i! j!)`, for `i + j <= order`. Arithmetic is the
//! Cauchy product truncated at the lower order of its operands; a function of one value is
//! its Taylor series about the constant term composed with the rest (Horner), its
//! coefficients from the function's own recurrence: `sin`/`cos` and `sinh`/`cosh` cycle,
//! `sqrt` and the reciprocal are binomial series, and `atan2(y, x)` is
//! `atan2(y0, x0) + atan(Y / X)` with `(X, Y)` the point turned by `-atan2(y0, x0)` (so `Y`
//! has no constant term and the arctangent's odd series applies).
//!
//! It is a point ring, as `f64` is ([`Ranged`]): its range is its value, `clip` keeps it,
//! and two values join only where they agree, so a piecewise evaluator reads the one piece
//! its parameter picks.

use core::ops::{Add, Div, Mul, Neg, Sub};

use scx_num::fmath;
use scx_num::ring::Ring;
use scx_num::trig::{Ranged, Trig};

/// The highest total order a [`Ser`] holds.
pub(crate) const MAX: usize = 6;

const W: usize = MAX + 1;

/// A truncated Taylor series in two variables (module docs).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Ser {
    /// `c[i][j] = F^(i,j) / (i! j!)`, zero past `i + j > order`.
    c: [[f64; W]; W],
    /// The highest total order held, `0..=MAX`.
    order: usize,
}

impl Ser {
    /// The constant `x` to order [`MAX`] (a constant is exact to every order).
    fn constant(x: f64) -> Self {
        let mut c = [[0.0; W]; W];
        put(&mut c, 0, 0, x);
        Self { c, order: MAX }
    }

    /// The coefficient `(i, j)`; zero outside the triangle's storage.
    fn at(&self, i: usize, j: usize) -> f64 {
        self.c.get(i).and_then(|r| r.get(j)).copied().unwrap_or(0.0)
    }

    /// The variable `axis` (0 for `u`, 1 for `v`) at `x`, to `order` (at most [`MAX`]), its
    /// first partial `slope`: a parameter run the other way has slope `-1`.
    pub(crate) fn variable(x: f64, slope: f64, axis: usize, order: usize) -> Self {
        let mut c = [[0.0; W]; W];
        put(&mut c, 0, 0, x);
        let order = order.min(MAX);
        if order >= 1 {
            if axis == 0 {
                put(&mut c, 1, 0, slope);
            } else {
                put(&mut c, 0, 1, slope);
            }
        }
        Self { c, order }
    }

    /// The partial `F^(i,j)`; NaN past the order held.
    pub(crate) fn partial(&self, i: usize, j: usize) -> f64 {
        if i + j > self.order {
            return f64::NAN;
        }
        self.at(i, j) * factorial(i) * factorial(j)
    }

    /// The value.
    pub(crate) fn value(&self) -> f64 {
        self.at(0, 0)
    }

    /// Every coefficient NaN: the series of a value that cannot be taken.
    fn nan(order: usize) -> Self {
        Self {
            c: [[f64::NAN; W]; W],
            order,
        }
    }

    fn scaled(mut self, k: f64) -> Self {
        for row in &mut self.c {
            for x in row {
                *x *= k;
            }
        }
        self
    }

    /// `Σ_k f[k] (self - self(0))^k`, `f[k]` the `k`-th Taylor coefficient of the function at
    /// the value; `f` holds at least `order + 1` entries.
    fn compose(self, f: &[f64; W]) -> Self {
        let n = self.order;
        let mut h = self;
        put(&mut h.c, 0, 0, 0.0);
        let mut out = Self::constant(f.get(n).copied().unwrap_or(0.0));
        out.order = n;
        for &fk in f.iter().take(n).rev() {
            out = out * h;
            let c0 = out.at(0, 0) + fk;
            put(&mut out.c, 0, 0, c0);
        }
        out
    }

    /// `1 / self`.
    fn recip(self) -> Self {
        let a = self.value();
        let mut f = [0.0; W];
        let mut g = 1.0 / a;
        for fk in &mut f {
            *fk = g;
            g = -g / a;
        }
        self.compose(&f)
    }

    /// `atan(self)` for a series with no constant term.
    fn atan_small(self) -> Self {
        let mut f = [0.0; W];
        for (k, fk) in f.iter_mut().enumerate() {
            if k % 2 == 1 {
                let sign = if k % 4 == 1 { 1.0 } else { -1.0 };
                *fk = sign / k as f64;
            }
        }
        self.compose(&f)
    }
}

/// Sets the coefficient `(i, j)` (inside the storage).
fn put(c: &mut [[f64; W]; W], i: usize, j: usize, x: f64) {
    if let Some(slot) = c.get_mut(i).and_then(|r| r.get_mut(j)) {
        *slot = x;
    }
}

/// `k!` for `k <= MAX`, exact.
fn factorial(k: usize) -> f64 {
    (1..=k).fold(1.0, |acc, i| acc * i as f64)
}

impl Add for Ser {
    type Output = Self;
    fn add(mut self, o: Self) -> Self {
        for (row, orow) in self.c.iter_mut().zip(&o.c) {
            for (x, y) in row.iter_mut().zip(orow) {
                *x += y;
            }
        }
        self.order = self.order.min(o.order);
        self
    }
}

impl Sub for Ser {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        self + (-o)
    }
}

impl Neg for Ser {
    type Output = Self;
    fn neg(self) -> Self {
        self.scaled(-1.0)
    }
}

impl Mul for Ser {
    type Output = Self;
    fn mul(self, o: Self) -> Self {
        let n = self.order.min(o.order);
        let mut c = [[0.0; W]; W];
        for (i, row) in c.iter_mut().enumerate().take(n + 1) {
            for (j, out) in row.iter_mut().enumerate().take(n + 1 - i) {
                let mut s = 0.0;
                for a in 0..=i {
                    for b in 0..=j {
                        s += self.at(a, b) * o.at(i - a, j - b);
                    }
                }
                *out = s;
            }
        }
        Self { c, order: n }
    }
}

impl Div for Ser {
    type Output = Self;
    fn div(self, o: Self) -> Self {
        // A constant divisor divides each coefficient, as `f64` does.
        let n = o.order;
        let constant = o.c.iter().flatten().skip(1).all(|&x| x == 0.0);
        if constant {
            let d = o.value();
            let mut out = self;
            for row in &mut out.c {
                for x in row {
                    *x /= d;
                }
            }
            out.order = self.order.min(n);
            return out;
        }
        self * o.recip()
    }
}

impl Ring for Ser {
    fn lift(d: f64) -> Self {
        Self::constant(d)
    }
}

/// A point ring, as `f64` (module docs).
impl Ranged for Ser {
    fn ends(self) -> (f64, f64) {
        (self.value(), self.value())
    }

    fn clip(self, _lo: f64, _hi: f64) -> Self {
        self
    }

    fn join(self, other: Self) -> Self {
        let same = self
            .c
            .iter()
            .flatten()
            .zip(other.c.iter().flatten())
            .all(|(a, b)| a.to_bits() == b.to_bits());
        if same && self.order == other.order {
            self
        } else {
            Self::nan(self.order.min(other.order))
        }
    }

    fn undefined() -> Self {
        Self::nan(MAX)
    }

    fn gap(right: Self, left: Self, _high: f64, _low: f64) -> Self {
        right + left
    }

    fn sqr(self) -> Self {
        self * self
    }
}

impl Trig for Ser {
    fn sin_cos(self) -> (Self, Self) {
        let (s, c) = fmath::sin_cos(self.value());
        let (mut fs, mut fc) = ([0.0; W], [0.0; W]);
        for (k, (fs, fc)) in fs.iter_mut().zip(&mut fc).enumerate() {
            let k_fact = factorial(k);
            let (ds, dc) = match k % 4 {
                0 => (s, c),
                1 => (c, -s),
                2 => (-s, -c),
                _ => (-c, s),
            };
            *fs = ds / k_fact;
            *fc = dc / k_fact;
        }
        (self.compose(&fs), self.compose(&fc))
    }

    fn sinh_cosh(self) -> (Self, Self) {
        let (s, c) = fmath::sinh_cosh(self.value());
        let (mut fs, mut fc) = ([0.0; W], [0.0; W]);
        for (k, (fs, fc)) in fs.iter_mut().zip(&mut fc).enumerate() {
            let k_fact = factorial(k);
            let (ds, dc) = if k % 2 == 0 { (s, c) } else { (c, s) };
            *fs = ds / k_fact;
            *fc = dc / k_fact;
        }
        (self.compose(&fs), self.compose(&fc))
    }

    fn sqrt(self) -> Self {
        let a = self.value();
        let mut f = [0.0; W];
        let mut g = a.sqrt();
        for (k, fk) in f.iter_mut().enumerate() {
            *fk = g;
            // binom(1/2, k + 1) / binom(1/2, k) = (1/2 - k) / (k + 1).
            g *= (0.5 - k as f64) / ((k + 1) as f64 * a);
        }
        self.compose(&f)
    }

    fn atan2(y: Self, x: Self) -> Self {
        let (y0, x0) = (y.value(), x.value());
        let theta = fmath::atan2(y0, x0);
        let big_x = x * Self::constant(x0) + y * Self::constant(y0);
        let mut big_y = y * Self::constant(x0) - x * Self::constant(y0);
        put(&mut big_y.c, 0, 0, 0.0);
        let mut out = (big_y / big_x).atan_small();
        put(&mut out.c, 0, 0, theta);
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: f64, b: f64, tol: f64) -> bool {
        (a - b).abs() <= tol * (1.0 + b.abs())
    }

    /// The partials of `f(u, v)` by central differences of `g`, a closed form of each
    /// partial, at a few points: each operation's series against its derivative.
    #[test]
    fn series_partials_match_closed_forms() {
        let (u0, v0) = (0.7, -0.4);
        let u = Ser::variable(u0, 1.0, 0, 4);
        let v = Ser::variable(v0, 1.0, 1, 4);
        // sin(u v): d/du = v cos(uv), d2/du dv = cos(uv) - uv sin(uv).
        let (s, _) = (u * v).sin_cos();
        let (sn, cs) = fmath::sin_cos(u0 * v0);
        assert!(close(s.partial(0, 0), sn, 1e-15));
        assert!(close(s.partial(1, 0), v0 * cs, 1e-14));
        assert!(close(s.partial(1, 1), cs - u0 * v0 * sn, 1e-14));
        assert!(close(s.partial(0, 2), -u0 * u0 * sn, 1e-14));
        // sqrt(u^2 + v^2 + 1): d2/du2 = (v^2 + 1) / r^3.
        let r = (u * u + v * v + Ser::lift(1.0)).sqrt();
        let r0 = (u0 * u0 + v0 * v0 + 1.0).sqrt();
        assert!(close(
            r.partial(2, 0),
            (v0 * v0 + 1.0) / (r0 * r0 * r0),
            1e-14
        ));
        // atan2(v, u): d/du = -v / (u^2 + v^2), d/dv = u / (u^2 + v^2).
        let t = Ser::atan2(v, u);
        let q = u0 * u0 + v0 * v0;
        assert!(close(t.partial(0, 0), fmath::atan2(v0, u0), 1e-15));
        assert!(close(t.partial(1, 0), -v0 / q, 1e-14));
        assert!(close(t.partial(0, 1), u0 / q, 1e-14));
        // d2/du dv atan2(v, u) = (v^2 - u^2) / q^2.
        assert!(close(t.partial(1, 1), (v0 * v0 - u0 * u0) / (q * q), 1e-13));
        // 1 / u: fourth derivative 24 / u^5.
        let w = Ser::lift(1.0) / u;
        assert!(close(
            w.partial(4, 0),
            24.0 / (u0 * u0 * u0 * u0 * u0),
            1e-12
        ));
        // cosh(v): d3/dv3 = sinh(v).
        let (_, ch) = v.sinh_cosh();
        assert!(close(ch.partial(0, 3), fmath::sinh_cosh(v0).0, 1e-14));
        // Past the order: NaN.
        assert!(s.partial(3, 2).is_nan());
    }
}
