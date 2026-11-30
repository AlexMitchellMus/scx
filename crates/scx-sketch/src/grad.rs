// Written for solidcorex. Apache-2.0.
//! [`Grad`]: a value and its gradient in `N` variables, the forward-mode dual of research
//! 79 §1.2 (R1). Its value is computed by exactly the `f64` operations a residual's `f64`
//! evaluation performs, so `Grad::v` equals the `f64` residual bit for bit; the gradient
//! follows the exact derivative rules, rounded once per operation.
//!
//! No rule has a small-value cut-off. Where the derivative does not exist (the square root
//! at zero, `atan2` at the origin, a 3-D length at the zero vector) every gradient component
//! is NaN, the `f64` convention for an undefined result; [`Scalar::representable`] is then
//! false and the residuals refuse it.

use core::ops::{Add, Div, Mul, Neg, Sub};

use scx_num::fmath;
use scx_num::ring::Ring;
use scx_num::trig::Elem;

use crate::error::SeedOutOfRange;
use crate::scalar::{Scalar, hypot3_f64};

/// A value `v` and its partial derivatives `d` in `N` variables.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Grad<const N: usize> {
    /// The value.
    pub v: f64,
    /// The partial derivatives, one per variable.
    pub d: [f64; N],
}

impl<const N: usize> Grad<N> {
    /// A constant: the value `v`, every derivative zero.
    #[must_use]
    pub const fn constant(v: f64) -> Self {
        Self { v, d: [0.0; N] }
    }

    /// Variable `I` at the value `v`: derivative 1 in variable `I`, 0 in the others. An index
    /// past the width does not compile.
    ///
    /// ```
    /// let g = scx_sketch::Grad::<2>::var::<1>(1.5);
    /// assert_eq!((g.v, g.d), (1.5, [0.0, 1.0]));
    /// ```
    ///
    /// ```compile_fail
    /// let g = scx_sketch::Grad::<2>::var::<2>(1.5);
    /// ```
    #[must_use]
    pub fn var<const I: usize>(v: f64) -> Self {
        const { assert!(I < N, "Grad::var: the variable index is past the width") };
        let mut g = Self::constant(v);
        if let Some(e) = g.d.get_mut(I) {
            *e = 1.0;
        }
        g
    }

    /// Variable `index` at the value `v`, for an index known only at run time.
    ///
    /// # Errors
    /// [`SeedOutOfRange`] when `index >= N`.
    pub fn seed(v: f64, index: usize) -> Result<Self, SeedOutOfRange> {
        let mut g = Self::constant(v);
        let e =
            g.d.get_mut(index)
                .ok_or(SeedOutOfRange { index, width: N })?;
        *e = 1.0;
        Ok(g)
    }

    /// The point whose coordinates are variables `first`, `first + 1` and `first + 2`.
    ///
    /// # Errors
    /// [`SeedOutOfRange`] when `first + 2 >= N`.
    pub fn seed_point(
        p: scx_num::vector3d::Point3,
        first: usize,
    ) -> Result<scx_num::vector3d::Point3<Self>, SeedOutOfRange> {
        Ok(scx_num::vector3d::Point3::new(
            Self::seed(p.x, first)?,
            Self::seed(p.y, first + 1)?,
            Self::seed(p.z, first + 2)?,
        ))
    }

    /// The value with the gradient `self.d * a + o.d * b`, componentwise.
    fn combine(v: f64, a: f64, x: &[f64; N], b: f64, y: &[f64; N]) -> Self {
        let mut d = *x;
        for (e, &f) in d.iter_mut().zip(y) {
            *e = *e * a + f * b;
        }
        Self { v, d }
    }

    /// The value with the gradient `x * a`.
    fn scaled(v: f64, a: f64, x: &[f64; N]) -> Self {
        let mut d = *x;
        for e in &mut d {
            *e *= a;
        }
        Self { v, d }
    }

    /// The value with every derivative NaN: the derivative does not exist.
    const fn undetermined(v: f64) -> Self {
        Self {
            v,
            d: [f64::NAN; N],
        }
    }
}

impl<const N: usize> Add for Grad<N> {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        let mut d = self.d;
        for (e, &f) in d.iter_mut().zip(&o.d) {
            *e += f;
        }
        Self { v: self.v + o.v, d }
    }
}

impl<const N: usize> Sub for Grad<N> {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        let mut d = self.d;
        for (e, &f) in d.iter_mut().zip(&o.d) {
            *e -= f;
        }
        Self { v: self.v - o.v, d }
    }
}

impl<const N: usize> Mul for Grad<N> {
    type Output = Self;
    /// The product rule: `(ab)' = a'b + ab'`.
    fn mul(self, o: Self) -> Self {
        Self::combine(self.v * o.v, o.v, &self.d, self.v, &o.d)
    }
}

impl<const N: usize> Div for Grad<N> {
    type Output = Self;
    /// The quotient rule with the quotient `q = a/b` reused: `(a/b)' = (a' - q b') / b`.
    /// Division by a zero value gives non-finite results, as in `f64`.
    fn div(self, o: Self) -> Self {
        let q = self.v / o.v;
        let mut d = self.d;
        for (e, &f) in d.iter_mut().zip(&o.d) {
            *e = (*e - q * f) / o.v;
        }
        Self { v: q, d }
    }
}

impl<const N: usize> Neg for Grad<N> {
    type Output = Self;
    fn neg(self) -> Self {
        Self::scaled(-self.v, -1.0, &self.d)
    }
}

impl<const N: usize> Ring for Grad<N> {
    fn lift(d: f64) -> Self {
        Self::constant(d)
    }
}

impl<const N: usize> Elem for Grad<N> {
    fn sin_cos(self) -> (Self, Self) {
        let (s, c) = fmath::sin_cos(self.v);
        (Self::scaled(s, c, &self.d), Self::scaled(c, -s, &self.d))
    }

    fn sinh_cosh(self) -> (Self, Self) {
        let (s, c) = fmath::sinh_cosh(self.v);
        (Self::scaled(s, c, &self.d), Self::scaled(c, s, &self.d))
    }

    /// `(sqrt a)' = a' / (2 sqrt a)`; at `a = 0` the derivative does not exist (NaN).
    fn sqrt(self) -> Self {
        let s = <f64 as Elem>::sqrt(self.v);
        if s > 0.0 {
            Self::scaled(s, 0.5 / s, &self.d)
        } else {
            Self::undetermined(s)
        }
    }

    /// `atan2(y, x)' = (x y' - y x') / (x^2 + y^2)`, taken as `(x/h)/h y' - (y/h)/h x'`
    /// with `h = hypot(x, y)`, so no square underflows or overflows; at the origin the
    /// derivative does not exist (NaN).
    fn atan2(y: Self, x: Self) -> Self {
        let v = fmath::atan2(y.v, x.v);
        let h = fmath::hypot(y.v, x.v);
        if h > 0.0 && h.is_finite() {
            Self::combine(v, (x.v / h) / h, &y.d, -((y.v / h) / h), &x.d)
        } else {
            Self::undetermined(v)
        }
    }
}

impl<const N: usize> Scalar for Grad<N> {
    const DERIVATIVES: bool = true;

    fn bounds(self) -> (f64, f64) {
        (self.v, self.v)
    }

    /// The value is the `f64` length's; `|x|' = sum (x_i / |x|) x_i'`, the ratios at most
    /// 1, so nothing underflows; at the zero vector the derivative does not exist (NaN).
    fn hypot3(x: Self, y: Self, z: Self) -> Self {
        let h = hypot3_f64(x.v, y.v, z.v);
        if !(h > 0.0 && h.is_finite()) {
            return Self::undetermined(h);
        }
        let (a, b, c) = (x.v / h, y.v / h, z.v / h);
        let mut d = x.d;
        for ((e, &f), &g) in d.iter_mut().zip(&y.d).zip(&z.d) {
            *e = *e * a + f * b + g * c;
        }
        Self { v: h, d }
    }

    fn representable(self) -> bool {
        self.v.is_finite() && self.d.iter().all(|e| e.is_finite())
    }
}
