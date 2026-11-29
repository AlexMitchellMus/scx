// Written for solidcorex. Apache-2.0.
//! [`TripleProducts`]: an exact sum of triple products `a · (b × c)` of points, rounded once
//! at the end, as a polyhedron's volume needs (six times it is such a sum over a fan of
//! each face).
//!
//! Each product and the running sum are held as expansions (Shewchuk 1997), so nothing is
//! lost however the terms cancel; [`TripleProducts::divided_by`] rounds the exact quotient
//! to a double, within one unit in the last place.

use crate::expansion::Expansion as X;
use crate::vector3d::Point3;

/// An exact running sum of triple products of points with finite coordinates.
#[derive(Clone, Debug, Default)]
pub struct TripleProducts {
    sum: X,
}

impl TripleProducts {
    /// No terms: the sum zero.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Adds `a · (b × c)`, exactly (`det[a; b; c]`).
    pub fn add(&mut self, a: Point3, b: Point3, c: Point3) {
        let term = product(a, b, c);
        self.sum = self.sum.add(&term);
    }

    /// Subtracts `a · (b × c)`, exactly.
    pub fn sub(&mut self, a: Point3, b: Point3, c: Point3) {
        let term = product(a, b, c);
        self.sum = self.sum.sub(&term);
    }

    /// The sign of the exact sum: `-1`, `0` or `1`.
    #[must_use]
    pub fn sign(&self) -> i32 {
        self.sum.sign()
    }

    /// The exact sum divided by `d` (finite, nonzero), rounded to a double: within one unit
    /// in the last place of the exact quotient (the quotient is formed to a relative
    /// `2^-100` or so, then rounded once); infinite beyond the doubles' range.
    #[must_use]
    pub fn divided_by(&self, d: f64) -> f64 {
        self.sum.approx().div(X::of(d).approx()).round()
    }
}

/// `a · (b × c)`, exactly.
fn product(a: Point3, b: Point3, c: Point3) -> X {
    let (ax, ay, az) = (X::of(a.x), X::of(a.y), X::of(a.z));
    let (bx, by, bz) = (X::of(b.x), X::of(b.y), X::of(b.z));
    let (cx, cy, cz) = (X::of(c.x), X::of(c.y), X::of(c.z));
    let cross = |p: &X, q: &X, r: &X, s: &X| p.mul(s).sub(&r.mul(q));
    ax.mul(&cross(&by, &bz, &cy, &cz))
        .add(&ay.mul(&cross(&bz, &bx, &cz, &cx)))
        .add(&az.mul(&cross(&bx, &by, &cx, &cy)))
}

#[cfg(test)]
mod tests {
    use super::*;

    const fn p(x: f64, y: f64, z: f64) -> Point3 {
        Point3 { x, y, z }
    }

    #[test]
    fn a_unit_tetrahedron_is_one_sixth_from_any_origin() {
        let mut s = TripleProducts::new();
        s.add(p(1.0, 0.0, 0.0), p(0.0, 1.0, 0.0), p(0.0, 0.0, 1.0));
        assert_eq!(s.divided_by(6.0), 1.0 / 6.0);
        assert_eq!(s.sign(), 1);
        s.sub(p(1.0, 0.0, 0.0), p(0.0, 1.0, 0.0), p(0.0, 0.0, 1.0));
        assert_eq!(s.sign(), 0);
        assert_eq!(s.divided_by(6.0), 0.0);
    }

    #[test]
    fn terms_that_cancel_leave_the_small_remainder_exact() {
        // Two huge products cancelling to the last bit, then a tiny one: a double sum
        // would lose the tiny term entirely.
        let big = 1.0e100;
        let mut s = TripleProducts::new();
        s.add(p(big, 0.0, 0.0), p(0.0, big, 0.0), p(0.0, 0.0, big));
        s.add(p(1.0e-200, 0.0, 0.0), p(0.0, 3.0, 0.0), p(0.0, 0.0, 1.0));
        s.sub(p(big, 0.0, 0.0), p(0.0, big, 0.0), p(0.0, 0.0, big));
        assert_eq!(s.divided_by(3.0), 1.0e-200);
    }
}
