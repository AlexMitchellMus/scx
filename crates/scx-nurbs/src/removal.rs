// Written for solidcorex. Apache-2.0.
//! Knot removal of a curve within a certified bound (research 81 §52, NC1).
//!
//! [`NurbsCurve::remove_knot`] removes copies of an interior knot one at a time, each by
//! the equations of Boehm's insertion read backwards (Tiller 1992; Piegl and Tiller A5.8):
//! inserting the knot into the new curve must give the old points, which is one equation
//! more than there are new points. The equations before the middle one are solved forward,
//! those after it backward, and the middle one is dropped, as A5.8 does.
//!
//! A5.8's own test of the dropped equation is an estimate (exact arithmetic, a basis maximum
//! found numerically). It is not the certificate here: after each removal the new curve is
//! compared with the original by [`deviation::distance`](crate::deviation::distance), a
//! bound on `|C(t) - C'(t)|` over the whole domain with every rounding counted, and the
//! removal is kept only while that bound is within the tolerance. The pin certifies a
//! polynomial curve the same way in spirit (re-insertion in interval arithmetic, bound
//! `removed * tol`) and refuses a rational one; here the bound is against the original
//! curve, not per removal, and rational curves are certified too (the deviation module's
//! rational bound), removed on their homogeneous points.

use crate::curve::{MISSING_POINT, split_weights};
use crate::deviation;
use crate::point::{Control, Weighted};
use crate::{KnotVector, NurbsCurve, NurbsError, Result};

/// The result of [`NurbsCurve::remove_knot`]: the curve with `removed` copies of the knot
/// gone, and a certified `bound` on how far it is from the curve it came from at any
/// parameter (zero when nothing was removed).
#[derive(Debug, Clone, PartialEq)]
pub struct KnotRemoval<const D: usize> {
    /// The curve after the removals.
    pub curve: NurbsCurve<D>,
    /// How many copies of the knot were removed, at most the number asked for.
    pub removed: usize,
    /// A bound `d >= |C(t) - curve(t)|` at every parameter `t` of the domain, every rounding
    /// counted ([`deviation::distance`]); `0` when `removed` is `0`.
    pub bound: f64,
}

impl<const D: usize> NurbsCurve<D> {
    /// The curve with up to `times` copies of the interior knot `u` removed, as many as keep
    /// it within `tolerance` of this curve at every parameter, certified (module docs).
    /// Removals stop at the first whose certified distance from this curve passes
    /// `tolerance`, or that cannot be built (a weight that is not positive, a point that is
    /// not finite) or bounded; that removal and any after it are not made. `removed` is
    /// then less than `times`, and may be `0` (the curve, cloned).
    ///
    /// A knot inserted and removed again comes back within rounding; a knot the curve is not
    /// smooth enough at for the removal stays, unless `tolerance` allows the change.
    ///
    /// # Errors
    ///
    /// [`NurbsError::Tolerance`] for a `tolerance` that is negative or not finite;
    /// [`NurbsError::ParameterNotFinite`], [`NurbsError::ParameterOutside`] (`u` must lie
    /// strictly inside the domain) and [`NurbsError::RemovalMultiplicity`] for more copies
    /// than `u` has.
    pub fn remove_knot(&self, u: f64, times: usize, tolerance: f64) -> Result<KnotRemoval<D>> {
        if !(tolerance.is_finite() && tolerance >= 0.0) {
            return Err(NurbsError::Tolerance { value: tolerance });
        }
        // Checks `u` and `times` against the knot vector.
        self.knot_vector().removed(u, times)?;
        let mut best = KnotRemoval {
            curve: self.clone(),
            removed: 0,
            bound: 0.0,
        };
        for _ in 0..times {
            let Ok(candidate) = best.curve.remove_one(u) else {
                break;
            };
            match deviation::distance(self, &candidate) {
                Ok(bound) if bound <= tolerance => {
                    best = KnotRemoval {
                        curve: candidate,
                        removed: best.removed + 1,
                        bound,
                    };
                }
                _ => break,
            }
        }
        Ok(best)
    }

    /// One copy of the interior knot `u` removed, uncertified.
    fn remove_one(&self, u: f64) -> Result<Self> {
        let (knots, plan) = Removal::of(self.knot_vector(), u)?;
        match self.weights().zip(self.weighted_points()) {
            None => Self::new(knots, plan.points(self.points())?, None),
            Some((w, wp)) => {
                let h: Vec<Weighted<D>> = wp
                    .iter()
                    .zip(w)
                    .map(|(&point, &weight)| Weighted { point, weight })
                    .collect();
                let (weighted, weights) = split_weights(plan.points(&h)?);
                Self::from_homogeneous(knots, weighted, weights)
            }
        }
    }
}

/// One copy of `u` removed from control points on `knots`: the old points `P[first..=last]`
/// are those of inserting `u` into the new points `Q[first - 1..=last]`. One plan serves
/// every polygon on the knots ([`NurbsCurve::remove_knot`], and
/// [`CompatibleCurves::without_knot`](crate::CompatibleCurves::without_knot) for a
/// surface's lines).
pub(crate) struct Removal<'a> {
    knots: &'a [f64],
    degree: usize,
    first: usize,
    last: usize,
    u: f64,
}

impl<'a> Removal<'a> {
    /// The knots with one copy of the interior knot `u` removed, and the plan for the
    /// points. Errs as [`KnotVector::removed`] does: `u` not strictly inside the domain, or
    /// not a knot.
    pub(crate) fn of(knot_vector: &'a KnotVector, u: f64) -> Result<(KnotVector, Self)> {
        let knots = knot_vector.removed(u, 1)?;
        let old = knot_vector.knots();
        let p = knot_vector.degree();
        let s = knot_vector.multiplicity(u);
        // The last copy of `u`.
        let r = old.partition_point(|&k| k <= u) - 1;
        let plan = Removal {
            knots: old,
            degree: p,
            first: r.checked_sub(p).ok_or(MISSING_POINT)?,
            last: r.checked_sub(s).ok_or(MISSING_POINT)?,
            u,
        };
        Ok((knots, plan))
    }

    /// The new points: `P[..first]`, the solved `Q[first..last]`, then `P[last + 1..]`.
    ///
    /// With `a_i = (u - U[i]) / (U[i + p + 1] - U[i])`, insertion gives
    /// `P[i] = a_i Q[i] + (1 - a_i) Q[i - 1]` for `i` in `first..=last`, with
    /// `Q[first - 1] = P[first - 1]` and `Q[last] = P[last + 1]`. Forward:
    /// `Q[i] = (P[i] - (1 - a_i) Q[i - 1]) / a_i`; backward:
    /// `Q[i - 1] = (P[i] - a_i Q[i]) / (1 - a_i)`.
    pub(crate) fn points<P: Control>(&self, pw: &[P]) -> Result<Vec<P>> {
        let (first, last) = (self.first, self.last);
        let unknowns = last - first;
        let forward = unknowns / 2;
        let alpha = |i: usize| -> Option<f64> {
            let lo = *self.knots.get(i)?;
            let hi = *self.knots.get(i + self.degree + 1)?;
            Some((self.u - lo) / (hi - lo))
        };
        let mut q: Vec<P> = vec![P::ZERO; unknowns];
        let mut prev = *pw
            .get(first.checked_sub(1).ok_or(MISSING_POINT)?)
            .ok_or(MISSING_POINT)?;
        for k in 0..forward {
            let i = first + k;
            let a = alpha(i).ok_or(MISSING_POINT)?;
            let pi = *pw.get(i).ok_or(MISSING_POINT)?;
            prev = P::combine(1.0 / a, pi, -(1.0 - a) / a, prev);
            *q.get_mut(k).ok_or(MISSING_POINT)? = prev;
        }
        let mut next = *pw.get(last + 1).ok_or(MISSING_POINT)?;
        for k in (forward..unknowns).rev() {
            // Q[first + k] from the equation at i = first + k + 1.
            let i = first + k + 1;
            let a = alpha(i).ok_or(MISSING_POINT)?;
            let pi = *pw.get(i).ok_or(MISSING_POINT)?;
            next = P::combine(1.0 / (1.0 - a), pi, -a / (1.0 - a), next);
            *q.get_mut(k).ok_or(MISSING_POINT)? = next;
        }
        let mut out = Vec::with_capacity(pw.len() - 1);
        out.extend_from_slice(pw.get(..first).ok_or(MISSING_POINT)?);
        out.extend_from_slice(&q);
        out.extend_from_slice(pw.get(last + 1..).ok_or(MISSING_POINT)?);
        Ok(out)
    }
}
