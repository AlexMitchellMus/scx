// Written for solidcorex. Apache-2.0.
//! Whether a rational surface's weight function has a zero too close to its domain for any
//! certified enclosure of the surface to settle (PF1810), the surface form of the curve's
//! [`scx_nurbs::weight_zeros`] (PF1803).
//!
//! Every certified enclosure of a rational surface expands `1 / w`, whose series about a
//! parameter converges only within the distance to the nearest complex zero of `w`. No
//! parameter cell is narrower than the step between doubles, so where a zero lies closer to
//! the domain than that step, no cell there settles.
//!
//! The check is one-way and reads only the sides of each Bezier patch: on a side, `w`
//! restricted to the side's line is the univariate polynomial of that side's weights, and a
//! zero of the restriction is a zero of `w`. Each side is checked at both its ends along its
//! own direction ([`scx_nurbs::weight_zeros::zero_by_end`]): a zero proved within the step
//! there refuses the surface. A zero the check misses (one near the inside of a side, or
//! reached only across the patch) keeps the late refusal it had before.

use scx_nurbs::NurbsError;
use scx_nurbs::weight_zeros::{step_at, zero_by_end};

use crate::{NurbsSurface, NurbsSurfaceError, ParamAxis, Result};

impl<const D: usize> NurbsSurface<D> {
    /// Checks that no zero of this rational surface's weight function is proved within one
    /// step of doubles of a corner of one of its Bezier patches, along a side of the patch
    /// (module docs). A polynomial surface, and one not clamped in both directions, pass.
    ///
    /// # Errors
    ///
    /// [`NurbsSurfaceError::WeightZero`] naming the direction, over
    /// [`NurbsError::WeightZeroNearDomain`] with the parameter along it.
    pub fn check_weight_zeros(&self) -> Result<()> {
        if self.weights().is_none() {
            return Ok(());
        }
        let (ku, kv) = (
            self.knot_vector(ParamAxis::U),
            self.knot_vector(ParamAxis::V),
        );
        if !(ku.is_clamped() && kv.is_clamped()) {
            return Ok(());
        }
        // The patches come from inserting every interior knot to the degree in each
        // direction: four rounded operations per insertion, `p` per knot along u and `q`
        // along v, each coefficient carrying at most all of them.
        let inner = |a: ParamAxis| {
            self.knot_vector(a).breakpoints().count().saturating_sub(2) * self.degree(a)
        };
        let rounding = 4 * (inner(ParamAxis::U) + inner(ParamAxis::V));
        for (b, form) in self.bernstein_patches()? {
            let Some(w) = form.weight() else { continue };
            let (p, q) = w.degrees();
            let c = w.coefficients();
            let at = |i: usize, j: usize| c.get(i * (q + 1) + j).copied().unwrap_or(f64::NAN);
            let (u0, u1, v0, v1) = (b.x_min(), b.x_max(), b.y_min(), b.y_max());
            // Along u: the sides v = v0 and v = v1 (columns 0 and q).
            for j in [0, q] {
                let side: Vec<f64> = (0..=p).map(|i| at(i, j)).collect();
                end_zeros(&side, u0, u1, rounding, ParamAxis::U)?;
            }
            // Along v: the sides u = u0 and u = u1 (rows 0 and p).
            for i in [0, p] {
                let side: Vec<f64> = (0..=q).map(|j| at(i, j)).collect();
                end_zeros(&side, v0, v1, rounding, ParamAxis::V)?;
            }
        }
        Ok(())
    }
}

/// The side's weights `side` over `[lo, hi]` along `axis`, checked at both ends.
fn end_zeros(side: &[f64], lo: f64, hi: f64, rounding: usize, axis: ParamAxis) -> Result<()> {
    let h = hi - lo;
    let back: Vec<f64> = side.iter().rev().copied().collect();
    for (coefficients, end) in [(side, lo), (back.as_slice(), hi)] {
        if let Some(distance) = zero_by_end(coefficients, h, end, rounding) {
            return Err(NurbsSurfaceError::WeightZero {
                axis,
                cause: NurbsError::WeightZeroNearDomain {
                    at: end,
                    distance,
                    step: step_at(end),
                },
            });
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use super::*;
    use crate::net::Net;
    use scx_nurbs::KnotVector;

    /// A quadratic-by-linear patch over `[0, 20] x [0, 10]`, a parabolic band, with the
    /// weights `wu[i] * wv[j]`.
    fn band(wu: [f64; 3], wv: [f64; 2]) -> NurbsSurface<3> {
        let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 20.0, 20.0, 20.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 10.0, 10.0]).unwrap();
        let mut points = Vec::new();
        let mut weights = Vec::new();
        for (i, a) in wu.iter().enumerate() {
            for (j, b) in wv.iter().enumerate() {
                points.push([i as f64, (i % 2) as f64, j as f64]);
                weights.push(a * b);
            }
        }
        NurbsSurface::new(
            u,
            v,
            Net::new(3, 2, points).unwrap(),
            Some(Net::new(3, 2, weights).unwrap()),
        )
        .unwrap()
    }

    /// `[1, R, 1]` along u has a zero `10 / R` past `u = 20`, where doubles are `3.55e-15`
    /// apart (the curve's case): refused from `R = 1e16`, along u.
    #[test]
    fn a_heavy_middle_weight_is_refused_along_its_direction() {
        assert!(
            band([1.0, 1e15, 1.0], [1.0, 1.0])
                .check_weight_zeros()
                .is_ok()
        );
        let e = band([1.0, 1e16, 1.0], [1.0, 1.0])
            .check_weight_zeros()
            .unwrap_err();
        let NurbsSurfaceError::WeightZero {
            axis: ParamAxis::U,
            cause: NurbsError::WeightZeroNearDomain { at, distance, step },
        } = e
        else {
            panic!("{e:?}")
        };
        assert_eq!(at, 20.0);
        assert!((1e-15..step).contains(&distance), "{distance}");
        assert_eq!(e.kind(), scx_num::error::ErrorKind::Unsupported);
    }

    /// Weights `[R, 1]` along v (a reparametrization of each line along v) put the zero
    /// `10 / (R - 1)` past `v = 10`, where doubles are `1.78e-15` apart: refused from
    /// `R = 1e16`, along v; the other way round the zero is past `v = 0`, in subnormal reach.
    #[test]
    fn a_fast_end_along_the_other_direction_is_refused() {
        assert!(band([1.0; 3], [1e15, 1.0]).check_weight_zeros().is_ok());
        let e = band([1.0; 3], [1e17, 1.0])
            .check_weight_zeros()
            .unwrap_err();
        assert!(
            matches!(
                e,
                NurbsSurfaceError::WeightZero {
                    axis: ParamAxis::V,
                    cause: NurbsError::WeightZeroNearDomain { at, .. }
                } if at == 10.0
            ),
            "{e:?}"
        );
        assert!(band([1.0; 3], [1.0, 1e17]).check_weight_zeros().is_ok());
    }

    /// Far zeros, and a polynomial surface, pass.
    #[test]
    fn far_zeros_pass() {
        for (wu, wv) in [
            ([1.0, 1.0, 1.0], [1.0, 1.0]),
            ([3.0, 1.0, 2.0], [2.0, 1.0]),
            ([1.0, 1e-20, 1.0], [1.0, 1.0]),
            ([1e20, 1.0, 1.0], [1.0, 1.0]),
        ] {
            assert!(band(wu, wv).check_weight_zeros().is_ok(), "{wu:?} {wv:?}");
        }
    }
}
