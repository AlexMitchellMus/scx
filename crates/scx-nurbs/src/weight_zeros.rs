// Written for solidcorex. Apache-2.0.
//! Whether a rational curve's weight function has a zero too close to its domain for any
//! certified enclosure of the curve to settle (PF1803).
//!
//! A rational curve is `A(u) / w(u)`, `w` the B-spline of its weights: positive on the domain,
//! a polynomial on each span. Every certified enclosure of the curve (the mass enclosure's
//! Taylor series, interval evaluation over a cell) expands `1 / w`, whose series about a
//! parameter `u` converges only within the distance from `u` to the nearest complex zero of
//! `w`. No representable parameter cell is narrower than the spacing of doubles at `u`, so
//! where a zero of `w` lies closer to the domain than that spacing, no cell there is ever
//! inside the series' radius: the enclosure splits to the arithmetic's floor and refuses late
//! (a box edge of weights `[1, 1e16, 1]` took 2-3 s to refuse its volume sign). The bound is
//! the double spacing against the Taylor radius of `1 / w`; no tolerance enters, and the
//! kernel's accuracy does not either: below it the curve encloses as tightly as asked, above
//! it at no accuracy.
//!
//! The check is one-way: it refuses only when a zero is proved that close. At a span end,
//! in `t` running from that end into the span (`t = (u - u_end) / h` over a span of width `h`),
//! the span's weight polynomial is `w(t) = sum a_k t^k` with `a_0` the end weight, positive.
//! With `m <= p` zeros `z_i`, `w(t) = a_0 prod (1 - t / z_i)`, so `a_k / a_0` is `(-1)^k` times
//! the `k`-th elementary symmetric function of the `1 / z_i`, at most `C(m, k)` times the
//! largest `|1 / z_i|` to the `k`: some zero has `|z| <= (C(p, k) a_0 / |a_k|)^(1/k)`, for
//! every `k` with `a_k != 0`. That bound is within a factor `2 p` of the nearest zero's
//! distance (Fujiwara's bound gives at least half the smallest of the same terms without
//! the binomials). Only span ends are looked at: for positive weights a zero within `delta`
//! of an inner point `s0` of a span (in its own `[0, 1]`) needs `min(s0, 1 - s0) <= p delta`
//! (`|w'| <= p w(s0) / min(s0, 1 - s0)` near `s0`), so it lies within `(p + 1) delta` of an
//! end. A zero the check misses keeps the late refusal it had before.

use crate::bezier::{bezier_spans, binomial};
use crate::{NurbsCurve, NurbsError, Result};

/// The unit roundoff of `f64`, `2^-53`.
const UNIT: f64 = f64::EPSILON / 2.0;

/// `gamma(n) = n u / (1 - n u)`, the relative error bound of `n` rounded operations
/// (Higham, §3.1); infinite where `n u >= 1`.
fn gamma(n: usize) -> f64 {
    let nu = n as f64 * UNIT;
    if nu < 1.0 {
        nu / (1.0 - nu)
    } else {
        f64::INFINITY
    }
}

/// The smallest step between doubles at `u`: the nearer of its neighbours.
#[must_use]
pub fn step_at(u: f64) -> f64 {
    (u - u.next_down()).min(u.next_up() - u)
}

/// A zero of the weight polynomial `coefficients` (Bernstein, `t` from the first one, over a
/// span of width `h`) proved within one step of doubles at the end `at`: its distance bound
/// in the parameter; `None` where none is proved. `rounding` is the number of rounded
/// operations the coefficients may carry from the knot insertions that made them (their
/// relative error is at most `gamma(rounding)`). The surface check reads each patch side's
/// weights through it.
#[must_use]
pub fn zero_by_end(coefficients: &[f64], h: f64, at: f64, rounding: usize) -> Option<f64> {
    let p = coefficients.len().checked_sub(1)?;
    let &b0 = coefficients.first()?;
    let step = step_at(at);
    // A lower bound on `step / h` (one rounding in the division).
    let y = step / h * (1.0 - UNIT);
    if !(y > 0.0 && y.is_finite()) {
        return None;
    }
    let a0 = b0 * (1.0 + gamma(rounding));
    let mut best: Option<f64> = None;
    let mut yk = 1.0;
    for k in 1..=p {
        // A lower bound on y^k: k more roundings.
        yk *= y;
        let yk_low = yk * (1.0 - gamma(k));
        if yk_low <= 0.0 {
            break;
        }
        // a_k = C(p, k) * sum_j (-1)^(k-j) C(k, j) b_j: the k-th forward difference.
        let (cp, mut sum, mut size) = (binomial(p, k)?, 0.0_f64, 0.0_f64);
        for j in 0..=k {
            let c = binomial(k, j)? * coefficients.get(j)?;
            sum += if (k - j) % 2 == 0 { c } else { -c };
            size += c;
        }
        // The rounding of the sum (k + 1 terms, a product each) and of the coefficients
        // themselves, then the factor C(p, k).
        let err = gamma(k + 2 + rounding) * size;
        let low = (sum.abs() - err) * cp * (1.0 - gamma(1));
        if !(low > 0.0 && low.is_finite()) {
            continue;
        }
        // A zero within (C(p, k) a_0 / |a_k|)^(1/k) of the end; within the step when
        // C(p, k) a_0 / |a_k| < y^k (upper bound of the ratio against the lower of y^k).
        let ratio = cp * a0 / low * (1.0 + gamma(2));
        if ratio < yk_low {
            let d = scx_num::fmath::powf(ratio, 1.0 / k as f64) * h;
            best = Some(best.map_or(d, |b: f64| b.min(d)));
        }
    }
    best
}

impl<const D: usize> NurbsCurve<D> {
    /// Checks that no zero of this rational curve's weight function lies within one step of
    /// doubles of a span end of its domain (module docs): where one does, no certified
    /// enclosure of the curve can settle there, at any accuracy. A polynomial curve, and a
    /// curve whose Bezier spans cannot be cut out (not clamped), pass.
    ///
    /// # Errors
    ///
    /// [`NurbsError::WeightZeroNearDomain`] naming the span end, the proved bound on the
    /// zero's distance and the step there.
    pub fn check_weight_zeros(&self) -> Result<()> {
        if self.weights().is_none() {
            return Ok(());
        }
        let Some(spans) = bezier_spans(self) else {
            return Ok(());
        };
        let p = self.degree();
        let ends: Vec<f64> = self.knot_vector().breakpoints().map(|(k, _)| k).collect();
        if ends.len() != spans.len() + 1 {
            return Ok(());
        }
        // Each span's weights come from inserting the interior knots: each insertion a
        // convex combination of two positive weights (three roundings, with its ratio's),
        // at most `p` per knot.
        let inserted = ends.len().saturating_sub(2);
        let rounding = 4 * p * inserted;
        for (span, ends) in spans.iter().zip(ends.windows(2)) {
            let &[lo, hi] = ends else { continue };
            let h = hi - lo;
            let w: Vec<f64> = span.iter().map(|&(_, w)| w).collect();
            if let Some(distance) = zero_by_end(&w, h, lo, rounding) {
                return Err(NurbsError::WeightZeroNearDomain {
                    at: lo,
                    distance,
                    step: step_at(lo),
                });
            }
            let back: Vec<f64> = w.iter().rev().copied().collect();
            if let Some(distance) = zero_by_end(&back, h, hi, rounding) {
                return Err(NurbsError::WeightZeroNearDomain {
                    at: hi,
                    distance,
                    step: step_at(hi),
                });
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use super::*;
    use crate::KnotVector;

    fn curve(knots: Vec<f64>, n: usize, weights: Vec<f64>) -> NurbsCurve<3> {
        let points = (0..n).map(|i| [i as f64, (i % 2) as f64, 0.0]).collect();
        let degree = knots.len() - n - 1;
        let knots = KnotVector::new(degree, knots).unwrap();
        NurbsCurve::new(knots, points, Some(weights)).unwrap()
    }

    fn quadratic(w: [f64; 3]) -> NurbsCurve<3> {
        curve(vec![0.0, 0.0, 0.0, 20.0, 20.0, 20.0], 3, w.to_vec())
    }

    /// `[1, R, 1]` has a zero `10 / R` past `u = 20`, where doubles are `3.55e-15` apart: the
    /// true cut is `R = 2.8e15`; the bound (within `2 p`) proves it from `5.6e15`.
    #[test]
    fn a_heavy_middle_weight_is_refused_past_the_step() {
        assert!(quadratic([1.0, 1e15, 1.0]).check_weight_zeros().is_ok());
        let e = quadratic([1.0, 1e16, 1.0])
            .check_weight_zeros()
            .unwrap_err();
        let NurbsError::WeightZeroNearDomain { at, distance, step } = e else {
            panic!("{e:?}")
        };
        assert_eq!(at, 20.0);
        assert_eq!(step, 20.0 - 20.0_f64.next_down());
        // The zero is at 20 + 1e-15: the bound is above it and below the step.
        assert!((1e-15..step).contains(&distance), "{distance}");
        assert_eq!(e.kind(), scx_num::error::ErrorKind::Unsupported);
        assert!(quadratic([1.0, 1e20, 1.0]).check_weight_zeros().is_err());
    }

    /// A heavy or light end weight leaves the zeros far: `[R, 1, 1]` has them `R^(-1/2)`
    /// from its light end (in the span's parameter), `[1, 1e-20, 1]` at `1/2 +- i/2`. A
    /// polynomial curve passes.
    #[test]
    fn far_zeros_pass() {
        for w in [
            [1e20, 1.0, 1.0],
            [1.0, 1.0, 1e20],
            [1.0, 1e-20, 1.0],
            [3.0, 1.0, 2.0],
        ] {
            assert!(quadratic(w).check_weight_zeros().is_ok(), "{w:?}");
        }
        let poly = NurbsCurve::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            vec![[0.0; 3], [1.0; 3]],
            None,
        )
        .unwrap();
        assert!(poly.check_weight_zeros().is_ok());
    }

    /// `[R, 1, 1]`'s zeros are `1 +- i / sqrt(R - 1)` in the span's own parameter: a
    /// complex pair by the light end, `20 / sqrt(R)` from `u = 20`, found only through the
    /// `t^2` term. Under the step `3.55e-15` from `R = 3.2e31` (the `t^2` bound is exact here).
    #[test]
    fn a_complex_pair_by_an_end_is_found() {
        assert!(quadratic([1e31, 1.0, 1.0]).check_weight_zeros().is_ok());
        let e = quadratic([1e34, 1.0, 1.0])
            .check_weight_zeros()
            .unwrap_err();
        assert!(
            matches!(e, NurbsError::WeightZeroNearDomain { at, .. } if at == 20.0),
            "{e:?}"
        );
        // The same pair by `u = 0` (weights the other way) is in subnormal reach there.
        assert!(quadratic([1.0, 1.0, 1e34]).check_weight_zeros().is_ok());
    }

    /// A degree-1 piece `[1e20, 1]`'s zero is `2e-19` past `u = 20`. At `u = 0` doubles are
    /// subnormal-close, so a fast start there stays resolvable.
    #[test]
    fn a_degree_one_piece_is_checked_at_its_far_end() {
        let fast_end = curve(vec![0.0, 0.0, 20.0, 20.0], 2, vec![1e20, 1.0]);
        let e = fast_end.check_weight_zeros().unwrap_err();
        assert!(
            matches!(e, NurbsError::WeightZeroNearDomain { at, .. } if at == 20.0),
            "{e:?}"
        );
        let fast_start = curve(vec![0.0, 0.0, 20.0, 20.0], 2, vec![1.0, 1e20]);
        assert!(fast_start.check_weight_zeros().is_ok());
    }

    /// An interior knot: each span is checked at both its ends.
    #[test]
    fn spans_are_checked_at_interior_knots() {
        let ok = curve(vec![0.0, 0.0, 0.0, 10.0, 20.0, 20.0, 20.0], 4, vec![1.0; 4]);
        assert!(ok.check_weight_zeros().is_ok());
        let heavy = curve(
            vec![0.0, 0.0, 0.0, 10.0, 20.0, 20.0, 20.0],
            4,
            vec![1.0, 1.0, 1e18, 1.0],
        );
        assert!(heavy.check_weight_zeros().is_err());
    }
}
