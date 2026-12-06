// Written for solidcorex. Apache-2.0.
//! A curve's direction at an end where it has no speed (row `PF1246`): where the first two
//! control points at a clamped end are the same point, `C'(t0) = 0`, and `C'` is `|t - t0|`
//! times a curve `D` (along `C'`) read from the end span's control points with no cancellation:
//! [`NurbsCurve::lead`].
//!
//! On the end span `[a, b]` (degree `p`, homogeneous points `(w_i P_i, w_i)`), the
//! derivative's numerator `N = P'w - P w'` is
//! `sum_ij w_i w_j (P_i - P_j) B_i' B_j`, a Bezier of degree `2p - 1` whose first point is
//! `p w_0 w_1 (P_1 - P_0) / (b - a) = 0`. Dividing by `t - a = (b - a) u` takes each of the
//! others, `n_m B_{m, 2p-1}`, to `n_m (2p - 1) / (m (b - a)) B_{m-1, 2p-2}`: no difference of
//! nearly equal values is taken, so `D = M / w^2` keeps its direction to rounding however
//! near `t0` it is read, where `C'` itself is read as `|t - t0|` times the control points'
//! differences.

use scx_num::interval::Ivl;

use crate::bezier::{bezier_spans, binomial, elevate};
use crate::proportion::CurveEnd;
use crate::{KnotVector, NurbsCurve};

impl<const D: usize> NurbsCurve<D> {
    /// At `end` where the curve has no speed, `C'(t) = |t - t0| D(t)` over the end's span, `t0`
    /// the end's parameter: `D`, along `C'`, a rational Bezier of degree `2p` on that span (its "points"
    /// are vectors). Decided from the structure: the end's first two control points are the
    /// same point (`same_points`), on a clamped curve of degree 2 or more. `None` for any other
    /// end, and for one where `D(t0)` is zero too (no speed to second order).
    #[must_use]
    pub fn lead(&self, end: CurveEnd) -> Option<Self> {
        let p = self.degree();
        let n = self.points().len();
        let (i, j) = match end {
            CurveEnd::Start => (0, 1),
            CurveEnd::End => (n.checked_sub(1)?, n.checked_sub(2)?),
        };
        let still = self.same_points(i, j)?;
        if !still || p < 2 {
            return None;
        }
        let (lo, hi) = (self.domain().min(), self.domain().max());
        let breaks: Vec<f64> = self.knot_vector().breakpoints().map(|(k, _)| k).collect();
        let (a, b) = match end {
            CurveEnd::Start => (lo, breaks.iter().copied().find(|&k| k > lo)?),
            CurveEnd::End => (breaks.iter().copied().rev().find(|&k| k < hi)?, hi),
        };
        let spans = bezier_spans(self)?;
        let mut span = match end {
            CurveEnd::Start => spans.first()?.clone(),
            CurveEnd::End => spans.last()?.clone(),
        };
        // the end at `b` read from `a` in `t' = a + b - t`: `C'(t) / (t - b)` is the reversed
        // span's `C~'(t') / (t' - a)`, so its points are that one's reversed, and negated to
        // `C'(t) / (b - t)`, along `C'`
        if end == CurveEnd::End {
            span.reverse();
        }
        let h = b - a;
        let w: Vec<f64> = span.iter().map(|x| x.1).collect();
        let at: Vec<[f64; D]> = span.iter().map(|(pw, wi)| pw.map(|x| x / wi)).collect();
        let (wk, pk) = (|i: usize| w.get(i).copied(), |i: usize| at.get(i).copied());
        // n_m, m = 1 ..= 2p - 1 (n_0 is zero: the end has no speed)
        let pf = p as f64;
        let mut n = vec![[0.0; D]; 2 * p];
        for k in 0..p {
            for j in 0..=p {
                if k + j == 0 {
                    continue;
                }
                let c = binomial(p - 1, k)? * binomial(p, j)? / binomial(2 * p - 1, k + j)?;
                let (w0, w1, wj) = (wk(k)?, wk(k + 1)?, wk(j)?);
                let (q0, q1, qj) = (pk(k)?, pk(k + 1)?, pk(j)?);
                let slot = n.get_mut(k + j)?;
                for (((sx, &a1), &a0), &aj) in slot.iter_mut().zip(&q1).zip(&q0).zip(&qj) {
                    let e = w1 * wj * (a1 - aj) - w0 * wj * (a0 - aj);
                    *sx += pf * c * e / h;
                }
            }
        }
        let top = (2 * p - 1) as f64;
        let m: Vec<[f64; D]> = (1..2 * p)
            .map(|i| n.get(i).map(|v| v.map(|x| x * top / (i as f64 * h))))
            .collect::<Option<_>>()?;
        if m.first()?.iter().all(|&x| x == 0.0) {
            return None;
        }
        let mut weighted = elevate(&m, 2).ok()?;
        // w^2's Bernstein points
        let mut weights: Vec<f64> = (0..=2 * p)
            .map(|i| {
                let mut s = 0.0;
                for k in i.saturating_sub(p)..=i.min(p) {
                    s += binomial(p, k)? * binomial(p, i - k)? / binomial(2 * p, i)?
                        * wk(k)?
                        * wk(i - k)?;
                }
                Some(s)
            })
            .collect::<Option<_>>()?;
        if end == CurveEnd::End {
            weighted.reverse();
            weights.reverse();
            for v in &mut weighted {
                *v = v.map(|x| -x);
            }
        }
        let q = 2 * p;
        let knots = [vec![a; q + 1], vec![b; q + 1]].concat();
        Self::from_homogeneous(KnotVector::new(q, knots).ok()?, weighted, weights).ok()
    }
}

impl NurbsCurve<3> {
    /// At a clamped `end`, an enclosure of `C''(t0) x C'''(t0)`, which is `2 D(t0) x D'(t0)`
    /// where the end has no speed ([`NurbsCurve::lead`]): zero exactly where the curvature
    /// there is finite. Each homogeneous control coordinate is taken as the rounding of a
    /// true value, the interval one ulp either side of it ([`Ivl::outward_ulp`]), and the
    /// end's derivatives are carried in [`Ivl`] through the knot-difference recursion
    /// `Q^k_i = (p - k + 1) (Q^{k-1}_{i+1} - Q^{k-1}_i) / (u_{i+p+1} - u_{i+k})` and
    /// Leibniz's rule for `C = A / w`. So the enclosure holds zero wherever control points
    /// within their own rounding give a finite curvature, and leaves zero out only where
    /// none does. `None` for a curve of degree below 3 or not clamped there.
    #[must_use]
    pub fn end_turn(&self, end: CurveEnd) -> Option<[Ivl; 3]> {
        let p = self.degree();
        if p < 3 || !self.knot_vector().is_clamped() {
            return None;
        }
        let knots = self.knots();
        let hom: Vec<[f64; 4]> = match (self.weighted_points(), self.weights()) {
            (Some(pw), Some(w)) => pw
                .iter()
                .zip(w)
                .map(|(x, &wi)| [x[0], x[1], x[2], wi])
                .collect(),
            _ => self
                .points()
                .iter()
                .map(|x| [x[0], x[1], x[2], 1.0])
                .collect(),
        };
        // the end's four points and the knots they need, read from the start end; the far
        // end mirrored (u -> -u), which flips the odd derivatives and so only C'''s sign
        let (pts, us): (Vec<[f64; 4]>, Vec<f64>) = match end {
            CurveEnd::Start => (hom.get(..4)?.to_vec(), knots.get(..p + 4)?.to_vec()),
            CurveEnd::End => (
                hom.get(hom.len().checked_sub(4)?..)?
                    .iter()
                    .rev()
                    .copied()
                    .collect(),
                knots
                    .get(knots.len().checked_sub(p + 4)?..)?
                    .iter()
                    .rev()
                    .map(|&u| -u)
                    .collect(),
            ),
        };
        let wide = |x: f64| Ivl::outward_ulp(x, x);
        let mut q: Vec<[Ivl; 4]> = pts.iter().map(|x| x.map(wide)).collect();
        // A^(k)(t0) = Q^k_0
        let mut a = vec![*q.first()?];
        for k in 1..=3 {
            let mut next = Vec::new();
            for i in 0..q.len() - 1 {
                let gap = Ivl::from(*us.get(i + p + 1)?) - Ivl::from(*us.get(i + k)?);
                let f = Ivl::from((p - k + 1) as f64) / gap;
                let (lo, hi) = (q.get(i)?, q.get(i + 1)?);
                let mut d = *hi;
                for (dx, &l) in d.iter_mut().zip(lo) {
                    *dx = f * (*dx - l);
                }
                next.push(d);
            }
            q = next;
            a.push(*q.first()?);
        }
        // C^(k) = (A^(k) - sum_{i=1..k} C(k, i) w^(i) C^(k-i)) / w
        let mut c: Vec<[Ivl; 3]> = Vec::new();
        for k in 0..=3 {
            let ak = a.get(k)?;
            let mut v = [ak[0], ak[1], ak[2]];
            for i in 1..=k {
                let wi = a.get(i)?[3] * Ivl::from(binomial(k, i)?);
                let ck = c.get(k - i)?;
                for (vx, &cx) in v.iter_mut().zip(ck) {
                    *vx = *vx - wi * cx;
                }
            }
            let w0 = a.first()?[3];
            c.push(v.map(|x| x / w0));
        }
        let (c2, c3) = (c.get(2)?, c.get(3)?);
        Some([
            c2[1] * c3[2] - c2[2] * c3[1],
            c2[2] * c3[0] - c2[0] * c3[2],
            c2[0] * c3[1] - c2[1] * c3[0],
        ])
    }
}

impl<const D: usize> NurbsCurve<D> {
    /// Whether control points `i` and `j` are one point: their stored points equal bit for
    /// bit, or on a rational curve their homogeneous coordinates cross-multiplied
    /// (`P_i w_i w_j == P_j w_j w_i`, no division) equal. `None` past the points.
    fn same_points(&self, i: usize, j: usize) -> Option<bool> {
        let pts = self.points();
        if pts.get(i)? == pts.get(j)? {
            return Some(true);
        }
        let (Some(pw), Some(w)) = (self.weighted_points(), self.weights()) else {
            return Some(false);
        };
        let (a, b, wa, wb) = (pw.get(i)?, pw.get(j)?, *w.get(i)?, *w.get(j)?);
        Some(a.iter().zip(b).all(|(&x, &y)| x * wb == y * wa))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Approach;

    /// `arc(t^2)` from `(1, 0)` to `(0, 1)` on the unit circle: a rational quartic with no
    /// speed at its start (`end` false) or, reversed, at its end.
    fn still_quarter(end: bool) -> NurbsCurve<3> {
        let w = core::f64::consts::FRAC_1_SQRT_2;
        let h = [[1.0, 0.0, 0.0, 1.0], [w, w, 0.0, w], [0.0, 1.0, 0.0, 1.0]];
        let lin = |f: [f64; 3]| -> [f64; 4] {
            core::array::from_fn(|i| f[0] * h[0][i] + f[1] * h[1][i] + f[2] * h[2][i])
        };
        let (pa, pb, pc) = (
            lin([1.0, 0.0, 0.0]),
            lin([-2.0, 2.0, 0.0]),
            lin([1.0, -2.0, 1.0]),
        );
        let b = |k: [f64; 3]| -> [f64; 4] {
            core::array::from_fn(|i| k[0] * pa[i] + k[1] * pb[i] + k[2] * pc[i])
        };
        let mut hw = [
            b([1.0, 0.0, 0.0]),
            b([1.0, 0.0, 0.0]),
            b([1.0, 1.0 / 6.0, 0.0]),
            b([1.0, 0.5, 0.0]),
            b([1.0, 1.0, 1.0]),
        ];
        if end {
            hw.reverse();
        }
        let knots = KnotVector::new(4, [vec![0.0; 5], vec![1.0; 5]].concat()).unwrap();
        NurbsCurve::from_homogeneous(
            knots,
            hw.iter().map(|x| [x[0], x[1], x[2]]).collect(),
            hw.iter().map(|x| x[3]).collect(),
        )
        .unwrap()
    }

    fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    }

    #[test]
    fn a_still_end_leads_by_its_derivative_over_the_parameter() {
        for end in [false, true] {
            let c = still_quarter(end);
            let (which, t0, other) = if end {
                (CurveEnd::End, 1.0, CurveEnd::Start)
            } else {
                (CurveEnd::Start, 0.0, CurveEnd::End)
            };
            assert!(c.lead(other).is_none());
            let d = c.lead(which).unwrap();
            // away from the end, D = C' / |t - t0|
            for t in [0.1, 0.3, 0.5, 0.7, 0.9] {
                let [_, d1] = c.derivs::<2>(t, Approach::Above).unwrap();
                let [dt] = d.derivs::<1>(t, Approach::Above).unwrap();
                for x in 0..3 {
                    let want = d1[x] / (t - t0).abs();
                    assert!((dt[x] - want).abs() < 1e-12 * (1.0 + want.abs()), "{t} {x}");
                }
            }
            // at the end D is the tangent, its turn D x D' is zero (finite curvature) and
            // the curvature D''_perp / |D|^2 is the unit circle's
            let [d0, d1, d2] = d.derivs::<3>(t0, Approach::Above).unwrap();
            let s = (d0[0] * d0[0] + d0[1] * d0[1] + d0[2] * d0[2]).sqrt();
            assert!(s > 1.0, "{d0:?}");
            let turn = cross(d0, d1);
            assert!(turn.iter().all(|x| x.abs() < 1e-12), "{turn:?}");
            let along = (d2[0] * d0[0] + d2[1] * d0[1]) / (s * s);
            // the limit of D'_perp / (|t - t0| |D|^2): + at the start, - at the end
            let sense = if end { -1.0 } else { 1.0 };
            let k = [
                sense * (d2[0] - along * d0[0]) / (s * s),
                sense * (d2[1] - along * d0[1]) / (s * s),
            ];
            let at = c.point(t0, Approach::Above).unwrap();
            // the curvature vector points to the centre, length 1
            assert!(
                (k[0] + at[0]).abs() < 1e-12 && (k[1] + at[1]).abs() < 1e-12,
                "{k:?}"
            );
        }
    }

    /// `arc(t^2)`'s end turn holds zero (finite curvature); the cubic's off its line leaves
    /// zero out.
    #[test]
    fn the_end_turn_holds_zero_only_for_a_finite_curvature() {
        for end in [false, true] {
            let which = if end { CurveEnd::End } else { CurveEnd::Start };
            let t = still_quarter(end).end_turn(which).unwrap();
            assert!(t.iter().all(|x| x.lo <= 0.0 && 0.0 <= x.hi), "{t:?}");
        }
        let cubic = NurbsCurve::new(
            KnotVector::new(3, [vec![0.0; 4], vec![1.0; 4]].concat()).unwrap(),
            vec![[0.0; 3], [0.0; 3], [1.0, 1.0, 0.0], [2.0, 0.0, 0.0]],
            None,
        )
        .unwrap();
        let t = cubic.end_turn(CurveEnd::Start).unwrap();
        assert!(t.iter().any(|x| x.mig() > 0.0), "{t:?}");
        // the same cubic's last two points differ: its far end turns, with speed
        assert!(cubic.lead(CurveEnd::End).is_none());
    }

    #[test]
    fn an_end_with_speed_or_degree_one_has_no_lead() {
        let line = NurbsCurve::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            vec![[0.0; 3], [1.0, 0.0, 0.0]],
            None,
        )
        .unwrap();
        assert!(line.lead(CurveEnd::Start).is_none());
        // a cubic whose first three points are one: no speed to second order
        let flat = NurbsCurve::new(
            KnotVector::new(3, [vec![0.0; 4], vec![1.0; 4]].concat()).unwrap(),
            vec![[0.0; 3], [0.0; 3], [0.0; 3], [1.0, 0.0, 0.0]],
            None,
        )
        .unwrap();
        assert!(flat.lead(CurveEnd::Start).is_none());
    }

    /// A cubic whose first two points are one but whose third is off their line turns at an
    /// infinite rate at its start: `D x D'` is not zero there.
    #[test]
    fn a_still_cubic_off_its_line_turns_without_bound() {
        let c = NurbsCurve::new(
            KnotVector::new(3, [vec![0.0; 4], vec![1.0; 4]].concat()).unwrap(),
            vec![[0.0; 3], [0.0; 3], [1.0, 1.0, 0.0], [2.0, 0.0, 0.0]],
            None,
        )
        .unwrap();
        let d = c.lead(CurveEnd::Start).unwrap();
        let [d0, d1] = d.derivs::<2>(0.0, Approach::Above).unwrap();
        assert!(cross(d0, d1)[2].abs() > 1.0, "{d0:?} {d1:?}");
        for t in [0.25, 0.5, 0.75] {
            let [_, c1] = c.derivs::<2>(t, Approach::Above).unwrap();
            let [dt] = d.derivs::<1>(t, Approach::Above).unwrap();
            for x in 0..3 {
                assert!((dt[x] - c1[x] / t).abs() < 1e-12, "{t} {x}");
            }
        }
    }
}
