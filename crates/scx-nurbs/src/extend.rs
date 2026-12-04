// Written for solidcorex (docs/research/78-step8-idiom-prep.md §2.5, LO1). Apache-2.0.
//! A curve continued past its domain by its end pieces' own polynomials: the same curve over
//! a wider domain, with no fit.
//!
//! Past either end of its domain a curve already evaluates its end piece's polynomial
//! ([`NurbsCurve`]); [`NurbsCurve::extended`] writes that continuation as control points over
//! a domain that covers the ask. At the high end `b`, with `k` the last non-empty span:
//!
//! - the knots `U[..=k]` are kept, `b` follows `p` times as an interior knot (the joint), and
//!   the new end `e` follows `p + 1` times;
//! - the points whose knot window lies in `U[..=k]` and `b` are kept bit for bit (for end
//!   knots clamped at `b`, every point is), so the curve on its own domain evaluates as
//!   before, bit for bit;
//! - the `p` new points are the end piece's blossom `f(b, .., b, e, .., e)` (`p - j` copies
//!   of `b`, `j` of `e`, for `j = 1..=p`), evaluated by de Boor's recurrence with one
//!   argument per level, on the homogeneous points for a rational curve (a conic stays on its
//!   conic).
//!
//! The polynomial past the joint is the end piece itself, so the curve is smooth to every
//! order across it; the knot of multiplicity `p` there is the representation's, not a crease.
//! The low end is the same on the reversed curve (negation is exact).
//!
//! The new points are rounded once per de Boor level, as any evaluation is; the arguments
//! lie past the span, so each level extrapolates and the rounding grows with the length of
//! the extension against the end span's knots. Nothing here bounds it: a caller that needs
//! the extension within a distance of the end piece measures it.
//!
//! At the pin, the Natural mode of `Surface::extended_by_distance` (`surface/extend.rs`) keeps
//! the source's net and knots bit for bit and appends spans after the end knot at
//! multiplicity `p`, as here. Its Tangent, Curvature and Ruled modes are
//! `scx_nurbs_surface::SideRows`; its distance solve is not here.

use scx_num::extent1d::Extent1d;

use crate::curve::split_weights;
use crate::point::{Control, Weighted};
use crate::{CompatibleCurves, KnotVector, NurbsCurve, NurbsError, Result};

/// The continuation of polygons on `knots` past the high end of the domain, to `end`.
struct Continuation<'a> {
    knots: &'a [f64],
    degree: usize,
    /// The last non-empty span: `U[span] < U[span + 1] = high`.
    span: usize,
    high: f64,
    end: f64,
}

impl<'a> Continuation<'a> {
    fn new(knots: &'a KnotVector, end: f64) -> Self {
        let high = knots.domain().max();
        let u = knots.knots();
        // `U[p] < high`, so at least `p + 1` knots lie below it and the span is at least `p`.
        let span = u.partition_point(|&k| k < high).saturating_sub(1);
        Self {
            knots: u,
            degree: knots.degree(),
            span,
            high,
            end,
        }
    }

    /// `U[..=span]`, then `high` `p` times and `end` `p + 1` times.
    fn knots(&self) -> Result<KnotVector> {
        let p = self.degree;
        let kept = self.knots.get(..=self.span).ok_or(SHORT)?;
        let knots = kept
            .iter()
            .copied()
            .chain(core::iter::repeat_n(self.high, p))
            .chain(core::iter::repeat_n(self.end, p + 1))
            .collect();
        KnotVector::new(p, knots)
    }

    /// The continued polygon: `span + 1 + p` points.
    fn polygon<P: Control>(&self, old: &[P]) -> Option<Vec<P>> {
        let (p, k) = (self.degree, self.span);
        let base = old.get(k.checked_sub(p)?..=k)?;
        let mut out = Vec::with_capacity(k + 1 + p);
        out.extend_from_slice(old.get(..=k - p)?);
        let mut args = Vec::with_capacity(p);
        let mut scratch = Vec::with_capacity(p + 1);
        // The points whose window `U[i+1..=i+p]` reaches past `span`: kept where the old
        // window past `span` is `high` already (clamped end knots), else the blossom.
        for i in k - p + 1..=k {
            let past = self.knots.get(k + 1..=i + p)?;
            if past.iter().all(|&t| t == self.high) {
                out.push(*old.get(i)?);
            } else {
                args.clear();
                args.extend_from_slice(self.knots.get(i + 1..=k)?);
                args.extend(core::iter::repeat_n(self.high, i + p - k));
                out.push(self.blossom(base, &args, &mut scratch)?);
            }
        }
        for j in 1..=p {
            args.clear();
            args.extend(core::iter::repeat_n(self.high, p - j));
            args.extend(core::iter::repeat_n(self.end, j));
            out.push(self.blossom(base, &args, &mut scratch)?);
        }
        Some(out)
    }

    /// The blossom of the last span's polynomial at `args` (`p` values): de Boor's
    /// recurrence on `base = P[span-p..=span]` with argument `args[r - 1]` at level `r`.
    fn blossom<P: Control>(&self, base: &[P], args: &[f64], d: &mut Vec<P>) -> Option<P> {
        let (p, k, u) = (self.degree, self.span, self.knots);
        d.clear();
        d.extend_from_slice(base);
        for (r, &t) in (1..=p).zip(args) {
            for j in (r..=p).rev() {
                let i = k - p + j;
                let (lo, hi) = (*u.get(i)?, *u.get(i + p + 1 - r)?);
                // `hi >= U[span + 1] > U[span] >= lo`: the span's own knots bracket it.
                let alpha = (t - lo) / (hi - lo);
                let (a, b) = (*d.get(j)?, *d.get(j - 1)?);
                *d.get_mut(j)? = P::affine(alpha, a, b);
            }
        }
        d.get(p).copied()
    }
}

/// An index the knot vector's invariants rule out was missing.
const SHORT: NurbsError = NurbsError::Defect {
    why: "a continued polygon's index is outside the knot vector",
};

/// The weights of continued homogeneous points are positive; else the first that is not.
fn check_positive<const D: usize>(points: &[Weighted<D>], n: usize) -> Result<()> {
    match points
        .iter()
        .position(|q| q.weight.is_nan() || q.weight <= 0.0)
    {
        Some(at) => Err(NurbsError::Weight {
            index: at % n.max(1),
            weight: points.get(at).map_or(f64::NAN, |q| q.weight),
        }),
        None => Ok(()),
    }
}

/// Which ends to continue for `to` against `domain`, as the high-end targets of the curve
/// and of its reversal: `(Some(e), _)` past the high end, `(_, Some(-e))` past the low end.
fn ends(domain: Extent1d, to: Extent1d) -> (Option<f64>, Option<f64>) {
    let high = (to.max() > domain.max()).then_some(to.max());
    let low = (to.min() < domain.min()).then_some(-to.min());
    (high, low)
}

impl<const D: usize> NurbsCurve<D> {
    /// The same curve over a domain that covers `to`: each end piece continued as its own
    /// polynomial (rational: on the homogeneous points) past the end `to` reaches beyond, to
    /// `to`'s end there (module docs). An end `to` does not pass is kept as it is; a `to`
    /// inside the domain gives the curve, cloned.
    ///
    /// The curve on its own domain is unchanged, its knots and points bit for bit where the
    /// continued end's knots are clamped. Each continued end becomes an interior knot of
    /// multiplicity `p`; the curve is smooth to every order there.
    ///
    /// # Errors
    ///
    /// `Refused`: [`NurbsError::Weight`] where a continued rational curve's new weight is not
    /// positive (its denominator may vanish past the domain), naming the weight's index and
    /// value; [`NurbsError::PointNotFinite`] where a new point overflows.
    pub fn extended(&self, to: Extent1d) -> Result<Self> {
        let (high, low) = ends(self.domain(), to);
        let mut curve = match high {
            Some(e) => self.continued(e)?,
            None => self.clone(),
        };
        if let Some(e) = low {
            curve = curve.reversed().continued(e)?.reversed();
        }
        Ok(curve)
    }

    /// The curve continued past its high end to `end`.
    fn continued(&self, end: f64) -> Result<Self> {
        let plan = Continuation::new(self.knot_vector(), end);
        let knots = plan.knots()?;
        match self.weights().zip(self.weighted_points()) {
            None => Self::new(knots, plan.polygon(self.points()).ok_or(SHORT)?, None),
            Some((w, wp)) => {
                let h: Vec<Weighted<D>> = wp
                    .iter()
                    .zip(w)
                    .map(|(&point, &weight)| Weighted { point, weight })
                    .collect();
                let points = plan.polygon(&h).ok_or(SHORT)?;
                check_positive(&points, points.len())?;
                let (weighted, weights) = split_weights(points);
                Self::from_homogeneous(knots, weighted, weights)
            }
        }
    }
}

impl<const D: usize> CompatibleCurves<D> {
    /// Every curve continued over a domain that covers `to`: [`NurbsCurve::extended`] of
    /// each, bit for bit, with the same conditions and errors (a weight's index is within its
    /// curve).
    pub fn extended(&self, to: Extent1d) -> Result<Self> {
        let (high, low) = ends(self.knot_vector().domain(), to);
        let mut curves = match high {
            Some(e) => self.continued(e)?,
            None => self.clone(),
        };
        if let Some(e) = low {
            curves = curves.reversed().continued(e)?.reversed();
        }
        Ok(curves)
    }

    /// Every curve continued past the high end to `end`.
    fn continued(&self, end: f64) -> Result<Self> {
        let plan = Continuation::new(self.knot_vector(), end);
        let knots = plan.knots()?;
        let n = self.knot_vector().point_count();
        let m = knots.point_count();
        match self.weights().zip(self.weighted_points()) {
            None => Self::new(
                knots,
                self.count(),
                continue_each(&plan, self.points(), n, m)?,
                None,
            ),
            Some((w, wp)) => {
                let h: Vec<Weighted<D>> = wp
                    .iter()
                    .zip(w)
                    .map(|(&point, &weight)| Weighted { point, weight })
                    .collect();
                let points = continue_each(&plan, &h, n, m)?;
                check_positive(&points, m)?;
                let (weighted, weights) = split_weights(points);
                Self::from_homogeneous(knots, self.count(), weighted, weights)
            }
        }
    }
}

/// The continuation of each run of `n` points, `m` points each, one after another.
fn continue_each<P: Control>(
    plan: &Continuation<'_>,
    polygons: &[P],
    n: usize,
    m: usize,
) -> Result<Vec<P>> {
    let mut out = Vec::with_capacity(polygons.len() / n.max(1) * m);
    for polygon in polygons.chunks_exact(n.max(1)) {
        out.extend(plan.polygon(polygon).ok_or(SHORT)?);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use scx_num::extent1d::Extent1d;

    use crate::{Approach, CompatibleCurves, KnotVector, NurbsCurve, NurbsError};

    fn ext(a: f64, b: f64) -> Extent1d {
        Extent1d::new(a, b).unwrap()
    }

    /// A cubic on clamped knots, and one whose high end knots are not clamped.
    fn cubic(clamped: bool, rational: bool) -> NurbsCurve<3> {
        let knots = if clamped {
            vec![-1.0, -1.0, -1.0, -1.0, 0.25, 0.25, 1.5, 3.0, 3.0, 3.0, 3.0]
        } else {
            vec![-1.0, -1.0, -1.0, -1.0, 0.25, 0.25, 1.5, 3.0, 3.5, 4.25, 5.0]
        };
        let points = vec![
            [0.0, 0.0, 0.0],
            [1.0, 2.0, -1.0],
            [2.0, -1.0, 0.5],
            [3.0, 0.5, 2.0],
            [4.0, 3.0, -2.0],
            [5.0, 1.0, 1.0],
            [6.0, -2.0, 0.0],
        ];
        // Weights whose denominator stays positive out to the tests' boxes: a continuation
        // where it vanishes is refused (`a_vanishing_denominator_is_refused`).
        let weights = rational.then(|| vec![1.0, 0.9, 1.1, 1.0, 1.05, 0.95, 1.0]);
        NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, weights).unwrap()
    }

    fn at(c: &NurbsCurve<3>, t: f64) -> [f64; 3] {
        c.point(t, Approach::Above).unwrap()
    }

    fn close(p: [f64; 3], q: [f64; 3], tol: f64) -> bool {
        p.iter()
            .zip(&q)
            .all(|(a, b)| (a - b).abs() <= tol * (1.0 + a.abs()))
    }

    /// The old domain bit for bit (clamped ends), the source's own end-piece continuation
    /// past it, and a joint of multiplicity `p` at each continued end.
    #[test]
    fn a_continued_curve_is_the_same_curve() {
        for rational in [false, true] {
            let c = cubic(true, rational);
            let e = c.extended(ext(-2.0, 4.5)).unwrap();
            assert_eq!(e.domain(), ext(-2.0, 4.5));
            let u = e.knots();
            assert_eq!(&u[..4], &[-2.0; 4]);
            assert_eq!(&u[4..7], &[-1.0; 3], "the low joint, multiplicity p");
            assert_eq!(&u[u.len() - 7..u.len() - 4], &[3.0; 3], "the high joint");
            assert_eq!(&e.points()[3..10], c.points(), "the old net, bit for bit");
            for i in 0..=80 {
                let t = -1.0 + 4.0 * f64::from(i) / 80.0;
                assert_eq!(at(&e, t), at(&c, t), "{rational} at {t}: bit for bit");
            }
            for i in 0..=40 {
                let t = -2.0 + f64::from(i) / 40.0;
                assert!(close(at(&e, t), at(&c, t), 1e-12), "{rational} at {t}");
                let t = 3.0 + 1.5 * f64::from(i) / 40.0;
                assert!(close(at(&e, t), at(&c, t), 1e-12), "{rational} at {t}");
            }
        }
    }

    /// End knots that are not clamped: the points whose window reaches past the end are
    /// the blossom; the curve on its domain and past it is the same.
    #[test]
    fn unclamped_end_knots_continue_the_end_piece() {
        for rational in [false, true] {
            let c = cubic(false, rational);
            assert_eq!(c.domain(), ext(-1.0, 3.0));
            let e = c.extended(ext(-1.0, 4.0)).unwrap();
            assert_eq!(e.domain(), ext(-1.0, 4.0));
            for i in 0..=100 {
                let t = -1.0 + 5.0 * f64::from(i) / 100.0;
                assert!(close(at(&e, t), at(&c, t), 1e-12), "{rational} at {t}");
            }
        }
    }

    /// A cubic polynomial written as a Bezier curve: the new points are its blossom
    /// `f(x, y, z) = a0 + a1 (x + y + z) / 3 + a2 (xy + yz + zx) / 3 + a3 xyz` at
    /// `(1, 1, e)`, `(1, e, e)`, `(e, e, e)`, by coefficient identity.
    #[test]
    fn the_new_points_are_the_polynomial_blossom() {
        let a = [
            [1.0, -2.0, 0.5],
            [3.0, 1.0, -1.0],
            [-2.0, 0.25, 4.0],
            [0.5, 1.5, -0.75],
        ];
        let f = |x: f64, y: f64, z: f64| {
            let (s1, s2, s3) = ((x + y + z) / 3.0, (x * y + y * z + z * x) / 3.0, x * y * z);
            core::array::from_fn::<f64, 3, _>(|k| {
                a[0][k] + a[1][k] * s1 + a[2][k] * s2 + a[3][k] * s3
            })
        };
        let points = vec![
            f(0.0, 0.0, 0.0),
            f(0.0, 0.0, 1.0),
            f(0.0, 1.0, 1.0),
            f(1.0, 1.0, 1.0),
        ];
        let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        let c = NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap();
        let e = c.extended(ext(0.0, 2.5)).unwrap();
        assert_eq!(
            e.knots(),
            &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.5, 2.5, 2.5, 2.5]
        );
        assert_eq!(&e.points()[..4], c.points());
        let want = [f(1.0, 1.0, 2.5), f(1.0, 2.5, 2.5), f(2.5, 2.5, 2.5)];
        for (got, want) in e.points()[4..].iter().zip(want) {
            assert!(close(*got, want, 1e-14), "{got:?} against {want:?}");
        }
        // And the curve is the polynomial past the old end.
        for i in 0..=30 {
            let t = 1.0 + 1.5 * f64::from(i) / 30.0;
            assert!(close(at(&e, t), f(t, t, t), 1e-13), "at {t}");
        }
    }

    /// A rational quarter circle continued stays on its circle.
    #[test]
    fn a_continued_conic_stays_on_its_conic() {
        let h = core::f64::consts::FRAC_1_SQRT_2;
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points = vec![[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        let c = NurbsCurve::new(knots, points, Some(vec![1.0, h, 1.0])).unwrap();
        let e = c.extended(ext(-1.5, 2.0)).unwrap();
        assert!(e.weights().unwrap().iter().all(|&w| w > 0.0));
        for i in 0..=70 {
            let t = -1.5 + 3.5 * f64::from(i) / 70.0;
            let p = e.point(t, Approach::Above).unwrap();
            assert!(
                (scx_num::fmath::hypot(p[0], p[1]) - 1.0).abs() <= 1e-14,
                "at {t}: {p:?}"
            );
        }
    }

    /// A continued weight that is not positive is refused, naming it.
    #[test]
    fn a_vanishing_denominator_is_refused() {
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points = vec![[0.0, 0.0], [1.0, 1.0], [2.0, 0.0]];
        let c = NurbsCurve::new(knots, points, Some(vec![1.0, 5.0, 0.1])).unwrap();
        // The blossom's weight f(1, e) = 5 (1 - e) + 0.1 e is negative at e = 3.
        let err = c.extended(ext(0.0, 3.0)).unwrap_err();
        assert!(
            matches!(err, NurbsError::Weight { index: 3, .. }),
            "{err:?}"
        );
        assert!(c.extended(ext(0.0, 1.01)).is_ok());
    }

    /// Compatible curves continue as each curve does, bit for bit; a `to` inside gives them
    /// back unchanged.
    #[test]
    fn compatible_curves_continue_one_by_one() {
        for rational in [false, true] {
            let a = cubic(false, rational);
            let b = {
                let w = a
                    .weights()
                    .map(|w| w.iter().map(|x| x * 1.5 + 0.25).collect());
                let pts = a
                    .points()
                    .iter()
                    .map(|p| [p[1], -p[0], p[2] + 1.0])
                    .collect();
                NurbsCurve::new(a.knot_vector().clone(), pts, w).unwrap()
            };
            let all = CompatibleCurves::from_curves(&[a.clone(), b.clone()]).unwrap();
            let to = ext(-1.75, 3.5);
            let got = all.extended(to).unwrap();
            let one: Vec<NurbsCurve<3>> = (0..got.count()).filter_map(|i| got.curve(i)).collect();
            assert_eq!(one, vec![a.extended(to).unwrap(), b.extended(to).unwrap()]);
            assert_eq!(all.extended(ext(0.0, 1.0)).unwrap(), all);
        }
    }
}
