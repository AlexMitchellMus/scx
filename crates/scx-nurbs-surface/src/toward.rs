// Written for solidcorex. Apache-2.0.
//! The parameter along a pole side whose iso-line leaves the pole along a given direction
//! (the pin's p7 `find_degen_param_for_direction` / `degen_param_search`).
//!
//! At a pole side (a natural boundary that is one point `P0`, [`NurbsSurface::boundary_collapsed`])
//! every iso-line across the side starts at `P0`; the one at `s` leaves it along the
//! surface's partial across the side, `S_t(s, t0)`. On one Bezier piece with numerators `X`
//! and weight `W` (`S = X / W`, [`NurbsSurface::bernstein_over`]), `X = W P0` along the side,
//! so `S_t = (X_t - P0 W_t) / W` there, and with `W > 0` its direction is that of
//! `E(s) = X_t(s, t0) - P0 W_t(s, t0)`: a polynomial in `s`, exactly the net's first row
//! across the side less the pole's. The alignment `A(s) = E . d / |E|` with the unit
//! direction `d` is largest at an end of a span or where `A' = 0`, whose numerator
//! `f = (E' . d)(E . E) - (E . d)(E . E')` is a polynomial too; its roots are isolated in
//! Bernstein form ([`scx_algo::bernstein::bernstein_roots`]). The answer is the most aligned
//! of the span ends, those roots and the caller's guess, ties (within rounding) going to the
//! one nearest the guess.
//!
//! | solidcore at the pin (`surface/surface/p7.rs`) | here |
//! |---|---|
//! | `find_degen_param_for_direction`, `degen_param_search`: ten samples, a near-best tie-break, Newton (`SmFindSingularParamWithGivenTangentDirEFO`) from the best and from upstream's starts, brackets between samples | [`NurbsSurface::pole_param_toward`]: every stationary point of the alignment on every span, from its polynomial; no sample |
//! | `singular_param_solve` (the Newton solve) | the Bernstein roots of `f` |
//! | `dir_from_pole` (negates the direction toward the pole) | the caller negates `d` |
//! | `NoTangentTowardDirection` (every sampled tangent points away) | [`CollapseCause::NoTangentToward`] |

use scx_algo::bernstein::{Bernstein2, RootLimits, bernstein_roots};
use scx_num::extent2d::Extent2d;
use scx_nurbs::Approach;

use crate::{Boundary, CollapseCause, NurbsSurface, NurbsSurfaceError, ParamAxis, Result};

/// The parameter along a pole side whose iso-line leaves the pole most nearly along a
/// direction ([`NurbsSurface::pole_param_toward`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PoleParam {
    /// The parameter along the side.
    pub param: f64,
    /// The cosine of the angle between the iso-line's leaving tangent and the direction.
    pub alignment: f64,
}

/// One span of the side: its range and the leaving direction `E` over it (unit square).
struct Span {
    a: f64,
    b: f64,
    e: [Bernstein2; 3],
}

impl Span {
    fn local(&self, s: f64) -> f64 {
        ((s - self.a) / (self.b - self.a)).clamp(0.0, 1.0)
    }

    /// `A` at the span's local parameter `x`, `None` where `E` is zero there.
    fn alignment(&self, x: f64, d: [f64; 3]) -> Option<f64> {
        let e = self.e.each_ref().map(|c| c.eval(x, 0.0));
        let len = e.iter().map(|c| c * c).sum::<f64>().sqrt();
        let dot: f64 = e.iter().zip(d).map(|(a, b)| a * b).sum();
        (len > 0.0 && len.is_finite()).then(|| (dot / len).clamp(-1.0, 1.0))
    }
}

fn fail(cause: CollapseCause) -> NurbsSurfaceError {
    NurbsSurfaceError::Collapse(cause)
}

/// `a . b` of two forms' triples.
fn dot(a: &[Bernstein2; 3], b: &[Bernstein2; 3]) -> Option<Bernstein2> {
    let [a0, a1, a2] = a;
    let [b0, b1, b2] = b;
    a0.mul(b0)
        .ok()?
        .add(&a1.mul(b1).ok()?)
        .ok()?
        .add(&a2.mul(b2).ok()?)
        .ok()
}

/// `a . d` with a constant `d`.
fn dot_d(a: &[Bernstein2; 3], d: [f64; 3]) -> Option<Bernstein2> {
    let [a0, a1, a2] = a;
    a0.scale(d[0])
        .add(&a1.scale(d[1]))
        .ok()?
        .add(&a2.scale(d[2]))
        .ok()
}

impl NurbsSurface<3> {
    /// The parameter along the pole side `side` whose iso-line leaves the pole most nearly
    /// along `dir` (module docs): the largest alignment over the whole side, ties within
    /// rounding going to the one nearest `near` (the caller's guess, clamped to the side).
    /// For the iso-line that arrives at the pole along `dir`, pass `-dir`. The side must be
    /// one point within `reach` ([`Self::boundary_collapsed`]); the leaving direction is
    /// read against the side's first point, so it is exact at an exact pole (`reach` 0).
    ///
    /// # Errors
    ///
    /// [`NurbsSurfaceError::Collapse`] over [`CollapseCause::Toward`] (`dir` zero or not
    /// finite), [`CollapseCause::NotAPole`], [`CollapseCause::NoTangentToward`] (no iso-line
    /// leaves with a positive alignment, or every leaving tangent vanishes),
    /// [`CollapseCause::PoleSearch`] (a span's stationary points could not be isolated);
    /// those of [`Self::boundary_collapsed`] and [`Self::bernstein_over`].
    pub fn pole_param_toward(
        &self,
        side: Boundary,
        dir: [f64; 3],
        near: f64,
        reach: f64,
    ) -> Result<PoleParam> {
        let len = dir.iter().map(|c| c * c).sum::<f64>().sqrt();
        if !(len > 0.0 && len.is_finite()) {
            return Err(fail(CollapseCause::Toward { dir }));
        }
        let d = dir.map(|c| c / len);
        if !self.boundary_collapsed(side, reach)? {
            return Err(fail(CollapseCause::NotAPole { side }));
        }
        let spans = self.side_spans(side)?;
        let (Some(first), Some(last)) = (spans.first(), spans.last()) else {
            return Err(fail(CollapseCause::NotAPole { side }));
        };
        let near = near.clamp(first.a, last.b);
        let mut best: Option<PoleParam> = None;
        let mut consider = |s: f64, a: Option<f64>| {
            let Some(alignment) = a else { return };
            let take = best.is_none_or(|b| {
                let tie = (alignment - b.alignment).abs() <= 4.0 * f64::EPSILON;
                if tie {
                    (s - near).abs() < (b.param - near).abs()
                } else {
                    alignment > b.alignment
                }
            });
            if take {
                best = Some(PoleParam {
                    param: s,
                    alignment,
                });
            }
        };
        for sp in &spans {
            if sp.a <= near && near <= sp.b {
                consider(near, sp.alignment(sp.local(near), d));
            }
            let f = Self::stationary(&sp.e, d)
                .ok_or_else(|| fail(CollapseCause::PoleSearch { side }))?;
            let mut xs = vec![0.0, 1.0];
            if f.coefficients().iter().any(|&c| c != 0.0) {
                let roots = bernstein_roots(f.coefficients(), 0.0, 1.0, RootLimits::DEFAULT);
                if !roots.isolated {
                    return Err(fail(CollapseCause::PoleSearch { side }));
                }
                xs.extend(roots.places);
            }
            for x in xs {
                consider(sp.a + x * (sp.b - sp.a), sp.alignment(x, d));
            }
        }
        match best {
            Some(b) if b.alignment > 0.0 => Ok(b),
            _ => Err(fail(CollapseCause::NoTangentToward { side })),
        }
    }

    /// `f = (E' . d)(E . E) - (E . d)(E . E')` on a span.
    fn stationary(e: &[Bernstein2; 3], d: [f64; 3]) -> Option<Bernstein2> {
        let de = e.each_ref().map(Bernstein2::deriv_u);
        let left = dot_d(&de, d)?.mul(&dot(e, e)?).ok()?;
        let right = dot_d(e, d)?.mul(&dot(e, &de)?).ok()?;
        left.sub(&right).ok()
    }

    /// The side's spans, each with its leaving direction `E` as forms in the span's local
    /// parameter (degree 0 across).
    fn side_spans(&self, side: Boundary) -> Result<Vec<Span>> {
        let along = side.along();
        let across = match along {
            ParamAxis::U => ParamAxis::V,
            ParamAxis::V => ParamAxis::U,
        };
        let dom = self.domain();
        let (s_lo, s_hi, t_lo, t_hi) = match along {
            ParamAxis::U => (dom.x_min(), dom.x_max(), dom.y_min(), dom.y_max()),
            ParamAxis::V => (dom.y_min(), dom.y_max(), dom.x_min(), dom.x_max()),
        };
        let at_min = matches!(side, Boundary::UMin | Boundary::VMin);
        let inner = |lo: f64, hi: f64, axis: ParamAxis| {
            let mut k: Vec<f64> = self
                .knots(axis)
                .iter()
                .copied()
                .filter(|&k| lo < k && k < hi)
                .collect();
            k.dedup();
            k
        };
        let t_inner = inner(t_lo, t_hi, across);
        let (t0, t1) = if at_min {
            (t_lo, t_inner.first().copied().unwrap_or(t_hi))
        } else {
            (t_inner.last().copied().unwrap_or(t_lo), t_hi)
        };
        let side_t = if at_min { t_lo } else { t_hi };
        let pole = match along {
            ParamAxis::U => self.point([s_lo, side_t], [Approach::Above; 2])?,
            ParamAxis::V => self.point([side_t, s_lo], [Approach::Above; 2])?,
        };
        let mut cuts = vec![s_lo];
        cuts.extend(inner(s_lo, s_hi, along));
        cuts.push(s_hi);
        let mut out = Vec::with_capacity(cuts.len());
        for (&a, &b) in cuts.iter().zip(cuts.iter().skip(1)) {
            let uv = match along {
                ParamAxis::U => Extent2d::from_corners([a, t0].into(), [b, t1].into()),
                ParamAxis::V => Extent2d::from_corners([t0, a].into(), [t1, b].into()),
            }
            .ok_or_else(|| {
                fail(CollapseCause::Range {
                    axis: along,
                    range: [a, b],
                })
            })?;
            let form = self.bernstein_over(&uv)?;
            let e = Self::leaving(&form, along, at_min, pole)
                .ok_or_else(|| fail(CollapseCause::NotAPole { side }))?;
            out.push(Span { a, b, e });
        }
        Ok(out)
    }

    /// `E` from a piece's form: the partial across the side at the side, less the pole's
    /// part, as a form in the parameter along (negated at a max side, so it leaves).
    fn leaving(
        form: &crate::BernsteinForm<3>,
        along: ParamAxis,
        at_min: bool,
        pole: [f64; 3],
    ) -> Option<[Bernstein2; 3]> {
        let partial = |c: &Bernstein2| match along {
            ParamAxis::U => c.deriv_v(),
            ParamAxis::V => c.deriv_u(),
        };
        // The row (or column) at the side, as a polynomial along the side.
        let row = |c: &Bernstein2| -> Option<Vec<f64>> {
            let (du, dv) = c.degrees();
            let k = c.coefficients();
            match along {
                ParamAxis::U => {
                    let j = if at_min { 0 } else { dv };
                    (0..=du).map(|i| k.get(i * (dv + 1) + j).copied()).collect()
                }
                ParamAxis::V => {
                    let i = if at_min { 0 } else { du };
                    (0..=dv).map(|j| k.get(i * (dv + 1) + j).copied()).collect()
                }
            }
        };
        let sign = if at_min { 1.0 } else { -1.0 };
        let dw = match form.weight() {
            Some(w) => Some(row(&partial(w))?),
            None => None,
        };
        let mut out = Vec::with_capacity(3);
        for (c, p0) in form.coordinates().iter().zip(pole) {
            let mut r = row(&partial(c))?;
            if let Some(dw) = &dw {
                for (x, w) in r.iter_mut().zip(dw) {
                    *x -= p0 * w;
                }
            }
            let n = r.len().checked_sub(1)?;
            out.push(Bernstein2::new(n, 0, r.into_iter().map(|x| sign * x).collect()).ok()?);
        }
        out.try_into().ok()
    }
}

#[cfg(test)]
mod tests;
