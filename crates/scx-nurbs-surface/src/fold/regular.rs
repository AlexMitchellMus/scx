// Written for solidcorex. Apache-2.0.
// After solidcore at 08ddd4cd09: `solidcore-kernel/src/offset/construction/sheets.rs`
// (`certify_regular` at distance 0: `RegularityForms`, `own_frame`, `reduced_normal_bounded`,
// `certify_regular_on`'s subdivision), as `solidcore-kernel/src/sweep/skin_ends.rs`'s
// `leave_regular` calls it.
// Upstream record (verbatim from the first): Offset-sheet construction for B-spline faces:
// certified offset nets and their regularity.
// Changes: only distance 0, where the forms are the squared reduced normal `X'^2` and its
// square (the curvature terms carry the factor `d` and vanish); the pole factor is the
// surface's ([`crate::PoleFactor`], found once on the net, not on each Bezier patch); no fold
// witness (at distance 0 the middle of `Q` is never below 0, so the pin never looks for one).

//! A certified test that a surface has no zero normal (the pin's `certify_regular` at
//! distance 0, which a loft whose ends turn or stretch must pass: `leave_regular`).
//!
//! **What is proved.** Over every Bezier patch of the surface (its knot spans) the reduced
//! normal `N'` (`P_u × P_v`, or `w P_u × P_v − w_v P_u × P − w_u P × P_v` for a rational
//! patch, `A_u × A_v = w N'`) does not vanish: every Bernstein coefficient of
//! `X'^2 = N' · N'`, less its running error bound, is above 0, and so is every coefficient of
//! `X'^4` past `gamma(8)` of itself. A patch not proved whole is quartered (its forms split,
//! not formed again), the quarter with the least middle first, until [`MAX_REGULARITY_PATCHES`]
//! patches have been examined; past that the answer is [`Regularity::NotCertified`].
//!
//! **Beside a pole.** On a smooth pole's band ([`crate::PoleFactor`]) `N'` vanishes on the
//! side, so the patch there is read from the factor: with `H = (P_x, P_y, λ Z)` the factor's
//! numerators in its frame (`R = H / W`), `W^3 m~ = λ N'_H + W (λ_v H_u x H + λ_u H x H_v)`,
//! `N'_H` the reduced normal of `H` with the weights `W`, and `X'^2 = M . M` for that `M`.
//! `λ > 0` inside the band and `W > 0`, so `M` vanishes nowhere exactly where `S_u x S_v`
//! does not inside the band and its limit on the side is not zero. The factor's numerators
//! carry [`crate::PoleFactor::residual`] in their bounds. A collapsed side that is not smooth
//! has no factor, and its patch is not certified, as before.
//!
//! **How.** Each patch's net is moved by the middle of its points' box first (`P − c w`, one
//! fused multiply-add per coefficient, `gamma(1)` of the moved net), so the forms' rounding
//! follows the patch's size, not its distance from the origin. The Bezier extraction's own
//! rounding is not counted, as the pin does not.
//!
//! | solidcore at the pin (`sheets.rs`) | here |
//! |---|---|
//! | `certify_regular(k, s, 0.0, None)`, `Regularity::{Regular, NotCertified}` | [`NurbsSurface::certify_regular`], [`Regularity`] |
//! | `RegularityForms::{new, certified, middle, quarters}` at `d = 0` | `Forms` |
//! | `own_frame`, `reduced_normal_bounded` | `own_frame`, `reduced_normal` |
//! | `MAX_REGULARITY_PATCHES` | [`MAX_REGULARITY_PATCHES`] |
//! | `detect_pole`, `RegularityForms::new_pole` at `d = 0` | [`NurbsSurface::pole_factors`], `Forms::new_pole` |

use scx_algo::bernstein::{Bernstein2, Bounded, Bounded3, Half, MAX_DEGREE, Poly3};
use scx_num::certified::gamma;
use scx_num::eft::fma;
use scx_num::extent2d::Extent2d;

use crate::{BernsteinForm, NurbsSurface, ParamAxis, PoleFactor, Result};

/// The most patches [`NurbsSurface::certify_regular`] examines.
pub const MAX_REGULARITY_PATCHES: usize = 20_000;

/// The answer of [`NurbsSurface::certify_regular`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Regularity {
    /// The normal vanishes nowhere on the surface.
    Regular,
    /// Not proved within [`MAX_REGULARITY_PATCHES`] patches, or a patch's forms are not
    /// finite.
    NotCertified,
}

/// `x > 0` (false for NaN).
fn positive(x: f64) -> bool {
    x > 0.0
}

/// The forms of one patch at distance 0: `x2 = X'^2` and `q0 = X'^4`.
struct Forms {
    q0: Bounded,
    x2: Bounded,
}

impl Forms {
    /// The forms of the patch with homogeneous numerators `p` and weight `w`.
    fn new(p: &[Bernstein2], w: Option<&Bernstein2>) -> Option<Self> {
        let (p, w) = own_frame(p, w)?;
        let n = reduced_normal(&p, w.as_ref())?;
        let x2 = n.dot(&n).ok()?;
        let q0 = x2.mul(&x2).ok()?;
        Some(Self { q0, x2 })
    }

    /// The forms of a patch on `pole`'s band from the factor's form over it, `M` for `N'`
    /// (module docs).
    fn new_pole(form: &BernsteinForm<3>, pole: &PoleFactor) -> Option<Self> {
        let [x, y, z] = form.coordinates() else {
            return None;
        };
        let bounded = |f: &Bernstein2| -> Option<Bounded> {
            let err = gamma(1) * f.max_abs_coefficient() + pole.residual() + f64::MIN_POSITIVE;
            err.is_finite().then(|| Bounded { f: f.clone(), err })
        };
        // `λ` over the patch: 0 on the side, 1 at the band's other end, `λ_c = g`.
        let high = pole.end() == pole.band().1;
        let (ends, g) = if high {
            (vec![1.0, 0.0], -1.0)
        } else {
            (vec![0.0, 1.0], 1.0)
        };
        let lam = match pole.across() {
            ParamAxis::U => Bernstein2::new(1, 0, ends),
            ParamAxis::V => Bernstein2::new(0, 1, ends),
        };
        let lam = Bounded::exact(lam.ok()?);
        let h = Poly3::new(bounded(x)?, bounded(y)?, bounded(z)?.mul(&lam).ok()?);
        let w = form.weight().cloned().map(Bounded::exact);
        let n = reduced_normal(&h, w.as_ref())?;
        let turn = match pole.across() {
            ParamAxis::V => h.deriv_u().cross(&h).ok()?,
            ParamAxis::U => h.cross(&h.deriv_v()).ok()?,
        };
        let turn = match &w {
            Some(w) => turn.mul_each(w).ok()?,
            None => turn,
        };
        let m = n.mul_each(&lam).ok()?.add(&turn.scale(g)).ok()?;
        let x2 = m.dot(&m).ok()?;
        let q0 = x2.mul(&x2).ok()?;
        Some(Self { q0, x2 })
    }

    /// `X'^2 > 0` and `X'^4 > 0` over the whole patch, from their coefficients.
    fn certified(&self) -> bool {
        if !(self.q0.is_finite() && self.x2.is_finite()) {
            return false;
        }
        if !positive(self.x2.f.min_coefficient() - self.x2.err) {
            return false;
        }
        let q0_min = self.q0.f.min_coefficient() - self.q0.err;
        q0_min > gamma(8) * q0_min.abs() + f64::MIN_POSITIVE
    }

    /// `X'^4` at the patch's middle.
    fn middle(&self) -> f64 {
        self.q0.f.eval(0.5, 0.5)
    }

    fn quarters(&self) -> [Self; 4] {
        let r = |u: Half, v: Half| Self {
            q0: self.q0.quarter(u, v),
            x2: self.x2.quarter(u, v),
        };
        [
            r(Half::Lower, Half::Lower),
            r(Half::Upper, Half::Lower),
            r(Half::Lower, Half::Upper),
            r(Half::Upper, Half::Upper),
        ]
    }
}

/// The forms of one patch of the offset by `d` (the pin's `RegularityForms::new`):
/// `Q = q0 - X q1` with `X = sqrt(x2)`, `x2 = X'^2`, `q0 = X'^4 + d^2 w^2 K'` and
/// `q1 = d H'`, where `H' = E' n'' + G' l'' - 2 F' m''`, `K' = l'' n'' - m''^2`,
/// `E' = A_u . A_u`, ..., `l'' = (P_uu w - w_uu P) . N'`, ... (module docs of the pin's
/// `sheets.rs`: `Q` has the sign of `(1 - k1 d)(1 - k2 d)`).
struct OffsetForms {
    q0: Bounded,
    q1: Bounded,
    x2: Bounded,
}

impl OffsetForms {
    /// The forms of the patch with homogeneous numerators `p` and weight `w`, offset by `d`
    /// along `S_u x S_v`.
    fn new(p: &[Bernstein2], w: Option<&Bernstein2>, d: f64) -> Option<Self> {
        let (p, w) = own_frame(p, w)?;
        let w = w.as_ref();
        let (pu, pv) = (p.deriv_u(), p.deriv_v());
        let (au, av) = match w {
            None => (pu, pv),
            Some(w) => (
                pu.mul_each(w)
                    .ok()?
                    .sub(&p.mul_each(&w.deriv_u()).ok()?)
                    .ok()?,
                pv.mul_each(w)
                    .ok()?
                    .sub(&p.mul_each(&w.deriv_v()).ok()?)
                    .ok()?,
            ),
        };
        let ax = reduced_normal(&p, w)?;
        let x2 = ax.dot(&ax).ok()?;
        let second = |pdd: Bounded3, wdd: Option<Bounded>| -> Option<Bounded> {
            let v = match (w, wdd) {
                (Some(w), Some(wdd)) => pdd.mul_each(w).ok()?.sub(&p.mul_each(&wdd).ok()?).ok()?,
                _ => pdd,
            };
            v.dot(&ax).ok()
        };
        let l = second(p.deriv_u().deriv_u(), w.map(|w| w.deriv_u().deriv_u()))?;
        let m = second(p.deriv_u().deriv_v(), w.map(|w| w.deriv_u().deriv_v()))?;
        let n = second(p.deriv_v().deriv_v(), w.map(|w| w.deriv_v().deriv_v()))?;
        let e1 = au.dot(&au).ok()?;
        let f1 = au.dot(&av).ok()?;
        let g1 = av.dot(&av).ok()?;
        let h = e1
            .mul(&n)
            .ok()?
            .add(&g1.mul(&l).ok()?)
            .ok()?
            .add_scaled(&f1.mul(&m).ok()?, -2.0)
            .ok()?;
        let k = l.mul(&n).ok()?.sub(&m.mul(&m).ok()?).ok()?;
        let w2 = match w {
            Some(w) => w.mul(w).ok()?,
            None => Bounded::exact(Bernstein2::constant(1.0)),
        };
        // `d^2 w^2 K'` as `d (d w^2 K')`, each product with `d` counted.
        let q0 = x2
            .mul(&x2)
            .ok()?
            .add_scaled(&w2.mul(&k).ok()?.scale(d), d)
            .ok()?;
        let q1 = h.scale(d);
        Some(Self { q0, q1, x2 })
    }

    /// `Q > 0` over the whole patch (the pin's `RegularityForms::certified`): from the
    /// forms' ranges, else from the tangent bound of the root.
    fn certified(&self) -> bool {
        if !(self.q0.is_finite() && self.q1.is_finite() && self.x2.is_finite()) {
            return false;
        }
        let x2_min = self.x2.f.min_coefficient() - self.x2.err;
        if !positive(x2_min) {
            return false;
        }
        let x_max = (self.x2.f.max_coefficient() + self.x2.err).sqrt();
        let x_min = x2_min.sqrt();
        let q1_max = self.q1.f.max_coefficient() + self.q1.err;
        // `- X q1 >= - X_max q1_max` where `q1` may be positive, `- X_min q1_max` where not.
        let worst = if q1_max > 0.0 {
            x_max * q1_max
        } else {
            x_min * q1_max
        };
        let q0_min = self.q0.f.min_coefficient() - self.q0.err;
        if q0_min - worst > gamma(8) * (q0_min.abs() + worst.abs()) + f64::MIN_POSITIVE {
            return true;
        }
        self.tangent_certified()
    }

    /// `Q > 0` from one polynomial where `q1 >= 0` (the pin's `tangent_certified`): the
    /// root lies under its tangent at `c^2`, `X <= (x2 + c^2) / (2c)`, so
    /// `Q >= R = q0 - q1 (x2 + c^2) / (2c)`, `c` the root at the patch's middle; `R`'s least
    /// coefficient, less its rounding bound and the tangent's rounding slack, above 0.
    fn tangent_certified(&self) -> bool {
        if self.q1.f.min_coefficient() - self.q1.err < 0.0 {
            return false;
        }
        if self.middle() <= self.q0.err {
            return false;
        }
        let ((pu, pv), (xu, xv)) = (self.q1.f.degrees(), self.x2.f.degrees());
        if pu + xu > MAX_DEGREE || pv + xv > MAX_DEGREE {
            return false;
        }
        let c = self.x2.f.eval(0.5, 0.5).sqrt();
        if !positive(c) || !c.is_finite() {
            return false;
        }
        let scale = 0.5 / c;
        let Ok(up) = self
            .x2
            .add_scaled(&Bounded::exact(Bernstein2::constant(1.0)), c * c)
        else {
            return false;
        };
        let Ok(t) = self.q1.mul(&up) else {
            return false;
        };
        let Ok(r) = self.q0.add_scaled(&t, -scale) else {
            return false;
        };
        if !(r.f.coefficients().iter().all(|x| x.is_finite()) && r.err.is_finite()) {
            return false;
        }
        let slack = gamma(2) * scale * (t.f.max_abs_coefficient() + t.err);
        let least = r.f.min_coefficient();
        least - r.err - slack > gamma(4) * (least.abs() + r.err + slack) + f64::MIN_POSITIVE
    }

    /// `Q` at the patch's middle.
    fn middle(&self) -> f64 {
        let x = self.x2.f.eval(0.5, 0.5).max(0.0).sqrt();
        self.q0.f.eval(0.5, 0.5) - x * self.q1.f.eval(0.5, 0.5)
    }

    fn quarters(&self) -> [Self; 4] {
        let r = |u: Half, v: Half| Self {
            q0: self.q0.quarter(u, v),
            q1: self.q1.quarter(u, v),
            x2: self.x2.quarter(u, v),
        };
        [
            r(Half::Lower, Half::Lower),
            r(Half::Upper, Half::Lower),
            r(Half::Lower, Half::Upper),
            r(Half::Upper, Half::Upper),
        ]
    }
}

/// The patch moved by minus the middle of its points' box: `P − c w` (`P − c` polynomial),
/// each coefficient one fused multiply-add, bounded by `gamma(1)` of the moved net; the
/// weight exact. `None` for a weight that is not positive or a point that is not finite.
fn own_frame(p: &[Bernstein2], w: Option<&Bernstein2>) -> Option<(Bounded3, Option<Bounded>)> {
    let [px, py, pz] = p else {
        return None;
    };
    let ws: Vec<f64> = match w {
        Some(w) => w.coefficients().to_vec(),
        None => vec![1.0; px.coefficients().len()],
    };
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for (i, &wi) in ws.iter().enumerate() {
        if !positive(wi) || !wi.is_finite() {
            return None;
        }
        for (k, c) in [px, py, pz].into_iter().enumerate() {
            let x = c.coefficients().get(i).copied().unwrap_or(f64::NAN) / wi;
            if !x.is_finite() {
                return None;
            }
            if let (Some(l), Some(h)) = (lo.get_mut(k), hi.get_mut(k)) {
                *l = l.min(x);
                *h = h.max(x);
            }
        }
    }
    let moved = |c: &Bernstein2, k: usize| -> Option<Bounded> {
        let mid = match (lo.get(k), hi.get(k)) {
            (Some(&l), Some(&h)) => 0.5 * l + 0.5 * h,
            _ => 0.0,
        };
        let coefficients = c
            .coefficients()
            .iter()
            .zip(&ws)
            .map(|(&x, &wi)| fma(-mid, wi, x))
            .collect();
        let (du, dv) = c.degrees();
        let f = Bernstein2::new(du, dv, coefficients).ok()?;
        let size = f.max_abs_coefficient();
        let err = if size.is_finite() {
            gamma(1) * size + f64::MIN_POSITIVE
        } else {
            f64::INFINITY
        };
        Some(Bounded { f, err })
    };
    Some((
        Poly3::new(moved(px, 0)?, moved(py, 1)?, moved(pz, 2)?),
        w.cloned().map(Bounded::exact),
    ))
}

/// The reduced normal `N'` of the net `p` with weights `w`, with error bounds.
fn reduced_normal(p: &Bounded3, w: Option<&Bounded>) -> Option<Bounded3> {
    let (pu, pv) = (p.deriv_u(), p.deriv_v());
    let n = pu.cross(&pv).ok()?;
    match w {
        None => Some(n),
        Some(w) => {
            let a = n.mul_each(w).ok()?;
            let b = pu.cross(p).ok()?.mul_each(&w.deriv_v()).ok()?;
            let c = p.cross(&pv).ok()?.mul_each(&w.deriv_u()).ok()?;
            a.sub(&b).ok()?.sub(&c).ok()
        }
    }
}

impl NurbsSurface<3> {
    /// Whether the surface's normal vanishes nowhere (see the module): it neither folds to
    /// a cusp nor turns over. [`Regularity::NotCertified`] where that is not proved.
    ///
    /// # Errors
    ///
    /// Those of [`NurbsSurface::bernstein_over`].
    pub fn certify_regular(&self) -> Result<Regularity> {
        let spans = |axis| -> Vec<f64> {
            self.knot_vector(axis)
                .breakpoints()
                .map(|(k, _)| k)
                .collect()
        };
        let (us, vs) = (spans(ParamAxis::U), spans(ParamAxis::V));
        let poles = self.pole_factors();
        let mut stack: Vec<(f64, Forms)> = Vec::new();
        for u in us.windows(2) {
            for v in vs.windows(2) {
                let (&[u0, u1], &[v0, v1]) = (u, v) else {
                    continue;
                };
                let Some(b) = Extent2d::from_bounds(u0, v0, u1, v1) else {
                    continue;
                };
                if !(u0 < u1 && v0 < v1) {
                    continue;
                }
                let on_band = |p: &&PoleFactor| match p.across() {
                    ParamAxis::U => p.band() == (u0, u1),
                    ParamAxis::V => p.band() == (v0, v1),
                };
                let forms = if let Some(p) = poles.iter().find(on_band) {
                    Forms::new_pole(&p.factor().bernstein_over(&b)?, p)
                } else {
                    let form = self.bernstein_over(&b)?;
                    Forms::new(form.coordinates(), form.weight())
                };
                let Some(forms) = forms else {
                    return Ok(Regularity::NotCertified);
                };
                stack.push((forms.middle(), forms));
            }
        }
        let mut examined = 0usize;
        while let Some((_, forms)) = stack.pop() {
            examined += 1;
            if forms.certified() {
                continue;
            }
            if examined > MAX_REGULARITY_PATCHES {
                return Ok(Regularity::NotCertified);
            }
            let mut quarters: Vec<(f64, Forms)> = forms
                .quarters()
                .into_iter()
                .map(|q| (q.middle(), q))
                .collect();
            // The least middle first: a zero is met before the budget runs out along it.
            quarters.sort_by(|a, b| b.0.total_cmp(&a.0));
            stack.extend(quarters);
        }
        Ok(Regularity::Regular)
    }
}

impl NurbsSurface<3> {
    /// Whether the offset of the surface by `d` along `S_u x S_v` is regular over `over`
    /// (the pin's `certify_regular(k, s, d, Some(box))`): `(1 - k1 d)(1 - k2 d) > 0` proved
    /// on every Bezier patch of the box, quartering a patch not proved, the least middle
    /// first, up to [`MAX_REGULARITY_PATCHES`] patches. [`Regularity::NotCertified`] past
    /// that, for a patch on a pole's band (the pin's factored forms at a distance are not
    /// ported: the offset's own fold check reads the band from the factor), and for forms
    /// that are not finite. No fold is looked for: where `Q` is negative the budget runs
    /// out.
    ///
    /// # Errors
    ///
    /// Those of [`NurbsSurface::bernstein_over`].
    pub fn certify_offset_regular(&self, d: f64, over: Extent2d) -> Result<Regularity> {
        let spans = |axis, lo: f64, hi: f64| -> Vec<f64> {
            let mut c = vec![lo];
            c.extend(
                self.knot_vector(axis)
                    .breakpoints()
                    .map(|(k, _)| k)
                    .filter(|&k| lo < k && k < hi),
            );
            c.push(hi);
            c
        };
        let (lo, hi) = (over.min(), over.max());
        let (us, vs) = (
            spans(ParamAxis::U, lo.x, hi.x),
            spans(ParamAxis::V, lo.y, hi.y),
        );
        let poles = self.pole_factors();
        let mut stack: Vec<(f64, OffsetForms)> = Vec::new();
        for u in us.windows(2) {
            for v in vs.windows(2) {
                let (&[u0, u1], &[v0, v1]) = (u, v) else {
                    continue;
                };
                if !(u0 < u1 && v0 < v1) {
                    continue;
                }
                let Some(b) = Extent2d::from_bounds(u0, v0, u1, v1) else {
                    continue;
                };
                let on_band = |p: &PoleFactor| {
                    let (a, z) = p.band();
                    match p.across() {
                        ParamAxis::U => u0 < z && a < u1,
                        ParamAxis::V => v0 < z && a < v1,
                    }
                };
                if poles.iter().any(on_band) {
                    return Ok(Regularity::NotCertified);
                }
                let form = self.bernstein_over(&b)?;
                let Some(forms) = OffsetForms::new(form.coordinates(), form.weight(), d) else {
                    return Ok(Regularity::NotCertified);
                };
                stack.push((forms.middle(), forms));
            }
        }
        let mut examined = 0usize;
        while let Some((_, forms)) = stack.pop() {
            examined += 1;
            if forms.certified() {
                continue;
            }
            if examined > MAX_REGULARITY_PATCHES {
                return Ok(Regularity::NotCertified);
            }
            let mut quarters: Vec<(f64, OffsetForms)> = forms
                .quarters()
                .into_iter()
                .map(|q| (q.middle(), q))
                .collect();
            quarters.sort_by(|a, b| b.0.total_cmp(&a.0));
            stack.extend(quarters);
        }
        Ok(Regularity::Regular)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_nurbs::KnotVector;

    use crate::Net;

    /// A bilinear patch: the square `[0, 1]²` scaled by `a` along `x`.
    fn square(a: f64, z: [f64; 4]) -> NurbsSurface<3> {
        let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(
            2,
            2,
            vec![
                [0.0, 0.0, z[0]],
                [0.0, 1.0, z[1]],
                [a, 0.0, z[2]],
                [a, 1.0, z[3]],
            ],
        )
        .unwrap();
        NurbsSurface::new(k.clone(), k, net, None).unwrap()
    }

    #[test]
    fn a_flat_square_and_a_saddle_are_regular() {
        assert_eq!(
            square(1.0, [0.0; 4]).certify_regular().unwrap(),
            Regularity::Regular
        );
        assert_eq!(
            square(2.0, [0.0, 1.0, 1.0, 0.0]).certify_regular().unwrap(),
            Regularity::Regular
        );
    }

    /// A patch collapsed to a line (its `x` scale 0) has no normal anywhere.
    #[test]
    fn a_patch_with_no_normal_is_not_certified() {
        assert_eq!(
            square(0.0, [0.0; 4]).certify_regular().unwrap(),
            Regularity::NotCertified
        );
    }

    /// A bowtie (the corners `(1, 0)` and `(1, 1)` swapped) turns over along a line: its
    /// normal vanishes there and the budget runs out along it.
    #[test]
    fn a_patch_that_turns_over_is_not_certified() {
        let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(
            2,
            2,
            vec![
                [0.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [1.0, 1.0, 0.0],
                [1.0, 0.0, 0.0],
            ],
        )
        .unwrap();
        let s = NurbsSurface::new(k.clone(), k, net, None).unwrap();
        assert_eq!(s.certify_regular().unwrap(), Regularity::NotCertified);
    }

    /// A quarter of the cylinder of radius 5 about `z` (its normal `S_u x S_v` outward):
    /// moved out by any distance, or in by less than its radius, it is regular; in by more
    /// it folds, and is not certified. A plane is regular at any distance.
    #[test]
    fn a_cylinder_offset_is_regular_short_of_its_axis() {
        use crate::pole_factor::tests::rational;
        let h = core::f64::consts::FRAC_1_SQRT_2;
        let quarter = rational(
            2,
            1,
            &[
                &[([5.0, 0.0, 0.0], 1.0), ([5.0, 0.0, 10.0], 1.0)],
                &[([5.0, 5.0, 0.0], h), ([5.0, 5.0, 10.0], h)],
                &[([0.0, 5.0, 0.0], 1.0), ([0.0, 5.0, 10.0], 1.0)],
            ],
        );
        let all = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let part = Extent2d::from_bounds(0.25, 0.1, 0.75, 0.6).unwrap();
        for d in [4.9, 4.0, 1.0, -4.0, -4.9, -40.0] {
            for over in [all, part] {
                assert_eq!(
                    quarter.certify_offset_regular(-d, over).unwrap(),
                    Regularity::Regular,
                    "in by {d}"
                );
            }
        }
        for d in [5.1, 6.0, 50.0] {
            assert_eq!(
                quarter.certify_offset_regular(-d, all).unwrap(),
                Regularity::NotCertified,
                "in by {d}"
            );
        }
        for d in [-100.0, 3.0, 100.0] {
            assert_eq!(
                square(1.0, [0.0; 4])
                    .certify_offset_regular(d, all)
                    .unwrap(),
                Regularity::Regular
            );
        }
    }

    /// The pin's smooth polar cap is regular up to its pole (its normal there is the limit),
    /// also turned over (`u` and `v` swapped, the pole across `u`); a cone's apex is not
    /// (the pin's `sharp_cone_pole_is_not_falsely_certified`).
    #[test]
    fn a_smooth_pole_is_regular_and_a_sharp_one_is_not() {
        use crate::pole_factor::tests::{cone, polar_cap, rational};
        let cap = polar_cap();
        assert_eq!(cap.certify_regular().unwrap(), Regularity::Regular);
        let (pts, ws) = (cap.points(), cap.weights().unwrap());
        let rows: Vec<Vec<([f64; 3], f64)>> = (0..3)
            .map(|j| {
                (0..3)
                    .map(|i| (*pts.get(i, j).unwrap(), *ws.get(i, j).unwrap()))
                    .collect()
            })
            .collect();
        let rows: Vec<&[([f64; 3], f64)]> = rows.iter().map(Vec::as_slice).collect();
        assert_eq!(
            rational(2, 2, &rows).certify_regular().unwrap(),
            Regularity::Regular
        );
        assert_eq!(cone().certify_regular().unwrap(), Regularity::NotCertified);
    }
}
