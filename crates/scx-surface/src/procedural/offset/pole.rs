// Written for solidcorex. Apache-2.0.
//! The offset up to a pole of a NURBS base (PF971; the pin's `detect_pole`,
//! `shift_and_zero_pole`, `factored_reduced_normal`, `point_and_normal`,
//! `smooth_pole_boundary` and `RegularityForms::new_pole`, `offset/construction/sheets.rs`).
//!
//! A side of the net's domain whose control points are one point `A` (to the pin's
//! `gamma(32)`) is a pole: every iso-line across it starts at `A`, and `B_u x B_v` vanishes
//! there, so [`super::Def`] has no normal to move along. On the last span across the side (the
//! band) the base is `B = A + λ R`: `λ` is affine across, 0 on the side and 1 at the band's
//! other end (`λ_c = g`, `λ` constant along), and `R = (X - A W) / (λ W)` is a rational patch
//! with the base's weights whose numerators are the shifted net divided by `λ` exactly, row
//! by row across ([`Bernstein2::div_v1`]). From `B_u = λ R_u + λ_u R`, `B_v = λ R_v + λ_v R`,
//!
//! `B_u x B_v = λ m~`, `m~ = λ R_u x R_v + λ_v R_u x R + λ_u R x R_v`,
//!
//! so on the band the normal is `m~ / |m~|`, which on the side is the limit of the normals:
//! the pin's factored normal.
//!
//! That limit is one direction only where the leaving directions (`R` on the side) lie in one
//! plane, the pin's `smooth_pole_boundary`: its normal `n` from the widest pair of the rows'
//! leaving directions, every one within `gamma(64)` of the largest off it, `n` on the side of
//! the base's normal. A pole that is not smooth has no factor ([`poles`] leaves it out), and
//! the offset is refused there as before ([`ProceduralError::NoNormal`]).
//!
//! `R` is held in the frame `(e1, e2, n)`: `R = e1 P_x + e2 P_y + n λ Z`, its component along
//! `n` zero on the side and so divided by `λ` once more (the pin's rotation into the tangent
//! frame in `RegularityForms::new_pole`). The rows on the side that are set to zero before each
//! division are within the pin's tolerances of zero, so the factored surface is the base to
//! those roundings.
//!
//! # The fold check on the band
//!
//! With `a` the parameter along the side and `c` across it, `E F G` and `L' M' N'` (module
//! docs of [`super`]) of `B` carry powers of `λ`: `B_aa = λ R_aa`, `B_ac = λ R_ac + g R_a`,
//! `B_cc = λ R_cc + 2 g R_c`, `R_a . m~ = 0`, so
//!
//! ```text
//! E N' - 2 F M' + G L' = λ^3 (|R_a|^2 (λ R_cc + 2 g R_c) . m~
//!                             - 2 R_a . (λ R_c + g R) R_ac . m~ + |λ R_c + g R|^2 k),
//! L' N' - M'^2 = λ^4 (k (λ R_cc + 2 g R_c) . m~ - (R_ac . m~)^2),
//! ```
//!
//! with `k = R_aa . m~ / λ = [R_aa, R_a, R_c] + g [R_aa, R_a, R] / λ`. On a smooth pole the
//! fan is flat, `[R_aa, R_a, R]` vanishes on the side, and in the frame it is `λ` times
//! `det(e1, e2, n) (Z_aa P_a x P - Z_a P_aa x P + Z P_aa x P_a)` (`x` the plane's cross
//! product). So `Phi = λ^4 Phi~`, `Psi = λ^3 Psi~` with `Phi~`, `Psi~` the forms with `W~ = |m~|`
//! and the brackets above, both enclosed up to the side ([`Pole::shape`]). `λ > 0` inside the
//! band, so their signs are `Phi`'s and `Psi`'s.

use scx_algo::bernstein::Bernstein2;
use scx_num::certified::gamma;
use scx_num::eft::fma;
use scx_num::extent2d::Extent2d;
use scx_num::ring::Ring;
use scx_num::trig::{Ranged, Trig};
use scx_nurbs::Approach;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

use super::{Shape, cross, dot};

/// A smooth pole of a NURBS base and its factor over the band beside it (module docs).
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Pole {
    /// The direction across the side.
    across: ParamAxis,
    /// The band across: the last span before the side.
    band: (f64, f64),
    /// The side's parameter across.
    end: f64,
    /// `λ_c`: `1 / h` from a side at the low end, `-1 / h` from one at the high end.
    slope: f64,
    /// `e1, e2, n`.
    frame: [[f64; 3]; 3],
    /// `(P_x, P_y, Z)` over the band, the whole domain along.
    factor: NurbsSurface<3>,
}

/// The smooth poles of `net` (module docs).
pub(super) fn poles(net: &NurbsSurface<3>) -> Vec<Pole> {
    let mut out = Vec::new();
    for across in [ParamAxis::U, ParamAxis::V] {
        for high in [false, true] {
            if let Some(p) = Pole::at(net, across, high) {
                out.push(p);
            }
        }
    }
    out
}

/// `c / (1 - v)` along a row across (degree `q` in `v`), the side at `v = 1` where `high` and
/// at `v = 0` otherwise; the side's coefficient must be zero.
fn divided(row: Vec<f64>, high: bool) -> Option<Bernstein2> {
    let q = row.len().checked_sub(1)?;
    let f = Bernstein2::new(0, q, row).ok()?;
    if high {
        f.div_v1()
    } else {
        f.flip_v().div_v1().map(|g| g.flip_v())
    }
}

/// `sum c_k v_k` of the vectors `v_k`.
fn combine<T: Ring>(terms: &[(T, [T; 3])]) -> [T; 3] {
    let mut out = [T::lift(0.0); 3];
    for &(c, v) in terms {
        for (o, x) in out.iter_mut().zip(v) {
            *o = *o + c * x;
        }
    }
    out
}

fn length(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

impl Pole {
    /// The pole on the side of `net` at the `high` or low end of `across`, if that side is one
    /// point and smooth.
    #[allow(clippy::too_many_lines)]
    fn at(net: &NurbsSurface<3>, across: ParamAxis, high: bool) -> Option<Self> {
        let kv = net.knot_vector(across);
        let (lo, hi) = kv.ends();
        let breaks: Vec<f64> = kv.breakpoints().map(|(t, _)| t).collect();
        let (band, end) = if high {
            ((breaks.iter().rev().copied().find(|&t| t < hi)?, hi), hi)
        } else {
            ((lo, breaks.iter().copied().find(|&t| t > lo)?), lo)
        };
        let h = band.1 - band.0;
        if !(h > 0.0 && h.is_finite()) {
            return None;
        }
        let slope = if high { -1.0 / h } else { 1.0 / h };
        let dom = net.domain();
        let uv = match across {
            ParamAxis::U => Extent2d::from_bounds(band.0, dom.y_min(), band.1, dom.y_max()),
            ParamAxis::V => Extent2d::from_bounds(dom.x_min(), band.0, dom.x_max(), band.1),
        }?;
        let piece = net.restrict(&uv).ok()?;
        let q = piece.degree(across);
        let pts = piece.weighted_points().unwrap_or_else(|| piece.points());
        let ws = piece.weights();
        let (rows, cols) = (pts.nrows(), pts.ncols());
        let (n_along, n_across) = match across {
            ParamAxis::U => (cols, rows),
            ParamAxis::V => (rows, cols),
        };
        if q == 0 || n_across != q + 1 {
            return None;
        }
        let index = |k: usize, j: usize| match across {
            ParamAxis::U => (j, k),
            ParamAxis::V => (k, j),
        };
        let at = |k: usize, j: usize| -> Option<([f64; 3], f64)> {
            let (i, jj) = index(k, j);
            let p = *pts.get(i, jj)?;
            let w = ws.map_or(Some(1.0), |w| w.get(i, jj).copied())?;
            (w > 0.0 && w.is_finite() && p.iter().all(|x| x.is_finite())).then_some((p, w))
        };
        let side = if high { q } else { 0 };
        // The pole: a unit weight's point where there is one, as the pin's `detect_pole`.
        let row = (0..n_along)
            .map(|k| at(k, side))
            .collect::<Option<Vec<_>>>()?;
        let (pr, wr) = row
            .iter()
            .copied()
            .find(|&(_, w)| w == 1.0)
            .or_else(|| row.first().copied())?;
        let apex = pr.map(|x| x * (1.0 / wr));
        if !apex.iter().all(|x| x.is_finite()) {
            return None;
        }
        for &(p, w) in &row {
            for (pc, cc) in p.into_iter().zip(apex) {
                let tol = gamma(32) * (pc.abs() + cc.abs() * w) + f64::MIN_POSITIVE;
                if fma(-cc, w, pc).abs() > tol {
                    return None;
                }
            }
        }
        // `Q = (X - A W) / λ` along each row across, the side's coefficient set to zero (the
        // pin's `shift_and_zero_pole`), as its three coordinates of degree `q - 1`.
        let mut quotients: Vec<[Bernstein2; 3]> = Vec::with_capacity(n_along);
        for k in 0..n_along {
            let cells = (0..=q).map(|j| at(k, j)).collect::<Option<Vec<_>>>()?;
            let coordinate = |c: usize| -> Option<Bernstein2> {
                let shifted = cells
                    .iter()
                    .enumerate()
                    .map(|(j, &(p, w))| {
                        if j == side {
                            Some(0.0)
                        } else {
                            Some(fma(-*apex.get(c)?, w, *p.get(c)?))
                        }
                    })
                    .collect::<Option<Vec<_>>>()?;
                divided(shifted, high)
            };
            quotients.push([coordinate(0)?, coordinate(1)?, coordinate(2)?]);
        }
        // The leaving directions: `Q` on the side.
        let on_side = if high { q - 1 } else { 0 };
        let leaving: Vec<[f64; 3]> = quotients
            .iter()
            .map(|c| c.each_ref().map(|f| f.coefficients().get(on_side).copied()))
            .map(|c| match c {
                [Some(x), Some(y), Some(z)] => Some([x, y, z]),
                _ => None,
            })
            .collect::<Option<_>>()?;
        // The plane of the fan (the pin's `smooth_pole_boundary`): the widest pair's normal.
        let mut widest = ([0.0; 3], 0.0_f64);
        for (i, &a) in leaving.iter().enumerate() {
            for &b in leaving.iter().skip(i + 1) {
                let c = cross(a, b);
                let l = length(c);
                if l > widest.1 {
                    widest = (c, l);
                }
            }
        }
        if !(widest.1 > 0.0 && widest.1.is_finite()) {
            return None;
        }
        let n = widest.0.map(|x| x / widest.1);
        let largest = leaving.iter().map(|&v| length(v)).fold(0.0_f64, f64::max);
        let off = leaving
            .iter()
            .map(|&v| dot(v, n).abs())
            .fold(0.0_f64, f64::max);
        if off > gamma(64) * largest + f64::MIN_POSITIVE {
            return None;
        }
        // A frame on the plane: `e1` square to `n` and to the axis `n` leans least along.
        let [ax, ay, az] = n.map(f64::abs);
        let axis = if ax <= ay && ax <= az {
            [1.0, 0.0, 0.0]
        } else if ay <= az {
            [0.0, 1.0, 0.0]
        } else {
            [0.0, 0.0, 1.0]
        };
        let e1 = cross(n, axis);
        let e1 = e1.map(|x| x / length(e1));
        let e2 = cross(n, e1);
        // `P_x`, `P_y` and `Z` along each row, each written in degree `q` with the weights.
        let along = |f: &Bernstein2| f.elevate(0, q).ok();
        let mut cells: Vec<Option<[f64; 3]>> = vec![None; rows * cols];
        for (kk, qc) in quotients.iter().enumerate() {
            let at_j = |j: usize| -> [f64; 3] {
                qc.each_ref()
                    .map(|f| f.coefficients().get(j).copied().unwrap_or(f64::NAN))
            };
            let proj = |e: [f64; 3]| -> Vec<f64> { (0..q).map(|j| dot(at_j(j), e)).collect() };
            let px = along(&Bernstein2::new(0, q - 1, proj(e1)).ok()?)?;
            let py = along(&Bernstein2::new(0, q - 1, proj(e2)).ok()?)?;
            let mut qz = proj(n);
            let z = if q == 1 {
                Bernstein2::new(0, q, vec![0.0; q + 1]).ok()?
            } else {
                if let Some(c) = qz.get_mut(on_side) {
                    *c = 0.0;
                }
                along(&divided(qz, high)?)?
            };
            for j in 0..=q {
                let (i, jj) = index(kk, j);
                let get = |f: &Bernstein2| f.coefficients().get(j).copied();
                if let (Some(x), Some(y), Some(zz)) = (get(&px), get(&py), get(&z))
                    && let Some(cell) = cells.get_mut(i * cols + jj)
                {
                    *cell = Some([x, y, zz]);
                }
            }
        }
        let cells: Vec<[f64; 3]> = cells.into_iter().collect::<Option<_>>()?;
        let homogeneous = Net::new(rows, cols, cells).ok()?;
        let (ku, kv) = (
            piece.knot_vector(ParamAxis::U).clone(),
            piece.knot_vector(ParamAxis::V).clone(),
        );
        let factor = match ws {
            Some(w) => NurbsSurface::from_homogeneous(ku, kv, homogeneous, w.clone()).ok()?,
            None => NurbsSurface::new(ku, kv, homogeneous, None).ok()?,
        };
        let mut pole = Self {
            across,
            band,
            end,
            slope,
            frame: [e1, e2, n],
            factor,
        };
        // `n` on the base's normal's side: `m~` on the side, at the middle of each span along,
        // the largest of them read (the pin's widest patch).
        let mut best = ([0.0; 3], 0.0_f64);
        let along_axis = match across {
            ParamAxis::U => ParamAxis::V,
            ParamAxis::V => ParamAxis::U,
        };
        let spans: Vec<f64> = pole
            .factor
            .knot_vector(along_axis)
            .breakpoints()
            .map(|(t, _)| t)
            .collect();
        for s in spans.windows(2) {
            let &[a, b] = s else { continue };
            let mid = 0.5 * (a + b);
            let uv = match across {
                ParamAxis::U => [end, mid],
                ParamAxis::V => [mid, end],
            };
            let into = if high {
                Approach::Below
            } else {
                Approach::Above
            };
            let side = match across {
                ParamAxis::U => [into, Approach::Above],
                ParamAxis::V => [Approach::Above, into],
            };
            let m = pole.normal_at(uv, side);
            let l = length(m);
            if l > best.1 && l.is_finite() {
                best = (m, l);
            }
        }
        if best.1.is_nan() || best.1 <= 0.0 {
            return None;
        }
        let align = dot(best.0, n);
        if align.abs() < 0.5 * best.1 {
            return None;
        }
        if align < 0.0 {
            pole.flip()?;
        }
        Some(pole)
    }

    /// `n` turned, and `Z` with it: `R` is kept.
    fn flip(&mut self) -> Option<()> {
        let [e1, e2, n] = self.frame;
        self.frame = [e1, e2, n.map(|x| -x)];
        let turned = self.factor.points().map(|p| [p[0], p[1], -p[2]]);
        self.factor = self.factor.with_points(turned).ok()?;
        Some(())
    }

    /// `m~` at a point, in `f64`.
    fn normal_at(&self, uv: [f64; 2], side: [Approach; 2]) -> [f64; 3] {
        use crate::procedural::dual::D1;
        let r = self.factor.point_over([D1::u(uv[0]), D1::v(uv[1])], side);
        let c = match self.across {
            ParamAxis::U => D1::u(uv[0]),
            ParamAxis::V => D1::v(uv[1]),
        };
        let l = self.lambda(c);
        self.reduced(
            r.map(|x| x.v),
            r.map(|x| x.du),
            r.map(|x| x.dv),
            [l.v, l.du, l.dv],
        )
    }

    /// The direction across the side.
    pub(super) const fn across(&self) -> ParamAxis {
        self.across
    }

    /// The factor `(P_x, P_y, Z)` over the band.
    pub(super) const fn factor(&self) -> &NurbsSurface<3> {
        &self.factor
    }

    /// `λ` at the parameter across `c`.
    pub(super) fn lambda<T: Ring>(&self, c: T) -> T {
        (c - T::lift(self.end)) * T::lift(self.slope)
    }

    /// Whether the band holds the box `uv` (the base's uv), a point on the band's inner end
    /// read on the band's side.
    pub(super) fn holds<T: Ranged>(&self, uv: [T; 2], side: [Approach; 2]) -> bool {
        let (c, s) = match self.across {
            ParamAxis::U => (uv[0], side[0]),
            ParamAxis::V => (uv[1], side[1]),
        };
        let (lo, hi) = c.ends();
        if !(self.band.0 <= lo && hi <= self.band.1) {
            return false;
        }
        let high = self.end == self.band.1;
        // The inner end alone: the piece the side picks there.
        if lo == hi {
            if high && lo == self.band.0 {
                return s == Approach::Above;
            }
            if !high && lo == self.band.1 {
                return s == Approach::Below;
            }
        }
        true
    }

    /// `x e1 + y e2 + z n`.
    fn world<T: Ring>(&self, [x, y, z]: [T; 3]) -> [T; 3] {
        let [e1, e2, n] = self.frame.map(|e| e.map(T::lift));
        combine(&[(x, e1), (y, e2), (z, n)])
    }

    /// `m~ = λ R_u x R_v + λ_v R_u x R + λ_u R x R_v` from the factor's `(P_x, P_y, Z)` and its
    /// partials and `[λ, λ_u, λ_v]`, in any ring (module docs).
    pub(super) fn reduced<T: Ring>(
        &self,
        r: [T; 3],
        ru: [T; 3],
        rv: [T; 3],
        [l, lu, lv]: [T; 3],
    ) -> [T; 3] {
        let big = self.world([r[0], r[1], l * r[2]]);
        let bu = self.world([ru[0], ru[1], l * ru[2] + lu * r[2]]);
        let bv = self.world([rv[0], rv[1], l * rv[2] + lv * r[2]]);
        let a = cross(bu, bv);
        let b = cross(bu, big);
        let c = cross(big, bv);
        combine(&[(l, a), (lv, b), (lu, c)])
    }

    /// The fold check's quantities divided by their powers of `λ` (module docs), from the
    /// factor's `(P_x, P_y, Z)` and its partials `[r, r_u, r_v, r_uu, r_uv, r_vv]` and `λ`.
    pub(super) fn shape<T: Trig>(&self, j: [[T; 3]; 6], l: T, d: f64) -> Shape<T> {
        let [r, ru, rv, ruu, ruv, rvv] = j;
        let (ra, rc, raa, rac, rcc, sigma) = match self.across {
            ParamAxis::V => (ru, rv, ruu, ruv, rvv, 1.0),
            ParamAxis::U => (rv, ru, rvv, ruv, ruu, -1.0),
        };
        let g = T::lift(self.slope);
        let two = T::lift(2.0);
        let big = self.world([r[0], r[1], l * r[2]]);
        let ba = self.world([ra[0], ra[1], l * ra[2]]);
        let bc = self.world([rc[0], rc[1], l * rc[2] + g * r[2]]);
        let baa = self.world([raa[0], raa[1], l * raa[2]]);
        let bac = self.world([rac[0], rac[1], l * rac[2] + g * ra[2]]);
        let bcc = self.world([rcc[0], rcc[1], l * rcc[2] + two * g * rc[2]]);
        let (x, y) = (cross(ba, bc), cross(ba, big));
        let m = combine(&[(l, x), (g, y)]);
        let w2 = dot(m, m);
        let flat = |a: [T; 3], b: [T; 3]| a[0] * b[1] - a[1] * b[0];
        let [e1, e2, n] = self.frame.map(|e| e.map(T::lift));
        let det = dot(e1, cross(e2, n));
        let fan = raa[2] * flat(ra, r) - ra[2] * flat(raa, r) + r[2] * flat(raa, ra);
        let k = dot(baa, cross(ba, bc)) + g * det * fan;
        // `B_c` and `B_cc` over `λ^0` and `λ^1`.
        let along_c = combine(&[(l, bc), (g, big)]);
        let ncc = dot(combine(&[(l, bcc), (two * g, bc)]), m);
        let mac = dot(bac, m);
        let mean = T::lift(sigma)
            * (dot(ba, ba) * ncc - two * dot(ba, along_c) * mac + dot(along_c, along_c) * k);
        let gauss = k * ncc - mac.sqr();
        let w = w2.sqrt();
        let d = T::lift(d);
        Shape {
            w2,
            phi: w2.sqr() - d * w * mean + d.sqr() * gauss,
            psi: w2 * w - d * mean / two,
            mean,
            gauss,
        }
    }
}
