// Written for solidcorex. Apache-2.0.
//! The Gⁿ section's control points over a span of spine parameters, as series in the spine
//! parameter (row `BL3b`): the feet's jets and the equal-area weight, each enclosed at every
//! `t` of the span, so a Gⁿ span is certified as the others are.
//!
//! The feet's jets of [`super::super::section`]'s `feet.rs` (each foot's curve as the ball
//! shrinks, `F_i(1 + e) = sum_k c_ik e^k`) are found there by a chord iteration in a series
//! in `e` at one station. Here the same iteration runs in the ring `R` of series in `e`
//! whose coefficients are [`Ser`]s in the spine parameter: the surface formulas of the
//! analytic kinds are polynomial or rational in `(u, v)` ([`Cylinder::eval`] and the others
//! take any ring), so they run unchanged on `R`; the station's Jacobian `J0` is a matrix of
//! `Ser`s, inverted by cofactors, so each pass fixes one more coefficient of `e` at every `t`
//! of the span, as it does at a point. Every operation is the point formula run on
//! intervals, so each coefficient (in `e` and in the spine parameter) encloses the exact one
//! at every `t`. The weight's series along the parameter is `weight_series` of the cosine
//! between the radii (`SectionMemo::weight_series`: the equal-area root proved over the
//! span's half angles and the pin's `sm_GnInvert` over intervals).
//!
//! NURBS and procedural supports have no formula over `R` and are [`Fail::NoSeries`]; so is
//! a section whose fullness is not equal area (its weight is a different solve).

// `!(x < 0.0)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use scx_num::ring::Ring;
use scx_num::trig::Ranged;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;

use super::ser::{D1, Ser};
use super::{Hom, Solved, station};
use crate::Surface;
use crate::blend::section::SectionMemo;
use crate::blend::section::form::form_in;
use crate::blend::section::tay::{Tay, tay_sqrt_with};
use crate::blend::{Blend, Fullness, Section};

/// The coefficients of `e` kept: `e^0` to `e^4`, what the form of order 4 takes.
const E: usize = 5;
/// A series in `e` whose coefficients are series in the spine parameter.
type R = Tay<Ser, E>;
type V = Vec3<R>;

/// Why a span has no series.
pub(super) enum Fail {
    /// A support has no formula over `R`, or the section is not the equal-area one.
    NoSeries,
    /// The enclosures were too wide: bisect.
    Over,
}

fn lifted(v: Vec3<Ser>) -> V {
    Vec3::new(R::constant(v.x), R::constant(v.y), R::constant(v.z))
}

/// The point and the unit normal on the side `sign` of `s` at `x + (du, dv)`, `du` and `dv`
/// series in `e` with no constant term; `None` for a kind with no formula over `R` or where
/// the box leaves the home piece.
fn offset(s: &Surface, near: Point2, sign: f64, at: [Ser; 2], du: &R, dv: &R) -> Option<(V, V)> {
    if !station::in_piece(s, near, at[0].value(), at[1].value()) {
        return None;
    }
    let (u, v) = (R::constant(at[0]) + *du, R::constant(at[1]) + *dv);
    let (u, v) = (D1::variable(u, 0), D1::variable(v, 1));
    let p: [D1<R>; 3] = match s {
        Surface::Plane(k) => k.eval(u, v, near).to_array(),
        Surface::Cylinder(k) => k.eval(u, v, near).to_array(),
        Surface::Cone(k) => k.eval(u, v, near).to_array(),
        Surface::Sphere(k) => k.eval(u, v, near).to_array(),
        Surface::Torus(k) => k.eval(u, v, near).to_array(),
        Surface::Nurbs(_) | Surface::Procedural(_) => return None,
    };
    let [x, y, z] = p;
    let (pt, su, sv) = (
        Vec3::new(x.f, y.f, z.f),
        Vec3::new(x.u, y.u, z.u),
        Vec3::new(x.v, y.v, z.v),
    );
    let n = su.cross(sv);
    let k = R::lift(sign) / tay_sqrt_with(&n.dot(n), Ser::sqrt);
    Some((pt, n * k))
}

/// The determinant of the 3 x 3 matrix `m` with row `skip_r` and column `skip_c` of the
/// 4 x 4 removed.
fn minor(m: &[[Ser; 4]; 4], skip_r: usize, skip_c: usize) -> Ser {
    let rows: Vec<usize> = (0..4).filter(|&r| r != skip_r).collect();
    let cols: Vec<usize> = (0..4).filter(|&c| c != skip_c).collect();
    let at = |i: usize, j: usize| -> Ser {
        rows.get(i)
            .zip(cols.get(j))
            .and_then(|(&r, &c)| m.get(r).and_then(|row| row.get(c)))
            .copied()
            .unwrap_or_else(Ser::undefined)
    };
    at(0, 0) * (at(1, 1) * at(2, 2) - at(1, 2) * at(2, 1))
        - at(0, 1) * (at(1, 0) * at(2, 2) - at(1, 2) * at(2, 0))
        + at(0, 2) * (at(1, 0) * at(2, 1) - at(1, 1) * at(2, 0))
}

/// The inverse of a 4 x 4 matrix of series by cofactors; `None` where the determinant's
/// value may hold zero or a coefficient is not finite.
fn inverse(m: &[[Ser; 4]; 4]) -> Option<[[Ser; 4]; 4]> {
    let mut det = Ser::lift(0.0);
    for c in 0..4 {
        let sign = if c % 2 == 0 { 1.0 } else { -1.0 };
        det = det + Ser::lift(sign) * m.first()?.get(c).copied()? * minor(m, 0, c);
    }
    let v = det.value();
    if !(v.lo > 0.0 || v.hi < 0.0) {
        return None;
    }
    let mut out = [[Ser::lift(0.0); 4]; 4];
    for (i, row) in out.iter_mut().enumerate() {
        for (j, x) in row.iter_mut().enumerate() {
            // inverse[i][j] = cofactor[j][i] / det
            let sign = if (i + j) % 2 == 0 { 1.0 } else { -1.0 };
            *x = Ser::lift(sign) * minor(m, j, i) / det;
        }
    }
    out.iter().flatten().all(Ser::is_finite).then_some(out)
}

/// Whether the blend's Gⁿ section has a series at all: equal area, on supports the ring has
/// formulas for.
pub(super) fn has_series(blend: &Blend) -> bool {
    let kinds = blend
        .supports()
        .iter()
        .all(|s| !matches!(s.surface(), Surface::Nurbs(_) | Surface::Procedural(_)));
    kinds
        && matches!(
            blend.section(),
            Section::Smooth {
                fullness: Fullness::EqualArea,
                ..
            }
        )
}

/// The homogeneous control points of the Gⁿ section of order `n` over the span the series
/// `sol` is about, relative to the origin `o`, each coefficient enclosing the exact one at
/// every `t` of the span.
pub(super) fn controls(
    blend: &Blend,
    n: usize,
    sol: &Solved,
    o: Vec3,
    memo: &mut SectionMemo,
) -> Result<Vec<Hom<Ser>>, Fail> {
    if !has_series(blend) {
        return Err(Fail::NoSeries);
    }
    let [s1, s2] = blend.supports();
    let [h1, h2] = sol.homes;
    let (g1, g2) = (s1.side().sign(), s2.side().sign());
    let [u1, v1, u2, v2] = sol.x;
    let (a1, a2) = ([u1, v1], [u2, v2]);
    let (c, d) = sol.spine;
    let (cs, ds) = (lifted(c), lifted(d));
    let r = sol.feet.r;

    // J0 by columns in (u1, v1, u2, v2): the e^1 coefficient of each offset point along one
    // parameter, the first three rows the points' difference, the fourth the first foot's
    // component along the spine
    let x = R::of_terms(Ser::lift(0.0), Ser::lift(1.0));
    let o_r = R::zero();
    let mut jac = [[Ser::lift(0.0); 4]; 4];
    for k in 0..4 {
        let (du, dv) = if k % 2 == 0 { (x, o_r) } else { (o_r, x) };
        let (surface, near, sign, at, by) = if k < 2 {
            (s1.surface(), h1, g1, a1, 1.0)
        } else {
            (s2.surface(), h2, g2, a2, -1.0)
        };
        let (p, m) = offset(surface, near, sign, at, &du, &dv).ok_or(Fail::NoSeries)?;
        let w = p + m * R::constant(r);
        let g = Vec3::new(w.x.at(1), w.y.at(1), w.z.at(1));
        let h = if k < 2 { g.dot(d) } else { Ser::lift(0.0) };
        let col = [
            Ser::lift(by) * g.x,
            Ser::lift(by) * g.y,
            Ser::lift(by) * g.z,
            h,
        ];
        for (row, val) in jac.iter_mut().zip(col) {
            if let Some(slot) = row.get_mut(k) {
                *slot = val;
            }
        }
    }
    let inv = inverse(&jac).ok_or(Fail::Over)?;

    // the chord iteration: each pass fixes one more coefficient of `e`
    let tau_r = R::of_terms(r, r);
    let mut delta = [R::zero(); 4];
    for _ in 1..E {
        let [da, db, dc, dd] = delta;
        let (p1, m1) = offset(s1.surface(), h1, g1, a1, &da, &db).ok_or(Fail::NoSeries)?;
        let (p2, m2) = offset(s2.surface(), h2, g2, a2, &dc, &dd).ok_or(Fail::NoSeries)?;
        let v1p = p1 + m1 * tau_r;
        let g = v1p - (p2 + m2 * tau_r);
        let h = (v1p - cs).dot(ds);
        let f = [g.x, g.y, g.z, h];
        for (di, row) in delta.iter_mut().zip(&inv) {
            let mut step = R::zero();
            for (&a, &fj) in row.iter().zip(&f) {
                step = step + R::constant(a) * fj;
            }
            *di = *di - step;
            di.set(0, Ser::lift(0.0));
        }
    }
    let [da, db, dc, dd] = delta;
    let (p1, _) = offset(s1.surface(), h1, g1, a1, &da, &db).ok_or(Fail::NoSeries)?;
    let (p2, _) = offset(s2.surface(), h2, g2, a2, &dc, &dd).ok_or(Fail::NoSeries)?;
    let jet = |p: &V, shift: bool| -> [Vec3<Ser>; E] {
        core::array::from_fn(|k| {
            let q = Vec3::new(p.x.at(k), p.y.at(k), p.z.at(k));
            if k == 0 && shift {
                q - Vec3::new(Ser::lift(o.x), Ser::lift(o.y), Ser::lift(o.z))
            } else {
                q
            }
        })
    };
    let (c1, c2) = (jet(&p1, true), jet(&p2, true));
    if !c1
        .iter()
        .chain(&c2)
        .all(|v| [v.x, v.y, v.z].iter().all(Ser::is_finite))
    {
        return Err(Fail::Over);
    }

    // the weight's series along the spine parameter, from the cosine between the radii (the normals' dot product, free of the feet's travel)
    let [m1, m2] = sol.feet.m;
    let cos = m1.dot(m2);
    let ws = memo.weight_series(n, cos.c).ok_or(Fail::Over)?;
    let form = form_in(n, Ser::of(ws));
    let [fa, fb] = &form.g;
    let mut out = Vec::with_capacity(form.w.len());
    for (j, &wj) in form.w.iter().enumerate() {
        let mut p = Vec3::new(Ser::lift(0.0), Ser::lift(0.0), Ser::lift(0.0));
        for (gk, ck) in fa.iter().zip(&c1).chain(fb.iter().zip(&c2)) {
            let g = gk.get(j).copied().ok_or(Fail::Over)?;
            p = p + *ck * g;
        }
        let h: Hom<Ser> = [p.x, p.y, p.z, wj];
        if !h.iter().all(Ser::is_finite) {
            return Err(Fail::Over);
        }
        out.push(h);
    }
    Ok(out)
}
