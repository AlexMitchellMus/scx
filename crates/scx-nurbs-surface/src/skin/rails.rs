// Written for solidcorex. Apache-2.0.
//! The rail steps of [`super::skin_strips`], on homogeneous points `(w x, w y, w z, w)`: the
//! pin's tests and adjustments around rails (`srf_adv::p5` with `p4::adjust_weight_scale`,
//! `p4::merge_knot_vectors` and `crv_adv::p2::Curve::reparam_end_weights`), with the pin's
//! tolerances, each named where it is defined.

use scx_num::fmath::powf;
use scx_nurbs::{KnotVector, NurbsCurve};

use super::strips::H;

/// The pin's `NL_MTOL` (`MODEL_TOL`): its model-space tolerance, used here for a section's end
/// on a rail, a strip's C1 match with a rail, the colinearity of three points in space, and
/// the translation of a skin whose rails' end tangents pass through the origin.
pub(super) const MODEL_TOL: f64 = 1.0e-7;

/// The pin's `NL_WTOL` (`WEIGHT_TOL`): weights closer than this are equal.
pub(super) const WEIGHT_TOL: f64 = 1.0e-3;

/// The pin's `NL_PTOL` (`PTOL`): its parameter-space tolerance.
pub(super) const PTOL: f64 = 1.0e-12;

/// The pin's `NL_ZCTL` (`ZERO_COEFFICIENT_TOL`): a squared sine below this is parallel.
pub(super) const ZCTL: f64 = 1.0e-12;

type V3 = [f64; 3];

pub(super) fn euclid(h: H) -> V3 {
    [h[0] / h[3], h[1] / h[3], h[2] / h[3]]
}

fn drop_w(h: H) -> V3 {
    [h[0], h[1], h[2]]
}

fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn times(s: f64, a: V3) -> V3 {
    [s * a[0], s * a[1], s * a[2]]
}

fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

pub(super) fn length(a: V3) -> f64 {
    dot(a, a).sqrt()
}

pub(super) fn distance(a: V3, b: V3) -> f64 {
    length(sub(a, b))
}

/// `a` with its length, `None` for a zero or not finite length (the pin's `normalize`).
fn unit(a: V3) -> Option<(V3, f64)> {
    let l = length(a);
    (l > 0.0 && l.is_finite()).then(|| (times(1.0 / l, a), l))
}

/// The distance of `p` from the segment `ab` (the pin's `dist_pt_line_seg_tol` with
/// [`MODEL_TOL`]): from the midpoint when `a` and `b` are within the tolerance.
fn distance_to_segment(p: V3, a: V3, b: V3) -> f64 {
    let ab = distance(a, b);
    if ab < MODEL_TOL {
        return distance(p, times(0.5, add(a, b)));
    }
    let (ba, pa, bp) = (sub(b, a), sub(p, a), sub(b, p));
    let (dap, dbp) = (dot(pa, ba), dot(bp, ba));
    if dap >= 0.0 && dbp >= 0.0 {
        length(cross(pa, ba)) / ab
    } else if dap < 0.0 {
        distance(p, a)
    } else if dbp < 0.0 {
        distance(p, b)
    } else {
        f64::NAN
    }
}

/// Whether `q` lies on the segment `pr` within twice [`MODEL_TOL`], in space (the pin's
/// `cpts_are_colinear` in three dimensions).
pub(super) fn colinear_3d(p: H, q: H, r: H) -> bool {
    distance_to_segment(euclid(q), euclid(p), euclid(r)) <= 2.0 * MODEL_TOL
}

/// Whether `q - p` and `r - q` are parallel in the homogeneous coordinates without the weight
/// (the pin's `cpts_are_colinear` "in four dimensions": a squared sine below [`ZCTL`]).
pub(super) fn colinear_4d(p: H, q: H, r: H) -> bool {
    let (Some((a, _)), Some((b, _))) = (
        unit(sub(drop_w(q), drop_w(p))),
        unit(sub(drop_w(r), drop_w(q))),
    ) else {
        return false;
    };
    let d = dot(a, a) * dot(b, b) - dot(a, b) * dot(a, b);
    d.abs() < ZCTL
}

/// The midpoint of the closest points of the lines `p1 + t v1` and `p2 + t v2`, `None` when
/// they are parallel or a direction is zero (the pin's unbounded `isect_line_line`).
fn closest(p1: V3, v1: V3, p2: V3, v2: V3) -> Option<V3> {
    let (v1, _) = unit(v1)?;
    let (v2, _) = unit(v2)?;
    let p21 = sub(p2, p1);
    let (a00, a01, a11) = (dot(v1, v1), dot(v1, v2), dot(v2, v2));
    let (b0, b1) = (dot(v1, p21), dot(v2, p21));
    let den = a00 * a11 - a01 * a01;
    if den.abs() < ZCTL {
        return None;
    }
    let alpha = (b0 * a11 - b1 * a01) / den;
    let beta = (b0 * a01 - b1 * a00) / den;
    let out = times(
        0.5,
        add(add(p1, times(alpha, v1)), add(p2, times(beta, v2))),
    );
    out.iter().all(|x| x.is_finite()).then_some(out)
}

/// The new weight of `r` and the scale along `q - r` that make the homogeneous polygon
/// `p - q - r` G1 (the pin's `adjust_weight_scale`), `None` where a line intersection fails.
fn weight_scale(p: H, q: H, r: H) -> Option<(f64, f64)> {
    let (pe, wp) = (euclid(p), p[3]);
    let (qe, wq) = (euclid(q), q[3]);
    let (ps, qs, rs) = (drop_w(p), drop_w(q), drop_w(r));
    let (wr, bs) = if (wp - wq).abs() < WEIGHT_TOL {
        (0.5 * (wp + wq), sub(times(2.0, qs), ps))
    } else {
        let wr = wq * wq / wp;
        (wr, closest(times(wr, qe), sub(qe, pe), ps, sub(qs, ps))?)
    };
    let ds = closest(qs, sub(rs, qs), [0.0; 3], bs)?;
    let (d1, d2) = (distance(qs, ds), distance(qs, rs));
    let f = d1 / d2;
    f.is_finite().then_some((wr, f))
}

/// The line `to` moved toward `from` and reweighted so that `p - q - r` is G1 in homogeneous
/// space, `to[pick]` taking the new weight (the pin's `adjust_line`). `None` where
/// [`weight_scale`] fails.
pub(super) fn adjust_line(p: H, q: H, r: H, from: &[H], to: &mut [H], pick: usize) -> Option<()> {
    let (wa, f) = weight_scale(p, q, r)?;
    for (t, a) in to.iter_mut().zip(from) {
        for (x, y) in t.iter_mut().zip(a) {
            *x = (1.0 - f) * y + f * *x;
        }
    }
    let s = wa / to.get(pick)?[3];
    for t in to.iter_mut() {
        for x in t.iter_mut() {
            *x *= s;
        }
    }
    Some(())
}

/// The knots to insert into `r` and into `s` (both of degree `p`, with the same ends within
/// [`PTOL`]) to make them one knot vector (the pin's `merge_knot_vectors`); interior knots
/// within `PTOL` times the domain of each other are the same knot. `None` when the ends
/// differ or the knots do not compare.
pub(super) fn merge_knots(r: &[f64], s: &[f64], p: usize) -> Option<(Vec<f64>, Vec<f64>)> {
    let (mr, ms) = (r.len().checked_sub(1)?, s.len().checked_sub(1)?);
    let at = |k: &[f64], i: usize| k.get(i).copied();
    if (at(r, 0)? - at(s, 0)?).abs() > PTOL || (at(r, mr)? - at(s, ms)?).abs() > PTOL {
        return None;
    }
    let tol = PTOL * (at(r, mr)? - at(r, 0)?);
    let (mut xr, mut xs) = (Vec::new(), Vec::new());
    let (mut i, mut j) = (p + 1, p + 1);
    let inside = |i: usize, m: usize| i + p < m;
    let run = |k: &[f64], i: &mut usize, m: usize| -> Option<usize> {
        let first = *i;
        while inside(*i, m) && at(k, *i)? == at(k, *i + 1)? {
            *i += 1;
        }
        Some(*i - first + 1)
    };
    while inside(i, mr) || inside(j, ms) {
        if i > mr || j > ms {
            return None;
        }
        let (ri, sj) = (at(r, i)?, at(s, j)?);
        if (ri - sj).abs() < tol {
            let mult_r = run(r, &mut i, mr)?;
            let mult_s = run(s, &mut j, ms)?;
            for _ in mult_r..mult_s {
                xr.push(at(s, j)?);
            }
            for _ in mult_s..mult_r {
                xs.push(at(r, i)?);
            }
            i += 1;
            j += 1;
        } else if ri < sj {
            let mult = run(r, &mut i, mr)?;
            xs.extend(core::iter::repeat_n(at(r, i)?, mult));
            i += 1;
        } else if ri > sj {
            let mult = run(s, &mut j, ms)?;
            xr.extend(core::iter::repeat_n(at(s, j)?, mult));
            j += 1;
        } else {
            return None;
        }
    }
    Some((xr, xs))
}

/// `c` reparametrised by a Möbius map so that its end weights are `w0` and `wn`, its domain
/// kept (the pin's `Curve::reparam_end_weights`): the domain is taken to `[0, 1]`, the
/// weights divided by `prod_j (g u_(i+j) + d)` with `g = wn' - w0'`, `d = w0'`
/// (`w' = (w / w_end)^(1 / p)`), the knots mapped by `wn' u / (g u + d)` and the domain taken
/// back. `None` when the map is degenerate (`wn' w0' < PTOL`) or a division fails.
pub(super) fn end_weights(c: &NurbsCurve<4>, w0: f64, wn: f64) -> Option<NurbsCurve<4>> {
    let kv = c.knot_vector();
    let p = kv.degree();
    let (a, b) = kv.ends();
    let unit_knots = to_interval(kv.knots(), p, 0.0, 1.0);
    let pts = c.points();
    let (first, last) = (pts.first()?, pts.last()?);
    let e = 1.0 / p as f64;
    let (v0, vn) = (powf(first[3] / w0, e), powf(last[3] / wn, e));
    let (alf, gam, del) = (vn, vn - v0, v0);
    if alf * del < PTOL {
        return None;
    }
    let n = pts.len() - 1;
    let mut out = Vec::with_capacity(pts.len());
    for (i, q) in pts.iter().enumerate() {
        let unit = q.map(|x| x * (1.0 / q[3]));
        let w = if i == 0 {
            w0
        } else if i == n {
            wn
        } else {
            let mut f = 1.0;
            for j in 1..=p {
                f *= gam * unit_knots.get(i + j)? + del;
            }
            let w = q[3] / f.abs();
            if !w.is_finite() {
                return None;
            }
            w
        };
        let mut h = unit.map(|x| x * w);
        h[3] = w;
        out.push(h);
    }
    let mapped: Vec<f64> = unit_knots
        .iter()
        .map(|&u| alf * u / (gam * u + del))
        .collect();
    if mapped.iter().any(|u| !u.is_finite()) {
        return None;
    }
    let back = to_interval(&mapped, p, a, b);
    NurbsCurve::new(KnotVector::new(p, back).ok()?, out, None).ok()
}

/// The knots of degree `p` taken affinely onto `[c, d]`, the end knots set to the new ends
/// exactly; unchanged when they end there already (the pin's `reparam_to_interval`).
fn to_interval(k: &[f64], p: usize, c: f64, d: f64) -> Vec<f64> {
    let (Some(&a), Some(&b)) = (k.first(), k.last()) else {
        return k.to_vec();
    };
    if a == c && b == d {
        return k.to_vec();
    }
    let m = k.len() - 1;
    let f = (d - c) / (b - a);
    k.iter()
        .enumerate()
        .map(|(i, &u)| {
            if i <= p {
                c
            } else if i + p >= m {
                d
            } else {
                f * (u - a) + c
            }
        })
        .collect()
}

/// `h` with its point moved by `t` (the pin's `CPoint::translate`: `((x / w) + t) w`).
pub(super) fn translated(h: H, t: V3) -> H {
    let w = h[3];
    [
        (h[0] / w + t[0]) * w,
        (h[1] / w + t[1]) * w,
        (h[2] / w + t[2]) * w,
        w,
    ]
}

/// The longest Euclidean control point of `c`, the first of equally long ones (the pin's
/// `max_pos_vector`).
pub(super) fn longest(c: &NurbsCurve<4>) -> Option<V3> {
    let mut best: Option<(V3, f64)> = None;
    for &h in c.points() {
        let p = euclid(h);
        let l = length(p);
        if best.is_none_or(|(_, m)| l > m) {
            best = Some((p, l));
        }
    }
    best.map(|(p, _)| p)
}
