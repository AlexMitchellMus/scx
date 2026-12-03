// Written for solidcorex. Apache-2.0.
//! The Coons patch of four curves and its net (module docs of `patch`).

use scx_brep::op::Cx;
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_nurbs::{CompatibleCurves, KnotVector, NurbsCurve};
use scx_nurbs_surface::NurbsSurface;

use super::{CoonsFaces, H, PatchError, PatchSide, defect, held, looped, side_bound, target};
use crate::Made;
use crate::face::{Bound, face};

/// The Coons patch bounded by the four `sides`, which meet end to end round one loop in
/// the order given, each running either way: one face over the whole of a NURBS surface
/// whose sides are the curves (module docs of the `patch` module), and for each curve the
/// proved bound of its distance from the patch.
///
/// The patch's `v = 0` side is `sides[0]`, its `u = 1` side `sides[1]`, its `v = 1` side
/// `sides[2]` and its `u = 0` side `sides[3]`.
///
/// # Errors
///
/// [`PatchError::Refused`] for a gap between two sides past the zone (with the join and its
/// distance), a side whose ends meet, or an interval not finite or past its curve;
/// [`PatchError::Unsupported`] for a side with no exact NURBS form, or rational sides whose
/// blended weights are not all positive; [`PatchError::Compatible`] where the forms cannot be
/// made compatible exactly; [`PatchError::Exhausted`] and [`PatchError::Stopped`] from the
/// certificates; [`PatchError::Make`] where the face's constructor refuses.
pub fn coons(sides: &[PatchSide; 4], cx: &mut Cx<'_>) -> Result<Made<CoonsFaces>, PatchError> {
    let mut budget = cx.budget();
    let made = coons_within(sides, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    made
}

/// [`coons`] under the caller's `budget`.
#[allow(clippy::too_many_arguments)]
fn coons_within(
    sides: &[PatchSide; 4],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<CoonsFaces>, PatchError> {
    let stop = cx.stop;
    patch(sides, None, cx, budget, stop)
}

/// A chamfer's Coons patch of the four `sides` (the pin's `coons_chamfer`, its Mixed
/// corner's faces): [`coons`], except where `sides[1]` and `sides[2]` lie in one plane `W`
/// (every homogeneous control point within `wall` of it), the wall the corner's face runs
/// into, and the patch's corner `(0, 0)` is off `W` by more than `wall`. There the patch is
/// blended across `v` by `phi(v)`, `sides[3]`'s homogeneous distance from `W` over the
/// corner's, in place of `1 - v`, so its homogeneous distance from `W` is `phi(v)` times
/// `sides[0]`'s (to the sides' distance from `W`): the patch stays on the corner's side of
/// `W` where `sides[0]` and `sides[3]` do, read off their control points.
///
/// # Errors
///
/// As [`coons`].
pub fn coons_chamfer(
    sides: &[PatchSide; 4],
    wall: Length,
    cx: &mut Cx<'_>,
) -> Result<Made<CoonsFaces>, PatchError> {
    let mut budget = cx.budget();
    let made = coons_chamfer_within(sides, wall, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    made
}

/// [`coons_chamfer`] under the caller's `budget`.
#[allow(clippy::too_many_arguments)]
fn coons_chamfer_within(
    sides: &[PatchSide; 4],
    wall: Length,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<CoonsFaces>, PatchError> {
    let stop = cx.stop;
    patch(sides, Some(wall.mm()), cx, budget, stop)
}

/// [`coons`], or [`coons_chamfer`] with its wall's tolerance.
fn patch(
    sides: &[PatchSide; 4],
    wall: Option<f64>,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Made<CoonsFaces>, PatchError> {
    let doc = *cx.doc;
    let zone = doc.resolution().zone().mm();
    let work = looped(sides, zone)?;
    let [s0, s1, s2, s3] = work.as_slice() else {
        return Err(defect("four sides"));
    };
    let (b, r) = (&s0.work, &s1.work);
    let (t, l) = (
        super::unit(&s2.work.reversed())?,
        super::unit(&s3.work.reversed())?,
    );
    let w = match wall {
        Some(tol) => plane_of(b, r, &t, &l, tol)?,
        None => None,
    };
    let surface = match w {
        Some(w) => net_toward(b, r, &t, &l, &w)?,
        None => net(b, r, &t, &l)?,
    };
    let accuracy = target(doc)?;
    let corners = [
        Point2::new(0.0, 0.0),
        Point2::new(1.0, 0.0),
        Point2::new(1.0, 1.0),
        Point2::new(0.0, 1.0),
    ];
    let mut bounds = Vec::with_capacity(4);
    for (k, side) in work.iter().enumerate() {
        let (Some(&a), Some(&b)) = (corners.get(k), corners.get((k + 1) % 4)) else {
            return Err(defect("a side's corners"));
        };
        bounds.push(side_bound(
            &surface,
            side,
            [0.0, 1.0],
            [a, b],
            accuracy,
            budget,
            stop,
        )?);
    }
    let sides: [_; 4] = bounds.try_into().map_err(|_| defect("four certificates"))?;
    let domain = surface.domain();
    let made = face(&held(surface), &Bound::Box(domain), cx)?;
    Ok(Made {
        body: made.body,
        faces: CoonsFaces {
            face: made.faces,
            sides,
        },
    })
}

/// The Greville abscissae of a knot vector: `(k_(i+1) + ... + k_(i+p)) / p`.
fn greville(kv: &KnotVector) -> Result<Vec<f64>, PatchError> {
    let p = kv.degree();
    let k = kv.knots();
    let n = kv.point_count();
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let s: f64 = k
            .get(i + 1..=i + p)
            .ok_or(defect("a Greville abscissa's knots"))?
            .iter()
            .sum();
        out.push(s / p as f64);
    }
    // The ends exactly, so the corner rows are the sides themselves.
    if let Some(f) = out.first_mut() {
        *f = 0.0;
    }
    if let Some(l) = out.last_mut() {
        *l = 1.0;
    }
    Ok(out)
}

/// `(1 - x) a + x b`.
fn lerp(a: H, b: H, x: f64) -> H {
    let mut out = [0.0; 4];
    for ((o, p), q) in out.iter_mut().zip(a).zip(b) {
        *o = (1.0 - x) * p + x * q;
    }
    out
}

/// The two curves compatible: their shared knot vector and each one's control points.
fn pair(a: &NurbsCurve<4>, b: &NurbsCurve<4>) -> Result<(KnotVector, [Vec<H>; 2]), PatchError> {
    let both =
        CompatibleCurves::from_curves(&[a.clone(), b.clone()]).map_err(PatchError::Compatible)?;
    let (kv, mut points, _) = both.into_parts();
    let n = kv.point_count();
    if points.len() != 2 * n {
        return Err(defect("two compatible curves' points"));
    }
    let second = points.split_off(n);
    Ok((kv, [points, second]))
}

/// The wall `W` of [`coons_chamfer`] as the homogeneous distance from it over the corner
/// `(0, 0)`'s, where `t` and `r` lie in it within `tol` and that corner is off it by more:
/// the plane through `t`'s ends and `b`'s end.
fn plane_of(
    b: &NurbsCurve<4>,
    r: &NurbsCurve<4>,
    t: &NurbsCurve<4>,
    l: &NurbsCurve<4>,
    tol: f64,
) -> Result<Option<impl Fn(H) -> f64>, PatchError> {
    let first = |c: &NurbsCurve<4>| c.points().first().copied();
    let last = |c: &NurbsCurve<4>| c.points().last().copied();
    let (Some(a), Some(v), Some(p), Some(x)) = (last(b), first(t), last(t), first(l)) else {
        return Err(defect("the sides' ends"));
    };
    let o = super::project(p);
    let n = (super::project(v) - o).cross(super::project(a) - o);
    let len = n.length();
    let h = move |q: H| {
        (n.x * (q[0] - q[3] * o.x) + n.y * (q[1] - q[3] * o.y) + n.z * (q[2] - q[3] * o.z)) / len
    };
    let on = |c: &NurbsCurve<4>| {
        c.points()
            .iter()
            .all(|q| q[3] > 0.0 && (h(*q) / q[3]).abs() <= tol)
    };
    let hx = h(x);
    if !(len > 0.0 && on(t) && on(r) && (hx / x[3]).abs() > tol) {
        return Ok(None);
    }
    Ok(Some(move |q: H| h(q) / hx))
}

/// [`net`] blended across `v` by `phi`, `l`'s homogeneous distance from the wall over the
/// corner's (`phi` of a homogeneous point; [`coons_chamfer`]): `phi (b - its chord) +
/// (1 - phi) (t - its chord) + (1 - u) l + u r`. `phi` is linear in `l`'s homogeneous points,
/// so its coefficients on the shared basis are `phi` of `l`'s points there; its last is 0
/// exactly, so the patch keeps `t`.
fn net_toward(
    b: &NurbsCurve<4>,
    r: &NurbsCurve<4>,
    t: &NurbsCurve<4>,
    l: &NurbsCurve<4>,
    phi: &impl Fn(H) -> f64,
) -> Result<NurbsSurface<3>, PatchError> {
    let (ku, [bp, tp]) = pair(b, t)?;
    let (kv, [lp, rp]) = pair(l, r)?;
    let eta = greville(&ku)?;
    let (Some(&b0), Some(&b1), Some(&t0), Some(&t1)) =
        (bp.first(), bp.last(), tp.first(), tp.last())
    else {
        return Err(defect("the sides' ends"));
    };
    let mut f: Vec<f64> = lp.iter().map(|&q| phi(q)).collect();
    if let Some(e) = f.last_mut() {
        *e = 0.0;
    }
    let (nu, nv) = (eta.len(), lp.len());
    let mut homogeneous = Vec::with_capacity(nu * nv);
    for ((&bi, &ti), &e) in bp.iter().zip(&tp).zip(&eta) {
        let (cb, ct) = (lerp(b0, b1, e), lerp(t0, t1, e));
        for ((&lj, &rj), &fj) in lp.iter().zip(&rp).zip(&f) {
            let mut h = [0.0; 4];
            for k in 0..4 {
                let (Some(o), Some(bk), Some(cbk), Some(tk), Some(ctk), Some(lk), Some(rk)) = (
                    h.get_mut(k),
                    bi.get(k),
                    cb.get(k),
                    ti.get(k),
                    ct.get(k),
                    lj.get(k),
                    rj.get(k),
                ) else {
                    return Err(defect("a homogeneous coordinate"));
                };
                *o = fj * (bk - cbk) + (1.0 - fj) * (tk - ctk) + (1.0 - e) * lk + e * rk;
            }
            homogeneous.push(h);
        }
    }
    super::from_net(ku, kv, nu, nv, &homogeneous)
}

/// The Coons patch of the homogeneous curves on `[0, 1]`: `b` its `v = 0` side and `t` its
/// `v = 1` side, both running in `u`, `l` its `u = 0` side and `r` its `u = 1` side, both
/// running in `v`, meeting at the corners exactly (module docs of the `patch` module).
pub(super) fn net(
    b: &NurbsCurve<4>,
    r: &NurbsCurve<4>,
    t: &NurbsCurve<4>,
    l: &NurbsCurve<4>,
) -> Result<NurbsSurface<3>, PatchError> {
    let (ku, [bp, tp]) = pair(b, t)?;
    let (kv, [lp, rp]) = pair(l, r)?;
    let (eta, xi) = (greville(&ku)?, greville(&kv)?);
    let (Some(&l0), Some(&l1), Some(&r0), Some(&r1)) =
        (lp.first(), lp.last(), rp.first(), rp.last())
    else {
        return Err(defect("the sides' ends"));
    };
    let (nu, nv) = (eta.len(), xi.len());
    let mut homogeneous = Vec::with_capacity(nu * nv);
    for ((&bi, &ti), &e) in bp.iter().zip(&tp).zip(&eta) {
        for ((&lj, &rj), &x) in lp.iter().zip(&rp).zip(&xi) {
            let ruled = lerp(bi, ti, x);
            let (lc, rc) = (lerp(l0, l1, x), lerp(r0, r1, x));
            let mut h = ruled;
            for ((((o, l), l_ends), r), r_ends) in h.iter_mut().zip(lj).zip(lc).zip(rj).zip(rc) {
                *o += (1.0 - e) * (l - l_ends) + e * (r - r_ends);
            }
            homogeneous.push(h);
        }
    }
    super::from_net(ku, kv, nu, nv, &homogeneous)
}
