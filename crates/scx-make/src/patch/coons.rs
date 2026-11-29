// Written for solidcorex. Apache-2.0.
//! The Coons patch of four curves and its net (module docs of `patch`).

use scx_brep::Document;
use scx_num::budget::{Budget, Stop};
use scx_num::vector2d::Point2;
use scx_nurbs::{CompatibleCurves, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};

use super::{
    CoonsFaces, H, PatchError, PatchSide, PatchUnsupported, defect, held, looped, side_bound,
    target,
};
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
pub fn coons(
    sides: &[PatchSide; 4],
    doc: &Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Made<CoonsFaces>, PatchError> {
    let zone = doc.resolution().zone().mm();
    let work = looped(sides, zone)?;
    let [s0, s1, s2, s3] = work.as_slice() else {
        return Err(defect("four sides"));
    };
    let surface = net(
        &s0.work,
        &s1.work,
        &super::unit(&s2.work.reversed())?,
        &super::unit(&s3.work.reversed())?,
    )?;
    let accuracy = target(*doc)?;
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
    let made = face(&held(surface), &Bound::Box(domain), doc)?;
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
    if homogeneous.len() != nu * nv {
        return Err(defect("the net's size"));
    }
    if homogeneous
        .iter()
        .any(|h| !(h[3] > 0.0 && h[3].is_finite()))
    {
        return Err(PatchError::Unsupported(PatchUnsupported::Weights));
    }
    let surface = if homogeneous.iter().all(|h| h[3] == 1.0) {
        let points = homogeneous.iter().map(|h| [h[0], h[1], h[2]]).collect();
        let net = Net::new(nu, nv, points).map_err(PatchError::Surface)?;
        NurbsSurface::new(ku, kv, net, None)
    } else {
        let weighted = homogeneous.iter().map(|h| [h[0], h[1], h[2]]).collect();
        let weights = homogeneous.iter().map(|h| h[3]).collect();
        let weighted = Net::new(nu, nv, weighted).map_err(PatchError::Surface)?;
        let weights = Net::new(nu, nv, weights).map_err(PatchError::Surface)?;
        NurbsSurface::from_homogeneous(ku, kv, weighted, weights)
    };
    surface.map_err(PatchError::Surface)
}
