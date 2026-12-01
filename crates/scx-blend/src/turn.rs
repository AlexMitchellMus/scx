// Written for solidcorex. Apache-2.0.
//! The turn mitre of two chamfers or chords on curved supports (row `BL9n`; research 80,
//! `BL9n` as built): where neither face is a plane (so [`crate::corner`]'s line of two
//! planes does not hold), the two faces are their certified nets, and the mitre is the
//! curve the nets meet in, traced by the general intersector.
//!
//! | pin (`fillet_geom/p4.rs`, `blend_corner`) | here |
//! |---|---|
//! | `calc_nx2_vert_fillet_x_fillet`: the two fillet surfaces marched (`srf_srf_intersection`), the `FilletXFillet` edge ending at the curve end nearer the vertex | [`net_mitre`]: [`scx_ssi::general::intersect`] of the two nets (each continued a little past its rims and ends, as its end pieces' polynomials), the branch's arc from the side point to where it crosses the shared support's rails, certified to the resolution's approximation tolerance |
//! | a turn whose side rails reach the sharp edge apart: the `FilletXSideFace` edge, one fillet cut by the other's side face | refused at the route ([`closes`]): row `BL22b`'s |
//!
//! **Why the nets.** A procedural blend face evaluates as its net (the face *is* the net, the
//! net's gap to the true blend being the face's own recorded bound), so a curve certified on
//! the two nets is certified on the two faces the inserter makes. Continuing each net past its rims
//! and ends (exactly, bit for bit inside: [`scx_nurbs_surface::NurbsSurface::extended`])
//! keeps the mitre's two ends, each on two rails and often at a run's end, off the corners
//! of both boxes at once, which no survey resolves; the rib is then the branch's arc between
//! the side point and its crossing of the shared rail's `v` row, inside both domains.
//!
//! **Closing.** Each side rail runs on until it leaves its support, across the sharp edge;
//! the turn closes where the two side rails leave at one point, within the reach the
//! corner step allows any rail end (four tolerances and the traces' bound). A turn that
//! does not close is the pin's `FilletXSideFace` shape, a later row's.

// `!(x <= bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use std::sync::Arc;

use scx_brep::{Brep, EdgeId, VertexId};
use scx_curve::{Curve, Curve2, CurveError, Inversion};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Resolution};
use scx_num::vector3d::Point3;
use scx_ssi::SsiError;
use scx_ssi::general::OnSurface;
use scx_surface::{Definition, Surface, pcurve_of};

use crate::corner::{At, CornerError};
use crate::{BlendFace, Corner, FaceEnd, FaceRail, Plan, Rib, Run};

/// The traced run of edge `e`.
fn run_of(plan: &Plan, e: EdgeId) -> Option<&Run> {
    plan.chains()
        .iter()
        .find(|c| c.chain().links().iter().any(|l| l.edge() == e))?
        .trace()?
        .runs()
        .iter()
        .find(|r| r.edge() == e)
}

/// Whether the turn at `corner` of two chamfers or chords on curved supports is
/// [`net_mitre`]'s: both runs are nets (no analytic round), and the two rails beside the
/// sharp edge leave their supports at one point, within four tolerances and the runs'
/// bound. Read at the route, off the plan's traces; the solve checks the same ends again.
pub(crate) fn closes(body: &Brep, plan: &Plan, corner: &Corner) -> bool {
    let v = corner.vertex();
    let ([a, b], [s]) = (corner.blended(), corner.others()) else {
        return false;
    };
    let (Some(at), Some(sharp)) = (body.vertex(v).map(scx_brep::Vertex::point), body.edge(*s))
    else {
        return false;
    };
    let beside: Vec<_> = sharp.fins().map(|f| f.face).collect();
    let mut bound = 0.0_f64;
    let mut ends = Vec::with_capacity(2);
    for e in [*a, *b] {
        let Some(run) = run_of(plan, e) else {
            return false;
        };
        if run.exact().is_some() {
            return false;
        }
        bound = bound.max(run.bound());
        let Some(j) = run.faces().iter().position(|f| beside.contains(f)) else {
            return false;
        };
        let (Some(support), Some(t)) = (run.blend().supports().get(j), run.rails().get(j).copied())
        else {
            return false;
        };
        let foot = |t: f64| support.surface().point(support.rail().point(t));
        // the rail's end at the vertex: the nearer of its run's two ends
        let [p0, p1] = [foot(t[0]), foot(t[1])];
        ends.push(if (p0 - at).length() <= (p1 - at).length() {
            p0
        } else {
            p1
        });
    }
    let reach = 4.0 * body.resolution().approx().mm() + bound;
    let [pa, pb] = ends.as_slice() else {
        return false;
    };
    (*pa - *pb).length() <= reach
}

/// The surface the general intersector reads for a net face (its net, which the face
/// evaluates as) and its domain.
fn net_of(f: &BlendFace) -> Result<(Surface, Extent2d), CornerError> {
    let bad = CornerError::NotNet { edge: f.edge };
    let Surface::Procedural(p) = &f.surface else {
        return Err(bad);
    };
    let Definition::Blend(_) = p.definition() else {
        return Err(bad);
    };
    let net = p.net();
    Ok((Surface::Nurbs(Arc::new(net.clone())), net.domain()))
}

/// Net `s` continued over box `d`, each line past its end as its end piece's polynomial.
fn widen(s: &Surface, d: Extent2d) -> Option<Surface> {
    let Surface::Nurbs(n) = s else {
        return None;
    };
    n.extended(d).ok().map(|n| Surface::Nurbs(Arc::new(n)))
}

/// The `v` row of rail `r` on its net (its pcurve there is the line `v = const`).
fn row(r: &FaceRail) -> Option<f64> {
    match &r.on_blend {
        Curve2::Line(l) => Some(l.origin().y),
        _ => None,
    }
}

/// The box `d` widened by `k` of its `v` span past both rails' rows, and by `k / 8` of its
/// `u` span past both ends: the mitre's ends, each on two rails and often at a run's end,
/// are then no corner of both boxes at once, which no survey resolves. The two nets take
/// different `k`, so their boxes' rims do not cross the mitre at one point either.
fn beyond(d: &Extent2d, k: f64) -> Option<Extent2d> {
    let (u, v) = (d.x_interval(), d.y_interval());
    let (du, dv) = (0.125 * k * u.length(), k * v.length());
    Some(Extent2d::from_intervals(
        Extent1d::new(u.min() - du, u.max() + du)?,
        Extent1d::new(v.min() - dv, v.max() + dv)?,
    ))
}

/// The parameter in `[from, to]` of a branch where its pcurve `on` reaches row `v`, by
/// bisection from `from` (on one side of the row) toward `to` (on the other); `None` where
/// the two are on one side.
fn reach_row(on: &Curve2, v: f64, from: f64, to: f64) -> Option<f64> {
    let g = |t: f64| on.point(t).y - v;
    let (mut lo, mut hi) = (from, to);
    let s = g(lo);
    if !(s * g(hi) <= 0.0) {
        return None;
    }
    for _ in 0..64 {
        let mid = 0.5 * (lo + hi);
        if g(mid) * s > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    Some(0.5 * (lo + hi))
}

/// Face `f`'s rails as (on the support it shares with `g`, the other); `None` where it
/// shares none, or both.
fn pair<'f>(f: &'f BlendFace, g: &BlendFace) -> Option<(&'f FaceRail, &'f FaceRail)> {
    let [r0, r1] = &f.rails;
    let on = |r: &FaceRail| g.rails.iter().any(|q| q.face == r.face);
    match (on(r0), on(r1)) {
        (true, false) => Some((r0, r1)),
        (false, true) => Some((r1, r0)),
        _ => None,
    }
}

fn face(all: &[Vec<BlendFace>], at: At) -> Result<&BlendFace, CornerError> {
    all.get(at.0)
        .and_then(|f| f.get(at.1))
        .ok_or(CornerError::Faces)
}

/// The foot of `p` on `rail` within its run, and its distance.
fn rail_foot(
    rail: &FaceRail,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(f64, f64), CornerError> {
    match rail.curve.invert_within(p, Some(&rail.over), budget, stop) {
        Ok(Inversion::Inside(f) | Inversion::Outside(f)) => Ok((f.at, f.distance)),
        Err(CurveError::Exhausted(x)) => Err(CornerError::Exhausted(x)),
        Err(CurveError::Stopped) => Err(CornerError::Stopped),
        Err(_) => Err(CornerError::Shape),
    }
}

/// The foot of `p` on `curve`, and its distance.
fn curve_foot(
    curve: &Curve,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(f64, f64), CornerError> {
    match curve.invert_within(p, None, budget, stop) {
        Ok(Inversion::Inside(f) | Inversion::Outside(f)) => Ok((f.at, f.distance)),
        Err(CurveError::Exhausted(x)) => Err(CornerError::Exhausted(x)),
        Err(CurveError::Stopped) => Err(CornerError::Stopped),
        Err(_) => Err(CornerError::Shape),
    }
}

/// Moves rail end `k` of `rail` to spine parameter `t`, inside its run (a net's rail cannot
/// run past its trace), and rebuilds its pcurve on the support where that is closed-form.
/// The pcurve on the net is its `v` row whatever the run.
fn trim(
    body: &Brep,
    rail: &mut FaceRail,
    k: usize,
    t: f64,
    res: Resolution,
    edge: EdgeId,
) -> Result<(), CornerError> {
    let bad = CornerError::Trim { edge };
    let t = t.clamp(rail.over.min(), rail.over.max());
    let over = if k == 0 {
        Extent1d::new(t, rail.over.max())
    } else {
        Extent1d::new(rail.over.min(), t)
    }
    .filter(|x| x.length() > 0.0)
    .ok_or(bad)?;
    if rail.closed_form {
        let support = body.face(rail.face).ok_or(bad)?.surface();
        rail.on_support =
            pcurve_of(&rail.curve, support, over, res).map_err(CornerError::Pcurve)?;
    }
    rail.over = over;
    Ok(())
}

/// Solves the turn mitre at `v` of two net faces `[a, b]` (the module docs): the nets'
/// intersection, from the crossing of their rails on the shared support to the point where
/// their side rails leave across the sharp edge, ends both faces as their one rib; each
/// rail is trimmed to its end of it.
///
/// # Errors
///
/// [`CornerError::NotNet`] for a face that is not a net; [`CornerError::Apart`] where the
/// side rails end apart; [`CornerError::Trace`] where the intersector refuses or no branch
/// joins the two ends certified to the resolution's approximation tolerance;
/// [`CornerError::Exhausted`] and [`CornerError::Stopped`].
#[allow(clippy::too_many_arguments)]
pub(crate) fn net_mitre(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    [a, b]: [At; 2],
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), CornerError> {
    let (fa, fb) = (face(all, a)?, face(all, b)?);
    let (sa, da) = net_of(fa)?;
    let (sb, db) = net_of(fb)?;
    // each face's rails as (shared support, beside the sharp edge)
    let (Some((a0, a1)), Some((b0, b1))) = (pair(fa, fb), pair(fb, fa)) else {
        return Err(CornerError::Faces);
    };
    let end = |r: &FaceRail, k: usize| {
        r.curve
            .point(if k == 0 { r.over.min() } else { r.over.max() })
    };
    let (xa, xb) = (end(a1, a.2), end(b1, b.2));
    let gap = (xa - xb).length();
    if !(gap <= reach) {
        return Err(CornerError::Apart { gap });
    }
    let x = xa + (xb - xa) * 0.5;
    let da = beyond(&da, 0.25).ok_or(CornerError::NotNet { edge: fa.edge })?;
    let db = beyond(&db, 0.375).ok_or(CornerError::NotNet { edge: fb.edge })?;
    let sa = widen(&sa, da).ok_or(CornerError::NotNet { edge: fa.edge })?;
    let sb = widen(&sb, db).ok_or(CornerError::NotNet { edge: fb.edge })?;
    let row_a = row(a0).ok_or(CornerError::NotNet { edge: fa.edge })?;
    let within = res.approx();
    let traced = scx_ssi::general::intersect(
        &sa,
        &da,
        &sb,
        &db,
        [Accuracy::ZERO; 2],
        res,
        within,
        budget,
        stop,
    )
    .map_err(|cause| match cause {
        SsiError::Budget(x) => CornerError::Exhausted(x),
        SsiError::Stopped => CornerError::Stopped,
        cause => CornerError::Trace(cause),
    })?;
    // the branch through the side point with an end on both shared rails: the rib is its
    // arc between the two
    let mut found = None;
    for branch in traced.branches {
        let curve = Curve::Nurbs(branch.curve.clone());
        let ParamDomain::Bounded(dom) = curve.domain() else {
            continue;
        };
        let (tx, dx) = curve_foot(&curve, x, budget, stop)?;
        if !(dx <= reach) {
            continue;
        }
        let side = curve.point(tx);
        // the crossing of the shared rails: where the branch reaches A's shared row, toward
        // whichever end lies past it
        let [on_a, _] = &branch.pcurves;
        let Some(tc) = [dom.min(), dom.max()]
            .into_iter()
            .find_map(|end| reach_row(on_a, row_a, tx, end))
        else {
            continue;
        };
        let c = curve.point(tc);
        let (ta, da) = rail_foot(a0, c, budget, stop)?;
        let (tb, db) = rail_foot(b0, c, budget, stop)?;
        if !(da <= reach && db <= reach) {
            continue;
        }
        let Some(over) = Extent1d::new(tc.min(tx), tc.max(tx)).filter(|o| o.length() > 0.0) else {
            continue;
        };
        let cert = &branch.certificate;
        if !(cert.to_intersection <= within)
            || cert
                .on_surface
                .iter()
                .any(|o| matches!(o, OnSurface::Within(w) if !(*w <= within)))
        {
            return Err(CornerError::Trace(SsiError::Uncertified { at: c }));
        }
        let (sa_t, _) = rail_foot(a1, side, budget, stop)?;
        let (sb_t, _) = rail_foot(b1, side, budget, stop)?;
        found = Some((curve, over, branch.pcurves, [ta, sa_t], [tb, sb_t]));
        break;
    }
    let Some((curve, over, [on_a, on_b], ts_a, ts_b)) = found else {
        return Err(CornerError::Trace(SsiError::Untraced { at: x }));
    };
    let first = |f: &BlendFace, g: &BlendFace| {
        let [r0, _] = &f.rails;
        g.rails.iter().any(|q| q.face == r0.face)
    };
    let (fa, fb) = (face(all, a)?, face(all, b)?);
    let (sh_a, sh_b) = (first(fa, fb), first(fb, fa));
    for (at, shared_first, ts, on_blend) in [(a, sh_a, ts_a, on_a), (b, sh_b, ts_b, on_b)] {
        let f = all
            .get_mut(at.0)
            .and_then(|f| f.get_mut(at.1))
            .ok_or(CornerError::Faces)?;
        let edge = f.edge;
        let [r0, r1] = &mut f.rails;
        let (shared, side) = if shared_first { (r0, r1) } else { (r1, r0) };
        trim(body, shared, at.2, ts[0], res, edge)?;
        trim(body, side, at.2, ts[1], res, edge)?;
        if let Some(e) = f.ends.get_mut(at.2) {
            *e = FaceEnd::Rounded {
                vertex: v,
                slot: 0,
                rib: Rib {
                    curve: curve.clone(),
                    over,
                    on_blend,
                    on_face: None,
                    sampled: None,
                },
            };
        }
    }
    Ok(())
}
