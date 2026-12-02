// Written for solidcorex. Apache-2.0.
//! A round that runs out on a smooth face at an end face (row `BL35`, research 80's
//! "BL35 as built").
//!
//! At an [`EndKind::RunsOut`](crate::EndKind::RunsOut) vertex `v` the trace of one rail (or
//! both) ran past the vertex to its reach without leaving its support: the support's edge
//! across the end of the round meets the rail exactly at (or within the tolerance of) the
//! vertex, so the leave search, which skips the vertex's own crossing, certified none. Where
//! the vertex is a plain end, its two other edges bounding the one end face `F` (each with
//! one support), the end is [`EndKind::OnEndFace`](crate::EndKind::OnEndFace)'s cut by `F`
//! after all: a rail that left onto `F` ends where it left, and a rail `k` that ran out ends
//! where it crosses its support's edge `e_k = S_k ∩ F`. That crossing is the root of the
//! signed side of the rail's foot `x_k(t)` from `e_k` on `S_k`,
//!
//! ```text
//! g(t) = (x_k(t) - q(t)) · (n_k(x_k(t)) × τ(q(t))),   q(t) the foot of x_k(t) on e_k,
//! ```
//!
//! bracketed by a scan from inside the run (as far before the vertex as the trace ran past
//! it) out to where the trace stopped, and bisected to the parameter's resolution. The root
//! is kept only where its point lies on `e_k` itself (within its interval) to the trace's
//! reach; a sign that never changes (an end face tangent to the support, whose cut of the
//! round meets the rail at a node) or a crossing beyond the edge's end (the cut needs a
//! spoke of its own across the support, research 80 `BL35` Open) is refused as
//! [`GeomError::RunOut`](crate::GeomError::RunOut).
//!
//! The vertex's other edges then re-end at the rails' ends and `F` takes the cut, as for any
//! cut by an end face ([`crate::insert`]): nothing new is written there.

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide, VertexId};
use scx_curve::{Curve, CurveError, Inversion};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use crate::{Leave, Plan, Run, TraceEnd};

/// The samples of the scan for the crossing's sign change.
const SCAN: usize = 32;

/// The bisection steps after it (each halves the bracket).
const HALVINGS: usize = 64;

/// The end face of a run-out end at `v` of the round on `e`, the faces' and edges' shape
/// only (no geometry is read): `v` has two other edges, both on one face `F` that is no
/// support, each on one support; and each rail of `e`'s run at `v` either leaves onto `F`
/// or runs out. `None` otherwise (the row's other shapes, `BL10`).
pub(crate) fn end_face(body: &Brep, plan: &Plan, v: VertexId, e: EdgeId) -> Option<FaceId> {
    let corner = plan.corner(v)?;
    let (run, leaves) = run_of(plan, e)?;
    let end = end_at(body, e, v)?;
    let supports = run.faces();
    let [a, b] = corner.others() else {
        return None;
    };
    let faces = |x: EdgeId| -> Option<[FaceId; 2]> {
        let fs: Vec<FaceId> = body.edge(x)?.fins().map(|f| f.face).collect();
        fs.try_into().ok()
    };
    let (fa, fb) = (faces(*a)?, faces(*b)?);
    let off = |fs: [FaceId; 2]| -> Option<(FaceId, FaceId)> {
        match fs {
            [s, f] | [f, s] if supports.contains(&s) && !supports.contains(&f) => Some((s, f)),
            _ => None,
        }
    };
    let ((sa, f), (sb, g)) = (off(fa)?, off(fb)?);
    if f != g || sa == sb {
        return None;
    }
    let traced = run.ends();
    let mut ran_out = false;
    for (j, ends) in traced.iter().enumerate() {
        let left = leaves
            .iter()
            .find(|l| l.rail() == j && l.end() == end)
            .map(Leave::onto);
        match (left, ends.get(end)?) {
            (Some(onto), _) if onto == f => {}
            (None, TraceEnd::RunsOut { .. }) => ran_out = true,
            _ => return None,
        }
    }
    ran_out.then_some(f)
}

/// Why a run-out rail's end is not found.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Missed {
    /// No crossing of the support's edge on the end face, or one beyond its end.
    NoCrossing,
    /// The crossing, at this parameter, lies on the edge's curve past its far end (the end
    /// that is not the vertex): the end may be a spoke ([`spoke`], row `BL35s`).
    PastFar(f64),
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The read was stopped.
    Stopped,
}

/// The parameter where rail `k` of `run`, which ran out at end `end` (vertex `v` at spine
/// parameter `tv`, the trace stopped at `reached`), crosses its support's edge on end face
/// `f`: the module's root, within `reach` of the edge. `inner` is the rail's other end.
#[allow(clippy::too_many_arguments)]
pub(crate) fn crossing(
    body: &Brep,
    run: &Run,
    k: usize,
    f: FaceId,
    v: VertexId,
    [tv, reached, inner]: [f64; 3],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, Missed> {
    budget.charge(1).map_err(Missed::Exhausted)?;
    let support = *run.faces().get(k).ok_or(Missed::NoCrossing)?;
    let s = run.blend().supports().get(k).ok_or(Missed::NoCrossing)?;
    let ek = body
        .vertex(v)
        .ok_or(Missed::NoCrossing)?
        .edges()
        .find(|x| {
            let fs: Vec<FaceId> = x.fins().map(|g| g.face).collect();
            fs.contains(&support) && fs.contains(&f)
        })
        .ok_or(Missed::NoCrossing)?;
    let EdgeShape::Curve { curve, interval } = ek.shape() else {
        return Err(Missed::NoCrossing);
    };
    let side = |t: f64, budget: &mut Budget| -> Result<Option<f64>, Missed> {
        let uv = s.rail().point(t);
        let p = s.surface().point(uv);
        let Some(n) = s.surface().normal(uv, [Approach::Above; 2]) else {
            return Ok(None);
        };
        let foot = match curve.invert_within(p, None, budget, stop) {
            Ok(i) => i.foot().at,
            Err(CurveError::Exhausted(x)) => return Err(Missed::Exhausted(x)),
            Err(CurveError::Stopped) => return Err(Missed::Stopped),
            Err(_) => return Ok(None),
        };
        let Some(tau) = curve.tangent_dir(foot, Approach::Above) else {
            return Ok(None);
        };
        let across = Vec3::from(n).cross(Vec3::from(tau));
        Ok(Some((p - curve.point(foot)).dot(across)))
    };
    // from as far inside the vertex as the trace ran past it (not past the rail's other
    // end) out to where it stopped
    let span = reached - tv;
    let back = tv - span;
    let start = if (back - inner) * span >= 0.0 {
        back
    } else {
        inner
    };
    let at = |i: usize| start + (reached - start) * (i as f64 / SCAN as f64);
    let mut lo = (start, side(start, budget)?.ok_or(Missed::NoCrossing)?);
    let mut hi = None;
    for i in 1..=SCAN {
        let t = at(i);
        let g = side(t, budget)?.ok_or(Missed::NoCrossing)?;
        if g == 0.0 || (g > 0.0) != (lo.1 > 0.0) {
            hi = Some((t, g));
            break;
        }
        lo = (t, g);
    }
    let (mut b, gb) = hi.ok_or(Missed::NoCrossing)?;
    let mut a = if gb == 0.0 { b } else { lo.0 };
    if gb != 0.0 {
        let positive = lo.1 > 0.0;
        for _ in 0..HALVINGS {
            let m = 0.5 * (a + b);
            if m == a || m == b {
                break;
            }
            let g = side(m, budget)?.ok_or(Missed::NoCrossing)?;
            if g == 0.0 {
                a = m;
                b = m;
                break;
            }
            if (g > 0.0) == positive {
                a = m;
            } else {
                b = m;
            }
        }
    }
    let t = 0.5 * (a + b);
    // on the edge itself or its extension past the vertex (where the end face runs on over
    // the round's run-out), never past the edge's far end: there the cut is no part of the
    // end face (research 80 `BL35` Open). An inversion's foot outside the interval is the
    // curve's, not moved to the interval's end, so a foot past the far end is measured from
    // that end (never less than the true distance: a refusal, not a wrong end).
    let p = s.surface().point(s.rail().point(t));
    let (near, far) = if ek.start().id() == v {
        (interval.min(), interval.max())
    } else {
        (interval.max(), interval.min())
    };
    let (on, past_far) = match curve.invert_within(p, Some(interval), budget, stop) {
        Ok(Inversion::Inside(f)) => (f.distance, None),
        // past the end nearer the point (by distance: a periodic curve's parameter wraps)
        Ok(Inversion::Outside(f)) => {
            let to = |x: f64| (p - curve.point(x)).length();
            let (dn, df) = (to(near), to(far));
            if df < dn {
                (df, Some(f.distance))
            } else {
                (f.distance, None)
            }
        }
        Err(CurveError::Exhausted(x)) => return Err(Missed::Exhausted(x)),
        Err(CurveError::Stopped) => return Err(Missed::Stopped),
        Err(_) => return Err(Missed::NoCrossing),
    };
    match past_far {
        _ if on <= reach => Ok(t),
        // on the curve itself, past the far end
        Some(own) if own <= reach => Err(Missed::PastFar(t)),
        _ => Err(Missed::NoCrossing),
    }
}

/// Which end of `e` is `v` (`0` its start); `None` for a closed edge.
fn end_at(body: &Brep, e: EdgeId, v: VertexId) -> Option<usize> {
    let edge = body.edge(e)?;
    match (edge.start().id() == v, edge.end().id() == v) {
        (true, false) => Some(0),
        (false, true) => Some(1),
        _ => None,
    }
}

/// The traced run of `e`, with its leaves.
pub(crate) fn run_of(plan: &Plan, e: EdgeId) -> Option<(&Run, &[Leave])> {
    for c in plan.chains() {
        let Some(trace) = c.trace() else { continue };
        if let Some(i) = trace.runs().iter().position(|r| r.edge() == e) {
            let leaves = c.leaves().get(i).map_or(&[][..], Vec::as_slice);
            return Some((trace.runs().get(i)?, leaves));
        }
    }
    None
}

/// The two blended edges at the mixed corner `v` (row `BL11`) whose rails cross before
/// it ([`crate::corner::CornerRoute::RailsCross`], research 80 "`BL35j` as built"): they
/// touch there (meet tangent, here turning back on each other, so their common face closes
/// to a cusp: 76's rails-cross peg) and one of the blended edges runs out there, unled by
/// any leave. Pass 1's round would then end by running out against the other pass's round
/// across the cusp, a corner the two passes do not define. `None` where no such pair is.
pub(crate) fn rails_cross(
    body: &Brep,
    plan: &Plan,
    v: VertexId,
    blended: &[EdgeId],
) -> Option<[EdgeId; 2]> {
    let touch = |a: EdgeId, b: EdgeId| crate::chain::touch(body, a, b, v).unwrap_or(false);
    let pair = blended.iter().find_map(|&a| {
        blended
            .iter()
            .find(|&&b| a != b && touch(a, b))
            .map(|&b| [a, b])
    })?;
    blended
        .iter()
        .any(|&e| runs_out(plan, body, v, e))
        .then_some(pair)
}

/// Whether a rail of the run on `e` runs out at `v`, unled by any leave.
fn runs_out(plan: &Plan, body: &Brep, v: VertexId, e: EdgeId) -> bool {
    let (Some((run, leaves)), Some(end)) = (run_of(plan, e), end_at(body, e, v)) else {
        return false;
    };
    run.ends().iter().enumerate().any(|(j, ends)| {
        matches!(ends.get(end), Some(TraceEnd::RunsOut { .. }))
            && !leaves.iter().any(|l| l.rail() == j && l.end() == end)
    })
}

/// The least sine of the angle by which a spoke's faces must clear each other's planes
/// ([`spoke`]): nearer than that the end is refused, not built.
const CLEAR: f64 = 1e-2;

/// A run-out rail's end past its support edge's far end (row `BL35s`, research 80's
/// "BL35s as built"): the support `S_k`'s edge `e_k = S_k ∩ F` runs from the vertex `v` to
/// its far vertex `W`, where `F`'s next edge `N` (between `F` and a face `X`) and `S_k`'s
/// next edge `M` (between `S_k` and `X`) leave; the rail crosses `e_k`'s line past `W` at
/// `R`. The round cut by `F`'s plane then reaches below `X`: the part of the cut beyond `N`
/// is a new face on `F`'s plane facing the round, bounded by the cut from `N` to `R`, the
/// spoke from `R` back along `e_k`'s line to `W`, and `N` from `W` to where the cut crosses
/// it. `e_k` and `v` go.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct SpokeAt {
    /// The rail that ran out.
    pub(crate) rail: usize,
    /// Its support's edge on the end face, `e_k`.
    pub(crate) edge: EdgeId,
    /// That edge's far vertex, `W`.
    pub(crate) far: VertexId,
    /// The end face's next edge at `W`, `N`.
    pub(crate) across: EdgeId,
    /// The support's next edge at `W`, `M`.
    pub(crate) along: EdgeId,
    /// The face beyond both, `X`.
    pub(crate) beyond: FaceId,
    /// The rail's end, `R`.
    pub(crate) end: Point3,
}

/// The spoke end of rail `k` of `run` at `v` on end face `f`, where the rail crosses its
/// support's edge's line past the far end at parameter `t`, by the faces' shape and their
/// planes (no search): `S_k`, `F` and `X` planes, `e_k` and `N` lines, `W` with the three
/// edges `e_k`, `N` and `M` only; `M` leaving `W` into `F`'s outer side and the spoke
/// running into `X`'s inner side, each by more than [`CLEAR`]; `R` on `e_k`'s line past `W`
/// by more than `reach`. `None` otherwise (refused as before).
pub(crate) fn spoke(
    body: &Brep,
    run: &Run,
    k: usize,
    f: FaceId,
    v: VertexId,
    t: f64,
    reach: f64,
) -> Option<SpokeAt> {
    let sk = *run.faces().get(k)?;
    let s = run.blend().supports().get(k)?;
    let r = s.surface().point(s.rail().point(t));
    let faces = |x: EdgeId| -> Option<[FaceId; 2]> {
        let fs: Vec<FaceId> = body.edge(x)?.fins().map(|g| g.face).collect();
        let [a, b]: [FaceId; 2] = fs.try_into().ok()?;
        (a != b).then_some([a, b])
    };
    let e = body
        .vertex(v)?
        .edges()
        .find(|x| faces(x.id()).is_some_and(|fs| fs.contains(&sk) && fs.contains(&f)))?;
    let (ek, start) = (e.id(), e.start().id());
    let w = if start == v { e.end().id() } else { start };
    if w == v
        || !matches!(
            e.shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        )
    {
        return None;
    }
    let at_w: Vec<EdgeId> = body.vertex(w)?.edges().map(scx_brep::Edge::id).collect();
    if at_w.len() != 3 || !at_w.contains(&ek) {
        return None;
    }
    let mut across = None;
    let mut along = None;
    for &x in at_w.iter().filter(|&&x| x != ek) {
        match faces(x)? {
            [a, g] | [g, a] if a == f && g != sk => across = Some((x, g)),
            [a, g] | [g, a] if a == sk && g != f => along = Some((x, g)),
            _ => return None,
        }
    }
    let ((n, beyond), (m, x2)) = (across?, along?);
    if beyond != x2 {
        return None;
    }
    let plane = |g: FaceId| -> Option<Vec3> { outward(body, g) };
    let (out_f, out_x) = (plane(f)?, plane(beyond)?);
    plane(sk)?;
    if !matches!(
        body.edge(n)?.shape(),
        EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        }
    ) {
        return None;
    }
    let (pv, pw) = (body.vertex(v)?.point(), body.vertex(w)?.point());
    let u = Vec3::from((pw - pv).normalized()?);
    // M leaves W into F's outer side, the spoke runs into X's inner side
    let m_out = leaving(body, m, w)?;
    if !(m_out.dot(out_f) > CLEAR && u.dot(out_x) < -CLEAR) {
        return None;
    }
    let past = (r - pw).dot(u);
    let off = (r - pw) - u * past;
    (past > reach && off.length() <= reach).then_some(SpokeAt {
        rail: k,
        edge: ek,
        far: w,
        across: n,
        along: m,
        beyond,
        end: r,
    })
}

/// The unit outward normal of plane face `g` (away from the solid); `None` for any other
/// surface.
fn outward(body: &Brep, g: FaceId) -> Option<Vec3> {
    let face = body.face(g)?;
    let Surface::Plane(p) = face.surface() else {
        return None;
    };
    let n = Vec3::from(p.frame().z());
    Some(if face.shell(FaceSide::Front).region().is_solid() {
        -n
    } else {
        n
    })
}

/// The unit tangent of edge `x` leaving its end `w`.
pub(crate) fn leaving(body: &Brep, x: EdgeId, w: VertexId) -> Option<Vec3> {
    let edge = body.edge(x)?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    if edge.start().id() == w {
        curve
            .tangent_dir(interval.min(), Approach::Above)
            .map(Vec3::from)
    } else if edge.end().id() == w {
        curve
            .tangent_dir(interval.max(), Approach::Below)
            .map(|d| -Vec3::from(d))
    } else {
        None
    }
}

/// Whether the body leaves room for a spoke's new face, whose box (with the round's cut
/// over it) is `region`: no face but the support, the end face and the face beyond meets
/// it, and no edge of those three but `e_k`, `N` and `M` does, within `reach`. Every other
/// part of the body is then clear of the new face, so it bounds the solid there alone.
pub(crate) fn clear(
    body: &Brep,
    s: &SpokeAt,
    own: [FaceId; 2],
    region: Extent3d,
    reach: f64,
) -> bool {
    let Some(grown) = region.expanded(reach) else {
        return false;
    };
    let [sk, f] = own;
    let mine = [sk, f, s.beyond];
    if body.faces_meeting(grown).any(|g| !mine.contains(&g.id())) {
        return false;
    }
    let skip = [s.edge, s.across, s.along];
    body.edges().all(|x| {
        if skip.contains(&x.id()) || !x.fins().any(|g| mine.contains(&g.face)) {
            return true;
        }
        x.bounding_box()
            .is_some_and(|b| b.are_disjoint(&grown, 0.0))
    })
}
