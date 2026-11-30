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

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::{CurveError, Inversion};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;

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
    let on = match curve.invert_within(p, Some(interval), budget, stop) {
        Ok(Inversion::Inside(f)) => f.distance,
        // past the end nearer the point (by distance: a periodic curve's parameter wraps)
        Ok(Inversion::Outside(f)) => {
            let to = |x: f64| (p - curve.point(x)).length();
            let (dn, df) = (to(near), to(far));
            if df < dn { df } else { f.distance }
        }
        Err(CurveError::Exhausted(x)) => return Err(Missed::Exhausted(x)),
        Err(CurveError::Stopped) => return Err(Missed::Stopped),
        Err(_) => return Err(Missed::NoCrossing),
    };
    if on <= reach {
        Ok(t)
    } else {
        Err(Missed::NoCrossing)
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
fn run_of(plan: &Plan, e: EdgeId) -> Option<(&Run, &[Leave])> {
    for c in plan.chains() {
        let Some(trace) = c.trace() else { continue };
        if let Some(i) = trace.runs().iter().position(|r| r.edge() == e) {
            let leaves = c.leaves().get(i).map_or(&[][..], Vec::as_slice);
            return Some((trace.runs().get(i)?, leaves));
        }
    }
    None
}

/// Whether the rounds at the mixed corner `v` (row `BL11`) touch there (two blended edges
/// meet tangent, here turning back on each other: 76's rails-cross peg) and one of them
/// runs out there, unled by any leave: pass 1's round then ends by running out against the
/// other pass's round, a corner no truth fixes yet (row `BL35j`).
pub(crate) fn runs_out_into_mixed(
    body: &Brep,
    plan: &Plan,
    v: VertexId,
    blended: &[EdgeId],
) -> bool {
    let touch = |a: EdgeId, b: EdgeId| crate::chain::touch(body, a, b, v).unwrap_or(false);
    let touching = blended
        .iter()
        .any(|&a| blended.iter().any(|&b| a != b && touch(a, b)));
    touching && blended.iter().any(|&e| runs_out(plan, body, v, e))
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
