// Written for solidcorex. Apache-2.0.

//! The roll-on past a smooth seam (row `BL47b`): where a run's rail crosses a G1 seam of
//! its support onto an earlier round and the ball rolls on across it (a certified smooth
//! leave, [`crate::Leave::smooth`]), the round between the crossing and the chain's join is
//! a second piece on the next link's supports, the shared face and the round.
//!
//! The pin's order of work (`ProcessRollOver`, `Recovery::segments`): split the run at the
//! crossing, keep the piece before it, swap the support across the seam for the face beyond
//! and retrace from the crossing. Here the piece is traced as its own run, on the run's own
//! spine (its stations are the run's), its first station solved at the crossing from the
//! run's feet there and marched to the join, where it must reach the next link's section
//! with both rails on their faces. Nothing is extended or guessed: a piece whose first ball
//! is not the run's ball at the crossing, or whose march leaves a face or runs out before the
//! join, is not built, and the plan refuses the call by name ([`TraceError::RollOn`]).

use super::{FOCAL, Run, TraceEnd, Tracer, curvature_toward, placeholder};
use scx_brep::{Brep, FaceId, UvSide, VertexId};
use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_surface::blend::{Blend, RailSpan, Support, rail_curve};

use crate::TraceError;
use crate::chain::curve_of;

/// Where a run rolls on: the crossing's spine parameter `t`, the run's `end` (0 or 1) it
/// rolls on toward, the chain's join `vertex` there, and the round `onto` past the seam.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Crossing {
    pub(crate) t: f64,
    pub(crate) end: usize,
    pub(crate) vertex: VertexId,
    pub(crate) onto: FaceId,
}

/// The piece of `run` past its smooth crossing `at`, on the supports of `next` (the chain's
/// link across `at.vertex`): its rail on the face the two runs share continues `run`'s
/// there, and its other rail runs on `at.onto` from the seam. `None` where the piece is not
/// the roll-on: the runs share no face, `next` is not on `at.onto`, the first ball is not
/// `run`'s at the crossing, a foot starts off its face, or the march does not reach the join
/// with both rails on their faces.
///
/// # Errors
///
/// The march's own ([`TraceError::Station`], [`TraceError::Rail`], [`TraceError::Folds`],
/// [`TraceError::Stalled`], [`TraceError::TooTight`]), the budget's and the stop's.
#[allow(clippy::too_many_arguments)]
pub(crate) fn piece(
    body: &Brep,
    run: &Run,
    next: &Run,
    at: Crossing,
    tol: f64,
    scale: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Run>, TraceError> {
    let e = run.edge();
    // the shared face keeps its slot; the other slot's support is the round's, as `next`
    // holds it
    let Some(keep) = (0..2).find(|&j| next.faces().contains(pick(&run.faces(), j))) else {
        return Ok(None);
    };
    let swap = 1 - keep;
    let Some(n) = next.faces().iter().position(|f| *f == at.onto) else {
        return Ok(None);
    };
    let kept = *pick(&run.faces(), keep);
    // the run's rail on the shared face runs on to the join: the ball crosses there whole
    let joined = TraceEnd::Join { vertex: at.vertex };
    if pick(&run.ends(), keep).get(at.end) != Some(&joined) {
        return Ok(None);
    }
    if *pick(&run.faces(), swap) == at.onto || *pick(&next.faces(), 1 - n) != kept {
        return Ok(None);
    }
    let faces = if keep == 0 {
        [kept, at.onto]
    } else {
        [at.onto, kept]
    };
    let (_, edge_t) = curve_of(body, e)?;
    let Some(&limit) = edge_t.get(at.end) else {
        return Ok(None);
    };
    let dir = if at.end == 1 { 1.0 } else { -1.0 };
    if !((limit - at.t) * dir > 0.0) {
        return Ok(None);
    }

    // the run's ball at the crossing, from its own rails' points there
    let own = run.blend();
    let [r0, r1] = own.supports();
    budget.charge(1)?;
    let Ok(before) = own.station_from(at.t, [r0.rail().point(at.t), r1.rail().point(at.t)]) else {
        return Ok(None);
    };
    // the seeds: the shared face's foot as it is, the seam foot found on the round
    let round = body.face(at.onto).ok_or(TraceError::NoFoot {
        edge: e,
        face: at.onto,
    })?;
    if !round.is_region_proved() {
        return Err(TraceError::RegionUnproved { face: at.onto });
    }
    budget.charge(1)?;
    let seam_foot = *pick(&before.feet(), swap);
    let Ok(inv) = round.surface().invert(seam_foot, None, None, budget, stop) else {
        return Ok(None);
    };
    let kept_uv = *pick(&before.uv(), keep);
    let seeds = if keep == 0 {
        [kept_uv, inv.foot().at]
    } else {
        [inv.foot().at, kept_uv]
    };
    let (kept_s, round_s) = (pick(own.supports(), keep), pick(next.blend().supports(), n));
    let (a, b) = if keep == 0 {
        (kept_s, round_s)
    } else {
        (round_s, kept_s)
    };
    let [u0, u1] = seeds;
    let blend = Blend::new(
        [
            Support::new(a.shared().clone(), a.side(), placeholder(u0)?),
            Support::new(b.shared().clone(), b.side(), placeholder(u1)?),
        ],
        own.spine().clone(),
        own.size(),
        own.section(),
    )
    .map_err(|cause| TraceError::Blend { cause })?;
    let tracer = Tracer {
        body,
        edge: e,
        faces,
        blend,
        edge_t,
        tol,
        scale,
        vanish: [None, None],
        entry: None,
        past: [false, false],
    };

    // the first station: the same ball as the run's (the round is tangent to the face it
    // leaves along the seam, so the ball touching both there is one ball), within the
    // tolerance and the two stations' bounds
    budget.charge(1)?;
    let Ok(first) = tracer.blend.station_from(at.t, seeds) else {
        return Ok(None);
    };
    let near = tol + before.bound() + first.bound();
    let same = (first.centre() - before.centre()).length() <= near
        && first
            .feet()
            .iter()
            .zip(before.feet())
            .all(|(p, q)| (*p - q).length() <= near);
    if !same {
        return Ok(None);
    }
    for (k, face) in faces.iter().enumerate() {
        let surface = tracer.face(k)?.surface();
        let uv = *pick(&first.uv(), k);
        let offset = *pick(&first.offsets(), k);
        let kk = curvature_toward(surface, uv, first.centre() - *pick(&first.feet(), k));
        if 1.0 - offset * kk < -FOCAL {
            return Err(TraceError::TooTight {
                edge: e,
                face: *face,
                offset,
                fits: 1.0 / kk,
            });
        }
        if tracer.point_side(k, uv)? == UvSide::Outside {
            return Ok(None);
        }
    }
    budget.charge(1)?;
    let k0 = tracer
        .blend
        .rail_knot(&first)
        .map_err(|cause| TraceError::Rail { edge: e, cause })?;
    let leg = tracer.march(&k0, dir, limit, Some(at.vertex), budget, stop)?;
    // both rails reach the join on their faces: the piece ends on the next link's section
    if leg.out || leg.reached != limit || leg.exits.iter().any(Option::is_some) {
        return Ok(None);
    }
    let mut spans: Vec<RailSpan> = leg.spans;
    let mut joints = leg.joints;
    if dir < 0.0 {
        spans.reverse();
        joints.reverse();
    }
    let lo_hi = if dir > 0.0 {
        [at.t, limit]
    } else {
        [limit, at.t]
    };
    let mut ends = [TraceEnd::RunsOut { t: at.t }; 2];
    if let Some(slot) = ends.get_mut(at.end) {
        *slot = TraceEnd::Join { vertex: at.vertex };
    }
    let mut curves = Vec::with_capacity(2);
    for j in 0..2 {
        curves.push(match rail_curve(&spans, j) {
            Some(c) => c,
            None => placeholder(*pick(&seeds, j))?,
        });
    }
    let [c0, c1] =
        <[Curve2; 2]>::try_from(curves).map_err(|_| TraceError::NotTwoFaces { edge: e })?;
    let [p0, p1] = tracer.blend.supports();
    let blend = Blend::new(
        [
            Support::new(p0.shared().clone(), p0.side(), c0),
            Support::new(p1.shared().clone(), p1.side(), c1),
        ],
        own.spine().clone(),
        own.size(),
        own.section(),
    )
    .map_err(|cause| TraceError::Blend { cause })?;
    let exact = blend.exact();
    Ok(Some(Run {
        edge: e,
        faces,
        blend,
        spans,
        joints,
        rails: [lo_hi; 2],
        ends: [ends; 2],
        exact,
        closed: None,
        closes: [None, None],
        past: [false; 2],
    }))
}

/// The run of the chain's other link at `at.vertex` that lies on `at.onto`, the one
/// `runs[k]`'s piece past `at` rolls on to ([`piece`]); `None` where there is none. No
/// marching: the piece itself is traced only when the chain's own faces are built.
pub(crate) fn next_of(body: &Brep, runs: &[Run], k: usize, at: Crossing) -> Option<usize> {
    let run = runs.get(k)?;
    runs.iter().enumerate().position(|(i, r)| {
        i != k
            && r.edge() != run.edge()
            && r.faces().contains(&at.onto)
            && body
                .edge(r.edge())
                .is_some_and(|x| x.ends().contains(&at.vertex))
    })
}

/// Slot `j` of a pair: the first for 0, else the second.
fn pick<T>(pair: &[T; 2], j: usize) -> &T {
    let [a, b] = pair;
    if j == 0 { a } else { b }
}
