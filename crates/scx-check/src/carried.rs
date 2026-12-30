// Written for solidcorex. Apache-2.0.
//! The faults an edit's result has from the body it started from (row `PF12554`, issue #3221; 09 §6):
//! told apart from the edit's own, so that a step far from an imported part's loose edge is not refused
//! for that edge.
//!
//! Three kinds say how an edge or vertex of the body came and not what the step did: a record past the
//! ratio limit ([`Finding::WideEdge`], [`Finding::WideVertex`]), one that bridges its curve's end
//! ([`Finding::LooseEdge`]) and a curve's shape ([`Finding::CurveShape`]). Such a finding is carried
//! where the base had it on the same thing, no wider:
//!
//! - **a wide edge**: an edge of the base with the same curve value over the same stretch or a longer
//!   one ([`piece_of`]), between faces on the same surfaces ([`between_same`]), recorded as wide or
//!   wider. An end the step made has to stand beside its vertex, square to the curve
//!   ([`beside`]): where the curve leaves its faces, the corner the step made on them is off it by as
//!   much, which is the old fault. A gap along the curve is a cut in the wrong place, and the step's,
//!   whatever the edge's old record reaches over. An edge the step ran along (one of its faces is
//!   another now), refitted or widened is the step's;
//! - **a loose edge**: the same with both ends the base's own, as the fault is at an end;
//! - **a wide vertex**: a vertex of the base at the same point, recorded as wide or wider, where every
//!   edge that ends at it now is such a piece of one that ended there. A vertex the step made, or ran
//!   an edge of its own into, is the step's;
//! - **a curve's shape**: an edge of the base with the same curve value over the same stretch or a
//!   longer one, whose own shape tests fail the same test on that stretch. The faces do not count, as
//!   the test reads none but for a tangent end, and the base's own answer is asked.
//!
//! Every other kind stays a finding, and what the step could change is asked as ever: the gaps of a
//! piece against its faces, its uses and its ends are searched anew ([`Brep::edges_since`]).
//!
//! Matched by value and not by the operation's [`Changes`](scx_brep::Changes): a check has the two
//! bodies alone. Two edges with one curve value over one stretch are one place in space.
//!
//! perf: nothing where the result has no such finding. Where it has, a pass over the base's edges for
//! each whose edge has not kept its id, paid from the budget, and for a curve's shape the base's edge scanned once more.

use scx_brep::op::Cx;
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Vertex, VertexId};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::cert::{Proofs, Recorded};
use scx_num::certified::gamma;
use scx_nurbs::Approach;

use crate::curves;
use crate::error::CheckError;
use crate::findings::Finding;
use crate::gaps::{EdgeEnd, end_bridged};

/// `list`, the findings of `body` as an edit of `base`, parted into the edit's own and those
/// carried from `base` (module docs), each in its order.
///
/// # Errors
///
/// [`CheckError::Cancelled`] when `cx.stop` is set.
pub(crate) fn part(
    body: &Brep,
    base: &Brep,
    list: Vec<Finding>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<(Vec<Finding>, Vec<Finding>), CheckError> {
    let (mut own, mut carried) = (Vec::with_capacity(list.len()), Vec::new());
    for f in list {
        cx.stop.check().map_err(|_| CheckError::Cancelled)?;
        let had = match f {
            Finding::WideEdge { edge, .. } => as_wide(body, base, edge, false, budget),
            Finding::LooseEdge { edge, .. } => as_wide(body, base, edge, true, budget),
            Finding::WideVertex { vertex, .. } => as_wide_at(body, base, vertex, budget),
            Finding::CurveShape { .. } => as_shaped(body, base, &f, budget, cx)?,
            _ => false,
        };
        if had { &mut carried } else { &mut own }.push(f);
    }
    Ok((own, carried))
}

/// Whether the edge `id` of `body` is one of `base`, or a piece of one, recorded as wide or wider
/// there; `whole`: with both ends the base's.
fn as_wide(body: &Brep, base: &Brep, id: EdgeId, whole: bool, budget: &mut Budget) -> bool {
    let zone = body.resolution().zone().mm();
    body.edge(id).is_some_and(|now| {
        among(base, id, budget, |was| {
            no_wider(now.accuracy(), was.accuracy())
                && piece_of(now, was)
                && between_same(now, was)
                && ends_held(now, was, whole, zone)
        })
    })
}

/// Whether the vertex `id` of `body` is one of `base` recorded as wide or wider there, with no edge
/// at it but pieces of the edges that ended there.
fn as_wide_at(body: &Brep, base: &Brep, id: VertexId, budget: &mut Budget) -> bool {
    let Some(now) = body.vertex(id) else {
        return false;
    };
    let zone = body.resolution().zone().mm();
    let same = |was: Vertex<'_>| {
        was.point() == now.point()
            && no_wider(now.accuracy(), was.accuracy())
            && now.edges().all(|e| {
                was.edges()
                    .any(|w| piece_of(e, w) && between_same(e, w) && ends_held(e, w, false, zone))
            })
    };
    base.vertex(id).is_some_and(same)
        || (paid(budget, base.vertices().count()) && base.vertices().any(same))
}

/// Whether the curve's shape finding `f` of `body` is one `base` has on the same stretch of the
/// same curve.
fn as_shaped(
    body: &Brep,
    base: &Brep,
    f: &Finding,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, CheckError> {
    let &Finding::CurveShape { edge, test, at } = f else {
        return Ok(false);
    };
    let Some(now) = body.edge(edge) else {
        return Ok(false);
    };
    let mut from = None;
    if !among(base, edge, budget, |was| {
        let is = piece_of(now, was);
        if is {
            from = Some(was.id());
        }
        is
    }) {
        return Ok(false);
    }
    let (Some(from), EdgeShape::Curve { curve, interval }) = (from, now.shape()) else {
        return Ok(false);
    };
    let Curve::Nurbs(curve) = curve else {
        // a conic's one test reads the least radius over the stretch: the longer one has it too
        return Ok(true);
    };
    let (lo, hi) = curves::spans_over(curve, *interval);
    // proving, whatever the check's mode: each failure is listed, not the first of a kind alone
    let had = curves::run_on(
        base,
        cx.scratch,
        Some(&[from]),
        None,
        Proofs::Prove,
        &mut Vec::new(),
        budget,
        cx.stop,
    )?;
    Ok(had.list.iter().any(|w| {
        matches!(*w, Finding::CurveShape { test: t, at: x, .. }
            if t == test && (x == at || (lo <= x && x <= hi)))
    }))
}

/// Whether an edge of `base` `is` the one asked for: the one of the id `id` first, which it is
/// unless the edit numbered it anew. `false` where the pass over them cannot be [`paid`] for.
fn among<'b>(
    base: &'b Brep,
    id: EdgeId,
    budget: &mut Budget,
    mut is: impl FnMut(Edge<'b>) -> bool,
) -> bool {
    base.edge(id).is_some_and(&mut is)
        || (paid(budget, base.edges().count()) && base.edges().any(is))
}

/// Whether the budget pays for a pass over `n` entities, a unit for each [`A_UNIT`]. Where it does not,
/// nothing is looked up and the finding stays the step's: a short budget excuses no fault.
fn paid(budget: &mut Budget, n: usize) -> bool {
    let work = (n / A_UNIT) as u64 + 1;
    budget.remaining() >= work && budget.charge(work).is_ok()
}

/// The entities of the base looked at for one unit of the budget.
const A_UNIT: usize = 16;

/// Whether a record is no wider than another; one that is not there claims nothing past the zone.
fn no_wider(now: Option<&Recorded>, was: Option<&Recorded>) -> bool {
    let mm = |r: Option<&Recorded>| r.map_or(0.0, |r| r.acc.length().mm());
    mm(now) <= mm(was)
}

/// Whether `now` is `was` or a piece of it: the same curve value over a stretch within its own (not
/// a refit, whose curve is another value).
fn piece_of(now: Edge<'_>, was: Edge<'_>) -> bool {
    match (now.shape(), was.shape()) {
        (
            EdgeShape::Curve {
                curve: c,
                interval: i,
            },
            EdgeShape::Curve {
                curve: d,
                interval: j,
            },
        ) => j.min() <= i.min() && i.max() <= j.max() && c == d,
        _ => false,
    }
}

/// Whether `now` runs between faces on the surfaces `was` ran between, each one once.
fn between_same(now: Edge<'_>, was: Edge<'_>) -> bool {
    let mut left: Vec<_> = was.uses().map(|u| u.face().surface()).collect();
    now.uses().all(|u| {
        let s = u.face().surface();
        let at = left.iter().position(|w| *w == s);
        at.map(|i| left.swap_remove(i)).is_some()
    }) && left.is_empty()
}

/// Whether each end of the piece `now` of `was` is that edge's own end, or, where not all have to
/// be (`whole`), stands [`beside`] its vertex.
fn ends_held(now: Edge<'_>, was: Edge<'_>, whole: bool, zone: f64) -> bool {
    let (Some(i), Some(j)) = (interval(now), interval(was)) else {
        return false;
    };
    [
        (
            i.0 == j.0 && now.start().point() == was.start().point(),
            EdgeEnd::Start,
        ),
        (
            i.1 == j.1 && now.end().point() == was.end().point(),
            EdgeEnd::End,
        ),
    ]
    .into_iter()
    .all(|(same, end)| same || (!whole && beside(now, end, zone)))
}

/// The stretch of its curve an edge runs over.
fn interval(e: Edge<'_>) -> Option<(f64, f64)> {
    match e.shape() {
        EdgeShape::Curve { interval, .. } => Some((interval.min(), interval.max())),
        EdgeShape::Collapsed => None,
    }
}

/// Whether the curve of `e` runs past its vertex at `end` no farther along itself than the zone and the
/// vertex's record: what else parts the two is square to the curve. `false` where the curve stands
/// still there, unless the two are that close altogether.
fn beside(e: Edge<'_>, end: EdgeEnd, zone: f64) -> bool {
    if !end_bridged(e, end, zone) {
        return true;
    }
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return false;
    };
    let (v, t, side) = match end {
        EdgeEnd::Start => (e.start(), interval.min(), Approach::Above),
        EdgeEnd::End => (e.end(), interval.max(), Approach::Below),
    };
    let jet = curve.jet::<1>(t, side);
    let [along] = jet.d;
    let speed = along.length();
    let off = v.point() - jet.point;
    let p = v.point();
    let size = p.x.abs().max(p.y.abs()).max(p.z.abs());
    let reach = zone + v.accuracy().map_or(0.0, |r| r.acc.length().mm()) + gamma(64) * size;
    speed > 0.0 && off.dot(along).abs() <= reach * speed
}
