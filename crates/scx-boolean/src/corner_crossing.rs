// Written for solidcorex. Apache-2.0.
//! Crossings of two edges that can only be a corner both operands have (PF7886; the pin's
//! #36782, `ProtoTopologyManager::crossing_at_shared_corner`).
//!
//! **The case.** A vertex `v` of one operand is within coincidence of a vertex `w` of the
//! other. Straight edges `e` from `v` and `g` from `w` leave it at a shallow angle `θ`, and `w`
//! stands a gap off `e`: the two cross at that gap over `sin θ` from the corner, past the
//! coincidence for a small `θ` (2.2e-5 for a gap of 3.5e-6 at 9 degrees).
//!
//! **The proof.** Another edge `h` leaves `w`, and it and `e` run along each other: straight,
//! together at the corner, and the far end of the shorter one on the other, so within
//! coincidence all the way. They are one edge of the result. `g` and `h` are two lines through
//! `w`, which meet once, so `g` meets that one edge at the corner and nowhere else. A second
//! place would split `e` and `g` beside the corner and not `h`. The piece of `g` up to the
//! crossing runs from within coincidence of `e` onto it, so all of it lies on that edge: with the
//! crossing left out nothing is cut and nothing is gone.
//!
//! Without such an `h` the crossing stays: two edges that leave a corner at a shallow angle and
//! cross beyond it are one up to the crossing and two past it.
//!
//! # A curve that hasn't left the edge yet (issue 1088)
//!
//! **The case.** The corner `w` stands anywhere on `e`, and `g` is a curve that leaves it nearly along
//! `e`: the line of a round on a box's top, which touches the box's edge at its two ends and goes
//! 1.2e-5 away from it between them. Fitted, it starts 2e-7 on the wrong side and crosses `e` 0.02 from
//! `w`. Another edge `h` of the same body runs along `e` from `w`, past that place. The crossing cut `e`
//! and `g` and not `h`, so the piece of `e` that `h` lies on was missing. An arc against a line states
//! the same place as one touch.
//!
//! **The proof.** `g` is proved to run along `e` from `w` to that place, within the coincidence of the
//! two edges ([`runs_along`]): all of it up to there is on `e`, and so is `h` beside it. `h` is proved to run along `e` to its other end, or as far as `e` goes, so `h` is the edge of
//! its body that lies on `e`. `g` is not proved to, so it is the one that leaves. With the place left out
//! nothing is cut and nothing is gone.
//!
//! **A seam of `e` before the place** is a vertex that both `g` and `h` pass within coincidence. Read on
//! both, it made one edge of the two up to there, with four faces. By the same proof it is on `h` alone.
//!
//! Where `h` runs the other way, or ends before the place, the crossing cuts no piece that `h` lies on: it
//! stays. So it does wherever `g` is farther from `e` than the coincidence somewhere before it.
//!
//! Where `e` ends at the place, or before it and another edge of its body goes on, the place stays: a
//! corner of that body is a place of its own.

use std::collections::BTreeSet;

use scx_brep::{Edge, EdgeId, EdgeShape, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::tol::rounding_of_copies;

use crate::contact::{Contact, Member, On};
use crate::error::BooleanError;
use crate::faceface::{EdgeArcs, RunProof, curve_failed, foot_within, runs_along};
use crate::geom::{Operands, Side, recorded};
use crate::points::as_vertex;

/// The member of `side`.
const fn of(c: &Contact, side: Side) -> Member {
    let [a, b] = c.members;
    match side {
        Side::A => a,
        Side::B => b,
    }
}

/// `contacts` without the crossings that are a corner both operands have (see the module).
pub(crate) fn without_corner_crossings(
    ops: Operands<'_>,
    mut contacts: Vec<Contact>,
) -> Vec<Contact> {
    // perf: a vertex pair is looked for only where two edges cross.
    let gone: Vec<bool> = contacts
        .iter()
        .map(|c| {
            Side::BOTH
                .into_iter()
                .any(|s| is_corner(ops, &contacts, c, s))
        })
        .collect();
    let mut gone = gone.into_iter();
    contacts.retain(|_| !gone.next().unwrap_or(false));
    contacts
}

/// Whether the crossing `c` of `side`'s edge `e` and the other side's `g` is a corner of both,
/// by an edge `h` of the other side that runs along `e` from it.
fn is_corner(ops: Operands<'_>, contacts: &[Contact], c: &Contact, side: Side) -> bool {
    let other = side.other();
    let (On::Edge { edge: e, .. }, On::Edge { edge: g, .. }) = (of(c, side).on, of(c, other).on)
    else {
        return false;
    };
    let (mine, theirs) = (ops.of(side), ops.of(other));
    let (Some(ee), Some(ge)) = (mine.edge(e), theirs.edge(g)) else {
        return false;
    };
    let tol = rounding_of_copies(ops.size()).mm();
    if c.tangent || !straight(ee, tol) || !straight(ge, tol) {
        return false;
    }
    let vertices = |k: &Contact| match (of(k, side).on, of(k, other).on) {
        (On::Vertex(v), On::Vertex(w)) => Some((v, w)),
        _ => None,
    };
    contacts.iter().filter_map(vertices).any(|(v, w)| {
        let Some(far_e) = far_end(ee, v).filter(|_| far_end(ge, w).is_some()) else {
            return false;
        };
        let Some(corner) = theirs.vertex(w) else {
            return false;
        };
        corner
            .edges()
            .filter(|h| h.id() != g && straight(*h, tol))
            .any(|h| {
                let Some(far_h) = far_end(h, w) else {
                    return false;
                };
                // how far along the two run together: to the end of one, on the other
                let together = contacts.iter().find_map(|k| {
                    let ends_on = match (of(k, side).on, of(k, other).on) {
                        (On::Vertex(p), On::Vertex(q)) => p == far_e && q == far_h,
                        (On::Edge { edge, .. }, On::Vertex(q)) => edge == e && q == far_h,
                        (On::Vertex(p), On::Edge { edge, .. }) => p == far_e && edge == h.id(),
                        _ => false,
                    };
                    ends_on.then(|| of(k, other).point.distance(corner.point()))
                });
                together.is_some_and(|l| of(c, other).point.distance(corner.point()) <= l)
            })
    })
}

/// The work of a walk over `n` entries, at most a foot on a line or an arc for each: a unit for every
/// 64, as a curve read segment by segment costs. A foot on a spline is charged by its search.
const fn walked(n: usize) -> u64 {
    n as u64 / 64
}

/// The corners of either side that the contacts have on an edge of the other, or at its end.
struct Corners<'a> {
    contacts: &'a [Contact],
    // perf: listed at the first question, which few Booleans ask, once and paid.
    on: Option<BTreeSet<(Side, VertexId, EdgeId)>>,
}

impl Corners<'_> {
    /// Whether a contact has the corner `w` of `side` on the other side's edge `e`, or at its end.
    fn has(
        &mut self,
        ops: Operands<'_>,
        (side, w): (Side, VertexId),
        e: EdgeId,
        budget: &mut Budget,
    ) -> Result<bool, BooleanError> {
        if self.on.is_none() {
            let mut on = BTreeSet::new();
            budget.charge(walked(self.contacts.len()))?;
            for c in self.contacts {
                for at in Side::BOTH {
                    if let On::Vertex(v) = of(c, at).on {
                        let edges = edges_at(ops, at.other(), c);
                        budget.charge(walked(edges.len()))?;
                        on.extend(edges.into_iter().map(|e| (at, v, e)));
                    }
                }
            }
            self.on = Some(on);
        }
        Ok(self
            .on
            .as_ref()
            .is_some_and(|on| on.contains(&(side, w, e))))
    }
}

/// `contacts` without the places where an edge meets one it hasn't left yet since a corner on it
/// (issue 1088, see the module).
///
/// # Errors
///
/// The budget's, the stop's, and those of a foot on an edge that is not found.
pub(crate) fn without_meetings_before_leaving(
    ops: Operands<'_>,
    mut contacts: Vec<Contact>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Contact>, BooleanError> {
    let mut gone = Vec::with_capacity(contacts.len());
    let mut corners = Corners {
        contacts: &contacts,
        on: None,
    };
    for c in &contacts {
        gone.push(
            meets_before_leaving(ops, &mut corners, c, Side::A, budget, stop)?
                || meets_before_leaving(ops, &mut corners, c, Side::B, budget, stop)?,
        );
    }
    let mut gone = gone.into_iter();
    contacts.retain(|_| !gone.next().unwrap_or(false));
    Ok(contacts)
}

/// The edges of `side` that end at the vertex `c`'s member stands at, or the member's own edge where it
/// stands at none.
fn edges_at(ops: Operands<'_>, side: Side, c: &Contact) -> Vec<EdgeId> {
    if let Some(v) = as_vertex(ops, side, c).and_then(|v| ops.of(side).vertex(v)) {
        return v.edges().map(Edge::id).collect();
    }
    match of(c, side).on {
        On::Edge { edge, .. } => vec![edge],
        On::Vertex(_) | On::Face { .. } => Vec::new(),
    }
}

/// The edges of `side` that go on through `c`: as [`edges_at`], at a vertex only a closed edge, which
/// has its seam there.
fn edges_through(ops: Operands<'_>, side: Side, c: &Contact) -> Vec<EdgeId> {
    let mut on = edges_at(ops, side, c);
    if as_vertex(ops, side, c).is_some() {
        let closed = |e: Edge<'_>| {
            let [a, b] = e.ends();
            a == b
        };
        on.retain(|e| ops.of(side).edge(*e).is_some_and(closed));
    }
    on
}

/// Whether `c` is where an edge `g` of the other side meets `side`'s edge `e` before it leaves it: `g`
/// has run along `e` since its end on `e` and goes away from it later, and another edge of the other
/// side runs from that end along `e`, past this place, as long as there is an edge to run along.
fn meets_before_leaving(
    ops: Operands<'_>,
    corners: &mut Corners<'_>,
    c: &Contact,
    side: Side,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let other = side.other();
    let On::Edge { edge: g, t: at_g } = of(c, other).on else {
        return Ok(false);
    };
    let Some(g) = ops.of(other).edge(g) else {
        return Ok(false);
    };
    let met = edges_through(ops, side, c);
    // Beside an end of `g` the place is that end.
    if met.is_empty() || as_vertex(ops, other, c).is_some() {
        return Ok(false);
    }
    stop.check()?;
    for (w, from) in ends(g) {
        let Some(corner) = ops.of(other).vertex(w) else {
            continue;
        };
        budget.charge(walked(corner.edges().count().saturating_mul(met.len())))?;
        for h in corner.edges().filter(|h| h.id() != g.id()) {
            for &e in &met {
                // perf: asked first, since of two edges that leave a corner hardly ever both pass
                // one place: a foot for each edge at the corner, and no run is proved for any other.
                if passes(ops, (side, e), c, h, budget, stop)?
                    && corners.has(ops, (other, w), e, budget)?
                    && leaves_beside(ops, (side, e), (g, [from, at_g]), (h, w), budget, stop)?
                {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

/// Whether `h`, an edge of the other side, comes to the place `c` on `side`'s edge `e`, within the
/// coincidence of the two edges or the contact's own.
fn passes(
    ops: Operands<'_>,
    (side, e): (Side, EdgeId),
    c: &Contact,
    h: Edge<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let (Some(e), EdgeShape::Curve { curve, interval }) = (ops.of(side).edge(e), h.shape()) else {
        return Ok(false);
    };
    let at = of(c, side).point;
    let foot = foot_within(curve, interval, at, budget, stop)
        .map_err(|err| curve_failed(err, h.id(), side.other()))?;
    let reach = ops.coincidence(recorded(e.accuracy()), recorded(h.accuracy()));
    Ok(curve.point(foot).distance(at) <= reach.max(c.reach))
}

/// Whether the other side's `g` is proved to run along `side`'s edge `e` over the two parameters and
/// not to stay on it, and `h`, from the same corner `w`, is proved to stay.
fn leaves_beside(
    ops: Operands<'_>,
    e: (Side, EdgeId),
    (g, run): (Edge<'_>, [f64; 2]),
    (h, w): (Edge<'_>, VertexId),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    if !runs(ops, e, g, run, budget, stop)? {
        return Ok(false);
    }
    let mut on = false;
    for (_, from) in ends(h).filter(|(v, _)| *v == w) {
        on = on || stays(ops, e, h, from, budget, stop)?;
    }
    let [from, _] = run;
    Ok(on && !stays(ops, e, g, from, budget, stop)?)
}

/// The two ends of `x`, each with its parameter: none for an edge that is a point.
fn ends(x: Edge<'_>) -> impl Iterator<Item = (VertexId, f64)> {
    let at = match x.shape() {
        EdgeShape::Curve { interval, .. } => Some([interval.min(), interval.max()]),
        EdgeShape::Collapsed => None,
    };
    at.into_iter()
        .flat_map(move |at| x.ends().into_iter().zip(at))
}

/// Whether `x`, an edge of the other side, is proved to run along `side`'s edge `e` from its end at
/// `from` until one of the two ends: to its own other end, or to where it is beside an end of `e`.
fn stays(
    ops: Operands<'_>,
    (side, e): (Side, EdgeId),
    x: Edge<'_>,
    from: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let (Some(along), EdgeShape::Curve { curve, interval }) = (ops.of(side).edge(e), x.shape())
    else {
        return Ok(false);
    };
    let reach = ops.coincidence(recorded(along.accuracy()), recorded(x.accuracy()));
    let mut to = if from == interval.min() {
        interval.max()
    } else {
        interval.min()
    };
    let [a, b] = along.ends();
    // A closed edge has no end, only a seam to run through.
    for v in [a, b].into_iter().filter(|_| a != b) {
        let Some(end) = ops.of(side).vertex(v) else {
            continue;
        };
        let at = foot_within(curve, interval, end.point(), budget, stop)
            .map_err(|err| curve_failed(err, x.id(), side.other()))?;
        let beside = curve.point(at);
        if beside.distance(end.point()) <= reach
            && beside.distance(curve.point(from)) > reach
            && (at - from).abs() < (to - from).abs()
        {
            to = at;
        }
    }
    runs(ops, (side, e), x, [from, to], budget, stop)
}

/// Whether `x`, an edge of the other side, is proved to run along `side`'s edge `e` between two of its
/// parameters, within the coincidence of the two edges ([`runs_along`]; through a seam of `e` too).
fn runs(
    ops: Operands<'_>,
    (side, e): (Side, EdgeId),
    x: Edge<'_>,
    [from, to]: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let (EdgeShape::Curve { curve, .. }, Some(t)) =
        (x.shape(), Extent1d::new(from.min(to), from.max(to)))
    else {
        return Ok(false);
    };
    // Proved under `Proofs::Sample` too: a place is left out for good, and owes nothing.
    let proof = runs_along(
        ops,
        &EdgeArcs::default(),
        side,
        e,
        curve,
        t,
        [None, None],
        None,
        recorded(x.accuracy()),
        Proofs::Prove,
        budget,
        stop,
    )?;
    Ok(proof == RunProof::Proved)
}

/// Whether `e` is straight to `tol` over its whole length.
fn straight(e: Edge<'_>, tol: f64) -> bool {
    match e.shape() {
        EdgeShape::Curve { curve, interval } => curve.line_within(*interval, tol).is_some(),
        EdgeShape::Collapsed => false,
    }
}

/// The end of `e` that is not `v`, where the other one is.
fn far_end(e: Edge<'_>, v: VertexId) -> Option<VertexId> {
    let [a, b] = e.ends();
    match (a == v, b == v) {
        (true, false) => Some(b),
        (false, true) => Some(a),
        _ => None,
    }
}
