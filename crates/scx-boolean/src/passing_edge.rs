// Written for solidcorex. Apache-2.0.
//! A seam of one operand that passes a corner of the section a hair beside it (`PF12710`).
//!
//! **The case.** An edge `g` of one body meets a face `f` of the other at a point `P`: two of the
//! section's curves end there, one for each face beside `g`. An edge `e` of `f` (a ball's seam) passes
//! `P` nearer than the coincidence, so `e` goes through `P` too and is cut there. A little on it crosses
//! one of the two curves, at `Q`. How far on is its distance from `P` over the sine of its angle to the
//! curve, so `Q` can stand past the coincidence though `e` never leaves it: a ball of radius 10, its seam
//! `8e-6` beside the edge of a box, crosses the box's side `2.5e-5` from the corner. Then `f` has two
//! edges from `P` to `Q`, the section's and a piece of `e`, and between them a face thinner than the
//! resolution whose class no point of it tells.
//!
//! **The rule.** The two are one edge (entities within coincidence of each other all along coincide,
//! the 12-10 ruling, clause (a)): the piece of `e` lies on the other operand's face. It is given here as
//! the [`Lying`] piece it is, and stage 5 folds the section into it ([`crate::imprint`], `doubled`).
//! Stage 2 gives no such piece: it reads `e` against that face alone, which it crosses at an open angle.
//! `e` stays where it is, and both places stay.
//!
//! **A seam alone** ([`bounds_nothing`]): what goes is a sliver of one wall between a line that bounds
//! nothing and the section. Beside an edge between two walls the same sliver can be the end of a body
//! exactly as thin as the resolution (two rods' lens at a chamfer), which stays (D190).
//!
//! It is decided once, from a proof: every point of the section's piece is within the edge's
//! coincidence of the piece of `e` ([`near`]), or no farther than the two end apart at a merged point
//! that holds both ends ([`lens_reach`]). Nothing else is between the two places on `e`.

use std::collections::BTreeSet;

use scx_brep::{Edge, EdgeId, EdgeShape, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_ssi::analytic::Contact;

use crate::contact::On;
use crate::error::BooleanError;
use crate::faceface::{FaceFace, Lying, Section, curve_failed};
use crate::geom::{Operands, Side, recorded};
use crate::imprint::{lens_reach, near};
use crate::points::Point;
use crate::seam_strip::{Join, apply, covered_paid};

/// What the merged point `p` is on, of `side`.
fn on_side(p: &Point, side: Side) -> &[On] {
    let [a, b] = &p.on;
    match side {
        Side::A => a,
        Side::B => b,
    }
}

/// The parameter of `side`'s `edge` at the merged point `p`, where `p` is on it.
fn at(ops: Operands<'_>, side: Side, edge: EdgeId, p: &Point) -> Option<f64> {
    let e = ops.of(side).edge(edge)?;
    let EdgeShape::Curve { interval, .. } = e.shape() else {
        return None;
    };
    let [first, last] = e.ends();
    on_side(p, side).iter().find_map(|on| match *on {
        On::Edge { edge: x, t } if x == edge => Some(t),
        // a closed edge's vertex is at both of its ends
        On::Vertex(v) if first != last && v == first => Some(interval.min()),
        On::Vertex(v) if first != last && v == last => Some(interval.max()),
        _ => None,
    })
}

/// Joins two merged points that are one place read twice, no farther apart than the merge lets one
/// point spread, where one is on nothing the other is not on:
///
/// - the ends of a section without length on its own curve: a traced one, whose start and whose crossing
///   with the passing edge are one place to the trace, though the merge holds them apart (a ring's seam
///   `8e-6` beside a box's edge: `1.36e-5`). Left, the section's next piece starts at the crossing's
///   vertex with its curve at the corner's;
/// - the ends of an edge's piece on a face, where nothing else ends at one of them: every section has its
///   end at the other, and no section ends inside a face, so the edge crosses the face there. (A box's
///   leaning edge crosses a cone `1.2e-5` beside its seam: it passes the seam `1.14e-5` on, and the
///   corner's curves end there.) Left, the piece bounds nothing on one side, and the draft doesn't close.
///
/// perf: for each section three points of its curve; for each short lying piece a pass over the pieces.
fn one_place(
    ops: Operands<'_>,
    points: &mut Vec<Point>,
    ff: &mut FaceFace,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let rounding = scx_num::tol::rounding_of_copies(ops.size()).mm();
    let most = 2.0 * ops.coincidence(None, None);
    let mut joins: Vec<Join> = Vec::new();
    let mut join = |from: usize, into: usize, budget: &mut Budget| {
        let (Some(f), Some(t)) = (points.get(from), points.get(into)) else {
            return Ok::<bool, BooleanError>(false);
        };
        let taken = |i: usize| joins.iter().any(|j| j.from == i || j.into == i);
        let one = from != into
            && f.at.distance(t.at) <= most
            && !taken(from)
            && !taken(into)
            && covered_paid(ops, f, t, budget, stop)?;
        if one {
            joins.push(Join { from, into });
        }
        Ok(one)
    };
    for s in &ff.sections {
        let Some([p, q]) = s.ends else { continue };
        // its ends on its curve apart by rounding alone, and no closed curve's one place
        let (first, last) = (s.curve.point(s.t.min()), s.curve.point(s.t.max()));
        let mid = s.curve.point(s.t.mid());
        if first.distance(last).max(first.distance(mid)) <= rounding && !join(q, p, budget)? {
            join(p, q, budget)?;
        }
    }
    for (i, l) in ff.lying.iter().enumerate() {
        let [p, q] = l.ends;
        let near = |a: usize, b: usize| matches!((points.get(a), points.get(b)), (Some(a), Some(b)) if a.at.distance(b.at) <= most);
        if p == q || !near(p, q) {
            continue;
        }
        budget.charge((ff.sections.len() + ff.lying.len()) as u64)?;
        let alone = |x: usize| {
            !(ff.sections.iter()).any(|s| s.ends.is_some_and(|e| e.contains(&x)))
                && !(ff.lying.iter().enumerate()).any(|(k, m)| k != i && m.ends.contains(&x))
                && !ff.touches.iter().any(|t| t.point == Some(x))
                && !ff.dips.iter().any(|d| d.point == x)
                && !ff.shared_corners.iter().any(|&(_, c)| c == x)
        };
        for (from, into) in [(q, p), (p, q)] {
            if alone(from) && !alone(into) && join(from, into, budget)? {
                break;
            }
        }
    }
    if !joins.is_empty() {
        apply(points, ff, &joins, &[], &BTreeSet::new());
    }
    Ok(())
}

/// The pieces of the operands' edges that a section runs beside from one merged point to another
/// (module docs), as lying pieces of `ff`.
///
/// perf: for each section the entities of its two points; only where one edge holds both, a pass over the
/// points and the lying pieces and the two curves' closed-form distance.
///
/// # Errors
///
/// [`BooleanError::Cancelled`] when `stop` is set, [`BooleanError::Exhausted`] when `budget` runs out,
/// and the proof's curve failures.
pub(crate) fn passing_edges(
    ops: Operands<'_>,
    points: &mut Vec<Point>,
    ff: &mut FaceFace,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    one_place(ops, points, ff, budget, stop)?;
    let mut found: Vec<Lying> = Vec::new();
    for s in &ff.sections {
        if s.contact != Contact::Transversal || ff.opened.contains(&s.faces) {
            continue;
        }
        for side in Side::BOTH {
            if let Some(l) = beside(ops, points, s, side, budget, stop)?
                && !ff.lying.iter().chain(&found).any(|x| {
                    (x.side, x.edge, x.face) == (l.side, l.edge, l.face)
                        && x.t.min() < l.t.max()
                        && l.t.min() < x.t.max()
                })
            {
                found.push(l);
            }
        }
    }
    ff.lying.append(&mut found);
    Ok(())
}

/// Whether both sides of `e` are the face `own`: a seam, or a line across the face.
pub(crate) fn bounds_nothing(e: Edge<'_>, own: FaceId) -> bool {
    e.fins().count() == 2 && e.fins().all(|f| f.face == own)
}

/// The piece of an edge of `side`'s face that the section `s` runs beside from end to end.
fn beside(
    ops: Operands<'_>,
    points: &[Point],
    s: &Section,
    side: Side,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Lying>, BooleanError> {
    let [fa, fb] = s.faces;
    let (own, other) = match side {
        Side::A => (fa, fb),
        Side::B => (fb, fa),
    };
    let Some(([p, q], [from, to])) = s.ends.and_then(|e| {
        let [p, q] = e;
        (p != q).then_some(())?;
        Some((e, [points.get(p)?, points.get(q)?]))
    }) else {
        return Ok(None);
    };
    let edges = on_side(from, side).iter().chain(on_side(to, side));
    for on in edges {
        let On::Edge { edge, .. } = *on else { continue };
        let (Some(a), Some(b)) = (at(ops, side, edge, from), at(ops, side, edge, to)) else {
            continue;
        };
        let Some(e) = ops.of(side).edge(edge) else {
            continue;
        };
        let (EdgeShape::Curve { curve, .. }, Some(t)) =
            (e.shape(), Extent1d::new(a.min(b), a.max(b)))
        else {
            continue;
        };
        if t.min() >= t.max() || !bounds_nothing(e, own) {
            continue;
        }
        stop.check()?;
        budget.charge(points.len() as u64)?;
        let between =
            |x: &Point| at(ops, side, edge, x).is_some_and(|u| t.min() < u && u < t.max());
        if points.iter().any(between) {
            continue;
        }
        let reach = ops.coincidence(recorded(e.accuracy()), None);
        let reach = lens_reach(
            curve,
            t,
            &s.curve,
            s.t,
            reach,
            2.0 * ops.coincidence(None, None),
        );
        if near(curve, t, &s.curve, s.t, reach, &[], reach, budget, stop)
            .map_err(|e| curve_failed(e, edge, side))?
            .is_some()
        {
            return Ok(Some(Lying {
                side,
                edge,
                face: other,
                t,
                along: None,
                ends: if a < b { [p, q] } else { [q, p] },
            }));
        }
    }
    Ok(None)
}
