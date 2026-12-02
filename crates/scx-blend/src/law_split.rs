// Written for solidcorex. Apache-2.0.
//! A law of several pieces, or one asked along a tangent chain of edges, is blended on its
//! edges placed and cut at its breaks (row `PT200`; the pin's `fillet_variable` with a
//! knotted law, `blend_law_corners`, and its law along a tangent chain, `chain_of_radii`,
//! #19147).
//!
//! Each piece of an [`EdgeLaw`] is one polynomial, which the definition's
//! [`scx_surface::blend::Law`] holds, and a span's series never crosses a break. So before
//! the blend, the ask's edges are walked as one open chain from the law's `from`, each edge
//! given its share of the law, and each cut at every break inside its share
//! ([`scx_brep::Draft::split_edge`]). The pieces stay in the one ask (one chain, so each
//! break's vertex, with only the two pieces at it, is a plain join), and the law is
//! [`EdgeLaw::placed`] on every edge and piece, so each reads its own part of the law. A
//! trace step lands on the break, as the pin's does on a law corner (pin #22016,
//! `landed_on_through_point`): the join's limit is the vertex.
//!
//! An edge's share is the pin's (#19147): its parameter interval, stretched so the chain's
//! speed agrees where two edges meet (each edge's stretch is the one before's times its
//! entry speed over the one before's exit speed), so the law is one function of the joined
//! curve's parameter; for lines and arcs, of length along the chain.
//!
//! The pin cuts its round only at the law's corners and marches a smooth knot through; here
//! every break is cut, smooth or not (a span's series may not cross a polynomial break), so a
//! smooth knot leaves an edge between two faces of the round that meet tangent there.
//!
//! [`LawRound::CrossSection`]'s sections are the ball's great circles, the same either side
//! of a break, so the pieces' faces meet on one section. [`LawRound::RollingBall`]'s touch
//! circles differ either side of a corner (the slope changes): the pin joins them by the
//! corner ball's zone where the round dips there and by the pieces' crossing where it peaks.
//! Neither is built, so such a corner is refused by name ([`SizeError::LawCornerRolling`]).
//!
//! Asks with no law of several pieces or edges cost one scan of the asks and nothing else.

use std::collections::BTreeMap;

use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, SplitError, VertexId};
use scx_nurbs::Approach;
use scx_surface::blend::LawRound;

use crate::error::{PlanError, TraceError};
use crate::{BlendAsk, InsertError, Size, SizeError};

/// The body with the asked law edges cut at their laws' breaks.
pub(crate) struct Cut {
    /// The cut body.
    pub body: Brep,
    /// What the cut changed.
    pub changes: Changes,
    /// The asks on the cut body: each law edge's pieces in its place, the law placed.
    pub asks: Vec<BlendAsk>,
    /// Each piece of a cut edge to the asked edge it is part of.
    pub back: BTreeMap<EdgeId, EdgeId>,
}

/// [`Cut`] of `body` for `asks`; `None` where no ask's law has more than one piece or edge.
///
/// # Errors
///
/// [`InsertError::Plan`] with a [`SizeError`] for a law whose `from` is not an end of its
/// chain ([`SizeError::LawNotOnEdge`]), edges that are not one open chain from there
/// ([`SizeError::LawChain`]), a rolling-ball law with a corner
/// ([`SizeError::LawCornerRolling`]), or an edge that does not cut
/// ([`SizeError::LawBreaks`]); [`InsertError::Full`] and [`InsertError::Finish`] for the
/// draft.
pub(crate) fn cut(
    body: &Brep,
    asks: &[BlendAsk],
    cx: &mut Cx<'_>,
) -> Result<Option<Cut>, InsertError> {
    let placed =
        |a: &BlendAsk| matches!(a.size, Size::Law(l) if l.pieces() > 1 || a.edges.len() > 1);
    if !asks.iter().any(placed) {
        return Ok(None);
    }
    let refuse = |ask: usize, edge: EdgeId, cause: SizeError| {
        InsertError::Plan(PlanError::Trace {
            ask,
            cause: TraceError::Size { edge, cause },
        })
    };
    let mut draft = body.clone().into_draft();
    let mut out = asks.to_vec();
    let mut back = BTreeMap::new();
    for (i, ask) in out.iter_mut().enumerate() {
        let Size::Law(law) = ask.size else {
            continue;
        };
        if !placed(ask) {
            continue;
        }
        let Some(&first) = ask.edges.first() else {
            continue;
        };
        if law.round() == LawRound::RollingBall
            && let Some(j) = (1..law.pieces()).find(|&j| law.corner(j))
        {
            let at = law.breaks().get(j).copied().unwrap_or(f64::NAN);
            return Err(refuse(
                i,
                first,
                SizeError::LawCornerRolling { edge: first, at },
            ));
        }
        let links = chain(body, &ask.edges, law.from()).map_err(|(e, c)| refuse(i, e, c))?;
        let total: f64 = links.iter().map(|l| l.share).sum();
        let mut placed_law = law;
        let mut pieces = Vec::with_capacity(links.len() + law.pieces());
        let mut run = 0.0;
        for (n, link) in links.iter().enumerate() {
            let e = link.edge;
            let s0 = run / total;
            run += link.share;
            // the chain's far end is 1 exactly
            let s1 = if n + 1 == links.len() {
                1.0
            } else {
                run / total
            };
            let [ts, te] = link.ends;
            let length = (te - ts) / (s1 - s0);
            let tf = ts - s0 * length;
            let place = [tf, tf + length];
            if !(length.is_finite() && place.iter().all(|t| t.is_finite())) {
                return Err(refuse(i, e, SizeError::LawChain { edge: e }));
            }
            // cut from the top of the parameter down: `e` keeps the bottom each time; a break
            // within a rounding of a chain vertex is that vertex
            let slack = 1e-9;
            let mut at: Vec<f64> = law
                .breaks()
                .iter()
                .skip(1)
                .take(law.pieces().saturating_sub(1))
                .filter(|&&b| b > s0 + slack && b < s1 - slack)
                .map(|b| tf + b * length)
                .collect();
            at.sort_by(|a, b| b.total_cmp(a));
            let mut cut = vec![e];
            for t in at {
                let (_, new) = draft.split_edge(e, t).map_err(|c| match c {
                    SplitError::Full(_) => InsertError::Full,
                    _ => refuse(i, e, SizeError::LawBreaks { edge: e }),
                })?;
                back.insert(new, e);
                cut.push(new);
            }
            for &piece in &cut {
                placed_law = placed_law
                    .placed(piece, place)
                    .ok_or_else(|| refuse(i, piece, SizeError::LawChain { edge: piece }))?;
            }
            pieces.extend(cut);
        }
        ask.size = Size::Law(placed_law);
        ask.edges = pieces;
    }
    let (body, changes) = draft
        .finish(cx.doc)
        .map_err(|u| InsertError::Finish(Box::new(u.cause)))?;
    Ok(Some(Cut {
        body,
        changes,
        asks: out,
        back,
    }))
}

/// One edge of a law's chain.
struct Link {
    edge: EdgeId,
    /// The edge's parameters at its end toward the law's `from` and at its other end.
    ends: [f64; 2],
    /// Its share of the chain (module docs).
    share: f64,
}

/// `edges` walked as one open chain from vertex `from`, each with its share (module docs),
/// or the edge that refuses and why.
fn chain(body: &Brep, edges: &[EdgeId], from: VertexId) -> Result<Vec<Link>, (EdgeId, SizeError)> {
    let mut left = edges.to_vec();
    let mut links: Vec<Link> = Vec::with_capacity(edges.len());
    let mut at = from;
    let (mut stretch, mut exit) = (1.0, None::<f64>);
    while let Some(&head) = left.first() {
        let next = left
            .iter()
            .position(|&e| body.edge(e).is_some_and(|g| g.ends().contains(&at)));
        let Some(k) = next else {
            let e = head;
            return Err(if links.is_empty() {
                (e, SizeError::LawNotOnEdge { edge: e, from })
            } else {
                (e, SizeError::LawChain { edge: e })
            });
        };
        let e = left.remove(k);
        let not_on = (e, SizeError::LawNotOnEdge { edge: e, from });
        let g = body.edge(e).ok_or(not_on.clone())?;
        let EdgeShape::Curve { curve, interval } = g.shape() else {
            return Err((e, SizeError::LawBreaks { edge: e }));
        };
        let (lo, hi) = (interval.min(), interval.max());
        let (ends, side, far) = match g.ends() {
            [a, b] if a == b => return Err(not_on),
            [a, b] if a == at => ([lo, hi], [Approach::Above, Approach::Below], b),
            [a, _] => ([hi, lo], [Approach::Below, Approach::Above], a),
        };
        let speed = |t: f64, s: Approach| curve.jet::<1>(t, s).d[0].length();
        let (entry, leave) = (speed(ends[0], side[0]), speed(ends[1], side[1]));
        if !(entry.is_finite() && leave.is_finite() && entry > 0.0 && leave > 0.0) {
            return Err((e, SizeError::LawChain { edge: e }));
        }
        if let Some(before) = exit {
            stretch *= entry / before;
        }
        exit = Some(leave);
        let share = (hi - lo) * stretch;
        if !(share.is_finite() && share > 0.0) {
            return Err((e, SizeError::LawChain { edge: e }));
        }
        links.push(Link {
            edge: e,
            ends,
            share,
        });
        at = far;
        // an open chain: it does not come back to its start
        if at == from && !left.is_empty() {
            return Err((e, SizeError::LawChain { edge: e }));
        }
    }
    if let [_, .., last] = links.as_slice()
        && at == from
    {
        return Err((last.edge, SizeError::LawChain { edge: last.edge }));
    }
    Ok(links)
}
