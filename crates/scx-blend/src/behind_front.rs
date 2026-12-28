// Written for solidcorex. Apache-2.0.
//! What the opening beside a blend does behind the front wall its picked edge ends on (row
//! `PF11166`, Brett D193).
//!
//! An edge over a window or beside a notch ends on a wall. Past that end the opening may widen
//! behind that wall's own plane: the ceiling the blend stands on goes on there, up to a wall
//! farther out. [`behind`] is the one place that asks this, of one end of one edge on one face,
//! before anything is built. What a blend then does is the caller's setting at that end
//! ([`BlendOptions::style_at`](crate::BlendOptions::style_at)):
//! - [`EndStyle::Square`](crate::EndStyle::Square) ends it on the front wall's plane at every size,
//!   and the ceiling behind stays ([`WarningKind::BlendStoppedAtEnd`](scx_brep::op::WarningKind::BlendStoppedAtEnd));
//! - [`EndStyle::RunOn`](crate::EndStyle::RunOn) takes it on to the wall that stands there;
//! - [`EndStyle::AsBefore`](crate::EndStyle::AsBefore), the rule before: it ends on the plane where it
//!   fits there ([`contact_reaches_foot`], row `PF7818`) and runs on to the wall where it does not.
//!
//! With the first, the order of blends can tell in the result. A blend of the front wall's own edge moves
//! the plane the next one ends on, so what is blended first decides how far the other goes: 114.57
//! or 117.32 mm3 for the same chamfers. Brett's answer is that this is said, not cured.

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Vec3;
use scx_surface::Plane;

use scx_brep::op::Cx;

use crate::insert::InsertError;
use crate::opening::{Bound, bound, comes_past, other_foot, seen_at};
use crate::round_into_wall::leaving;

/// How far from one line two feet's unit directions read as running on into each other.
const IN_LINE: f64 = 1e-6;

/// What the opening does past the end of a picked edge ([`behind`]).
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum Behind {
    /// The walls there bound it and it goes nowhere past the front wall's plane by more than the
    /// tolerance: every style ends the blend alike. The feet are [`Bound::Across`]'s.
    Plain {
        feet: Vec<EdgeId>,
        whole: bool,
        until: Option<Extent1d>,
        past: f64,
    },
    /// The walls there bound it, and it goes on past the front wall's plane: by `past`, or by an
    /// amount that is not established. The feet are [`Bound::Across`]'s.
    Widens {
        feet: Vec<EdgeId>,
        whole: bool,
        until: Option<Extent1d>,
        past: Option<f64>,
        /// The front runs into the wall behind it without a fold (the end of a round made before): there
        /// is no front plane to stop on.
        smooth: bool,
    },
    /// No wall stands behind ([`Bound::Around`]), or the edge stands on the front wall's top.
    Shelf,
    /// Not established: never one of the others.
    Unread,
}

/// What the opening does behind the front wall whose foot `foot` leaves the end of `pick` on the plane
/// `face`, as deep as the blend is there (`reach`). `is_wall` tells the feet of walls; of a run
/// of them read already, `run` holds those that count.
///
/// # Errors
///
/// `is_wall`'s.
pub(crate) fn behind<E>(
    body: &Brep,
    on @ (face, _): (FaceId, &Plane),
    [foot, pick]: [EdgeId; 2],
    (reach, tol): (f64, f64),
    run: Option<&[EdgeId]>,
    mut is_wall: impl FnMut(EdgeId) -> Result<bool, E>,
) -> Result<Behind, E> {
    if let Some(top) = other_foot(body, face, [foot, pick])
        && is_wall(top)?
    {
        return Ok(Behind::Shelf);
    }
    let own = |e: EdgeId| match run {
        Some(run) => Ok(run.contains(&e)),
        None => is_wall(e),
    };
    Ok(match bound(body, on, [foot, pick], reach, tol, own)? {
        None => Behind::Unread,
        Some(Bound::Around) => Behind::Shelf,
        Some(Bound::Across {
            feet,
            whole,
            until,
            past: Some(past),
        }) if past <= tol => Behind::Plain {
            feet,
            whole,
            until,
            past,
        },
        Some(Bound::Across {
            feet,
            whole,
            until,
            past,
        }) => Behind::Widens {
            smooth: no_fold(body, on, [foot, pick], &feet, (reach, tol)),
            feet,
            whole,
            until,
            past,
        },
    })
}

/// Whether the run `feet` leaves the front wall's plane without a fold before it: on a curved foot, or
/// one that runs on smoothly from the front's. `false` where that is not read.
fn no_fold(
    body: &Brep,
    on: (FaceId, &Plane),
    at: [EdgeId; 2],
    feet: &[EdgeId],
    (reach, tol): (f64, f64),
) -> bool {
    let Some((from, into, away)) = seen_at(body, on, at) else {
        return false;
    };
    let mut before: Option<EdgeId> = None;
    for &g in feet {
        let Some(e) = body.edge(g) else {
            return false;
        };
        if let Some(b) = before {
            let joint = body
                .edge(b)
                .and_then(|b| b.ends().into_iter().find(|v| e.ends().contains(v)));
            let way = |e| joint.and_then(|v| leaving(body, e, v));
            match (way(b), way(g)) {
                (Some(p), Some(q)) if p.cross(q).length() <= IN_LINE && p.dot(q) < 0.0 => {}
                _ => return false,
            }
        }
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return false;
        };
        if comes_past(curve, *interval, (from, away), (from, into), reach, tol) {
            return true;
        }
        before = Some(g);
    }
    false
}

/// The end the edges `foot` and `pick` share.
pub(crate) fn end_of(body: &Brep, [foot, pick]: [EdgeId; 2]) -> Option<VertexId> {
    let (e, g) = (body.edge(pick)?, body.edge(foot)?);
    g.ends().into_iter().find(|v| e.ends().contains(v))
}

/// Whether the contact of a blend, `back` in along the unit direction `into`, is on the face
/// `face`, its boundary included, beside `edge`'s end at the straight edge `end` and where it meets the
/// line of `end`: the blend fits at that end. By the rule before D193 it then ends on the plane there
/// whatever the opening does behind it (row `PF7818`). `false` for a line it does not meet.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn contact_reaches_foot(
    body: &Brep,
    (edge, face): (EdgeId, FaceId),
    end: EdgeId,
    (into, back): (Vec3, f64),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let Some(v) = end_of(body, [end, edge]) else {
        return Ok(false);
    };
    let point = |v: VertexId| body.vertex(v).map(scx_brep::Vertex::point);
    let far = body
        .edge(end)
        .and_then(|g| g.ends().into_iter().find(|x| *x != v));
    let (Some(from), Some(far)) = (point(v), far.and_then(point)) else {
        return Ok(false);
    };
    let run = far - from;
    let depth = run.dot(into);
    if depth <= cx.doc.resolution().approx().mm() {
        return Ok(false);
    }
    for at in [from + into * back, from + run * (back / depth)] {
        let on = scx_bodyq::face_contains(body, face, at, budget, cx.stop);
        if crate::insert::not_on(on)? {
            return Ok(false);
        }
    }
    Ok(true)
}
