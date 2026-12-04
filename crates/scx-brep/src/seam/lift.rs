// Written for solidcorex. Apache-2.0.
//! A seam whose end lies on a feature of its face's rim (#24728): the wall of a notch cut
//! into a frustum's top rim, whose seam ends on the dip the frustum's side cuts into that
//! wall, or the frustum's own seam on the same dip. The seam's end cannot slide there, and
//! every turn that keeps it on the dip leaves the dip split at a vertex whose offset may not
//! exist.
//!
//! On a cylinder or a cone the seam is a ruling. Turned to an angle that no feature covers,
//! it meets its loop again on one arc of the rim (a circle about the axis): that arc is
//! split there, the seam ends at the new vertex, and the feature's edges run on past the
//! vertex the seam left.

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_surface::Surface;

use super::{FaceRead, Layout, Rims, Rotation, about_axis, carried};
use crate::document::Document;
use crate::draft::{Draft, EdgeJoin};
use crate::id::{EdgeId, FaceId, VertexId};
use crate::record::{EdgeShape, EdgeUse, FaceRecord};

/// A seam to move off a feature.
pub(super) struct Lift {
    /// The layout without the end that leaves: the rims' arcs are in none of its lists, so
    /// the hull of its `rest` is the features alone.
    pub(super) lay: Layout,
    /// The vertex the seam leaves.
    pub(super) left: VertexId,
    /// The seam's id.
    id: EdgeId,
    /// The seam (an index of the read edges), and which of its ends leaves.
    seam: (usize, usize),
    /// The loop of the face that holds the seam.
    at: usize,
    /// The seam loop's arcs about the axis (indices of the read edges).
    arcs: Vec<usize>,
}

/// Where the lifted end lands: the arc, its parameter there.
#[derive(Debug, Clone, Copy)]
pub(super) struct Onto {
    arc: EdgeId,
    t: f64,
}

/// The seam of `lay` as one to move off a feature: a cylinder's or cone's one seam, a
/// ruling, of whose two ends exactly one is left out to make the layout one the turn can
/// carry. `None` for any other shape.
pub(super) fn off_feature<I>(
    rec: &FaceRecord,
    read: &FaceRead,
    frame: &Frame,
    lay: &Layout,
    face: FaceId,
    edges: impl Fn() -> I,
) -> Option<Lift>
where
    I: Iterator<Item = (EdgeId, [VertexId; 2], bool)>,
{
    if !matches!(read.surface, Surface::Cylinder(_) | Surface::Cone(_)) {
        return None;
    }
    let &[seam] = lay.seams.as_slice() else {
        return None;
    };
    let e = read.edges.get(seam)?;
    if e.uses != 2
        || !matches!(
            e.shape,
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        )
    {
        return None;
    }
    let mut holding = rec
        .loops
        .iter()
        .enumerate()
        .filter(|(_, l)| l.uses.iter().any(|u| u.edge == e.id));
    let (at, seam_loop) = holding.next()?;
    if holding.next().is_some() {
        return None;
    }
    let mut found = None;
    for (end, &left) in e.ends.iter().enumerate() {
        if !lay.moved.contains(&left) {
            continue;
        }
        let moved: Vec<VertexId> = lay.moved.iter().copied().filter(|&v| v != left).collect();
        let (mut rims, mut rest, mut arcs) = (Vec::new(), Vec::new(), Vec::new());
        for (i, g) in read.edges.iter().enumerate() {
            if i == seam {
                continue;
            }
            if g.ends.iter().any(|v| moved.contains(v)) {
                rims.push(i);
            } else if g.uses == 1
                && g.ends[0] != g.ends[1]
                && matches!(&g.shape, EdgeShape::Curve { curve, .. }
                    if about_axis(curve, frame, g.reach))
                && seam_loop.uses.iter().any(|u| u.edge == g.id)
            {
                arcs.push(i);
            } else {
                rest.push(i);
            }
        }
        let lay = Layout {
            seams: vec![seam],
            rims,
            rest,
            moved,
        };
        // The seam's own use at the end that leaves is all the turn drops there.
        let others = edges().filter(|(id, ..)| *id != e.id);
        if arcs.is_empty()
            || edges().any(|(id, _, shared)| id == e.id && shared)
            || carried(read, frame, &lay, face, Rims::Broken, others).is_err()
        {
            continue;
        }
        if found.is_some() {
            return None;
        }
        found = Some(Lift {
            lay,
            left,
            id: e.id,
            seam: (seam, end),
            at,
            arcs,
        });
    }
    found
}

impl Lift {
    /// The seam, as an index of the read edges.
    pub(super) const fn seam_index(&self) -> usize {
        self.seam.0
    }

    /// The one arc the seam turned by `rot` ends on, and the face read with the seam grown
    /// (or shrunk) to it. No feature covers the new angle, so between its other end and the
    /// one arc that holds the angle the ruling lies inside the face. `None` where no arc or
    /// more than one holds the angle, or the seam would be no longer than its reach.
    pub(super) fn onto(
        &self,
        read: &FaceRead,
        frame: &Frame,
        rot: &Rotation,
    ) -> Option<(Onto, FaceRead)> {
        let (seam, end) = self.seam;
        let e = read.edges.get(seam)?;
        let EdgeShape::Curve {
            curve: curve @ Curve::Line(_),
            interval,
        } = &e.shape
        else {
            return None;
        };
        let z = frame.z().as_vec();
        let height = |t: f64| (curve.point(t) - frame.origin()).dot(z);
        let (lo, hi) = (interval.min(), interval.max());
        let (h0, h1) = (height(lo), height(hi));
        let mut found = None;
        for a in self.arcs.iter().filter_map(|&i| read.edges.get(i)) {
            let EdgeShape::Curve {
                curve: Curve::Circle(c),
                interval: over,
            } = &a.shape
            else {
                return None;
            };
            // The ruling's parameter at the arc's height, and the point there, turned.
            let h = (c.frame().origin() - frame.origin()).dot(z);
            let s = lo + (hi - lo) * ((h - h0) / (h1 - h0));
            if !s.is_finite() {
                return None;
            }
            let p = rot.point(curve.point(s));
            let w = p - c.frame().origin();
            let (x, y) = (w.dot(c.frame().x().as_vec()), w.dot(c.frame().y().as_vec()));
            let reach = a.reach.max(e.reach);
            let slack = reach / c.radius().mm();
            let turn = core::f64::consts::TAU;
            let t = over.min() + (fmath::atan2(y, x) - over.min()).rem_euclid(turn);
            if t >= over.max() + slack && t <= over.min() + turn - slack {
                continue;
            }
            // At one of the arc's ends, or on a second arc: not a place for the end.
            if found.is_some()
                || t <= over.min() + slack
                || t >= over.max() - slack
                || (c.point(t) - p).length() > reach
            {
                return None;
            }
            let grown = if end == 0 {
                Extent1d::new(s, hi)
            } else {
                Extent1d::new(lo, s)
            }?;
            if (curve.point(grown.max()) - curve.point(grown.min())).length() <= reach {
                return None;
            }
            found = Some((Onto { arc: a.id, t }, grown));
        }
        let (onto, interval) = found?;
        let mut grown = read.clone();
        if let Some(g) = grown.edges.get_mut(seam) {
            g.shape = EdgeShape::Curve {
                curve: curve.clone(),
                interval,
            };
        }
        Some((onto, grown))
    }

    /// Splits the arc, ends the seam at the new vertex, and takes the seam's side of its
    /// loop (the seam both ways and what lies past its other end) from the vertex it left to
    /// the new one ([`move_end`]). The new vertex, and the seam's end that moved to it, as
    /// [`Lifted`] records them; `None` where it could not, and the caller puts the draft back.
    pub(super) fn carry(&self, draft: &mut Draft, face: FaceId, onto: Onto) -> Option<Lifted> {
        let (w, _) = draft.split_edge(onto.arc, onto.t).ok()?;
        let lifted = Lifted {
            seam: self.id,
            end: self.seam.1,
            left: self.left,
            landed: w,
            at: self.at,
        };
        move_end(draft, face, &lifted, self.left, w).then_some(lifted)
    }
}

/// A seam end [`Lift::carry`] moved off a feature: what the turn back needs to carry it
/// back ([`back`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct Lifted {
    /// The seam.
    seam: EdgeId,
    /// Which of its ends moved.
    end: usize,
    /// The vertex on the feature it left.
    left: VertexId,
    /// The vertex it landed on, splitting the rim's arc.
    landed: VertexId,
    /// The loop of the face that holds the seam.
    at: usize,
}

impl Lifted {
    /// The seam.
    pub(super) const fn seam(&self) -> EdgeId {
        self.seam
    }

    /// The vertex on the feature the seam's end left.
    pub(super) const fn left(&self) -> VertexId {
        self.left
    }
}

/// Takes the seam's side of its loop (the seam both ways and what lies past its other end)
/// from `from`, where the seam's end `lifted.end` lies, to the one use of the rest of the loop
/// that ends at `to`, and ends the seam at `to`. Whether it could; on `false` the caller puts
/// the draft back.
fn move_end(
    draft: &mut Draft,
    face: FaceId,
    lifted: &Lifted,
    from: VertexId,
    to: VertexId,
) -> bool {
    let seam = lifted.seam;
    let Some(mut uses) = draft
        .face(face)
        .and_then(|f| f.record().loops.get(lifted.at).map(|l| l.uses.clone()))
    else {
        return false;
    };
    // Start the loop where the walk leaves `from` along the seam.
    let walk = |u: &EdgeUse| {
        let [a, b] = draft.edge(u.edge)?.ends();
        Some(match u.sense {
            Sense::Forward => [a, b],
            Sense::Reversed => [b, a],
        })
    };
    let leaves = |u: &EdgeUse, v: VertexId| walk(u).is_some_and(|[a, _]| a == v);
    let reaches = |u: &EdgeUse, v: VertexId| walk(u).is_some_and(|[_, b]| b == v);
    let Some(out) = uses.iter().position(|u| u.edge == seam && leaves(u, from)) else {
        return false;
    };
    uses.rotate_left(out);
    let Some(home) = uses
        .iter()
        .skip(1)
        .position(|u| u.edge == seam && reaches(u, from))
    else {
        return false;
    };
    let mut side: Vec<EdgeUse> = uses.drain(..home + 2).collect();
    let mut cuts = uses
        .iter()
        .enumerate()
        .filter(|(_, u)| reaches(u, to))
        .map(|(i, _)| i);
    let (Some(cut), None) = (cuts.next(), cuts.next()) else {
        return false;
    };
    let tail = uses.split_off(cut + 1);
    uses.append(&mut side);
    uses.extend(tail);
    draft.edit_face(face, |r| {
        if let Some(l) = r.loops.get_mut(lifted.at) {
            l.uses = uses;
        }
    });
    if let Some(g) = draft.edge_mut(seam)
        && let Some(v) = g.ends.get_mut(lifted.end)
    {
        *v = to;
        return true;
    }
    false
}

/// Carries the seam end [`Lift::carry`] moved back to the vertex it left, and joins the
/// rim's arc again at the vertex it landed on (`Draft::join_edges_at_anew`): the pin's
/// `seams_back` turns the seam back to its input ruling and joins the edges at the turned
/// seam's ends (`seam_turn::join_at`). The caller restores the seam's shape, the face's
/// surface and the moved records between the two steps ([`Back::join`]). `None` where the
/// face no longer holds the lifted layout: the seam not ending at the landed vertex, the
/// vertex it left gone, or edges other than the seam and the arc's two pieces at the landed
/// vertex; the caller then keeps the turned seam.
pub(super) fn back(draft: &mut Draft, face: FaceId, lifted: &Lifted) -> Option<Back> {
    let seam = draft.edge(lifted.seam)?;
    if seam.ends().get(lifted.end) != Some(&lifted.landed) || draft.vertex(lifted.left).is_none() {
        return None;
    }
    let at: Vec<EdgeId> = draft
        .edges()
        .filter(|e| e.ends().contains(&lifted.landed))
        .map(crate::view::Edge::id)
        .collect();
    if at.len() != 3 || !at.contains(&lifted.seam) {
        return None;
    }
    move_end(draft, face, lifted, lifted.landed, lifted.left).then_some(Back {
        landed: lifted.landed,
    })
}

/// A lifted seam end carried back ([`back`]): the arc's join left to do.
pub(super) struct Back {
    landed: VertexId,
}

impl Back {
    /// Joins the rim's arc at the vertex the seam end landed on, writing the pcurves of its
    /// faces again exactly.
    pub(super) fn join(self, draft: &mut Draft, doc: Document) -> Option<EdgeJoin> {
        draft.join_edges_at_anew(self.landed, &doc).ok()
    }
}
