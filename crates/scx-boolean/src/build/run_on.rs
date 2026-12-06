// Written for solidcorex. Apache-2.0.
//! A merged group's seam run on to its boundary: the pin's `complete_merged_face_seam`
//! (WR-599, `SmMerge::BooleanPostProcess` after each face merge), in the one shape
//! [`super::splice`] meets it (PF1167).
//!
//! Faces of the two operands on one cylinder merge into a face that wraps (a disc standing on
//! a bar's round end, `PF1167`'s peg). The disc's seam ends where the disc met the bar, at a
//! vertex the merge leaves inside the face: walked across the edges inside, the merged loops
//! each wind round the cylinder alone. The pin deletes the edges inside and completes the seam
//! across the whole face, splitting the boundary edge it crosses. Here the seam's ruling is
//! run on from that inner vertex, away from the seam, to the first boundary edge it crosses;
//! that edge is split there, and the piece of ruling between is a new line edge that cuts the
//! face it crosses in two. The walk then joins the loops through it, and the stage that joins
//! edges ([`super::join_edges`]) makes the seam and its run-on one edge.
//!
//! Everything is decided before the draft is touched:
//! - the survivor's surface is a cylinder or a cone, and the group holds exactly one seam (an
//!   edge used twice by one of its faces): a line, its ends within the zone of one ruling
//!   (the seam's own; the survivor's surface may start its angle elsewhere, and the exact
//!   writer places the seam's two uses a period apart wherever it lies);
//! - exactly one end of the seam is inside the group: every other edge there is an edge
//!   inside ([`super::inside`]);
//! - no boundary vertex but the seam's ends lies on the ruling (within the zone of its plane,
//!   not behind the axis): a run-on that ends at a vertex, or passes one, is not ported yet;
//! - the crossings of the ruling with the group's boundary edges are certified counts
//!   ([`scx_brep::seam::crossings`]), the nearest one past the inner vertex lies strictly
//!   inside its edge and farther than the zone from every other, and the face that edge bounds
//!   in the group also passes the inner vertex.
//!
//! A group that is not this shape (the first three points, read from topology, the seam's
//! line and the vertices' places) goes on to [`super::splice`]'s slits as before: a route chosen up front, not after a
//! failure. A group of this shape whose run-on is not proved (the last point) is refused as its
//! walk was (`Winds`), with no other route tried.

use std::collections::BTreeSet;

use scx_brep::{
    Document, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, LoopRecord, PcurveWriteError, VertexId,
};
use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_surface::Surface;

use super::{defect, inside};
use crate::error::BooleanError;
use crate::imprint::Imprint;

/// The run-on, written into the draft: the new line `edge` and the loops of the `face` it
/// cuts, in two, as [`super::spliced`] walks them in place of the face's own.
pub(super) struct Cut {
    pub(super) face: FaceId,
    pub(super) edge: EdgeId,
    pub(super) loops: Vec<LoopRecord>,
}

/// What [`plan`] found for a group.
pub(super) enum Route {
    /// The group is not the shape (module docs), read from its topology, the seam's line and
    /// the vertices' places alone: [`super::splice`] goes on to slits, as before.
    NotShape,
    /// The shape, but the run-on is not proved (a crossing count not certified, two
    /// crossings within the zone, the nearest at an edge's end, or no one face to cut): the
    /// group is refused as its walk was (`Winds`), with no other route tried. The draft is
    /// unchanged.
    Unproved,
    /// The run-on written into the draft, or the exact writer's refusal of its own pcurves.
    Cut(Result<Cut, PcurveWriteError>),
}

/// The run-on of the group `faces`'s seam (module docs), `zone` the body's resolution.
pub(super) fn plan(
    m: &mut Imprint,
    faces: &[FaceId],
    survivor: FaceId,
    zone: f64,
    doc: Document,
) -> Result<Route, BooleanError> {
    let Some(shape) = shape(m, faces, survivor, zone) else {
        return Ok(Route::NotShape);
    };
    let Some(found) = place(m, faces, &shape, zone) else {
        return Ok(Route::Unproved);
    };
    write(m, &found, doc).map(Route::Cut)
}

/// The shape [`plan`] reads first: the seam, its inner end `v` at `pv`, the run's direction
/// `dir`, the seam's ruling `frame`, and the group's edges (`used`, those inside `inner`).
struct Shape {
    seam: EdgeId,
    ends: [VertexId; 2],
    v: VertexId,
    pv: scx_num::vector3d::Point3,
    dir: scx_num::vector3d::Vec3,
    frame: scx_num::frame::Frame,
    used: BTreeSet<EdgeId>,
    inner: BTreeSet<EdgeId>,
}

/// What [`plan`] decided: the inner vertex `v`, and the boundary edge crossed at `t` by the
/// face `face`'s loop `lp`.
struct Found {
    v: VertexId,
    edge: EdgeId,
    t: f64,
    face: FaceId,
    lp: usize,
}

fn shape(m: &Imprint, faces: &[FaceId], survivor: FaceId, zone: f64) -> Option<Shape> {
    let survivor = m.draft.face(survivor)?;
    // A cylinder or a cone: either's seam ruling is a line in the half-plane through its
    // axis, so the run-on along it is a line on the surface. A cone's ruling meets the axis
    // only at the apex, where the crossings stop (no crossing within the zone of the axis).
    let axis = match survivor.surface() {
        Surface::Cylinder(cyl) => *cyl.frame(),
        Surface::Cone(cone) => *cone.frame(),
        _ => return None,
    };
    // The edges the group's faces use, and those one face uses twice.
    let mut used: BTreeSet<EdgeId> = BTreeSet::new();
    let mut twice: BTreeSet<EdgeId> = BTreeSet::new();
    for &f in faces {
        let mut once: BTreeSet<EdgeId> = BTreeSet::new();
        for u in m.draft.face(f)?.record().loops.iter().flat_map(|l| &l.uses) {
            used.insert(u.edge);
            if !once.insert(u.edge) {
                twice.insert(u.edge);
            }
        }
    }
    let inner: BTreeSet<EdgeId> = inside(m, faces).into_iter().collect();
    let seam = match twice.iter().copied().collect::<Vec<_>>().as_slice() {
        [s] => *s,
        _ => return None,
    };
    let edge = m.draft.edge(seam)?;
    let Some(EdgeShape::Curve {
        curve: Curve::Line(_),
        ..
    }) = edge.shape()
    else {
        return None;
    };
    let ends = edge.ends();
    let point = |v: VertexId| m.draft.vertex(v).map(scx_brep::Vertex::point);
    let [p0, p1] = [point(ends[0])?, point(ends[1])?];
    // The seam's ruling: the half-plane through the axis on the seam's side; the seam runs
    // along the axis, its ends a zone at most off one ruling.
    let up = axis.z().as_vec();
    let frame = scx_num::frame::Frame::new(axis.origin(), up, p0 - axis.origin())?;
    let off = |p: scx_num::vector3d::Point3| (p - frame.origin()).dot(frame.y().as_vec()).abs();
    if ends[0] == ends[1] || off(p1) > zone || (p1 - p0).dot(up).abs() <= zone {
        return None;
    }
    let is_inner = |v: VertexId| {
        let Some(view) = m.draft.vertex(v) else {
            return false;
        };
        let mut others = view
            .edges()
            .map(scx_brep::Edge::id)
            .filter(|&e| e != seam)
            .peekable();
        others.peek().is_some() && others.all(|e| inner.contains(&e))
    };
    let (v, far) = match (is_inner(ends[0]), is_inner(ends[1])) {
        (true, false) => (ends[0], p1),
        (false, true) => (ends[1], p0),
        _ => return None,
    };
    let pv = point(v)?;
    let dir = if (pv - far).dot(up) > 0.0 { up } else { -up };
    // A boundary vertex on the ruling (within the zone of its plane, not behind the axis):
    // the run-on may end there, splitting no edge, or pass it; not ported yet, so slits as
    // before. Read from the vertices' places, before anything is counted.
    let side = |p: scx_num::vector3d::Point3| (p - frame.origin()).dot(frame.x().as_vec());
    let on_ruling = used
        .iter()
        .filter(|e| !inner.contains(e) && **e != seam)
        .filter_map(|&e| m.draft.edge(e))
        .flat_map(scx_brep::Edge::ends)
        .filter(|w| !ends.contains(w))
        .filter_map(point)
        .any(|p| off(p) <= zone && side(p) >= -zone);
    if on_ruling {
        return None;
    }
    Some(Shape {
        seam,
        ends,
        v,
        pv,
        dir,
        frame,
        used,
        inner,
    })
}

/// The run-on's crossing and the face it cuts, each proved, or `None`.
fn place(m: &Imprint, faces: &[FaceId], sh: &Shape, zone: f64) -> Option<Found> {
    let Shape {
        seam,
        ends,
        v,
        pv,
        dir,
        ref frame,
        ref used,
        ref inner,
    } = *sh;
    let point = |w: VertexId| m.draft.vertex(w).map(scx_brep::Vertex::point);
    // The nearest crossing past `v` of the ruling with an edge of the group's boundary;
    // edges at the seam's ends meet the ruling there.
    let mut hits: Vec<(f64, EdgeId, f64)> = Vec::new();
    for &e in used.iter().filter(|e| !inner.contains(e) && **e != seam) {
        let view = m.draft.edge(e)?;
        if view.ends().iter().any(|w| ends.contains(w)) {
            continue;
        }
        let Some(EdgeShape::Curve { curve, interval }) = view.shape() else {
            continue;
        };
        for (t, _) in scx_brep::seam::crossings(curve, *interval, frame, zone)? {
            let h = (curve.point(t) - pv).dot(dir);
            if h > zone {
                hits.push((h, e, t));
            }
        }
    }
    hits.sort_by(|a, b| a.0.total_cmp(&b.0));
    let &(h, e, t) = hits.first()?;
    if hits.get(1).is_some_and(|n| n.0 - h <= zone) {
        return None;
    }
    let view = m.draft.edge(e)?;
    let c = view.shape().and_then(|s| match s {
        EdgeShape::Curve { curve, interval } if interval.min() < t && t < interval.max() => {
            Some(curve.point(t))
        }
        _ => None,
    })?;
    if view
        .ends()
        .iter()
        .any(|&w| point(w).is_none_or(|q| q.distance(c) <= zone))
    {
        return None;
    }
    // The one face of the group the crossed edge bounds, and its loop through `v`.
    let members: BTreeSet<FaceId> = faces.iter().copied().collect();
    let mut fins = view.fins().filter(|f| members.contains(&f.face));
    let (Some(fin), None) = (fins.next(), fins.next()) else {
        return None;
    };
    // The loop that uses the crossed edge once and arrives at `v` once.
    let lp = m
        .draft
        .face(fin.face)?
        .record()
        .loops
        .iter()
        .position(|l| {
            let count = |hit: &dyn Fn(&EdgeUse) -> bool| l.uses.iter().filter(|u| hit(u)).count();
            count(&|u| u.edge == e) == 1
                && count(&|u| {
                    m.draft
                        .edge(u.edge)
                        .is_some_and(|g| g.geometry().end(u.sense) == v)
                }) == 1
        })?;
    Some(Found {
        v,
        edge: e,
        t,
        face: fin.face,
        lp,
    })
}

/// Splits the crossed edge, adds the run-on and cuts its face's loop in two at its ends.
fn write(
    m: &mut Imprint,
    f: &Found,
    doc: Document,
) -> Result<Result<Cut, PcurveWriteError>, BooleanError> {
    // `place` proved `t` strictly inside the edge's curve interval, which is all a split
    // asks of a live edge with a curve.
    let (c, _) = m.draft.split_edge(f.edge, f.t).map_err(|_| defect())?;
    let at = |m: &Imprint, v: VertexId| m.draft.vertex(v).map(scx_brep::Vertex::point);
    let (pc, pv) = (at(m, c).ok_or_else(defect)?, at(m, f.v).ok_or_else(defect)?);
    let line = Line::through(pc, pv).map_err(|_| defect())?;
    let shape = EdgeShape::Curve {
        curve: Curve::Line(line),
        interval: Extent1d::new(0.0, 1.0).ok_or_else(defect)?,
    };
    let n = m
        .draft
        .add_edge(EdgeGeom::new(shape, [c, f.v]))
        .map_err(|_| defect())?;
    let face = m.draft.face(f.face).ok_or_else(defect)?;
    let surface = face.surface().clone();
    let mut loops = face.record().loops.clone();
    let lp = loops.get(f.lp).ok_or_else(defect)?;
    let arrive = |w: VertexId| {
        let mut at = lp.uses.iter().enumerate().filter(|(_, u)| {
            m.draft
                .edge(u.edge)
                .is_some_and(|g| g.geometry().end(u.sense) == w)
        });
        match (at.next(), at.next()) {
            (Some((i, _)), None) => Some(i),
            _ => None,
        }
    };
    let (Some(ic), Some(iv)) = (arrive(c), arrive(f.v)) else {
        return Err(defect());
    };
    let mut written = match m.draft.exact_loops(
        &surface,
        &[vec![(n, Sense::Forward), (n, Sense::Reversed)]],
        &doc,
    ) {
        Ok(w) => w,
        Err(e) => return Ok(Err(e)),
    };
    let mut pair = written.pop().ok_or_else(defect)?.uses.into_iter();
    let (Some(up), Some(down)) = (pair.next(), pair.next()) else {
        return Err(defect());
    };
    // From `c` round to `v`, back down the run-on; from `v` round to `c`, up it.
    let len = lp.uses.len();
    let run = |from: usize, to: usize| -> Vec<EdgeUse> {
        let steps = (to + len - from) % len;
        (1..=steps)
            .filter_map(|k| lp.uses.get((from + k) % len).cloned())
            .collect()
    };
    let mut a = run(ic, iv);
    a.push(down);
    let mut b = run(iv, ic);
    b.push(up);
    loops.splice(f.lp..=f.lp, [LoopRecord::new(a), LoopRecord::new(b)]);
    Ok(Ok(Cut {
        face: f.face,
        edge: n,
        loops,
    }))
}
