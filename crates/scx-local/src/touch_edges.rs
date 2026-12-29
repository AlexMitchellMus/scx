// Written for solidcorex. Apache-2.0.
//! An edge along which the body touches itself split into one edge for each side of the touch,
//! and such edges joined again (scx#1346): what [`crate::split_vertex_fans`] and
//! [`crate::join_vertex_fans`] do at a point, along an edge.
//!
//! Two blocks that touch along an edge share it, an edge of four faces, and its ends. An
//! operation on one block that reads what stands at such an end meets the other block's edges
//! there too.
//!
//! - [`split_touching_edge`]: the fins stand in radial order, material and void in turn between
//!   them. They are paired across the one or the other ([`TouchSide`]), each pair gets an edge of
//!   its own on the same curve, and the edge's ends are split by their fans of faces, as
//!   [`crate::split_vertex_fans`] splits them, but no face's loop is cut: an end where a face
//!   holds the sides together (the foot of two posts on one plate) stays one vertex, on both
//!   edges. Where the split parts a shell, each piece gets its own.
//!   The edge is left as it is where the two faces of a pair do not face one shell on their
//!   other side: a pair of its own would make one space of two. So it is where the two faces of
//!   a pair leave it the same way (the floor and the bore that touches it from above, on one
//!   side of the line): what lies between them closes to nothing at the edge.
//! - [`join_touching_edges`]: the inverse, after an operation that may have shortened or split
//!   the edges on either side. The edges lie on one curve; each is cut where another ends, and
//!   the pieces over one stretch become one edge, its fins in radial order
//!   ([`scx_brep::Draft::order_fins`]). A stretch only one side still has keeps its two faces.
//!
//! Neither changes any geometry.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{
    Absent, Brep, Draft, Edge, EdgeGeom, EdgeId, EdgeShape, Entity, FaceId, FaceSide, Fin, Origin,
    ShellId, UseGeom, VertexId,
};
use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;

use crate::error::{LocalDefect, LocalError};
use crate::fans::FanRefusal;
use crate::part::{Ring, across, fans, split_ends, write_ends};
use crate::remove::NoItems;

/// The sine of the angle up to which two faces leave an edge the same way.
const SAME_WAY: f64 = 1e-6;

/// What stays whole on each side of a touch along an edge when it is split.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TouchSide {
    /// The material: two blocks that touch come apart.
    Material,
    /// The space: two pockets that touch come apart.
    Void,
}

/// The body with an edge split along a touch.
#[derive(Debug, Clone)]
pub struct TouchSplit {
    /// The body, what changed and the work done.
    pub done: Done<NoItems>,
    /// The edges the touch is now, one a side, the edge given first.
    pub edges: Vec<EdgeId>,
    /// The vertices made at the edge's ends.
    pub made: Vec<VertexId>,
}

/// `edge` of `body`, an edge of four faces or more, split into one for each pair of its fins
/// across `side` (module docs), built in `body.edit()`. `None` where it is left as it is: an edge
/// of two faces, or one whose sides do not come apart.
///
/// # Errors
///
/// - [`LocalError::Stopped`].
/// - [`LocalDefect`]: a table run out of ids, or a split body that did not finish.
pub fn split_touching_edge(
    body: &Brep,
    edge: EdgeId,
    side: TouchSide,
    cx: &mut Cx<'_>,
) -> Result<Option<TouchSplit>, LocalError> {
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    let Some(e) = body.edge(edge) else {
        return Ok(None);
    };
    let geom = e.geometry();
    let fins: Vec<Fin> = e.fins().collect();
    if fins.len() < 4 || !matches!(geom.shape, EdgeShape::Curve { .. }) {
        return Ok(None);
    }
    let Some(pairs) = across(body, &fins, side == TouchSide::Material) else {
        return Ok(None);
    };
    if !pairs.iter().all(|&[a, b]| closes(body, a, b)) || !opens(e, &pairs) {
        return Ok(None);
    }
    let mut draft = body.edit();
    let mut edges = Vec::with_capacity(pairs.len());
    // the edge each use is on, and the ends of every edge at the vertices
    let mut on: BTreeMap<(FaceId, EdgeId, bool), EdgeId> = BTreeMap::new();
    let mut ends: BTreeMap<EdgeId, [VertexId; 2]> = BTreeMap::new();
    for (i, pair) in pairs.into_iter().enumerate() {
        let id = if i == 0 {
            edge
        } else {
            let mut piece = EdgeGeom::new(geom.shape.clone(), geom.ends);
            piece.accuracy.clone_from(&geom.accuracy);
            let id = draft.add_edge(piece).map_err(LocalDefect::Full)?;
            draft
                .derive(id, Origin::Edge(edge))
                .map_err(|_| absent(id))?;
            id
        };
        ends.insert(id, geom.ends);
        for fin in pair {
            on.insert((fin.face, edge, fin.sense == Sense::Forward), id);
        }
        edges.push(id);
    }
    let at: BTreeSet<VertexId> = geom.ends.into_iter().collect();
    let mut rings: BTreeMap<FaceId, Ring> = BTreeMap::new();
    for &v in &at {
        for e in body.vertex(v).ok_or_else(|| absent(v))?.edges() {
            ends.entry(e.id()).or_insert_with(|| e.geometry().ends);
            for fin in e.fins() {
                if let std::collections::btree_map::Entry::Vacant(slot) = rings.entry(fin.face) {
                    let face = body.face(fin.face).ok_or_else(|| absent(fin.face))?;
                    slot.insert(Ring::of(face.record(), fin.face, &on));
                }
            }
        }
    }
    let mut made = Vec::new();
    for &v in &at {
        let Some(fans) = fans(body, v, &ends, &mut rings, false) else {
            return Ok(None);
        };
        made.extend(split_ends(body, &mut draft, v, &fans, &mut ends)?);
    }
    write_ends(&mut draft, &ends).ok_or_else(|| absent(edge))?;
    for (&f, ring) in &rings {
        if ring.write(body, &mut draft, f).is_none() {
            return Ok(None);
        }
    }
    let shells: BTreeSet<ShellId> = fins
        .iter()
        .filter_map(|f| body.face(f.face))
        .flat_map(|f| f.record().sides)
        .collect();
    draft.split_shells(&shells).map_err(|e| match e {
        scx_brep::OpenError::Full(x) => LocalDefect::Full(x),
        scx_brep::OpenError::Absent(x) => LocalDefect::Absent(x),
    })?;
    let (out, changes) = draft
        .finish(cx.doc)
        .map_err(|u| LocalError::Defect(LocalDefect::Finish(u.cause)))?;
    Ok(Some(TouchSplit {
        done: Done::new(out, changes, Report::empty(0)),
        edges,
        made,
    }))
}

/// `edges` of `body`, on one curve, joined where they run over one stretch of it (module docs),
/// built in `body.edit()`. `None` where no two of them do.
///
/// # Errors
///
/// - [`FanRefusal::Curves`] (as [`crate::LocalRefusal::Fans`]) for edges not all on one curve.
/// - [`FanRefusal::ShareEdge`] where two ends to be joined bound one edge.
/// - [`FanRefusal::Order`] where the faces' order about the joined edge is not proved, or parts
///   two spaces the join would make one.
/// - [`LocalError::Stopped`]; [`LocalDefect`]: a cut not made, or a joined body that did not finish.
pub fn join_touching_edges(
    body: &Brep,
    edges: &[EdgeId],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<NoItems>>, LocalError> {
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    let zone = body.resolution().zone().mm();
    let mut spans: Vec<(EdgeId, Extent1d)> = Vec::new();
    let mut on: Option<&Curve> = None;
    for &e in edges.iter().collect::<BTreeSet<_>>() {
        let EdgeShape::Curve { curve, interval } =
            &body.edge(e).ok_or_else(|| absent(e))?.geometry().shape
        else {
            return Err(FanRefusal::Curves.into());
        };
        if *on.get_or_insert(curve) != curve {
            return Err(FanRefusal::Curves.into());
        }
        spans.push((e, *interval));
    }
    let Some(curve) = on.filter(|_| spans.len() > 1) else {
        return Ok(None);
    };
    let marks = marks(curve, &spans, zone);
    // which mark a parameter is
    let mark = |t: f64| {
        let near = |k: &usize| marks.get(*k).map_or(f64::INFINITY, |m| (m - t).abs());
        (0..marks.len()).min_by(|a, b| near(a).total_cmp(&near(b)))
    };
    let mut draft = body.edit();
    // the edges over each stretch between two marks, and the vertices at each mark
    let mut over: BTreeMap<usize, Vec<EdgeId>> = BTreeMap::new();
    let mut at: BTreeMap<usize, BTreeSet<VertexId>> = BTreeMap::new();
    for &(e, span) in &spans {
        let (Some(from), Some(to)) = (mark(span.min()), mark(span.max())) else {
            continue;
        };
        let cuts = marks.get(from + 1..to).unwrap_or_default();
        let made = draft
            .split_edge_at(e, cuts)
            .map_err(|_| LocalDefect::Absent(Absent { entity: e.into() }))?;
        let pieces = core::iter::once(e).chain(made.iter().map(|&(_, piece)| piece));
        for (k, piece) in (from..).zip(pieces) {
            let ends = draft
                .edge(piece)
                .ok_or_else(|| absent(piece))?
                .geometry()
                .ends;
            over.entry(k).or_default().push(piece);
            at.entry(k).or_default().insert(ends[0]);
            at.entry(k + 1).or_default().insert(ends[1]);
        }
    }
    // only the ends of a stretch that is joined are one vertex
    let joined: Vec<(usize, Vec<EdgeId>)> =
        over.into_iter().filter(|(_, on)| on.len() > 1).collect();
    if joined.is_empty() {
        return Ok(None);
    }
    let marks: BTreeSet<usize> = joined.iter().flat_map(|&(k, _)| [k, k + 1]).collect();
    let mut to: BTreeMap<VertexId, VertexId> = BTreeMap::new();
    for k in marks {
        // a closed curve's two ends are two marks at one vertex
        let mut all: BTreeSet<VertexId> = at.remove(&k).unwrap_or_default();
        all = all.iter().map(|v| *to.get(v).unwrap_or(v)).collect();
        let mut all = all.into_iter();
        let Some(kept) = all.next() else { continue };
        for gone in all {
            join_vertices(&mut draft, gone, kept)?;
            for v in to.values_mut().filter(|v| **v == gone) {
                *v = kept;
            }
            to.insert(gone, kept);
        }
    }
    for (_, on) in joined {
        let Some((&kept, rest)) = on.split_first() else {
            continue;
        };
        for &gone in rest {
            join_edges(&mut draft, gone, kept)?;
        }
        draft
            .order_fins(kept, zone)
            .map_err(|_| FanRefusal::Order)?;
        one_shell(&mut draft, kept)?;
    }
    let (out, changes) = draft
        .finish(cx.doc)
        .map_err(|u| LocalError::Defect(LocalDefect::Finish(u.cause)))?;
    Ok(Some(Done::new(out, changes, Report::empty(0))))
}

/// The parameters `spans` start and stop at, ascending, those no farther apart along `curve` than
/// `zone` as the first of them.
fn marks(curve: &Curve, spans: &[(EdgeId, Extent1d)], zone: f64) -> Vec<f64> {
    let mut all: Vec<f64> = spans.iter().flat_map(|(_, s)| [s.min(), s.max()]).collect();
    all.sort_by(f64::total_cmp);
    let mut out: Vec<f64> = Vec::new();
    for t in all {
        // the middle too: a closed curve ends where it starts
        let one = |m: f64| {
            let p = curve.point(m);
            [t, 0.5 * (m + t)]
                .iter()
                .all(|&t| curve.point(t).distance(p) <= zone)
        };
        if !out.last().is_some_and(|&m| one(m)) {
            out.push(t);
        }
    }
    out
}

/// Moves the edge ends at `gone` onto `kept` and merges the two.
fn join_vertices(draft: &mut Draft, gone: VertexId, kept: VertexId) -> Result<(), LocalError> {
    let at: Vec<(EdgeId, [VertexId; 2])> = draft
        .vertex(gone)
        .ok_or_else(|| absent(gone))?
        .edges()
        .map(|e| (e.id(), e.geometry().ends))
        .collect();
    if at.iter().any(|(_, ends)| ends.contains(&kept)) {
        return Err(FanRefusal::ShareEdge.into());
    }
    for (e, ends) in at {
        draft.edge_mut(e).ok_or_else(|| absent(e))?.ends =
            ends.map(|v| if v == gone { kept } else { v });
    }
    draft.merge_vertex(gone, kept).ok_or_else(|| absent(gone))?;
    Ok(())
}

/// Moves the uses of `gone` onto `kept`, an edge over the same stretch of the same curve, and
/// merges the two. The kept edge records the larger accuracy.
fn join_edges(draft: &mut Draft, gone: EdgeId, kept: EdgeId) -> Result<(), LocalError> {
    let (faces, lost) = {
        let e = draft.edge(gone).ok_or_else(|| absent(gone))?;
        let faces: BTreeSet<FaceId> = e.fins().map(|f| f.face).collect();
        (faces, e.geometry().accuracy.clone())
    };
    let geom = draft.edge_mut(kept).ok_or_else(|| absent(kept))?;
    let EdgeShape::Curve { interval: span, .. } = geom.shape else {
        return Err(FanRefusal::Curves.into());
    };
    let reach = |r: &scx_num::cert::Recorded| r.acc.length().mm();
    if let Some(r) = lost
        && geom
            .accuracy
            .as_deref()
            .is_none_or(|k| reach(k) < reach(&r))
    {
        geom.accuracy = Some(r);
    }
    for f in faces {
        draft
            .edit_face(f, |rec| {
                for u in rec.loops.iter_mut().flat_map(|l| &mut l.uses) {
                    if u.edge == gone {
                        u.edge = kept;
                        if let UseGeom::Pcurve { interval, .. } = &mut u.geom {
                            *interval = span;
                        }
                    }
                }
            })
            .ok_or_else(|| absent(f))?;
    }
    draft.merge_edge(gone, kept).ok_or_else(|| absent(gone))?;
    Ok(())
}

/// Makes the shells that meet between two neighbouring fins of `edge` one: the shells of two
/// sides that stood apart and touch again.
fn one_shell(draft: &mut Draft, edge: EdgeId) -> Result<(), LocalError> {
    let fins: Vec<Fin> = draft
        .edge(edge)
        .ok_or_else(|| absent(edge))?
        .fins()
        .collect();
    for (a, b) in fins.iter().zip(fins.iter().cycle().skip(1)) {
        let side = |f: FaceId, s: FaceSide| {
            let record = draft.face(f)?.record();
            Some(record.side(s))
        };
        let (Some(kept), Some(gone)) = (
            side(a.face, after(a.sense)),
            side(b.face, after(b.sense).other()),
        ) else {
            return Err(absent(edge).into());
        };
        if kept == gone {
            continue;
        }
        let region = |s: ShellId| draft.shell(s).map(|s| s.record().region);
        if region(kept) != region(gone) {
            return Err(FanRefusal::Order.into());
        }
        let faces: Vec<FaceId> = draft
            .faces()
            .filter(|f| f.record().sides.contains(&gone))
            .map(scx_brep::Face::id)
            .collect();
        for f in faces {
            for s in &mut draft.face_mut(f).ok_or_else(|| absent(f))?.sides {
                if *s == gone {
                    *s = kept;
                }
            }
        }
        let was = draft.remove_shell(gone).ok_or_else(|| absent(gone))?;
        let now = draft.shell_mut(kept).ok_or_else(|| absent(kept))?;
        now.wires.extend(was.wires);
        now.lone_vertices.extend(was.lone_vertices);
    }
    Ok(())
}

/// Whether `a` and `b`, a pair with one sector between them, face one shell on their other side
/// too, as the two faces of an edge do.
fn closes(body: &Brep, a: Fin, b: Fin) -> bool {
    let side = |f: Fin, s: FaceSide| body.face(f.face).map(|x| x.record().side(s));
    side(b, after(b.sense)) == side(a, after(a.sense).other())
}

/// Whether the two faces of each of `pairs` leave `edge` two ways, read at its middle. A face not
/// read there is taken not to.
fn opens(edge: Edge<'_>, pairs: &[[Fin; 2]]) -> bool {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return false;
    };
    let at = interval.mid();
    let Some(along) = curve.tangent_dir(at, Approach::Above) else {
        return false;
    };
    let ways: Vec<(Fin, Vec3)> = (edge.uses())
        .filter_map(|u| {
            let UseGeom::Pcurve { curve: on, .. } = u.geom() else {
                return None;
            };
            let up = u.face().surface();
            let up = up.normal(on.point(at), [Approach::Above; 2])?.as_vec();
            let way = up.cross(along.as_vec()) * u.sense().sign();
            Some((u.fin(), way.normalized()?.as_vec()))
        })
        .collect();
    let way = |f: Fin| ways.iter().find(|w| w.0 == f).map(|w| w.1);
    pairs.iter().all(|&[a, b]| {
        let (Some(a), Some(b)) = (way(a), way(b)) else {
            return false;
        };
        a.dot(b) <= 0.0 || a.cross(b).length() > SAME_WAY
    })
}

/// The side of its face a fin's sector is on, turning counter-clockwise about the edge.
const fn after(sense: Sense) -> FaceSide {
    match sense {
        Sense::Forward => FaceSide::Front,
        Sense::Reversed => FaceSide::Back,
    }
}

/// The entity a draft or body read does not hold.
fn absent(entity: impl Into<Entity>) -> LocalDefect {
    LocalDefect::Absent(Absent {
        entity: entity.into(),
    })
}
