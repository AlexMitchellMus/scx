// Written for solidcorex. Apache-2.0.
//! The shell (research 80 §6e, row `OF5`): [`shell`] hollows a solid into a wall of one
//! thickness, leaving some faces open, and [`offset_sheet`] moves every face of a body.
//!
//! **How.** The wall's other side is the body with every closed face offset by the
//! thickness and every open face left where it is: [`offset_faces`] with [`Join`], so the
//! wall's other side is exact wherever the offset is, and refused wherever it is (a change
//! of topology is `TopologyChanges`). Where each open face is one plain face (one loop, no
//! seam or pole) on the same surface in both bodies, no two open faces meet,
//! and the offset kept the body's faces, the shell is written directly into the body's
//! draft:
//!
//! - **Inward** (a negative thickness): the body is the outside; the offset (the cavity) is
//!   copied in, each face's sides turned to face the material, its records lineage
//!   [`Origin::Offset`] of the face, edge or vertex it offsets.
//! - **Outward** (positive): the offset is copied in as the outside, and the body's own
//!   faces turn round to line the cavity.
//! - **Closed** (no open face): the lining is its own shell around a new void region.
//! - **Open faces**: the cavity reaches the outside through each open face, so each open
//!   face becomes its rim: it keeps its id, and gains the cavity's loop on its plane as a
//!   hole (inward), or takes the offset's loop as its outer loop and turns its own into the
//!   hole (outward).
//!
//! Otherwise (open faces that meet, a cylinder's side, a dome, a body of planes the offset
//! built afresh) the rim is not one face gaining one hole, and the shell is the Boolean of the
//! body and its offset (research 74 §93, `CO14`): the body less the cavity inward, the grown
//! body less the body outward, each open face the offset kept stated as lying on its offset.
//! Walls that just meet leave a flat cavity, a set of no volume: the shell is the body.
//!
//! The result passes the executive's gate (no loops crossing on a plane face, no two faces
//! passing through each other), so a cavity reaching through the outside is
//! `TopologyChanges`, never a self-crossing body.
//!
//! **Wall room.** A wall that does not fit is [`OffsetError::WallTooThin`] with the largest
//! wall that does: a face's surface collapsing (a cylinder's radius) names that face and its
//! radius; a convex body of planes whose offsets miss each other gives the reach's overshoot.
//!
//! **Not built** (listed in research 80 `OF5 as built`): thin features (a pin thinner than
//! the wall taken off, shelled round and put back), a body already hollow, and everything
//! `offset_faces` refuses.

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::{BooleanOp, Fact, Incidences, boolean_given};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{
    Brep, Changes, Draft, EdgeGeom, EdgeId, EdgeUse, Entity, FaceId, FaceRecord, Fin, LoopRecord,
    Origin, RegionId, ShellId, ShellRecord, VertexId,
};
use scx_num::units::Length;

use crate::error::{
    JoinWhy, OffsetDefect, OffsetError, OffsetFacesError, OffsetSurfaceError, OffsetUnsupported,
    ShellWhy,
};
use crate::join::{Join, Offset, gate, offset_faces};

/// The result kind of [`shell`]: nothing is skipped.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Shelled {}

/// The two shells every face of a solid lies between.
#[derive(Debug, Clone, Copy)]
struct Pair {
    /// The shell on the void side.
    void: ShellId,
    /// The shell on the solid side.
    solid: ShellId,
    /// The solid region.
    region: RegionId,
}

/// The shells every face of `body` lies between: one solid side and one void side, the same
/// pair for every face.
fn pair(body: &Brep) -> Result<Pair, OffsetError> {
    let solid = |s: ShellId| body.shell(s).is_some_and(|s| s.region().is_solid());
    let mut found: Option<Pair> = None;
    for face in body.faces() {
        let [front, back] = face.record().sides;
        let p = match (solid(front), solid(back)) {
            (false, true) => (back, front),
            (true, false) => (front, back),
            _ => return Err(OffsetError::NotSolid),
        };
        let region = body
            .shell(p.0)
            .map(|s| s.region().id())
            .ok_or(OffsetError::NotSolid)?;
        match found {
            None => {
                found = Some(Pair {
                    void: p.1,
                    solid: p.0,
                    region,
                });
            }
            Some(f) if f.solid == p.0 && f.void == p.1 => {}
            Some(_) => {
                return Err(OffsetError::Unsupported(OffsetUnsupported::Shell(
                    ShellWhy::Shells,
                )));
            }
        }
    }
    found.ok_or(OffsetError::NotSolid)
}

/// `body` hollowed into a wall of `thickness`, with the faces `open` left open (module
/// docs). A negative thickness puts the wall inside the body (the usual hollow), a positive
/// one outside it; `join` joins the wall's faces as [`offset_faces`] does.
///
/// The work in the report is the offset's.
///
/// # Errors
///
/// - [`OffsetError::Thickness`] for a thickness not finite or within the resolution of zero;
///   [`OffsetError::OtherDocument`]; [`OffsetError::NotSolid`] for a body that is not one
///   solid; [`OffsetError::AllOpen`]; [`OffsetError::Faces`] for an open face not in the
///   body or given twice;
/// - [`OffsetError::WallTooThin`] when the wall does not fit, with the room it has;
///   [`OffsetError::NoSolid`] when the cavity of a body that is not convex vanishes (the
///   room is not measured there);
/// - [`OffsetError::Unsupported`]: [`ShellWhy`], [`Join::Round`] (not built for a shell),
///   and every refusal of [`offset_faces`]
///   (`TopologyChanges` among them, also for a cavity that reaches the outside);
/// - [`OffsetError::Exhausted`], [`OffsetError::Stopped`], [`OffsetError::Local`],
///   [`OffsetError::Defect`].
pub fn shell(
    body: &Brep,
    open: &[FaceId],
    thickness: Length,
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Done<Shelled>, OffsetError> {
    let t = thickness.mm();
    if !t.is_finite() || t.abs() <= body.resolution().zone().mm() {
        return Err(OffsetError::Thickness { value: t });
    }
    if body.resolution() != cx.doc.resolution() {
        return Err(OffsetError::OtherDocument);
    }
    // The wall is copied in with the body's topology; a rounded wall adds faces (OF4 Open).
    if join == Join::Round {
        return Err(OffsetError::Unsupported(OffsetUnsupported::Join {
            edge: None,
            why: JoinWhy::Round,
        }));
    }
    let pair = pair(body)?;
    let mut opened: BTreeSet<FaceId> = BTreeSet::new();
    for &f in open {
        if body.face(f).is_none() {
            return Err(OffsetError::Faces(OffsetFacesError::NoFace { face: f }));
        }
        if !opened.insert(f) {
            return Err(OffsetError::Faces(OffsetFacesError::Repeated { face: f }));
        }
    }
    let asks: Vec<(FaceId, Length)> = body
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| !opened.contains(f))
        .map(|f| (f, thickness))
        .collect();
    if asks.is_empty() {
        return Err(OffsetError::AllOpen);
    }
    let other = match offset_faces(body, &asks, join, cx) {
        Ok(other) => other,
        // The walls just meet: the cavity is flat, a set of no volume, and the body less it
        // is the body (research 74 §93).
        Err(OffsetError::Collapses { short }) if short <= body.resolution().zone().mm() => {
            return Ok(Done::new(
                body.clone(),
                Changes::default(),
                Report::empty(0),
            ));
        }
        Err(e) => return Err(wall(e, thickness)),
    };
    let work = other.report.work;
    if !direct(body, &other, &opened) {
        return by_boolean(body, &other, &opened, t, work, cx);
    }
    let mut draft = body.edit();
    if t < 0.0 {
        inward(&mut draft, body, &other.body, &opened, pair)?;
    } else {
        outward(&mut draft, body, &other.body, &opened, pair)?;
    }
    let (made, changes) = draft
        .finish(cx.doc)
        .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))?;
    gate(&made, cx)?;
    Ok(Done::new(made, changes, Report::empty(work)))
}

/// Whether the direct writer takes the open faces: no two share an edge, and each is one
/// loop with no seam or pole on the same surface as its offset's face, itself
/// one loop; and the offset kept the body's faces. Otherwise the rim is not one face gaining
/// one hole, and the shell is the Boolean ([`by_boolean`]).
fn direct(body: &Brep, other: &Done<Offset>, opened: &BTreeSet<FaceId>) -> bool {
    let kept = |f: FaceId| {
        let ch = &other.changes.faces;
        ch.split_of(f).is_none() && ch.removed.binary_search(&f).is_err()
    };
    // The writer copies the offset in by the body's ids: every face kept (a body of planes
    // offset by winding number is built afresh).
    if !body.faces().all(|f| kept(f.id())) {
        return false;
    }
    let other = &other.body;
    opened.iter().all(|&o| {
        let (Some(own), Some(top)) = (body.face(o), other.face(o)) else {
            return false;
        };
        // One loop, with no pole and no seam (an edge the face meets on both sides): the
        // other's loop as a hole would cut the pole off, or cross the seam.
        let plain = |f: &scx_brep::Face<'_>| {
            f.record().loops.len() == 1
                && f.uses().all(|u| {
                    let e = u.edge();
                    !matches!(e.shape(), scx_brep::EdgeShape::Collapsed)
                        && e.fins().filter(|x| x.face == f.id()).count() < 2
                })
        };
        own.surface() == top.surface()
            && plain(&own)
            && plain(&top)
            && own.uses().all(|u| {
                !u.edge()
                    .fins()
                    .any(|f| f.face != o && opened.contains(&f.face))
            })
    })
}

/// The shell as a Boolean of the body and its offset (`other`): the body less the cavity
/// inward, the grown body less the body outward. Each open face the offset kept lies on its
/// offset's face (left where it is), stated to the Boolean as a fact.
fn by_boolean(
    body: &Brep,
    other: &Done<Offset>,
    opened: &BTreeSet<FaceId>,
    t: f64,
    work: u64,
    cx: &mut Cx<'_>,
) -> Result<Done<Shelled>, OffsetError> {
    let ch = &other.changes.faces;
    let facts: Incidences = opened
        .iter()
        .filter(|&&o| {
            other.body.face(o).is_some()
                && ch.split_of(o).is_none()
                && ch.removed.binary_search(&o).is_err()
        })
        .map(|&o| Fact::FaceOnFace { a: o, b: o })
        .collect();
    let other = &other.body;
    let (a, b) = if t < 0.0 {
        (body, other)
    } else {
        (other, body)
    };
    let done =
        boolean_given(a, b, BooleanOp::Subtract, &facts, cx).map_err(OffsetError::Boolean)?;
    Ok(Done::new(
        done.body,
        done.changes,
        Report::empty(work.saturating_add(done.report.work)),
    ))
}

/// The offset's refusal as the shell's: a collapse is the wall's room.
fn wall(e: OffsetError, thickness: Length) -> OffsetError {
    let asked = Length::from_mm(thickness.mm().abs());
    match e {
        OffsetError::Collapses { short } => OffsetError::WallTooThin {
            face: None,
            room: Length::from_mm((asked.mm() - short).max(0.0)),
            asked,
        },
        OffsetError::Faces(OffsetFacesError::Face {
            face,
            cause: OffsetSurfaceError::Collapses { at, .. },
        }) => OffsetError::WallTooThin {
            face: Some(face),
            room: Length::from_mm(at.abs()),
            asked,
        },
        other => other,
    }
}

/// Where a copied face's sides go: the shell for its old void side and for its old solid
/// side.
#[derive(Debug, Clone, Copy)]
struct Turn {
    void: ShellId,
    solid: ShellId,
}

/// The two shells the lining's sides go to: the body's own when the cavity reaches the
/// outside through an open face; a new shell of the solid and a new void region's shell
/// when it is closed. Returns (material side, cavity side).
fn lining(draft: &mut Draft, pair: Pair, closed: bool) -> Result<(ShellId, ShellId), OffsetError> {
    if !closed {
        return Ok((pair.solid, pair.void));
    }
    let table = |e| OffsetError::Defect(OffsetDefect::Table(e));
    let material = draft
        .add_shell(ShellRecord::new(pair.region))
        .map_err(table)?;
    let void = draft.add_region(false).map_err(table)?;
    let cavity = draft.add_shell(ShellRecord::new(void)).map_err(table)?;
    Ok((material, cavity))
}

/// The inward shell: `cavity` copied in, turned to face the material, and each open face
/// given the cavity's loop on it as a hole.
fn inward(
    draft: &mut Draft,
    body: &Brep,
    cavity: &Brep,
    opened: &BTreeSet<FaceId>,
    pair: Pair,
) -> Result<(), OffsetError> {
    let (material, hollow) = lining(draft, pair, opened.is_empty())?;
    // The cavity's old void side faces the wall's material now; its solid side the hollow.
    let turn = Turn {
        void: material,
        solid: hollow,
    };
    let faces: Vec<FaceId> = cavity
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| !opened.contains(f))
        .collect();
    let edges = copy_in(draft, body, cavity, &faces, &[], turn)?;
    for &o in opened {
        let (Some(rim), Some(top)) = (body.face(o), cavity.face(o)) else {
            continue;
        };
        if rim.surface() != top.surface() || top.record().loops.len() != 1 {
            return Err(OffsetError::Unsupported(OffsetUnsupported::Shell(
                ShellWhy::RimSplits { face: o },
            )));
        }
        let hole = top
            .record()
            .loops
            .first()
            .map(|l| reversed(&remapped(l, &edges)))
            .ok_or(OffsetError::Defect(OffsetDefect::Geometry))?;
        add_fins(draft, o, &hole);
        let rec = draft
            .face_mut(o)
            .ok_or(OffsetError::Defect(OffsetDefect::Geometry))?;
        rec.loops.push(hole);
    }
    Ok(())
}

/// The outward shell: `grown` copied in as the outside, the body's faces turned round to
/// line the cavity, and each open face given the grown face's loop as its outer loop and its
/// own loop, reversed, as the hole.
fn outward(
    draft: &mut Draft,
    body: &Brep,
    grown: &Brep,
    opened: &BTreeSet<FaceId>,
    pair: Pair,
) -> Result<(), OffsetError> {
    let (material, hollow) = lining(draft, pair, opened.is_empty())?;
    for face in body.faces() {
        if opened.contains(&face.id()) {
            continue;
        }
        let rec = draft
            .face_mut(face.id())
            .ok_or(OffsetError::Defect(OffsetDefect::Geometry))?;
        for side in &mut rec.sides {
            *side = if *side == pair.void { material } else { hollow };
        }
    }
    let turn = Turn {
        void: pair.void,
        solid: pair.solid,
    };
    let faces: Vec<FaceId> = grown
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| !opened.contains(f))
        .collect();
    let rims: Vec<FaceId> = opened.iter().copied().collect();
    let edges = copy_in(draft, body, grown, &faces, &rims, turn)?;
    for &o in opened {
        let (Some(own), Some(top)) = (body.face(o), grown.face(o)) else {
            continue;
        };
        if own.surface() != top.surface()
            || own.record().loops.len() != 1
            || top.record().loops.len() != 1
        {
            return Err(OffsetError::Unsupported(OffsetUnsupported::Shell(
                ShellWhy::RimSplits { face: o },
            )));
        }
        let (Some(outer), Some(inner)) = (top.record().loops.first(), own.record().loops.first())
        else {
            continue;
        };
        let outer = remapped(outer, &edges);
        let hole = reversed(inner);
        // The old loop's fins turn with it; the outer loop's edges are new.
        for u in &inner.uses {
            if let Some(adj) = draft.adjacency_mut(u.edge) {
                for fin in &mut adj.fins {
                    if fin.face == o {
                        fin.sense = fin.sense.reversed();
                    }
                }
            }
        }
        add_fins(draft, o, &outer);
        let rec = draft
            .face_mut(o)
            .ok_or(OffsetError::Defect(OffsetDefect::Geometry))?;
        rec.loops = vec![outer, hole];
    }
    Ok(())
}

/// Copies `faces` of `from` (an offset of `body`, its topology kept) into `draft` with their
/// edges and vertices, and the edges of `rims`' loops, each side sent by `turn`, each record
/// declared an offset of `body`'s entity of the same id. Returns the copied edges.
fn copy_in(
    draft: &mut Draft,
    body: &Brep,
    from: &Brep,
    faces: &[FaceId],
    rims: &[FaceId],
    turn: Turn,
) -> Result<BTreeMap<EdgeId, EdgeId>, OffsetError> {
    let table = |e| OffsetError::Defect(OffsetDefect::Table(e));
    let lineage = |e| OffsetError::Defect(OffsetDefect::Lineage(e));
    let mut wanted: BTreeSet<EdgeId> = BTreeSet::new();
    for &f in faces.iter().chain(rims) {
        if let Some(face) = from.face(f) {
            wanted.extend(face.uses().map(|u| u.edge().id()));
        }
    }
    let mut vertices: BTreeMap<VertexId, VertexId> = BTreeMap::new();
    let mut edges: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
    for &e in &wanted {
        let Some(edge) = from.edge(e) else { continue };
        let mut ends = edge.ends();
        for v in &mut ends {
            if let Some(&n) = vertices.get(v) {
                *v = n;
                continue;
            }
            let rec = from
                .vertex(*v)
                .map(|x| x.record().clone())
                .ok_or(OffsetError::Defect(OffsetDefect::Geometry))?;
            let n = draft.add_vertex(rec).map_err(table)?;
            if body.vertex(*v).is_some() {
                draft
                    .derive(n, Origin::Offset(Entity::Vertex(*v)))
                    .map_err(lineage)?;
            }
            vertices.insert(*v, n);
            *v = n;
        }
        let geom = edge.geometry();
        let mut copy = EdgeGeom::new(geom.shape.clone(), ends);
        copy.accuracy.clone_from(&geom.accuracy);
        let n = draft.add_edge(copy).map_err(table)?;
        if body.edge(e).is_some() {
            draft
                .derive(n, Origin::Offset(Entity::Edge(e)))
                .map_err(lineage)?;
        }
        edges.insert(e, n);
    }
    let solid = |s: ShellId| from.shell(s).is_some_and(|s| s.region().is_solid());
    for &f in faces {
        let Some(face) = from.face(f) else { continue };
        let rec = face.record();
        let side = |s: ShellId| if solid(s) { turn.solid } else { turn.void };
        let sides = [side(rec.sides[0]), side(rec.sides[1])];
        let loops = rec.loops.iter().map(|l| remapped(l, &edges)).collect();
        let n = draft
            .add_face(FaceRecord::new(rec.surface.clone(), sides, loops))
            .map_err(table)?;
        if body.face(f).is_some() {
            draft
                .derive(n, Origin::Offset(Entity::Face(f)))
                .map_err(lineage)?;
        }
    }
    Ok(edges)
}

/// `l` with its edges sent by `edges` (an edge not in it kept).
fn remapped(l: &LoopRecord, edges: &BTreeMap<EdgeId, EdgeId>) -> LoopRecord {
    LoopRecord::new(
        l.uses
            .iter()
            .map(|u| {
                let mut c = EdgeUse::new(
                    edges.get(&u.edge).copied().unwrap_or(u.edge),
                    u.sense,
                    u.geom.clone(),
                );
                c.bound.clone_from(&u.bound);
                c
            })
            .collect(),
    )
}

/// `l` run the other way: its uses in reverse order, each sense turned. A use's pcurve and
/// interval are kept, since a reversed use runs its pcurve from the interval's end.
fn reversed(l: &LoopRecord) -> LoopRecord {
    LoopRecord::new(
        l.uses
            .iter()
            .rev()
            .map(|u| {
                let mut c = EdgeUse::new(u.edge, u.sense.reversed(), u.geom.clone());
                c.bound.clone_from(&u.bound);
                c
            })
            .collect(),
    )
}

/// A fin of face `f` on each edge of `l`, for a loop written into a face that is already
/// in the draft.
fn add_fins(draft: &mut Draft, f: FaceId, l: &LoopRecord) {
    for u in &l.uses {
        if let Some(adj) = draft.adjacency_mut(u.edge) {
            adj.fins.push(Fin::new(f, u.sense));
        }
    }
}

/// Every face of `body` moved by `distance`: for a solid, away from the material on every
/// face ([`offset_faces`] of all of them, joined by `join`); for a sheet of one plane face,
/// along its natural normal, its edges and vertices with it. (Not [`offset_sheets`](crate::offset_sheets),
/// which copies a body's faces out as a stitched sheet.)
///
/// # Errors
///
/// As [`offset_faces`] for a solid; for a sheet, [`OffsetError::Thickness`] for a distance
/// not finite, [`OffsetUnsupported::Sheet`] ([`SheetWhy`](crate::SheetWhy)) for a sheet of several faces or a face not on a
/// plane, [`OffsetError::Defect`].
pub fn offset_sheet(
    body: &Brep,
    distance: Length,
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    match pair(body) {
        Ok(_) => {
            let asks: Vec<(FaceId, Length)> = body.faces().map(|f| (f.id(), distance)).collect();
            offset_faces(body, &asks, join, cx)
        }
        Err(OffsetError::NotSolid) => {
            let d = distance.mm();
            if !d.is_finite() {
                return Err(OffsetError::Thickness { value: d });
            }
            if body.resolution() != cx.doc.resolution() {
                return Err(OffsetError::OtherDocument);
            }
            let face = crate::thicken::one_plane(body)?;
            let n = face.1;
            let mut draft = body.edit();
            draft
                .transform(&scx_num::math::Affine::translation(n * d), cx.doc)
                .map_err(|e| OffsetError::Defect(OffsetDefect::Transform(e)))?;
            let (made, changes) = draft
                .finish(cx.doc)
                .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))?;
            Ok(Done::new(made, changes, Report::empty(0)))
        }
        Err(e) => Err(e),
    }
}
