// Written for solidcorex (docs/research/74-step6-idiom-prep.md §6.3, §29).
//! The analytic build of one body: the file's topology as it shares it, each edge's and
//! vertex's accuracy raised to its certified gap, the exact pcurves, the orientation by
//! parity and the certified volume sign, and the import check.
//!
//! The steps, in order:
//!
//! 1. **Records.** Each `VERTEX_POINT` is a vertex and each `EDGE_CURVE` an edge, made the
//!    first time a face uses it: entities the file shares are shared, and nothing else is
//!    joined (two vertices at one point stay two). An edge runs its curve's way, from the
//!    vertex its `same_sense` puts first, over the parameters of the vertices' feet on the
//!    curve; on a closed curve the end is taken past the start, a whole turn when the
//!    vertices are one. A closed B-spline (no period, its ends within the allowance) is
//!    whole from one vertex, and a piece of it through its closing point runs forward to
//!    the domain's end or from its start. On an open curve whose feet run against
//!    `same_sense`, the vertices are believed: the edge is turned and [`Note::TurnedEdge`]
//!    says so.
//! 2. **Gaps** (09 §6, R3). Each edge's curve against each face's surface that uses it,
//!    and each vertex against each edge end, is enclosed: within the zone it is `None`;
//!    beyond, the entity records the certified upper bound, and where that is past the
//!    file's stated uncertainty (or the zone when it states none) a [`Raise`] is recorded.
//!    A gap the budget leaves straddling is [`BuildError::Undecided`]: never a guess.
//! 3. **Faces.** Loops are given relative to the surface's natural normal and written by
//!    the exact pcurve writer, with a collapsed edge where a loop passes a pole. A use the
//!    closed forms do not give is the certified uv line of a B-spline face's net where its
//!    curve lies along one, else fitted by the step-5 fitter ([`Note::Fitted`]); one whose
//!    edge is off the face past the zone waits ([`Waits::PcurveFit`], 74 §67). A face
//!    with an outer bound, or on a plane, whose loops prove to bound the region from inside
//!    is turned ([`Note::TurnedFace`]). Where no bound is marked outer, the loop that alone
//!    bounds a region is put first.
//! 4. **Orientation** (R4). Within each shell, two faces through an edge must use it in
//!    opposite senses about their normals; a walk from the shell's first face turns the
//!    faces that disagree (an odd cycle is [`BuildError::NotOrientable`]). A solid's shell
//!    then needs a positive certified volume sign for the region it bounds; a negative one
//!    turns the whole shell ([`Note::TurnedShell`]). Sheets take parity alone.
//! 5. **Check.** `scx_check::check` under `Scope::Import`; a body with findings is given
//!    with them.

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_brep::op::Scratch;

use scx_brep::op::Cx;
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, Entity, EntityChanges, FaceId, FaceRecord,
    FaceSide, FittedUse, Given, LoopRecord, Origin, PcurveWriteError, RegionId, ShellId,
    ShellRecord, Tracked, VertexId, VertexRecord,
};
use scx_check::Scope;
use scx_curve::{Curve, Curve2, Line2};
use scx_mass::{Sign, volume_sign};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Cert, Claim, EdgeEnd, Method, Reads, Recorded};
use scx_num::consts::MAX_ACCURACY_RATIO;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;
use scx_p21::Exchange;
use scx_p21::part42::read::Reader;
use scx_stitch::{Want, open_edges, sew_within};
use scx_surface::{
    Aim, Bracket, GapError, PcurveError, Surface, curve_surface_gap, pcurve_edge_gap, pcurve_of,
    vertex_curve_gap,
};

use crate::geom::{self, NotMade};
use crate::import::{BuildError, Built, GeomCause, Import, Note, Recognition, Unbuilt, Waits};
use crate::skeleton::{boolean, get, reference, refs, wrong};
mod seam;

use crate::{
    GapKind, ImportedBody, Raise, ReadOptions, ShellPlan, ShellRole, SolidOrSheet, StepError,
    Uncertainty, read,
};

type Result<T> = core::result::Result<T, BuildError>;

fn sense(forward: bool) -> Sense {
    if forward {
        Sense::Forward
    } else {
        Sense::Reversed
    }
}

/// `uses` run the other way: reversed in order, each sense turned.
fn reversed(uses: &[(EdgeId, Sense)]) -> Vec<(EdgeId, Sense)> {
    uses.iter().rev().map(|&(e, s)| (e, s.reversed())).collect()
}

fn made(entity: u64, n: NotMade) -> BuildError {
    match n {
        NotMade::Waits(waits) => BuildError::Pending { entity, waits },
        NotMade::Bad(cause) => BuildError::Geometry { entity, cause },
    }
}

/// An edge as the build holds it.
struct EdgeIn {
    entity: u64,
    id: EdgeId,
    curve: Curve,
    interval: Extent1d,
    ends: [VertexId; 2],
    /// Whether it is (a piece of) the file's edge; a seam the build adds is not.
    file: bool,
}

/// A face as the build holds it.
struct FaceIn {
    entity: u64,
    /// Its shell, by index in the body's plan.
    shell: usize,
    surface: Surface,
    /// Whether the face's normal (as built) is the surface's natural normal.
    natural: bool,
    /// Whether the file gives it a `FACE_OUTER_BOUND`, or it is on a plane.
    bounded: bool,
    /// Whether a bound is marked `FACE_OUTER_BOUND`.
    marked: bool,
    /// Its loops in the file's senses about the face's normal, the outer bound first, with
    /// a collapsed edge at each joint at a pole.
    loops: Vec<Vec<(EdgeId, Sense)>>,
    /// The vertices of its `VERTEX_LOOP` bounds: each must be a pole of the surface, which
    /// the seam pass ([`seam`]) takes into the loop it adds there.
    points: Vec<VertexId>,
    id: Option<FaceId>,
}

struct Builder<'a> {
    ex: &'a Exchange,
    body: &'a ImportedBody,
    doc: &'a Document,
    reader: Reader<'a>,
    draft: Draft,
    vertices: Vec<(u64, VertexId, Point3)>,
    vertex_at: BTreeMap<u64, (VertexId, Point3)>,
    edges: Vec<EdgeIn>,
    edge_at: BTreeMap<u64, (EdgeId, bool)>,
    faces: Vec<FaceIn>,
    recognized: Vec<Recognition>,
    notes: Vec<Note>,
    raised: Vec<Raise>,
    /// Closing gaps (74 §68): the distance within which a face's own vertices are one, and
    /// the vertices made for the face being read.
    join: Option<f64>,
    local: Vec<(VertexId, Point3)>,
}

/// What a built draft says besides its body.
struct Parts {
    recognized: Vec<Recognition>,
    raised: Vec<Raise>,
    notes: Vec<Note>,
    faces: Vec<(u64, FaceId)>,
    edges: Vec<(u64, EdgeId)>,
    vertices: Vec<(u64, VertexId)>,
}

/// Builds `body` from `ex` in `cx`'s document. The body is built once; the product tree
/// places it.
///
/// # Errors
///
/// [`BuildError`]: a kind a later task reads ([`BuildError::Pending`]), an entity or
/// geometry the body cannot be made of, a gap the budget leaves undecided, a shell that
/// cannot be oriented, or records that do not finish.
pub fn build(ex: &Exchange, body: &ImportedBody, cx: &mut Cx<'_>) -> Result<Built> {
    let (body_out, parts) = run(ex, body, cx, None)?;
    finished(body, body_out, parts, None, cx)
}

/// [`build`], and where the file's own topology leaves the body open, closes it through
/// `scx-stitch` (SP4, [`ReadOptions::closing_gaps`], 74 §68).
///
/// The file is built as [`build`] builds it first: a body that closes is exactly that body,
/// and the stitch is not run. Where that build is refused for loops that do not close or
/// edges that do not pair ([`BuildError::Unfinished`], [`BuildError::NotOrientable`], or an
/// edge off the face its vertex was meant to join ([`Waits::PcurveFit`])), and for a sheet
/// that has open edges, each face is built as a sheet of its own, on edges and vertices of
/// its own, with the vertices of one face within the body's allowance (the file's stated
/// uncertainty, never below the document's zone) made one. The sheets are then sewn by
/// [`sew_within`] at that allowance: vertices and edges of different faces within it are one,
/// each join certified, and a solid's result is oriented by the certified volume sign. What
/// stays open past the allowance is [`BuildError::Stitch`] for a solid, and stays open (named
/// in [`Built::stitch`]) for a sheet.
///
/// # Errors
///
/// As [`build`]; [`BuildError::Stitch`] where the stitch refuses or cannot close a solid.
pub fn build_closing_gaps(ex: &Exchange, body: &ImportedBody, cx: &mut Cx<'_>) -> Result<Built> {
    match build(ex, body, cx) {
        Err(
            BuildError::Unfinished(_)
            | BuildError::NotOrientable { .. }
            | BuildError::Pending {
                waits: Waits::PcurveFit,
                ..
            },
        ) => close(ex, body, cx),
        Ok(built) if body.kind == SolidOrSheet::Sheet && !open_edges(&built.body).is_empty() => {
            close(ex, body, cx)
        }
        r => r,
    }
}

/// The body as one sheet per face, sewn at its allowance.
fn close(ex: &Exchange, body: &ImportedBody, cx: &mut Cx<'_>) -> Result<Built> {
    let join = allowance_of(*cx.doc, body);
    // A shell of its own for each face: the faces do not meet yet, and a shell is connected.
    let sheets = ImportedBody {
        kind: SolidOrSheet::Sheet,
        shells: body
            .shells
            .iter()
            .flat_map(|s| {
                s.faces.iter().map(|f| ShellPlan {
                    entity: s.entity,
                    role: s.role,
                    closed: s.closed,
                    reversed: s.reversed,
                    faces: vec![f.clone()],
                })
            })
            .collect(),
        ..body.clone()
    };
    let (exploded, mut parts) = run(ex, &sheets, cx, Some(join))?;
    let want = match body.kind {
        SolidOrSheet::Solid => Want::Solid,
        SolidOrSheet::Sheet => Want::Sheets,
    };
    let sewn =
        sew_within(&exploded, Length::from_mm(join), want, cx).map_err(BuildError::Stitch)?;
    // The sewn body's faces are the sheets' faces: kept under their ids or derived from them.
    let sheet_face: BTreeMap<FaceId, u64> = parts.faces.iter().map(|&(e, f)| (f, e)).collect();
    parts.faces = sewn
        .done
        .body
        .faces()
        .filter_map(|f| {
            let id = f.id();
            let from = sewn.done.changes.faces.origins(id).map_or(Some(id), |o| {
                o.iter().find_map(|o| match o {
                    Origin::Operand(_, Entity::Face(f)) => Some(*f),
                    _ => None,
                })
            })?;
            sheet_face.get(&from).map(|&e| (e, id))
        })
        .collect();
    // Each face made its own edges and vertices (a file entity once per face that uses it),
    // which the stitch joined, cut and kept: each is followed to the result's.
    parts.edges = through(
        &sewn.done.changes.edges,
        sewn.done.body.edges().map(scx_brep::Edge::id),
        &parts.edges,
    );
    parts.vertices = through(
        &sewn.done.changes.vertices,
        sewn.done.body.vertices().map(scx_brep::Vertex::id),
        &parts.vertices,
    );
    finished(body, sewn.done.body, parts, Some(sewn.report), cx)
}

/// Each file entity of `sheet` (its entity and the sheets' copy of it) with the entities of
/// the sewn body that stand for that copy, in `sheet`'s order: the copy itself where the
/// stitch kept it, the survivor that took it in where the stitch merged it, and every piece
/// of it where the stitch cut it (a piece and its derived ones name the copy as their
/// origin). A file entity that two sheets wrote has two copies, so it is listed for each
/// result entity either copy ended in; one the stitch identified with another file entity's
/// is listed under the survivor as well, so the file's entity is found from the result's
/// and the result's from the file's. The stitch's lineage names the survivors in four ways,
/// all read: origins of a new entity, entities a survivor merged, entities found lying on
/// one (`coincident`), and a kept entity's own id.
fn through<I: Tracked>(
    changes: &EntityChanges<I>,
    result: impl Iterator<Item = I>,
    sheet: &[(u64, I)],
) -> Vec<(u64, I)> {
    let from = |o: &Origin| -> Option<I> {
        match *o {
            Origin::Operand(_, e) => I::of(e),
            o => o.part_of().and_then(I::of),
        }
    };
    // Where each sheet entity ended up.
    let mut into: BTreeMap<I, Vec<I>> = BTreeMap::new();
    for r in result {
        let mut sources: Vec<I> = Vec::new();
        match changes.origins(r) {
            Some(o) => sources.extend(o.iter().filter_map(from)),
            None => sources.push(r),
        }
        if let Some(m) = changes.merged.iter().find(|m| m.survivor == r) {
            sources.extend(m.absorbed.iter().copied());
            sources.extend(m.taken.iter().filter_map(from));
        }
        // Entities the stitch found lying on this one and let it stand for.
        sources.extend(
            changes
                .coincident
                .iter()
                .filter(|c| c.onto == r)
                .map(|c| c.entity),
        );
        for s in sources {
            let to = into.entry(s).or_default();
            if !to.contains(&r) {
                to.push(r);
            }
        }
    }
    sheet
        .iter()
        .flat_map(|&(entity, s)| {
            into.get(&s)
                .into_iter()
                .flatten()
                .map(move |&r| (entity, r))
        })
        .collect()
}

/// The built body of `parts`, after the import check.
fn finished(
    body: &ImportedBody,
    body_out: Brep,
    mut parts: Parts,
    stitch: Option<scx_stitch::StitchReport>,
    cx: &mut Cx<'_>,
) -> Result<Built> {
    let findings = scx_check::check(&body_out, cx, Scope::Import).map_err(BuildError::Check)?;
    parts.raised.sort_by_key(|r| r.entity);
    Ok(Built {
        entity: body.entity,
        name: body.name.clone(),
        kind: body.kind,
        body: body_out,
        recognized: parts.recognized,
        raised: parts.raised,
        notes: parts.notes,
        findings,
        faces: parts.faces,
        edges: parts.edges,
        vertices: parts.vertices,
        stitch,
    })
}

/// The body's allowance as [`Builder::allowance`].
fn allowance_of(doc: Document, body: &ImportedBody) -> f64 {
    let zone = doc.resolution().zone().mm();
    match body.context.uncertainty {
        Uncertainty::Stated(u) => u.max(zone),
        Uncertainty::Absent => zone,
    }
}

/// Everything of the build but the check: the finished body and what it says. With `join`,
/// every face is made on edges and vertices of its own, its vertices within `join` of each
/// other one vertex (a sheet per face, for [`close`]).
fn run(
    ex: &Exchange,
    body: &ImportedBody,
    cx: &mut Cx<'_>,
    join: Option<f64>,
) -> Result<(Brep, Parts)> {
    let mut b = Builder {
        ex,
        body,
        doc: cx.doc,
        reader: Reader::new(ex, body.context.units),
        draft: Draft::new(),
        vertices: Vec::new(),
        vertex_at: BTreeMap::new(),
        edges: Vec::new(),
        edge_at: BTreeMap::new(),
        faces: Vec::new(),
        recognized: Vec::new(),
        notes: Vec::new(),
        raised: Vec::new(),
        join,
        local: Vec::new(),
    };
    // A surface may be stated as a quadric within the body's allowance (SP2b).
    let accuracy = Accuracy::new(Length::from_mm(b.allowance())).ok_or(BuildError::Pending {
        entity: body.entity,
        waits: Waits::OtherSurface,
    })?;
    let mut recognition_budget = cx.budget();
    for (k, shell) in body.shells.iter().enumerate() {
        for plan in &shell.faces {
            if join.is_some() {
                // A face of its own: nothing of the others' edges and vertices is shared.
                b.vertex_at.clear();
                b.edge_at.clear();
                b.local.clear();
            }
            let mut rec = geom::Recognize {
                accuracy,
                budget: &mut recognition_budget,
                stop: cx.stop,
            };
            let f = b.face(plan, k, &mut rec)?;
            b.faces.push(f);
        }
    }
    b.split_at_poles()?;
    b.seams()?;
    let mut budget = cx.budget();
    b.gaps(&mut budget, cx.stop)?;
    let shells = b.shells()?;
    b.write_faces(
        &shells,
        Fit {
            budget: &mut budget,
            stop: cx.stop,
        },
    )?;
    b.orient(&shells)?;
    let body_out = b.finish(&shells, &mut budget, cx.stop)?;
    let parts = Parts {
        recognized: b.recognized,
        raised: b.raised,
        notes: b.notes,
        faces: b
            .faces
            .iter()
            .filter_map(|f| f.id.map(|id| (f.entity, id)))
            .collect(),
        edges: b
            .edges
            .iter()
            .filter(|e| e.file)
            .map(|e| (e.entity, e.id))
            .collect(),
        vertices: b.vertices.iter().map(|&(s, v, _)| (s, v)).collect(),
    };
    Ok((body_out, parts))
}

/// Reads `ex` and builds each body it lists, once. A body that cannot be built is
/// [`Unbuilt`] with its cause, and the rest are built; the report's
/// [`raised`](crate::ImportReport::raised) holds every built body's raises in entity order.
///
/// # Errors
///
/// [`StepError`] where the read refuses the file.
pub fn import(
    ex: &Exchange,
    opts: &ReadOptions,
    cx: &mut Cx<'_>,
) -> core::result::Result<Import, StepError> {
    let mut read = read(ex, opts)?;
    let mut built = Vec::new();
    let mut unbuilt = Vec::new();
    for body in &read.bodies {
        let made = if opts.close_gaps {
            build_closing_gaps(ex, body, cx)
        } else {
            build(ex, body, cx)
        };
        match made {
            Ok(b) => {
                read.report.raised.extend(b.raised.iter().copied());
                built.push(b);
            }
            Err(why) => unbuilt.push(Unbuilt {
                entity: body.entity,
                why,
            }),
        }
    }
    read.report.raised.sort_by_key(|r| r.entity);
    Ok(Import {
        read,
        built,
        unbuilt,
    })
}

/// What the fitting writer spends: the build's budget and the caller's stop.
struct Fit<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
}

/// The shells of each plan shell: the shell on the side its faces point out to, and the one
/// on the other side.
struct ShellPair {
    out: ShellId,
    inside: ShellId,
    /// The shell whose volume sign must be positive (a solid's), or `None` for a sheet.
    signed: Option<ShellId>,
}

impl Builder<'_> {
    fn vertex(&mut self, id: u64) -> Result<(VertexId, Point3)> {
        if let Some(&v) = self.vertex_at.get(&id) {
            return Ok(v);
        }
        let e = get(self.ex, id)?;
        let p = e
            .record("VERTEX_POINT")
            .ok_or_else(|| wrong(e, id, "VERTEX_POINT"))?;
        let at = reference(id, p, 1)?;
        let q = self.reader.point(at).map_err(|x| x.within(id))?;
        let point = Point3::new(q[0], q[1], q[2]);
        if let Some(join) = self.join
            && let Some(&near) = self
                .local
                .iter()
                .find(|(_, p)| (*p - point).length() <= join)
        {
            // Closing gaps: this face's other vertex within the allowance stands for it.
            self.vertex_at.insert(id, near);
            return Ok(near);
        }
        let v = self.draft.add_vertex(VertexRecord::new(point))?;
        self.vertices.push((id, v, point));
        self.vertex_at.insert(id, (v, point));
        self.local.push((v, point));
        Ok((v, point))
    }

    /// The vertex's foot on its edge's curve: the analytic kinds' closed forms, a NURBS curve's
    /// certified search (charged to the build's budget).
    fn foot(curve: &Curve, p: Point3, entity: u64, rec: &mut geom::Recognize<'_>) -> Result<f64> {
        curve
            .invert_within(p, None, rec.budget, rec.stop)
            .map(|i| i.foot().at)
            .map_err(|e| BuildError::Geometry {
                entity,
                cause: GeomCause::Curve(e),
            })
    }

    fn edge(&mut self, id: u64, rec: &mut geom::Recognize<'_>) -> Result<(EdgeId, bool)> {
        if let Some(&e) = self.edge_at.get(&id) {
            return Ok(e);
        }
        let e = get(self.ex, id)?;
        let p = e
            .record("EDGE_CURVE")
            .ok_or_else(|| wrong(e, id, "EDGE_CURVE"))?;
        let (v1, v2, g) = (
            reference(id, p, 1)?,
            reference(id, p, 2)?,
            reference(id, p, 3)?,
        );
        let same = boolean(id, p, 4)?;
        let (a, b) = (self.vertex(v1)?, self.vertex(v2)?);
        let read = self.reader.curve(g).map_err(|x| x.within(id))?;
        let curve = geom::curve(&read).map_err(|n| made(g, n))?;
        let (mut s, mut t) = if same { (a, b) } else { (b, a) };
        let mut flipped = !same;
        let mut t0 = Self::foot(&curve, s.1, g, rec)?;
        let mut t1 = Self::foot(&curve, t.1, g, rec)?;
        if let Some(period) = curve.domain().period() {
            t1 = if s.0 == t.0 {
                t0 + period
            } else {
                t0 + (t1 - t0).rem_euclid(period)
            };
        } else if s.0 == t.0 {
            // One vertex on a curve with no period: the edge is the whole of a curve whose
            // ends meet within the allowance (a closed B-spline), from its start to its end;
            // the vertex's gap to both ends is enclosed with the others. Any other curve
            // gives an edge of no length.
            let ParamDomain::Bounded(whole) = curve.domain() else {
                return Err(BuildError::Degenerate { edge: id });
            };
            let closes =
                (curve.point(whole.max()) - curve.point(whole.min())).length() <= self.allowance();
            if !closes {
                return Err(BuildError::Degenerate { edge: id });
            }
            (t0, t1) = (whole.min(), whole.max());
        } else if let ParamDomain::Bounded(whole) = curve.domain()
            && t1 < t0
            && (curve.point(whole.max()) - curve.point(whole.min())).length() <= self.allowance()
        {
            // A piece of a closed curve with no period (a loft's section spline) through
            // its closing point: a vertex there stands at both ends of the domain, and the
            // piece runs forward from `t0` to the end or from the start to `t1`.
            let at_close = |p: Point3| (p - curve.point(whole.min())).length() <= self.allowance();
            if at_close(t.1) {
                t1 = whole.max();
            } else if at_close(s.1) {
                t0 = whole.min();
            } else {
                core::mem::swap(&mut s, &mut t);
                core::mem::swap(&mut t0, &mut t1);
                flipped = !flipped;
                self.notes.push(Note::TurnedEdge { edge: id });
            }
        } else if t1 < t0 {
            core::mem::swap(&mut s, &mut t);
            core::mem::swap(&mut t0, &mut t1);
            flipped = !flipped;
            self.notes.push(Note::TurnedEdge { edge: id });
        }
        let interval = Extent1d::new(t0, t1)
            .filter(|_| t1 > t0)
            .ok_or(BuildError::Degenerate { edge: id })?;
        let ends = [s.0, t.0];
        let eid = self.draft.add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: curve.clone(),
                interval,
            },
            ends,
        ))?;
        self.edges.push(EdgeIn {
            entity: id,
            id: eid,
            curve,
            interval,
            ends,
            file: true,
        });
        self.edge_at.insert(id, (eid, flipped));
        Ok((eid, flipped))
    }

    /// A face's surface and loops, in the file's senses about the face's normal (turned
    /// where an `ORIENTED_FACE` reverses it).
    fn face(
        &mut self,
        plan: &crate::FacePlan,
        shell: usize,
        rec: &mut geom::Recognize<'_>,
    ) -> Result<FaceIn> {
        let (id, surface) = (plan.entity, plan.surface);
        let e = get(self.ex, id)?;
        let p = e
            .record("ADVANCED_FACE")
            .or_else(|| e.record("FACE_SURFACE"))
            .ok_or_else(|| wrong(e, id, "a face with a surface"))?;
        let bounds = refs(id, p, 1)?;
        let read = self.reader.surface(surface).map_err(|x| x.within(id))?;
        let (surf, deviation) = geom::surface(&read, rec).map_err(|n| made(surface, n))?;
        if let Some(deviation) = deviation {
            self.notes.push(Note::Recognized {
                face: id,
                deviation: deviation.mm(),
            });
            self.recognized.push(Recognition {
                face: id,
                surface,
                built_on: surf.clone(),
                deviation,
            });
        }
        let mut outer = None;
        let mut loops = Vec::with_capacity(bounds.len());
        let mut points = Vec::new();
        for bid in bounds {
            let be = get(self.ex, bid)?;
            let (bp, is_outer) = if let Some(bp) = be.record("FACE_OUTER_BOUND") {
                (bp, true)
            } else if let Some(bp) = be.record("FACE_BOUND") {
                (bp, false)
            } else {
                return Err(wrong(be, bid, "a face bound").within(id).into());
            };
            let lid = reference(bid, bp, 1)?;
            let orientation = boolean(bid, bp, 2)?;
            let le = get(self.ex, lid)?;
            if let Some(vp) = le.record("VERTEX_LOOP") {
                // A point bound: the seam pass takes it where it is a pole.
                let (v, _) = self.vertex(reference(lid, vp, 1)?)?;
                points.push(v);
                continue;
            }
            let lp = le
                .record("EDGE_LOOP")
                .ok_or_else(|| wrong(le, lid, "EDGE_LOOP"))?;
            let mut uses = Vec::new();
            for oid in refs(lid, lp, 1)? {
                let oe = get(self.ex, oid)?;
                // A SEAM_EDGE is an oriented_edge with the pcurve it runs along (ISO 10303-42);
                // its edge and orientation are where an ORIENTED_EDGE has them, and the pcurve
                // is not read (the edge's own curve is).
                let op = oe
                    .record("ORIENTED_EDGE")
                    .or_else(|| oe.record("SEAM_EDGE"))
                    .ok_or_else(|| wrong(oe, oid, "ORIENTED_EDGE"))?;
                let ec = reference(oid, op, 3)?;
                let along = boolean(oid, op, 4)?;
                // The edge runs from the `EDGE_CURVE`'s second vertex to its first when
                // `flipped`.
                let (edge, flipped) = self.edge(ec, rec)?;
                uses.push((edge, sense(along != flipped)));
            }
            if orientation == plan.reversed {
                // `FACE_BOUND.orientation`, turned again by an `ORIENTED_FACE` that
                // reverses the face (its bounds are `conditional_reverse`d).
                uses = reversed(&uses);
            }
            if is_outer && outer.is_none() {
                outer = Some(loops.len());
            }
            loops.push(uses);
        }
        if let Some(o) = outer {
            let first = loops.remove(o);
            loops.insert(0, first);
        }
        let bounded = outer.is_some() || matches!(surf, Surface::Plane(_));
        Ok(FaceIn {
            entity: id,
            shell,
            surface: surf,
            natural: plan.same_sense != plan.reversed,
            bounded,
            marked: outer.is_some(),
            loops,
            points,
            id: None,
        })
    }

    /// The accuracy a gap, or a surface written as another kind, is allowed without a raise:
    /// the file's stated uncertainty, never below the document's zone.
    fn allowance(&self) -> f64 {
        allowance_of(*self.doc, self.body)
    }

    /// The gap's upper bound, or `None` within the zone.
    fn gap(
        zone: f64,
        entity: u64,
        kind: GapKind,
        mut run: impl FnMut(Aim) -> core::result::Result<Bracket, GapError>,
    ) -> Result<Option<f64>> {
        let fail = |e: GapError| match e {
            GapError::Undecided { reached, .. } => BuildError::Undecided {
                entity,
                gap: kind,
                reached,
            },
            cause => BuildError::Gap { entity, cause },
        };
        let first = run(Aim::Against(zone)).map_err(fail)?;
        if first.exceeds(zone) == Some(false) {
            return Ok(None);
        }
        let b = run(Aim::Width(0.5 * zone)).map_err(fail)?;
        Ok(Some(b.upper().max(first.lower())))
    }

    /// Records `upper` as `entity`'s accuracy, and the raise where it is past `allowance`.
    fn record(
        &mut self,
        entity: u64,
        kind: GapKind,
        upper: f64,
        allowance: f64,
        zone: f64,
        claim: Claim,
    ) -> Option<Arc<Recorded>> {
        if upper > allowance {
            self.raised.push(Raise {
                entity,
                gap: kind,
                before: allowance,
                after: upper,
            });
        }
        let ratio = upper / zone;
        if ratio > MAX_ACCURACY_RATIO {
            self.notes.push(Note::PastRatio { entity, ratio });
        }
        let bound = Length::from_mm(upper);
        Accuracy::new(bound).map(|acc| {
            Arc::new(Recorded {
                acc,
                basis: Basis::Certified(Cert {
                    claim,
                    bound,
                    method: Method::Interval,
                    reads: Reads::NONE,
                }),
            })
        })
    }

    /// Each edge against each face that uses it, each vertex against each edge end.
    fn gaps(&mut self, budget: &mut Budget, stop: &Stop) -> Result<()> {
        let zone = self.doc.resolution().zone().mm();
        let allowance = self.allowance();
        let mut on: BTreeMap<EdgeId, Vec<usize>> = BTreeMap::new();
        for (fi, f) in self.faces.iter().enumerate() {
            for &(e, _) in f.loops.iter().flatten() {
                let faces = on.entry(e).or_default();
                if !faces.contains(&fi) {
                    faces.push(fi);
                }
            }
        }
        let edges: Vec<(u64, EdgeId, Curve, Extent1d)> = self
            .edges
            .iter()
            .map(|e| (e.entity, e.id, e.curve.clone(), e.interval))
            .collect();
        for (entity, id, curve, interval) in edges {
            let mut worst: Option<f64> = None;
            let surfaces = on
                .get(&id)
                .into_iter()
                .flatten()
                .filter_map(|&fi| self.faces.get(fi).map(|f| &f.surface));
            for s in surfaces {
                let g = Self::gap(zone, entity, GapKind::EdgeToFace, |aim| {
                    curve_surface_gap(&curve, &interval, s, aim, budget, stop)
                })?;
                worst = match (worst, g) {
                    (Some(w), Some(g)) => Some(w.max(g)),
                    (w, g) => w.or(g),
                };
            }
            if let Some(g) = worst {
                let rec = self.record(
                    entity,
                    GapKind::EdgeToFace,
                    g,
                    allowance,
                    zone,
                    Claim::CurveToIntersection,
                );
                if let Some(edge) = self.draft.edge_mut(id) {
                    edge.accuracy = rec;
                }
            }
        }
        // Each vertex's entity and point, and each edge end at it.
        let at: BTreeMap<VertexId, (u64, Point3)> =
            self.vertices.iter().map(|&(s, v, p)| (v, (s, p))).collect();
        let mut ends: Vec<(VertexId, u64, Point3, Curve, f64, EdgeEnd)> = Vec::new();
        for e in &self.edges {
            let [v0, v1] = e.ends;
            let both = [
                (v0, e.interval.min(), EdgeEnd::Start),
                (v1, e.interval.max(), EdgeEnd::End),
            ];
            for (v, t, end) in both {
                if let Some(&(entity, p)) = at.get(&v) {
                    ends.push((v, entity, p, e.curve.clone(), t, end));
                }
            }
        }
        // The widest gap past the zone at each vertex, with the end that has it.
        let mut worst: BTreeMap<VertexId, (u64, f64, EdgeEnd)> = BTreeMap::new();
        for (v, entity, p, curve, t, end) in ends {
            let g = Self::gap(zone, entity, GapKind::VertexToEdge, |_| {
                vertex_curve_gap(p, &curve, t)
            })?;
            if let Some(g) = g
                && worst.get(&v).is_none_or(|&(_, w, _)| g > w)
            {
                worst.insert(v, (entity, g, end));
            }
        }
        for (v, (entity, g, end)) in worst {
            let rec = self.record(
                entity,
                GapKind::VertexToEdge,
                g,
                allowance,
                zone,
                Claim::EndsAtVertex(end),
            );
            if let Some(vx) = self.draft.vertex_mut(v) {
                vx.accuracy = rec;
            }
        }
        Ok(())
    }

    /// The shells of the body's regions, one pair per plan shell.
    fn shells(&mut self) -> Result<Vec<ShellPair>> {
        let mut out = Vec::with_capacity(self.body.shells.len());
        match self.body.kind {
            SolidOrSheet::Solid => {
                let outside = self.draft.add_shell(ShellRecord::new(RegionId::OUTSIDE))?;
                let solid = self.draft.add_region(true)?;
                for plan in &self.body.shells {
                    out.push(if plan.role == ShellRole::Void {
                        let void = self.draft.add_region(false)?;
                        let v = self.draft.add_shell(ShellRecord::new(void))?;
                        let lining = self.draft.add_shell(ShellRecord::new(solid))?;
                        ShellPair {
                            out: v,
                            inside: lining,
                            signed: Some(v),
                        }
                    } else {
                        let m = self.draft.add_shell(ShellRecord::new(solid))?;
                        ShellPair {
                            out: outside,
                            inside: m,
                            signed: Some(m),
                        }
                    });
                }
            }
            SolidOrSheet::Sheet => {
                for _ in &self.body.shells {
                    let s = self.draft.add_shell(ShellRecord::new(RegionId::OUTSIDE))?;
                    out.push(ShellPair {
                        out: s,
                        inside: s,
                        signed: None,
                    });
                }
            }
        }
        Ok(out)
    }

    /// The loop records of `loops` (about the face's normal) about the surface's natural
    /// normal, adding a collapsed edge at each joint at a pole (and where the writer finds
    /// one the distance test missed).
    ///
    /// A use with no exact pcurve (a B-spline edge or face, or an analytic pair with no
    /// closed form) is fitted by the step-5 fitter ([`Draft::fitted_loops`]) to D10's aim;
    /// the edges it fitted are returned. A face whose uses are all exact does no fitting
    /// work: the exact writer runs first, and the fitter only where it refuses with
    /// `NeedsFit`.
    fn records(
        draft: &mut Draft,
        doc: Document,
        ends: &BTreeMap<EdgeId, [VertexId; 2]>,
        face: &mut FaceIn,
        entity: &BTreeMap<EdgeId, u64>,
        fit: &mut Fit<'_>,
    ) -> Result<(Vec<LoopRecord>, Vec<FittedUse>)> {
        // A collapsed edge at every joint at a pole: the pole's segment in uv is where the
        // loop meets the pole's line, a whole turn when the uses either side leave it at
        // the same `u` (a face bounded by its seam alone), which no gap would show.
        for lp in 0..face.loops.len() {
            while let Some((at, v)) = Self::pole_joint(draft, doc, ends, face, lp) {
                let c = draft.add_edge(EdgeGeom::new(EdgeShape::Collapsed, [v, v]))?;
                if let Some(l) = face.loops.get_mut(lp) {
                    l.insert(at, (c, Sense::Forward));
                }
            }
        }
        let mut fitting = false;
        loop {
            let about: Vec<Vec<(EdgeId, Sense)>> = if face.natural {
                face.loops.clone()
            } else {
                face.loops.iter().map(|l| reversed(l)).collect()
            };
            let written = if fitting {
                let given = Self::givens(draft, doc, &face.surface, &about, entity, fit)?;
                draft.fitted_loops(&face.surface, &about, &given, &doc, fit.budget, fit.stop)
            } else {
                draft
                    .exact_loops(&face.surface, &about, &doc)
                    .map(|r| (r, Vec::new()))
            };
            match written {
                Ok(r) => return Ok(r),
                Err(PcurveWriteError::NeedsFit { .. }) if !fitting => fitting = true,
                Err(PcurveWriteError::PoleNeedsEdge { lp, at }) => {
                    // The vertex between use `at - 1` and use `at` of the loop as written,
                    // which is the same joint of the file's loop.
                    let (lp_in, at_in) = if face.natural {
                        (lp, at)
                    } else {
                        let n = face.loops.get(lp).map_or(0, Vec::len);
                        (lp, (n - at) % n.max(1))
                    };
                    let uses = face.loops.get(lp_in).ok_or(BuildError::Pcurve {
                        face: face.entity,
                        cause: PcurveWriteError::PoleNeedsEdge { lp, at },
                    })?;
                    let &(e, s) =
                        uses.get(at_in % uses.len().max(1))
                            .ok_or(BuildError::Pcurve {
                                face: face.entity,
                                cause: PcurveWriteError::PoleNeedsEdge { lp, at },
                            })?;
                    let v = ends
                        .get(&e)
                        .map(|v| if s == Sense::Forward { v[0] } else { v[1] })
                        .ok_or(BuildError::Pcurve {
                            face: face.entity,
                            cause: PcurveWriteError::PoleNeedsEdge { lp, at },
                        })?;
                    let c = draft.add_edge(EdgeGeom::new(EdgeShape::Collapsed, [v, v]))?;
                    if let Some(l) = face.loops.get_mut(lp_in) {
                        l.insert(at_in, (c, Sense::Forward));
                    }
                }
                Err(cause) => {
                    return Err(match cause {
                        PcurveWriteError::Winds { .. } => BuildError::Pending {
                            entity: face.entity,
                            waits: Waits::Seamless,
                        },
                        PcurveWriteError::NeedsFit { .. } => BuildError::Pending {
                            entity: face.entity,
                            waits: Waits::PcurveFit,
                        },
                        cause => BuildError::Pcurve {
                            face: face.entity,
                            cause,
                        },
                    });
                }
            }
        }
    }

    /// What the fitter is handed for `about`'s uses with no exact pcurve: on a B-spline
    /// face, the uv line a use's curve lies along where one is certified within the zone
    /// (an iso line of a loft's or a skin's net, whose edge shares the surface's parameter);
    /// the rest are fitted.
    ///
    /// # Errors
    ///
    /// [`BuildError::Pending`] ([`Waits::PcurveFit`]) for a use left to the fitter whose edge
    /// is off the face past the zone (its accuracy recorded by the gaps): the fitter's
    /// certificate aims at the zone plus that accuracy, which no fit of an off-surface edge
    /// has been seen to reach (74 §67), so it is not run.
    fn givens(
        draft: &Draft,
        doc: Document,
        surface: &Surface,
        about: &[Vec<(EdgeId, Sense)>],
        entity: &BTreeMap<EdgeId, u64>,
        fit: &mut Fit<'_>,
    ) -> Result<Vec<Given>> {
        let res = doc.resolution();
        let zone = res.zone().mm();
        let mut out: Vec<Given> = Vec::new();
        for &(e, sense) in about.iter().flatten() {
            let Some(view) = draft.edge(e) else { continue };
            let Some(EdgeShape::Curve { curve, interval }) = view.shape() else {
                continue;
            };
            if out.iter().any(|g| g.edge == e && g.sense == sense) {
                continue;
            }
            // Only what the writer would fit; its other refusals stay its own.
            match pcurve_of(curve, surface, *interval, res) {
                Err(
                    PcurveError::NoClosedForm { .. }
                    | PcurveError::Inexact { .. }
                    | PcurveError::NotOnSurface { .. },
                ) => {}
                _ => continue,
            }
            if let Surface::Nurbs(_) = surface
                && let Some(pcurve) = uv_line(surface, curve, *interval, sense, zone, fit)
            {
                out.push(Given {
                    edge: e,
                    sense,
                    pcurve,
                    interval: *interval,
                    bound: None,
                });
                continue;
            }
            if view.accuracy().is_some() {
                return Err(BuildError::Pending {
                    entity: entity.get(&e).copied().unwrap_or(0),
                    waits: Waits::PcurveFit,
                });
            }
        }
        Ok(out)
    }

    /// The first joint of loop `lp` (index of the use after it, and its vertex) at a pole of
    /// the face's surface with no collapsed edge on either side.
    fn pole_joint(
        draft: &Draft,
        doc: Document,
        ends: &BTreeMap<EdgeId, [VertexId; 2]>,
        face: &FaceIn,
        lp: usize,
    ) -> Option<(usize, VertexId)> {
        let poles: Vec<Point3> = match &face.surface {
            Surface::Sphere(s) => s.poles().iter().map(|p| p.point).collect(),
            Surface::Cone(c) => vec![c.pole().point],
            _ => return None,
        };
        let uses = face.loops.get(lp)?;
        let collapsed = |e: EdgeId| !ends.contains_key(&e);
        let zone = doc.resolution().zone().mm();
        let n = uses.len();
        (0..n).find_map(|at| {
            let &(e, s) = uses.get(at)?;
            let &(before, _) = uses.get((at + n - 1) % n)?;
            if collapsed(e) || collapsed(before) {
                return None;
            }
            let [a, z] = *ends.get(&e)?;
            let v = if s == Sense::Forward { a } else { z };
            let vx = draft.vertex(v)?;
            let reach = zone + vx.accuracy().map_or(0.0, |r| r.acc.length().mm());
            poles
                .iter()
                .any(|&p| (vx.point() - p).length() <= reach)
                .then_some((at, v))
        })
    }

    /// Writes every face, turning one whose loops prove it inside out.
    fn write_faces(&mut self, shells: &[ShellPair], mut fit: Fit<'_>) -> Result<()> {
        let ends: BTreeMap<EdgeId, [VertexId; 2]> =
            self.edges.iter().map(|e| (e.id, e.ends)).collect();
        let entity: BTreeMap<EdgeId, u64> = self.edges.iter().map(|e| (e.id, e.entity)).collect();
        let allowance = self.allowance();
        for f in &mut self.faces {
            let pair = shells
                .get(f.shell)
                .ok_or(BuildError::NotOrientable { shell: 0 })?;
            let sides = [pair.out, pair.inside];
            let (mut records, mut fitted) =
                Self::records(&mut self.draft, *self.doc, &ends, f, &entity, &mut fit)?;
            if f.bounded
                && FaceRecord::new(f.surface.clone(), sides, records.clone()).is_bounded_region()
                    == Some(false)
            {
                f.natural = !f.natural;
                (records, fitted) =
                    Self::records(&mut self.draft, *self.doc, &ends, f, &entity, &mut fit)?;
                self.notes.push(Note::TurnedFace { face: f.entity });
            }
            for u in fitted {
                let edge = entity.get(&u.edge).copied().unwrap_or(0);
                self.notes.push(Note::Fitted {
                    face: f.entity,
                    edge,
                    bound: u.bound,
                    proved: u.proved,
                });
                // The step report's raise is past the file's allowance (as for the gaps);
                // the fitter's own (past D10's sum) is finer than that.
                if u.bound > allowance {
                    self.raised.push(Raise {
                        entity: edge,
                        gap: GapKind::PcurveToEdge,
                        before: allowance,
                        after: u.bound,
                    });
                }
            }
            if !f.marked && records.len() > 1 {
                // No bound is marked outer: on a plane the outer loop is the one that alone
                // bounds a region.
                let outer = records.iter().position(|r| {
                    FaceRecord::new(f.surface.clone(), sides, vec![r.clone()]).is_bounded_region()
                        == Some(true)
                });
                if let Some(o) = outer.filter(|&o| o > 0) {
                    let first = records.remove(o);
                    records.insert(0, first);
                }
            }
            f.id = Some(
                self.draft
                    .add_face(FaceRecord::new(f.surface.clone(), sides, records))?,
            );
        }
        Ok(())
    }

    /// Parity per shell, then each face's sides.
    fn orient(&mut self, shells: &[ShellPair]) -> Result<()> {
        // Each edge's uses: (face, forward about the face's normal).
        let mut uses: BTreeMap<EdgeId, Vec<(usize, bool)>> = BTreeMap::new();
        for (fi, f) in self.faces.iter().enumerate() {
            for &(e, s) in f.loops.iter().flatten() {
                uses.entry(e).or_default().push((fi, s == Sense::Forward));
            }
        }
        if let Some(e) = self
            .edges
            .iter()
            .find(|e| uses.get(&e.id).is_some_and(|u| u.len() > 2))
        {
            return Err(BuildError::Pending {
                entity: e.entity,
                waits: Waits::NonManifold,
            });
        }
        let shell_of: Vec<usize> = self.faces.iter().map(|f| f.shell).collect();
        let mut next: BTreeMap<usize, Vec<(usize, bool)>> = BTreeMap::new();
        for u in uses.values() {
            if let [(f, a), (g, b)] = u[..]
                && f != g
                && shell_of.get(f) == shell_of.get(g)
            {
                // Consistent when the two uses run opposite ways; otherwise one face turns.
                let turn = a == b;
                next.entry(f).or_default().push((g, turn));
                next.entry(g).or_default().push((f, turn));
            }
        }
        let mut turned: BTreeMap<usize, bool> = BTreeMap::new();
        for (start, &k) in shell_of.iter().enumerate() {
            if turned.contains_key(&start) {
                continue;
            }
            turned.insert(start, false);
            let mut queue = std::collections::VecDeque::from([start]);
            while let Some(f) = queue.pop_front() {
                let Some(&tf) = turned.get(&f) else { continue };
                for &(g, turn) in next.get(&f).into_iter().flatten() {
                    let want = tf != turn;
                    match turned.get(&g) {
                        None => {
                            turned.insert(g, want);
                            queue.push_back(g);
                        }
                        Some(&t) if t != want => {
                            return Err(BuildError::NotOrientable {
                                shell: self.shell_entity(k),
                            });
                        }
                        Some(_) => {}
                    }
                }
            }
        }
        for (fi, f) in self.faces.iter().enumerate() {
            let (Some(plan), Some(pair)) = (self.body.shells.get(f.shell), shells.get(f.shell))
            else {
                continue;
            };
            let Some(&flip) = turned.get(&fi) else {
                continue;
            };
            let out_front = (f.natural != flip) != plan.reversed;
            let sides = if out_front {
                [pair.out, pair.inside]
            } else {
                [pair.inside, pair.out]
            };
            if let Some(r) = f.id.and_then(|id| self.draft.face_mut(id)) {
                r.sides = sides;
            }
        }
        Ok(())
    }

    /// The file entity of the plan's `k`th shell.
    fn shell_entity(&self, k: usize) -> u64 {
        self.body.shells.get(k).map_or(0, |s| s.entity)
    }

    /// Finishes the draft and turns each solid shell whose volume sign is negative.
    fn finish(&mut self, shells: &[ShellPair], budget: &mut Budget, stop: &Stop) -> Result<Brep> {
        let draft = core::mem::take(&mut self.draft);
        let (body, _) = draft
            .finish(self.doc)
            .map_err(|u| BuildError::Unfinished(u.cause))?;
        let mut turn = Vec::new();
        for (k, pair) in shells.iter().enumerate() {
            let Some(shell) = pair.signed else { continue };
            let entity = self.shell_entity(k);
            match volume_sign(&body, shell, &mut Scratch::new(), budget, stop) {
                Ok(Sign::Positive) => {}
                Ok(Sign::Negative) => turn.push(k),
                Ok(Sign::Zero) => return Err(BuildError::Flat { shell: entity }),
                Err(cause) => {
                    return Err(BuildError::Mass {
                        shell: entity,
                        cause,
                    });
                }
            }
        }
        if turn.is_empty() {
            return Ok(body);
        }
        let mut draft = body.into_draft();
        for &k in &turn {
            for f in self.faces.iter().filter(|f| f.shell == k) {
                if let Some(r) = f.id.and_then(|id| draft.face_mut(id)) {
                    r.sides = [r.side(FaceSide::Back), r.side(FaceSide::Front)];
                }
            }
            let shell = self.shell_entity(k);
            self.notes.push(Note::TurnedShell { shell });
        }
        let (body, _) = draft
            .finish(self.doc)
            .map_err(|u| BuildError::Unfinished(u.cause))?;
        Ok(body)
    }
}

/// The uv line `curve` over `over` lies along on `surface`, certified within `zone` by
/// [`pcurve_edge_gap`], or `None`: the line through the feet of the curve's ends, affine in
/// the curve's parameter. An end on a side of a closed direction (where the opposite side
/// meets it within the zone) is tried on both sides; a line along such a side, used by a
/// seam, keeps the side the use's direction runs along in the natural, counter-clockwise
/// sense (up the `u` end, down the `u` start; along the `v` start, back along the `v` end).
/// The feet and three screening points cost a few evaluations; only lines that pass the
/// screen are certified.
fn uv_line(
    surface: &Surface,
    curve: &Curve,
    over: Extent1d,
    sense: Sense,
    zone: f64,
    fit: &mut Fit<'_>,
) -> Option<Curve2> {
    let (t0, t1) = (over.min(), over.max());
    let mut foot = |t: f64| {
        surface
            .invert(curve.point(t), None, None, fit.budget, fit.stop)
            .ok()
            .map(|i| i.into_foot().at)
    };
    let (a, b) = (foot(t0)?, foot(t1)?);
    let domain = surface.domain();
    let bounded = |d: ParamDomain| match d {
        ParamDomain::Bounded(x) => Some(x),
        _ => None,
    };
    let (du, dv) = (bounded(domain.u), bounded(domain.v));
    // The sides an end may stand on in each direction: its own coordinate, and each side
    // of a bounded direction the surface meets the end's point on within the zone.
    let sides = |p: Point2| -> Vec<Point2> {
        let at = surface.point(p);
        let near = |q: Point2| (surface.point(q) - at).length() <= zone;
        let mut us = vec![p.x];
        if let Some(x) = du {
            us.extend(
                [x.min(), x.max()]
                    .into_iter()
                    .filter(|&u| near(Point2::new(u, p.y))),
            );
        }
        let mut vs = vec![p.y];
        if let Some(x) = dv {
            vs.extend(
                [x.min(), x.max()]
                    .into_iter()
                    .filter(|&v| near(Point2::new(p.x, v))),
            );
        }
        us.iter()
            .flat_map(|&u| vs.iter().map(move |&v| Point2::new(u, v)))
            .collect()
    };
    let screen = |pc: &Curve2| {
        [0.25, 0.5, 0.75].iter().all(|&s| {
            let t = t0 + (t1 - t0) * s;
            (surface.point(pc.point(t)) - curve.point(t)).length() <= zone
        })
    };
    let mut lines: Vec<(Curve2, Vec2)> = Vec::new();
    for pa in sides(a) {
        for pb in sides(b) {
            let d = (pb - pa) / (t1 - t0);
            let Ok(line) = Line2::new(pa - d * t0, d) else {
                continue;
            };
            let pc = Curve2::Line(line);
            // An end already on a side is listed twice: the same line once.
            let again = lines.iter().any(|(q, e)| *e == d && q.point(t0) == pa);
            if !again && screen(&pc) {
                lines.push((pc, d));
            }
        }
    }
    if lines.len() > 1 {
        // A seam's side: the use runs up the `u` end and along the `v` start.
        let along = |pc: &Curve2, d: Vec2| {
            let p = pc.point(t0);
            let d = if sense == Sense::Forward { d } else { -d };
            let u_ok = du.is_none_or(|x| {
                if d.x == 0.0 && p.x == x.max() {
                    d.y > 0.0
                } else if d.x == 0.0 && p.x == x.min() {
                    d.y < 0.0
                } else {
                    true
                }
            });
            let v_ok = dv.is_none_or(|x| {
                if d.y == 0.0 && p.y == x.min() {
                    d.x > 0.0
                } else if d.y == 0.0 && p.y == x.max() {
                    d.x < 0.0
                } else {
                    true
                }
            });
            u_ok && v_ok
        };
        let kept: Vec<_> = lines
            .iter()
            .filter(|(pc, d)| along(pc, *d))
            .cloned()
            .collect();
        if !kept.is_empty() {
            lines = kept;
        }
    }
    lines.into_iter().map(|(pc, _)| pc).find(|pc| {
        pcurve_edge_gap(
            surface,
            pc,
            curve,
            &over,
            Aim::Against(zone),
            fit.budget,
            fit.stop,
        )
        .is_ok_and(|g| g.exceeds(zone) == Some(false))
    })
}
