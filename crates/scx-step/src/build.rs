// Written for solidcorex (docs/research/74-step6-idiom-prep.md §29).
//! The analytic build of one body: the file's entities read into the shared finishing step
//! ([`crate::assemble`]), then the import check.
//!
//! This module reads: each `VERTEX_POINT` is a vertex and each `EDGE_CURVE` an edge, given to
//! the [`Assembler`] the first time a face uses it, so entities the file shares are shared (the
//! two `VERTEX_POINT`s of an edge written at one point, or of one no longer than the allowance, are one vertex, [`Reading::joins`]); each
//! face's surface is made and its bounds turned by `FACE_BOUND.orientation`
//! and any `ORIENTED_FACE`. The assembler does the rest (gaps, pcurves, seams, orientation; its
//! module lists the steps), and the body is checked under `Scope::Import`: a body with findings
//! is given with them.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, Document, EdgeId, VertexId};
use scx_check::Scope;
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::{Extent3d, Hull3d};
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::Point3;
use scx_p21::Exchange;
use scx_p21::part42::read::Reader;
use scx_stitch::open_edges;
use scx_surface::Surface;

use crate::assemble::{
    Assembled, Assembler, BoundSpec, Corner, EdgeSpec, FaceSpec, ShellSpec, allowance, along,
    reversed, sew,
};
use crate::geom::{self, NotMade};
use crate::import::{AsSurfaces, BuildError, Built, Import, Note, Recognition, Unbuilt, Waits};
use crate::skeleton::{boolean, get, reference, refs, wrong};
use crate::{FacePlan, ImportedBody, ReadOptions, ShellPlan, SolidOrSheet, StepError, read};

mod slivers;

type Result<T> = core::result::Result<T, BuildError>;

fn made(entity: u64, n: NotMade) -> BuildError {
    n.at(entity)
}

/// The file's side of a build: the exchange, its reader, and the assembly it feeds.
struct Reading<'a> {
    ex: &'a Exchange,
    reader: Reader<'a>,
    asm: Assembler<'a>,
    /// The vertices made one and the edges collapsed ([`Reading::joins`]).
    joins: Joins,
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
/// edges that do not pair ([`BuildError::Unfinished`], [`BuildError::NotOrientable`]: where
/// the pin joins the vertices it reads at one point, the cause its joining answers), and for
/// a sheet that has open edges, each face is built as a sheet of its own, on edges and vertices of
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
        Err(BuildError::Unfinished(_) | BuildError::NotOrientable { .. }) => close(ex, body, cx),
        Ok(built) if body.kind == SolidOrSheet::Sheet && !open_edges(&built.body).is_empty() => {
            close(ex, body, cx)
        }
        r => r,
    }
}

/// The body as one sheet per face, sewn at its allowance.
fn close(ex: &Exchange, body: &ImportedBody, cx: &mut Cx<'_>) -> Result<Built> {
    let join = allowance_of(*cx.doc, body);
    let sheets = exploded(body, |_| true);
    let (exploded, parts) = run(ex, &sheets, cx, Some(join))?;
    let (sewn, parts, report) = sew(&exploded, parts, body.kind, join, cx)?;
    finished(body, sewn, parts, Some(report), cx)
}

/// `body`'s faces that `keep` takes, each in a shell of its own, as a sheet: the faces do not
/// meet yet, and a shell is connected.
fn exploded(body: &ImportedBody, mut keep: impl FnMut(&FacePlan) -> bool) -> ImportedBody {
    ImportedBody {
        kind: SolidOrSheet::Sheet,
        shells: body
            .shells
            .iter()
            .flat_map(|s| s.faces.iter().map(move |f| (s, f)))
            .filter(|(_, f)| keep(f))
            .map(|(s, f)| ShellPlan {
                entity: s.entity,
                role: s.role,
                closed: s.closed,
                reversed: s.reversed,
                faces: vec![f.clone()],
            })
            .collect(),
        ..body.clone()
    }
}

/// A body whose build was refused with `refused`, built as a sheet of its faces
/// ([`ReadOptions::surfaces_of_refused`], PF1642): the pin's `surface_part` (its step 2,
/// kernel `step_in/parallel.rs`), the outcome its import gives a solid SMLib refuses.
///
/// Where the refusal is of a face or an edge, each face is built alone first, as a sheet of
/// its own at the body's allowance: a face that is refused alone is left out, named in
/// [`AsSurfaces::left_out`] with its own cause. Where it is of the shells or the body
/// ([`BuildError::Unfinished`], [`BuildError::NotOrientable`], [`BuildError::Flat`],
/// [`BuildError::Mass`], [`BuildError::Stitch`]), every face was made before it, and all are
/// kept.
/// The faces that build are then built and sewn as [`close`] does, as a sheet whatever the
/// file says the body is, open edges left open: the body is [`SolidOrSheet::Sheet`], with
/// [`Built::surfaces`] holding `refused` and a [`Note::ImportedAsSurfaces`]. A face the
/// body's shells use more than once is one face of the sheet.
///
/// One path, decided from the refusal: nothing of the solid's build is tried again, and a
/// stop request is not overruled (a stopped build stays refused).
///
/// # Errors
///
/// `refused`, unchanged, where `cx.stop` is set, where no face builds alone, or where the
/// faces that do cannot be built together or sewn (the pin keeps the solid refused with the
/// reason it was, never a mesh of its faces).
// perf: under a face's or an edge's refusal every face is built alone and then each kept
// face again with the others (the alone builds decide which faces are in; the sew needs one
// body of them), and a face the solid's build never reached pays its own refusal: up to 55x
// the refused build (rod_doubled_edge, PF1642 slice report). Only refused bodies with the
// option on take it.
pub fn build_as_surfaces(
    ex: &Exchange,
    body: &ImportedBody,
    refused: BuildError,
    cx: &mut Cx<'_>,
) -> Result<Built> {
    if cx.stop.is_set() {
        return Err(refused);
    }
    let join = allowance_of(*cx.doc, body);
    let mut seen = BTreeSet::new();
    let mut left_out = Vec::new();
    // A refusal of the shells or the body came after every face was made (gaps and pcurves
    // written): no face is built alone to judge it.
    let faces_made = matches!(
        refused,
        BuildError::Unfinished(_)
            | BuildError::NotOrientable { .. }
            | BuildError::Flat { .. }
            | BuildError::Mass { .. }
            | BuildError::Stitch(_)
    );
    for plan in body.shells.iter().flat_map(|s| &s.faces) {
        if !seen.insert(plan.entity) || faces_made {
            continue;
        }
        let mut first = true;
        let alone = exploded(body, |f| {
            f.entity == plan.entity && core::mem::take(&mut first)
        });
        if let Err(why) = run(ex, &alone, cx, Some(join)) {
            left_out.push(Unbuilt {
                entity: plan.entity,
                why,
            });
        }
    }
    if left_out.len() == seen.len() || cx.stop.is_set() {
        return Err(refused);
    }
    let out: BTreeSet<u64> = left_out.iter().map(|u| u.entity).collect();
    let mut once = BTreeSet::new();
    let sheets = exploded(body, |f| !out.contains(&f.entity) && once.insert(f.entity));
    let Ok((exploded, parts)) = run(ex, &sheets, cx, Some(join)) else {
        return Err(refused);
    };
    let Ok((sewn, mut parts, report)) = sew(&exploded, parts, SolidOrSheet::Sheet, join, cx) else {
        return Err(refused);
    };
    parts.notes.push(Note::ImportedAsSurfaces {
        body: body.entity,
        left_out: left_out.len(),
    });
    let mut built =
        finished(&sheets, sewn, parts, Some(report), cx).map_err(|_| refused.clone())?;
    built.surfaces = Some(AsSurfaces { refused, left_out });
    Ok(built)
}

/// The built body of `parts`, after the import check.
fn finished(
    body: &ImportedBody,
    body_out: Brep,
    mut parts: Assembled,
    stitch: Option<scx_stitch::StitchReport>,
    cx: &mut Cx<'_>,
) -> Result<Built> {
    let findings = scx_check::check_proved(&body_out, &parts.proofs, cx, Scope::Import)
        .map_err(BuildError::Check)?;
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
        surfaces: None,
    })
}

/// The body's allowance as [`Assembler::allowance`].
fn allowance_of(doc: Document, body: &ImportedBody) -> f64 {
    allowance(doc, body.context.uncertainty)
}

/// Everything of the build but the check: the finished body and what it says. With `join`,
/// every face is made on edges and vertices of its own, its vertices within `join` of each
/// other one vertex (a sheet per face, for [`close`]).
fn run(
    ex: &Exchange,
    body: &ImportedBody,
    cx: &mut Cx<'_>,
    join: Option<f64>,
) -> Result<(Brep, Assembled)> {
    let shells = body
        .shells
        .iter()
        .map(|s| ShellSpec {
            entity: s.entity,
            role: s.role,
            reversed: s.reversed,
        })
        .collect();
    let mut b = Reading {
        ex,
        reader: Reader::new(ex, body.context.units),
        asm: Assembler::new(cx.doc, body.kind, body.context.uncertainty, shells, join),
        joins: Joins::default(),
    };
    b.joins(
        body,
        cx.doc.resolution().zone().mm(),
        &mut cx.budget(),
        cx.stop,
    );
    // A surface may be stated as a quadric within the body's allowance (SP2b).
    let accuracy =
        Accuracy::new(Length::from_mm(b.asm.allowance())).ok_or(BuildError::Pending {
            entity: body.entity,
            waits: Waits::OtherSurface,
        })?;
    let mut recognition_budget = cx.budget();
    for (k, shell) in body.shells.iter().enumerate() {
        let kept: Vec<_> = shell
            .faces
            .iter()
            .filter(|p| !b.joins.dropped.contains(&p.entity))
            .collect();
        for plan in kept {
            let mut rec = geom::Recognize {
                accuracy,
                budget: &mut recognition_budget,
                stop: cx.stop,
            };
            let f = b.face(plan, k, &mut rec)?;
            b.asm.add_face(f);
        }
    }
    b.asm.finish(cx)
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
        let made = match made {
            Err(refused) if opts.surfaces_of_refused => build_as_surfaces(ex, body, refused, cx),
            made => made,
        };
        match made {
            Ok(b) => {
                let b = if opts.heal {
                    crate::heal::healed(b, cx)
                } else {
                    b
                };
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

/// The `EDGE_CURVE`s of `body`, each once, in the order its faces list them, with their two
/// `VERTEX_POINT`s and `same_sense`. A reference the walk cannot follow is skipped; the build
/// reads it and refuses it.
fn body_edges(ex: &Exchange, body: &ImportedBody) -> Vec<(u64, [u64; 2], bool)> {
    let mut seen = BTreeSet::new();
    let mut out = Vec::new();
    let list = |p: &[scx_p21::Param], i: usize| {
        p.get(i)
            .and_then(scx_p21::Param::as_list)
            .into_iter()
            .flatten()
            .filter_map(scx_p21::Param::as_ref_id)
            .collect::<Vec<_>>()
    };
    for plan in body.shells.iter().flat_map(|s| &s.faces) {
        let Some(fp) = ex.get(plan.entity).and_then(|f| {
            f.record("ADVANCED_FACE")
                .or_else(|| f.record("FACE_SURFACE"))
        }) else {
            continue;
        };
        for bid in list(fp, 1) {
            let lp = ex.get(bid).and_then(|be| {
                let bp = be
                    .record("FACE_OUTER_BOUND")
                    .or_else(|| be.record("FACE_BOUND"))?;
                ex.get(bp.get(1)?.as_ref_id()?)?.record("EDGE_LOOP")
            });
            let Some(lp) = lp else { continue };
            for oid in list(lp, 1) {
                let edge = ex.get(oid).and_then(|oe| {
                    let op = oe
                        .record("ORIENTED_EDGE")
                        .or_else(|| oe.record("SEAM_EDGE"))?;
                    let ec = op.get(3)?.as_ref_id()?;
                    let p = ex.get(ec)?.record("EDGE_CURVE")?;
                    let ends = [p.get(1)?.as_ref_id()?, p.get(2)?.as_ref_id()?];
                    Some((ec, ends, p.get(4)?.as_bool()?))
                });
                if let Some(e) = edge
                    && seen.insert(e.0)
                {
                    out.push(e);
                }
            }
        }
    }
    out
}

/// Vertices of the file made one, and edges dropped, before any edge is made
/// ([`Reading::joins`]).
#[derive(Default)]
struct Joins {
    /// Each joined `VERTEX_POINT` and the key of its vertex (the lowest of its set).
    root: BTreeMap<u64, u64>,
    /// The `EDGE_CURVE`s collapsed to their one vertex, which no loop uses.
    collapsed: BTreeSet<u64>,
    /// The faces left out as slivers ([`Reading::slivers`]).
    dropped: BTreeSet<u64>,
    /// Each `EDGE_CURVE` of a sliver made one with its pair's other: that edge, and whether
    /// it runs against it ([`Reading::slivers`]).
    merged: BTreeMap<u64, (u64, bool)>,
    /// What was joined, in the body's order.
    notes: Vec<Note>,
}

impl Joins {
    fn find(&self, k: u64) -> u64 {
        self.root.get(&k).copied().unwrap_or(k)
    }

    /// Makes `a` and `z` one vertex; false where they already are.
    fn join(&mut self, a: u64, z: u64) -> bool {
        let (ra, rz) = (self.find(a), self.find(z));
        if ra == rz {
            return false;
        }
        let (keep, drop) = (ra.min(rz), ra.max(rz));
        for r in self.root.values_mut().filter(|r| **r == drop) {
            *r = keep;
        }
        self.root.insert(drop, keep);
        true
    }
}

impl Reading<'_> {
    /// The vertices of `body` made one before any edge is made, decided over the whole body so
    /// that the order in which faces use them does not matter, each join noted:
    ///
    /// - An `EDGE_CURVE` whose two `VERTEX_POINT`s are written at one point (their coordinates
    ///   equal) is closed on one vertex (the pin's `Builder::edge` with `at_one_point` and
    ///   `meet`, solidcraft#18784, PF1122): a full circle or a closed spline so written is the
    ///   whole curve, as when the file writes that vertex once ([`Note::EndsJoined`]).
    /// - An `EDGE_CURVE` whose certified length is no more than the document's `zone` is no
    ///   edge at its resolution (the body check refuses an edge no longer than its accuracy):
    ///   its two vertices are made one and no loop uses it ([`Note::EdgeCollapsed`], PF1121,
    ///   12-05 ruling). The pin keeps such an edge at the file's tolerance and its healer
    ///   takes it out. An edge longer than the zone stays, however far under the file's
    ///   stated uncertainty (a round thinner than it is still that round). A loop of nothing
    ///   else is refused ([`Reading::face`]).
    ///
    /// Nothing else is joined: two vertices at one point that no edge closes on stay two (R3).
    /// An edge whose length the budget leaves unsettled, or whose curve or feet cannot be
    /// read here, is left to the build.
    fn joins(&mut self, body: &ImportedBody, zone: f64, budget: &mut Budget, stop: &Stop) {
        for (edge, [a, z], same) in body_edges(self.ex, body) {
            if a == z {
                continue;
            }
            let (Some(pa), Some(pz)) = (self.vertex_at(a), self.vertex_at(z)) else {
                continue;
            };
            if pa == pz {
                if self.joins.join(a, z) {
                    self.joins.notes.push(Note::EndsJoined {
                        edge,
                        vertices: [a, z],
                    });
                }
            } else if (pa - pz).length() <= zone
                && self.short(edge, [pa, pz], same, zone, budget, stop) == Some(true)
            {
                self.joins.join(a, z);
                self.joins.collapsed.insert(edge);
                self.joins.notes.push(Note::EdgeCollapsed {
                    edge,
                    vertices: [a, z],
                });
            }
        }
        self.slivers(body, zone, budget, stop);
        for n in self.joins.notes.clone() {
            self.asm.note(n);
        }
    }

    /// Where `VERTEX_POINT` `v` is written; `None` where it cannot be read here.
    fn vertex_at(&self, v: u64) -> Option<Point3> {
        let at = self
            .ex
            .get(v)?
            .record("VERTEX_POINT")?
            .get(1)?
            .as_ref_id()?;
        let q = self.reader.point(at).ok()?;
        Some(Point3::new(q[0], q[1], q[2]))
    }

    /// Whether the open `EDGE_CURVE` `edge` from `ends[0]` to `ends[1]` (its vertices' points)
    /// is certified no longer than `zone`: its curve between the vertices' feet, run the way
    /// `same` says (forward round a period).
    fn short(
        &mut self,
        edge: u64,
        ends: [Point3; 2],
        same: bool,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<bool> {
        let p = self.ex.get(edge)?.record("EDGE_CURVE")?;
        let g = p.get(3)?.as_ref_id()?;
        let read = self.reader.curve(g).ok()?;
        let curve = geom::curve(&read).ok()?;
        let [s, t] = if same { ends } else { [ends[1], ends[0]] };
        Assembler::length_at_most(&curve, [s, t], zone, g, budget, stop)
    }

    fn vertex(&mut self, id: u64) -> Result<Corner> {
        // A vertex made one with another ([`Reading::joins`]) is that one, under its key.
        let id = self.joins.find(id);
        if let Some(v) = self.asm.vertex_of(id) {
            return Ok(v);
        }
        let e = get(self.ex, id)?;
        let p = e
            .record("VERTEX_POINT")
            .ok_or_else(|| wrong(e, id, "VERTEX_POINT"))?;
        let at = reference(id, p, 1)?;
        let q = self.reader.point(at).map_err(|x| x.within(id))?;
        self.asm.add_vertex(id, Point3::new(q[0], q[1], q[2]))
    }

    /// The edge of an `EDGE_CURVE`, and whether it runs the entity's way.
    fn edge(&mut self, id: u64, rec: &mut geom::Recognize<'_>) -> Result<(EdgeId, Sense)> {
        if let Some(e) = self.asm.edge_of(id) {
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
        let (start, end) = (self.vertex(v1)?, self.vertex(v2)?);
        let read = self.reader.curve(g).map_err(|x| x.within(id))?;
        let curve = geom::curve(&read).map_err(|n| made(g, n))?;
        // A rational spline that is exactly a circle is that circle's arc (PF1123).
        let ends = [start.point(), end.point()];
        let closed = start.id() == end.id();
        let curve = geom::circle::circle_edge(&curve, ends, same, closed, rec.budget, rec.stop)
            .unwrap_or(curve);
        self.asm.add_edge(
            EdgeSpec {
                entity: id,
                curve_entity: g,
                curve,
                start,
                end,
                same_sense: same,
            },
            rec.budget,
            rec.stop,
        )
    }

    /// The part of the spindle torus `read` that a face bounded by `loops` and `points` is
    /// on: the first of its boundary's points (each edge's middle, then its ends) that tells
    /// the parts apart; the last refusal (the surface's own, made alone) where none does.
    fn spindle(
        &self,
        read: &scx_p21::part42::geom::Surface,
        loops: &[BoundSpec],
        points: &[VertexId],
        mut refused: NotMade,
    ) -> core::result::Result<Surface, NotMade> {
        let sides = loops
            .iter()
            .flat_map(|l| l.uses.iter())
            .flat_map(|&(e, _)| self.asm.edge_points(e))
            .chain(points.iter().filter_map(|&v| self.asm.vertex_point(v)));
        for side in sides {
            match geom::spindle_at(read, side) {
                Some(Ok(s)) => return Ok(s),
                Some(Err(n)) => refused = n,
                None => break,
            }
        }
        Err(refused)
    }

    /// A face's surface and bounds, in the file's senses about the face's normal (turned
    /// where an `ORIENTED_FACE` reverses it).
    fn face(
        &mut self,
        plan: &FacePlan,
        shell: usize,
        rec: &mut geom::Recognize<'_>,
    ) -> Result<FaceSpec> {
        let (id, surface) = (plan.entity, plan.surface);
        let e = get(self.ex, id)?;
        let p = e
            .record("ADVANCED_FACE")
            .or_else(|| e.record("FACE_SURFACE"))
            .ok_or_else(|| wrong(e, id, "a face with a surface"))?;
        let bounds = refs(id, p, 1)?;
        let trimmed = self.reader.surface(surface).map_err(|x| x.within(id))?;
        // A face on a trimmed surface is on its basis, its normal turned by the senses.
        let (read, turned) = geom::untrimmed(&trimmed);
        let mut loops = Vec::with_capacity(bounds.len());
        let mut points = Vec::new();
        for bid in bounds {
            let be = get(self.ex, bid)?;
            let (bp, outer) = if let Some(bp) = be.record("FACE_OUTER_BOUND") {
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
                let v = self.vertex(reference(lid, vp, 1)?)?;
                points.push(v.id());
                continue;
            }
            let lp = le
                .record("EDGE_LOOP")
                .ok_or_else(|| wrong(le, lid, "EDGE_LOOP"))?;
            let mut uses = Vec::new();
            let mut keys = Vec::new();
            let mut dropped = None;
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
                // A sliver's edge made one with its pair's other ([`Reading::slivers`]).
                let (ec, against) = self.joins.merged.get(&ec).copied().unwrap_or((ec, false));
                if self.joins.collapsed.contains(&ec) {
                    // No edge at the document's resolution ([`Reading::joins`]).
                    dropped.get_or_insert(ec);
                    continue;
                }
                let forward = boolean(oid, op, 4)? != against;
                // The edge runs from the `EDGE_CURVE`'s second vertex to its first when it
                // runs against the entity.
                let (edge, way) = self.edge(ec, rec)?;
                uses.push((edge, along(forward == (way == Sense::Forward))));
                keys.push(ec);
            }
            if let (true, Some(edge)) = (uses.is_empty(), dropped) {
                // A loop of nothing but edges shorter than the allowance bounds no face.
                return Err(BuildError::Degenerate { edge });
            }
            if orientation == plan.reversed {
                // `FACE_BOUND.orientation`, turned again by an `ORIENTED_FACE` that
                // reverses the face (its bounds are `conditional_reverse`d).
                uses = reversed(&uses);
                keys.reverse();
            }
            for (&key, &(_, sense)) in keys.iter().zip(&uses) {
                self.asm.copy_use(key, sense);
            }
            loops.push(BoundSpec {
                uses,
                outer,
                pcurves: Vec::new(),
            });
        }
        // The face's vertices, where a spline side close to one is made a pole at it.
        let corners: Vec<Point3> = loops
            .iter()
            .flat_map(|l| &l.uses)
            .flat_map(|&(e, _)| self.asm.edge_points(e).into_iter().skip(1))
            .chain(points.iter().filter_map(|&v| self.asm.vertex_point(v)))
            .collect();
        // A swept surface unbounded along a direction is made over the piece its face needs:
        // the box of the face's edges' enclosures and its point bounds.
        let reach = if geom::reaches(read) {
            // Every edge enclosed, or no box: a box missing one edge holds no face.
            let boxes: Option<Vec<Extent3d>> = loops
                .iter()
                .flat_map(|l| &l.uses)
                .map(|&(e, _)| self.asm.edge_box(e))
                .collect();
            boxes.and_then(|boxes| {
                let mut hull = Hull3d::EMPTY;
                for bx in boxes {
                    hull.add_extent(bx);
                }
                for p in points.iter().filter_map(|&v| self.asm.vertex_point(v)) {
                    hull.add(p);
                }
                hull.finish()
            })
        } else {
            None
        };
        // A spindle torus is the part its face is on: made once the face's edges are read.
        let alone = match geom::cornered(read, rec, &corners, reach.as_ref()) {
            Err(n) if geom::sided(read) => Err(n),
            m => Ok(m.map_err(|n| made(surface, n))?),
        };
        if let Ok((surf, Some(deviation))) = &alone {
            self.asm.note(Note::Recognized {
                face: id,
                deviation: deviation.mm(),
            });
            self.asm.recognized(Recognition {
                face: id,
                surface,
                built_on: surf.clone(),
                deviation: *deviation,
            });
        }
        let surf = match alone {
            Ok((surf, _)) => surf,
            Err(refused) => self
                .spindle(read, &loops, &points, refused)
                .map_err(|n| made(surface, n))?,
        };
        Ok(FaceSpec {
            entity: id,
            shell,
            surface: surf,
            natural: (plan.same_sense != plan.reversed) != turned,
            bounds: loops,
            points,
        })
    }
}
