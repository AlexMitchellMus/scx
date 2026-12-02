// Written for solidcorex. Apache-2.0.
//! Wire edges and isolated vertices of a Boolean's operands (PT60; the pin's
//! `merge/p5.rs` `collect_wires_and_shell_vertices`, `intersect_wire_lamina_edges` and
//! `intersect_shell_vertices` of `topology_intersector/p1.rs`).
//!
//! An edge no face uses (a *wire*) and a vertex no edge uses are not boundary of any region,
//! so the six stages that build a solid never meet them. They are kept or dropped by where
//! they lie against the other operand, after the stages have run on the operands without them:
//!
//! 1. A shell of an operand that holds wires or lone vertices and no face is taken out of a
//!    copy of the operand. The stages run on the copies. A shell that holds both faces and
//!    wires is [`BooleanUnsupported::WireInFaceShell`].
//! 2. Each wire edge is cut where it meets the other operand ([`wire_cuts`](crate::contact):
//!    the stage 2 tests of an edge against the other's faces, edges and vertices), and the
//!    stretches between the cuts are each placed by the class of the point in the middle of
//!    the stretch: no stretch crosses a face, so one point places it.
//! 3. The pin's rule decides which stay. A wire of `a` is removed by a union or a
//!    subtraction where it lies in `b`'s material, and by an intersection where it lies in
//!    `b`'s void. A wire of `b` is kept by a union where it lies in `a`'s void, and by a
//!    subtraction or an intersection where it lies in `a`'s material (the pin keeps a tool's
//!    wires inside the target). A stretch on a face of the other operand takes the region
//!    in front of that face for `a`, and is dropped for `b`; one on an edge or vertex of the
//!    other stays for `a` and is dropped for `b`, where it only repeats that entity. Lone
//!    vertices follow the same rule; one on the other's boundary is `a`'s kept, `b`'s dropped.
//! 4. Each kept stretch is written into the result in the region it lies in (the class of its
//!    middle against the result), the stretches that touch in one region joined into one shell.
//!    Neighbouring stretches kept in one region are one edge.
//!
//! Deviations from the pin: nothing is marked; a wire is never merged with an operand edge it
//! lies along (the stretch is dropped for `b`), so a `b` wire along an `a` edge that the
//! operation removes is lost, where the pin keeps the edge as a wire. No sample places a stretch.

use std::collections::BTreeMap;

use scx_bodyq::{BodyqError, PointClass, classify_point};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, Entity, FaceSide, Origin, Region, RegionId,
    ShellId, ShellRecord, VertexId, VertexRecord,
};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Point3;

use crate::boolean::{BooleanOp, NoItems};
use crate::cells::Rule;
use crate::contact::wire_cuts;
use crate::error::{BooleanDefect, BooleanError, BooleanUnsupported};
use crate::geom::{Operands, Side};
use crate::witness::refute_empty;

/// Whether `body` has a shell of wires or lone vertices.
pub(crate) fn has_wires(body: &Brep) -> bool {
    body.shells()
        .any(|s| !s.record().wires.is_empty() || !s.record().lone_vertices.is_empty())
}

/// What a wire edge of an operand is.
struct Wire {
    edge: EdgeId,
    curve: Curve,
    interval: Extent1d,
    ends: [VertexId; 2],
    end_recs: [VertexRecord; 2],
    geom: EdgeGeom,
}

/// The wires and lone vertices of one operand.
#[derive(Default)]
struct Parts {
    wires: Vec<Wire>,
    lone: Vec<(VertexId, VertexRecord)>,
}

/// `body` without its wire-only shells, and what they held.
fn strip(body: &Brep, side: Side, doc: Document) -> Result<(Brep, Parts), BooleanError> {
    let mut parts = Parts::default();
    let mut gone: Vec<ShellId> = Vec::new();
    for s in body.shells() {
        let rec = s.record();
        if rec.wires.is_empty() && rec.lone_vertices.is_empty() {
            continue;
        }
        if s.faces().next().is_some() {
            return Err(BooleanError::Unsupported(
                BooleanUnsupported::WireInFaceShell {
                    operand: side.operand(),
                    shell: s.id(),
                },
            ));
        }
        for &e in &rec.wires {
            let Some(ed) = body.edge(e) else {
                return Err(BooleanError::Defect(BooleanDefect::Draft));
            };
            if let EdgeShape::Curve { curve, interval } = ed.shape() {
                let rec = |v: VertexId| {
                    body.vertex(v)
                        .map(|x| x.record().clone())
                        .ok_or(BooleanError::Defect(BooleanDefect::Draft))
                };
                let g = ed.geometry();
                parts.wires.push(Wire {
                    end_recs: [rec(g.ends[0])?, rec(g.ends[1])?],
                    edge: e,
                    curve: curve.clone(),
                    interval: *interval,
                    ends: ed.geometry().ends,
                    geom: ed.geometry().clone(),
                });
            }
        }
        for &v in &rec.lone_vertices {
            if let Some(vx) = body.vertex(v) {
                parts.lone.push((v, vx.record().clone()));
            }
        }
        gone.push(s.id());
    }
    let mut draft = body.edit();
    for w in &parts.wires {
        draft.remove_edge(w.edge);
    }
    for (v, _) in &parts.lone {
        draft.remove_vertex(*v);
    }
    for s in gone {
        draft.remove_shell(s);
    }
    // The vertices the wires ended at, left with no edge.
    for w in &parts.wires {
        for v in w.ends {
            draft.remove_vertex(v);
        }
    }
    let (stripped, _) = draft
        .finish(&doc)
        .map_err(|_| BooleanError::Defect(BooleanDefect::Build))?;
    Ok((stripped, parts))
}

/// Where a stretch of a wire, or a lone vertex, lies against the other operand.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Lies {
    /// In material.
    Material,
    /// In void.
    Void,
    /// On a face of the other, with its front in material or void.
    OnFace { front_solid: bool },
    /// On an edge or vertex of the other.
    OnEdge,
}

fn lies(other: &Brep, p: Point3, budget: &mut Budget, stop: &Stop) -> Result<Lies, BooleanError> {
    match classify_point(other, p, budget, stop) {
        Ok(PointClass::In(r)) => Ok(if other.region(r).is_some_and(Region::is_solid) {
            Lies::Material
        } else {
            Lies::Void
        }),
        Ok(PointClass::On(Entity::Face(f))) => Ok(Lies::OnFace {
            front_solid: other
                .face(f)
                .is_some_and(|fc| fc.shell(FaceSide::Front).region().is_solid()),
        }),
        Ok(_) => Ok(Lies::OnEdge),
        Err(BodyqError::Exhausted { limit }) => Err(BooleanError::Exhausted { limit }),
        Err(BodyqError::Cancelled) => Err(BooleanError::Cancelled),
        Err(e) => Err(BooleanError::Defect(BooleanDefect::Query(e))),
    }
}

/// Whether the pin keeps a thing of `side` that lies as `l`: `a`'s are removed where
/// `remove_in_region` says, `b`'s kept where `keep_other` says.
fn keeps(side: Side, op: BooleanOp, l: Lies) -> bool {
    let void = match l {
        Lies::Void => true,
        Lies::Material => false,
        Lies::OnFace { front_solid } => match side {
            Side::A => !front_solid,
            Side::B => return false,
        },
        Lies::OnEdge => return side == Side::A,
    };
    match side {
        Side::A => !match op {
            BooleanOp::Union | BooleanOp::Subtract => !void,
            BooleanOp::Intersect => void,
        },
        Side::B => match op {
            BooleanOp::Union => void,
            BooleanOp::Subtract | BooleanOp::Intersect => !void,
        },
    }
}

/// One stretch of a wire kept in the result.
struct Kept<'p> {
    side: Side,
    wire: &'p Wire,
    /// The parameters of its ends.
    at: [f64; 2],
    region: RegionId,
}

/// The parameters of `w`'s cuts that count: inside the interval and farther from each other
/// and from the ends than `reach`, by the curve's points.
fn breaks(w: &Wire, ts: Vec<f64>, reach: f64) -> Vec<f64> {
    let (lo, hi) = (w.interval.min(), w.interval.max());
    let mut out = vec![lo];
    for t in ts {
        let last = out.last().copied().unwrap_or(lo);
        if t > lo && t < hi && w.curve.point(t).distance(w.curve.point(last)) > reach {
            out.push(t);
        }
    }
    if let Some(last) = out.last().copied()
        && w.curve.point(hi).distance(w.curve.point(last)) <= reach
        && out.len() > 1
    {
        out.pop();
    }
    out.push(hi);
    out
}

/// [`boolean`](crate::boolean) of operands that have wires or lone vertices (PT60).
pub(crate) fn boolean(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, BooleanError> {
    for (side, body) in Side::BOTH.into_iter().zip([a, b]) {
        crate::boolean::same_document(body, side.operand(), cx)?;
    }
    let ((sa, pa), (sb, pb)) = (strip(a, Side::A, *cx.doc)?, strip(b, Side::B, *cx.doc)?);
    let done = crate::boolean::combine(&sa, &sb, &Rule::of(op), cx)?;
    let mut budget = cx.budget();
    if done.body.faces().next().is_none() {
        refute_empty(&sa, &sb, op, &mut budget, cx.stop)?;
    }
    let orig = Operands { a, b };
    let stripped = Operands { a: &sa, b: &sb };
    let mut kept: Vec<Kept<'_>> = Vec::new();
    let mut lone: Vec<(Side, VertexId, VertexRecord, RegionId)> = Vec::new();
    for (side, parts) in [(Side::A, &pa), (Side::B, &pb)] {
        let other = stripped.of(side.other());
        for w in &parts.wires {
            let reach = orig.coincidence(None, None);
            let ts = wire_cuts(orig, side, w.edge, &mut budget, cx.stop)?;
            let ts = breaks(w, ts, reach);
            let mut run: Option<Kept<'_>> = None;
            for (&t0, &t1) in ts.iter().zip(ts.iter().skip(1)) {
                let mid = w.curve.point(0.5 * (t0 + t1));
                let l = lies(other, mid, &mut budget, cx.stop)?;
                let region = if keeps(side, op, l) {
                    result_region(&done.body, mid, &mut budget, cx.stop)?
                } else {
                    None
                };
                match (region, run.as_mut()) {
                    (Some(r), Some(cur)) if cur.region == r => {
                        cur.at = [cur.at.first().copied().unwrap_or(t0), t1];
                    }
                    (Some(r), _) => {
                        kept.extend(run.take());
                        run = Some(Kept {
                            side,
                            wire: w,
                            at: [t0, t1],
                            region: r,
                        });
                    }
                    (None, _) => kept.extend(run.take()),
                }
            }
            kept.extend(run.take());
        }
        for (v, rec) in &parts.lone {
            let l = lies(other, rec.point, &mut budget, cx.stop)?;
            if keeps(side, op, l)
                && let Some(r) = result_region(&done.body, rec.point, &mut budget, cx.stop)?
            {
                lone.push((side, *v, rec.clone(), r));
            }
        }
    }
    if kept.is_empty() && lone.is_empty() {
        return Ok(Done::new(
            done.body,
            done.changes,
            Report::empty(done.report.work + budget.used()),
        ));
    }
    write(&kept, lone, done, budget.used(), cx)
}

/// The region of `body` a point of a kept stretch lies in; `None` where it lies on the
/// result's own boundary, which the result already has.
fn result_region(
    body: &Brep,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<RegionId>, BooleanError> {
    match classify_point(body, p, budget, stop) {
        Ok(PointClass::In(r)) => Ok(Some(r)),
        Ok(PointClass::On(Entity::Face(f))) => Ok(body
            .face(f)
            .map(|fc| fc.shell(FaceSide::Front).region().id())),
        Ok(_) => Ok(None),
        Err(BodyqError::Exhausted { limit }) => Err(BooleanError::Exhausted { limit }),
        Err(BodyqError::Cancelled) => Err(BooleanError::Cancelled),
        Err(e) => Err(BooleanError::Defect(BooleanDefect::Query(e))),
    }
}

/// Writes the kept stretches and lone vertices into the result.
fn write(
    kept: &[Kept<'_>],
    lone: Vec<(Side, VertexId, VertexRecord, RegionId)>,
    done: Done<NoItems>,
    used: u64,
    cx: &Cx<'_>,
) -> Result<Done<NoItems>, BooleanError> {
    let mut draft: Draft = done.body.edit();
    // A vertex per (side, wire, parameter, region): a stretch's end shared with the next in
    // its region is one vertex.
    let mut vertices: BTreeMap<(usize, u32, u64, RegionId), VertexId> = BTreeMap::new();
    let mut shells: BTreeMap<(RegionId, usize), ShellRecord> = BTreeMap::new();
    // Union-find over the kept stretches, by the first stretch that reached a vertex.
    let mut parent: BTreeMap<usize, usize> = BTreeMap::new();
    let mut owner: BTreeMap<VertexId, usize> = BTreeMap::new();
    let mut written: Vec<(usize, RegionId, EdgeId)> = Vec::new();
    for (i, k) in kept.iter().enumerate() {
        let mut made: Vec<VertexId> = Vec::with_capacity(2);
        let [r0, r1] = &k.wire.end_recs;
        for t in k.at {
            let key = (side_ix(k.side), k.wire.edge.raw(), t.to_bits(), k.region);
            let v = if let Some(&v) = vertices.get(&key) {
                v
            } else {
                let rec = if t == k.wire.interval.min() {
                    r0.clone()
                } else if t == k.wire.interval.max() {
                    r1.clone()
                } else {
                    VertexRecord::new(k.wire.curve.point(t))
                };
                let v = draft.add_vertex(rec).map_err(draft_defect)?;
                draft
                    .derive(
                        v,
                        Origin::Operand(k.side.operand(), Entity::Edge(k.wire.edge)),
                    )
                    .map_err(draft_defect)?;
                vertices.insert(key, v);
                v
            };
            made.push(v);
        }
        let [t0, t1] = k.at;
        let ends: [VertexId; 2] = match made[..] {
            [s, e] => [s, e],
            _ => return Err(BooleanError::Defect(BooleanDefect::Draft)),
        };
        let interval = Extent1d::new(t0, t1).ok_or(BooleanError::Defect(BooleanDefect::Draft))?;
        let mut geom = EdgeGeom::new(
            EdgeShape::Curve {
                curve: k.wire.curve.clone(),
                interval,
            },
            ends,
        );
        geom.accuracy.clone_from(&k.wire.geom.accuracy);
        let id = draft.add_edge(geom).map_err(draft_defect)?;
        draft
            .derive(
                id,
                Origin::Operand(k.side.operand(), Entity::Edge(k.wire.edge)),
            )
            .map_err(draft_defect)?;
        parent.insert(i, i);
        for v in ends {
            match owner.get(&v).copied() {
                Some(j) => {
                    let (ri, rj) = (find(&mut parent, i), find(&mut parent, j));
                    parent.insert(ri.max(rj), ri.min(rj));
                }
                None => {
                    owner.insert(v, i);
                }
            }
        }
        written.push((i, k.region, id));
    }
    for (i, region, edge) in written {
        let root = find(&mut parent, i);
        shells
            .entry((region, root))
            .or_insert_with(|| ShellRecord::new(region))
            .wires
            .push(edge);
    }
    for (n, (side, v, rec, region)) in lone.into_iter().enumerate() {
        let id = draft.add_vertex(rec).map_err(draft_defect)?;
        draft
            .derive(id, Origin::Operand(side.operand(), Entity::Vertex(v)))
            .map_err(draft_defect)?;
        let mut sh = ShellRecord::new(region);
        sh.lone_vertices.push(id);
        shells.insert((region, usize::MAX - n), sh);
    }
    for (_, sh) in shells {
        draft.add_shell(sh).map_err(draft_defect)?;
    }
    let (body, changes) = draft
        .finish(cx.doc)
        .map_err(|_| BooleanError::Defect(BooleanDefect::Build))?;
    let changes = done.changes.then(changes, &body, |o| o);
    Ok(Done::new(
        body,
        changes,
        Report::empty(done.report.work + used),
    ))
}

fn draft_defect<E>(_: E) -> BooleanError {
    BooleanError::Defect(BooleanDefect::Draft)
}

const fn side_ix(side: Side) -> usize {
    match side {
        Side::A => 0,
        Side::B => 1,
    }
}

fn find(parent: &mut BTreeMap<usize, usize>, mut i: usize) -> usize {
    while let Some(&p) = parent.get(&i) {
        if p == i {
            break;
        }
        i = p;
    }
    i
}
