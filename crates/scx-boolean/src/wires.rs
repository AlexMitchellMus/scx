// Written for solidcorex. Apache-2.0.
//! Wire edges and isolated vertices of the operands of a Boolean or a merge (PT60; the pin's
//! `merge/p5.rs` `collect_wires_and_shell_vertices`, `intersect_wire_lamina_edges` and
//! `intersect_shell_vertices` of `topology_intersector/p1.rs`).
//!
//! An edge no face uses (a *wire*) and a vertex no edge uses are not boundary of any region,
//! so the six stages that build a solid never meet them. They are kept or dropped by where
//! they lie against the other operands, after the stages have run on the operands without them:
//!
//! 1. The wires and lone vertices of an operand are taken out of a copy of it
//!    ([`Wires::of`]): a shell that holds nothing else goes with them, a shell that also
//!    holds faces stays with its faces (PF1294; the pin's `intersect_topology` meets wire
//!    edges in any shell). A wire's end at a vertex a face's edge also uses stays in the
//!    copy: the wire is *attached* there. The stages run on the copies.
//! 2. Each wire edge is cut where it meets each other operand
//!    ([`wire_cuts`](crate::contact): the stage 2 tests of an edge against the other's faces,
//!    edges and vertices), and the stretches between the cuts are each placed by the class of
//!    the point in the middle of the stretch: no stretch crosses a face, so one point places it.
//! 3. The selection decides which stay, by one rule for every operation: a stretch of operand
//!    `i` lying where the other operands make the cell `m` stays when adding `i` to `m` changes
//!    whether the cell is solid in the result (`rule.solid(m + i) != rule.solid(m)`), so the
//!    stretch lies on the boundary between solid and void that `i` would make. For two operands
//!    this is the pin's rule: `a`'s wires are removed by a union or a subtraction where they lie
//!    in `b`'s material and by an intersection where they lie in `b`'s void; `b`'s are kept by a
//!    union in `a`'s void and by a subtraction or an intersection in `a`'s material (the pin
//!    keeps a tool's wires inside the target).
//!    - On a face of another operand: operand 0's take the region in front of that face; the
//!      others' are dropped.
//!    - On an edge or vertex of another operand: operand 0's stay; another's stay where the
//!      selection keeps that operand's material alone or in common with operand 0 (a union or
//!      an intersection, not a subtraction), unless the result already has the edge there: a `b`
//!      wire along an `a` edge that the operation removes is kept as a wire, as the pin keeps
//!      its mate.
//!    - Lone vertices follow the same rule; on the boundary they are operand 0's kept and the
//!      others' dropped.
//! 4. Each kept stretch is written into the result in the region it lies in (the class of its
//!    middle against the result), the stretches that touch in one region joined into one shell.
//!    Neighbouring stretches kept in one region are one edge. A stretch ending at an attached
//!    end whose vertex the result kept (the result's vertex within coincidence of it) ends at
//!    that vertex, and the stretches joined to it go into the result's shell in their region
//!    that holds a face at the vertex. Stretches that would join two such shells are
//!    [`BooleanUnsupported::WireInFaceShell`]: the two shells would become one, which
//!    the result's shells do not record.
//!
//! The selection is the rule of [`merge`](crate::merge())'s `select`, `combine`, `boolean` and
//! `boolean_all`, which fold through `boolean`. No sample places a stretch.

use std::collections::BTreeMap;

use scx_bodyq::{BodyqError, PointClass, classify_point};
use scx_brep::op::{Done, Report};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, Entity, FaceSide, Operand, Origin, Region,
    RegionId, ShellId, ShellRecord, VertexId, VertexRecord,
};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::units::{Accuracy, coincident};
use scx_num::vector3d::Point3;

use crate::boolean::NoItems;
use crate::cells::{Membership, Rule};
use crate::contact::wire_cuts;
use crate::error::{BooleanDefect, BooleanError, BooleanUnsupported};
use crate::geom::{Operands, Side};

/// Whether `body` has a shell of wires or lone vertices.
pub(crate) fn has_wires(body: &Brep) -> bool {
    body.shells()
        .any(|s| !s.record().wires.is_empty() || !s.record().lone_vertices.is_empty())
}

/// What a wire edge of an operand is.
#[derive(Debug)]
struct Wire {
    edge: EdgeId,
    curve: Curve,
    interval: Extent1d,
    end_recs: [VertexRecord; 2],
    /// Whether each end's vertex is also on an edge a face uses (PF1294).
    attached: [bool; 2],
    geom: EdgeGeom,
}

/// The wires and lone vertices of one operand.
#[derive(Debug, Default)]
struct Parts {
    wires: Vec<Wire>,
    lone: Vec<(VertexId, VertexRecord)>,
}

/// The operands of a Boolean or a merge that have wires or lone vertices: each operand as
/// given, without them, and what they held.
#[derive(Debug)]
pub(crate) struct Wires {
    originals: Vec<Brep>,
    stripped: Vec<Brep>,
    parts: Vec<Parts>,
}

fn number(i: usize) -> Operand {
    Operand::from_raw(u32::try_from(i).unwrap_or(u32::MAX))
}

impl Wires {
    /// The wires of `operands`: `None` when none has a wire or a lone vertex.
    ///
    /// # Errors
    ///
    /// A draft failure is [`BooleanError::Defect`].
    pub(crate) fn of(operands: &[&Brep], doc: Document) -> Result<Option<Self>, BooleanError> {
        if !operands.iter().any(|b| has_wires(b)) {
            return Ok(None);
        }
        let mut w = Self {
            originals: Vec::new(),
            stripped: Vec::new(),
            parts: Vec::new(),
        };
        for &body in operands {
            let (s, p) = strip(body, doc)?;
            w.originals.push(body.clone());
            w.stripped.push(s);
            w.parts.push(p);
        }
        Ok(Some(w))
    }

    /// The operands without their wires.
    pub(crate) fn stripped(&self) -> impl Iterator<Item = &Brep> {
        self.stripped.iter()
    }

    /// `done`, the selection `rule` over the stripped operands, with the wires the rule keeps
    /// written into it.
    ///
    /// # Errors
    ///
    /// [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`]; a draft or query failure is
    /// [`BooleanError::Defect`].
    pub(crate) fn apply(
        &self,
        rule: &Rule<'_>,
        done: Done<NoItems>,
        cx: &mut scx_brep::op::Cx<'_>,
    ) -> Result<Done<NoItems>, BooleanError> {
        let mut budget = cx.budget();
        let mut kept: Vec<Kept<'_>> = Vec::new();
        let mut lone: Vec<(usize, VertexId, VertexRecord, RegionId)> = Vec::new();
        for (i, parts) in self.parts.iter().enumerate() {
            let own = Membership::of(i).unwrap_or(Membership::NONE);
            let Some(orig) = self.originals.get(i) else {
                continue;
            };
            for w in &parts.wires {
                let reach = Operands { a: orig, b: orig }.coincidence(None, None);
                let mut ts: Vec<f64> = Vec::new();
                for (j, other) in self.stripped.iter().enumerate() {
                    if j != i {
                        let ops = Operands { a: orig, b: other };
                        ts.extend(wire_cuts(ops, Side::A, w.edge, &mut budget, cx.stop)?);
                    }
                }
                ts.sort_by(f64::total_cmp);
                ts.dedup();
                let ts = breaks(w, ts, reach);
                let mut run: Option<Kept<'_>> = None;
                for (&t0, &t1) in ts.iter().zip(ts.iter().skip(1)) {
                    let mid = w.curve.point(0.5 * (t0 + t1));
                    let keep = self.keeps(rule, i, own, mid, &mut budget, cx.stop)?;
                    let region = if keep {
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
                                operand: number(i),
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
                if self.keeps(rule, i, own, rec.point, &mut budget, cx.stop)?
                    && let Some(r) = result_region(&done.body, rec.point, &mut budget, cx.stop)?
                {
                    lone.push((i, *v, rec.clone(), r));
                }
            }
        }
        if kept.is_empty() && lone.is_empty() {
            return Ok(done);
        }
        write(&kept, lone, done, budget.used(), cx)
    }

    /// Whether the selection keeps what operand `i` holds at `p`: where the other operands
    /// make the cell `m`, adding `i` to `m` changes whether the cell is solid.
    fn keeps(
        &self,
        rule: &Rule<'_>,
        i: usize,
        own: Membership,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, BooleanError> {
        let mut m = Membership::NONE;
        let mut on_edge = false;
        for (j, other) in self.stripped.iter().enumerate() {
            if j == i {
                continue;
            }
            let bit = Membership::of(j).unwrap_or(Membership::NONE);
            match lies(other, p, budget, stop)? {
                Lies::Material => m = m.union(bit),
                Lies::Void => {}
                Lies::OnFace { front_solid } => {
                    if i != 0 {
                        return Ok(false);
                    }
                    if front_solid {
                        m = m.union(bit);
                    }
                }
                Lies::OnEdge => on_edge = true,
            }
        }
        if on_edge {
            // On an edge or vertex of another operand: operand 0's stay; another's stay where
            // the selection keeps its material alone or in common with operand 0.
            return Ok(i == 0 || {
                let a = Membership::of(0).unwrap_or(Membership::NONE);
                (rule.solid)(own) || (rule.solid)(own.union(a))
            });
        }
        Ok((rule.solid)(m.union(own)) != (rule.solid)(m))
    }
}

/// Whether a face uses an edge at `v`: the vertex stays with the faces when its wires go.
fn on_a_face(body: &Brep, v: VertexId) -> bool {
    body.vertex(v)
        .is_some_and(|x| x.edges().any(|e| !e.is_wire()))
}

/// `body` without its wires and lone vertices, and what they held: a shell of nothing else
/// goes with them, a shell with faces stays.
fn strip(body: &Brep, doc: Document) -> Result<(Brep, Parts), BooleanError> {
    let mut parts = Parts::default();
    let mut gone: Vec<ShellId> = Vec::new();
    let mut emptied: Vec<ShellId> = Vec::new();
    let mut ends: Vec<VertexId> = Vec::new();
    for s in body.shells() {
        let rec = s.record();
        if rec.wires.is_empty() && rec.lone_vertices.is_empty() {
            continue;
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
                let attached = g.ends.map(|v| on_a_face(body, v));
                parts.wires.push(Wire {
                    end_recs: [rec(g.ends[0])?, rec(g.ends[1])?],
                    attached,
                    edge: e,
                    curve: curve.clone(),
                    interval: *interval,
                    geom: g.clone(),
                });
                ends.extend(
                    g.ends
                        .into_iter()
                        .zip(attached)
                        .filter(|&(_, a)| !a)
                        .map(|(v, _)| v),
                );
            }
        }
        for &v in &rec.lone_vertices {
            if let Some(vx) = body.vertex(v) {
                parts.lone.push((v, vx.record().clone()));
            }
        }
        if s.faces().next().is_some() {
            emptied.push(s.id());
        } else {
            gone.push(s.id());
        }
    }
    let mut draft = body.edit();
    for s in emptied {
        let sh = draft
            .shell_mut(s)
            .ok_or(BooleanError::Defect(BooleanDefect::Draft))?;
        sh.wires.clear();
        sh.lone_vertices.clear();
    }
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
    for v in ends {
        draft.remove_vertex(v);
    }
    let (stripped, _) = draft
        .finish(&doc)
        .map_err(|_| BooleanError::Defect(BooleanDefect::Build))?;
    Ok((stripped, parts))
}

/// Where a stretch of a wire, or a lone vertex, lies against another operand.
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

/// One stretch of a wire kept in the result.
struct Kept<'p> {
    operand: Operand,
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
    lone: Vec<(usize, VertexId, VertexRecord, RegionId)>,
    done: Done<NoItems>,
    used: u64,
    cx: &scx_brep::op::Cx<'_>,
) -> Result<Done<NoItems>, BooleanError> {
    let mut draft: Draft = done.body.edit();
    // A vertex per (side, wire, parameter, region): a stretch's end shared with the next in
    // its region is one vertex.
    let mut vertices: BTreeMap<(u32, u32, u64, RegionId), VertexId> = BTreeMap::new();
    let mut shells: BTreeMap<(RegionId, usize), ShellRecord> = BTreeMap::new();
    // Union-find over the kept stretches, by the first stretch that reached a vertex.
    let mut parent: BTreeMap<usize, usize> = BTreeMap::new();
    let mut owner: BTreeMap<VertexId, usize> = BTreeMap::new();
    let mut written: Vec<(usize, RegionId, EdgeId)> = Vec::new();
    // The result's face shell each stretch attached at a kept vertex joins (PF1294).
    let mut joins: Vec<(usize, ShellId)> = Vec::new();
    for (i, k) in kept.iter().enumerate() {
        let mut made: Vec<VertexId> = Vec::with_capacity(2);
        let [r0, r1] = &k.wire.end_recs;
        for t in k.at {
            let key = (k.operand.raw(), k.wire.edge.raw(), t.to_bits(), k.region);
            let end = if t == k.wire.interval.min() {
                Some((0, r0))
            } else if t == k.wire.interval.max() {
                Some((1, r1))
            } else {
                None
            };
            let at_face = end
                .filter(|&(j, _)| k.wire.attached.get(j) == Some(&true))
                .and_then(|(_, rec)| kept_vertex(&done.body, rec));
            let v = if let Some(v) = at_face {
                let shell = face_shell(&done.body, v, k.region)
                    .ok_or(BooleanError::Defect(BooleanDefect::Build))?;
                joins.push((i, shell));
                v
            } else if let Some(&v) = vertices.get(&key) {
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
                    .derive(v, Origin::Operand(k.operand, Entity::Edge(k.wire.edge)))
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
            .derive(id, Origin::Operand(k.operand, Entity::Edge(k.wire.edge)))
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
    // Each group of stretches joined at a kept vertex goes into that vertex's face shell.
    let mut into: BTreeMap<usize, ShellId> = BTreeMap::new();
    for (i, shell) in joins {
        let root = find(&mut parent, i);
        match into.get(&root) {
            Some(&s) if s != shell => {
                return Err(BooleanError::Unsupported(
                    BooleanUnsupported::WireInFaceShell {
                        operand: kept.get(i).map_or_else(|| number(0), |k| k.operand),
                        shell,
                    },
                ));
            }
            _ => {
                into.insert(root, shell);
            }
        }
    }
    for (i, region, edge) in written {
        let root = find(&mut parent, i);
        if let Some(&s) = into.get(&root) {
            draft
                .shell_mut(s)
                .ok_or(BooleanError::Defect(BooleanDefect::Draft))?
                .wires
                .push(edge);
            continue;
        }
        shells
            .entry((region, root))
            .or_insert_with(|| ShellRecord::new(region))
            .wires
            .push(edge);
    }
    for (n, (i, v, rec, region)) in lone.into_iter().enumerate() {
        let id = draft.add_vertex(rec).map_err(draft_defect)?;
        draft
            .derive(id, Origin::Operand(number(i), Entity::Vertex(v)))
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

/// The result's vertex standing for an attached wire end `rec`: the nearest vertex on an
/// edge a face uses within the coincidence of the two; `None` where the result dropped it.
fn kept_vertex(body: &Brep, rec: &VertexRecord) -> Option<VertexId> {
    let res = body.resolution();
    let acc = |r: Option<&scx_num::cert::Recorded>| r.map_or(Accuracy::ZERO, |r| r.acc);
    let own = acc(rec.accuracy.as_deref());
    body.vertices()
        .filter(|v| v.edges().any(|e| !e.is_wire()))
        .filter_map(|v| {
            let d = v.point().distance(rec.point);
            let c = coincident(res, own, acc(v.accuracy())).mm();
            (d <= c).then_some((d, v.id()))
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .map(|(_, v)| v)
}

/// The shell of `body` in `region` that holds a face at vertex `v`.
pub(crate) fn face_shell(body: &Brep, v: VertexId, region: RegionId) -> Option<ShellId> {
    let vx = body.vertex(v)?;
    vx.edges().flat_map(scx_brep::Edge::fins).find_map(|fin| {
        let f = body.face(fin.face)?;
        [FaceSide::Front, FaceSide::Back]
            .into_iter()
            .map(|side| f.shell(side))
            .find(|s| s.record().region == region)
            .map(scx_brep::Shell::id)
    })
}

fn draft_defect<E>(_: E) -> BooleanError {
    BooleanError::Defect(BooleanDefect::Draft)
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
