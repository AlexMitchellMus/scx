// Written for solidcorex. Apache-2.0.
//! [`boolean_all`]: one Boolean over many operands, as a balanced fold in operand order, with
//! box-disjoint tools composed into one cut (BO28).

use std::collections::BTreeMap;

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, Changes, Draft, EdgeId, Fin, Operand, RegionId, ShellId, VertexId};
use scx_num::extent3d::Extent3d;

use crate::boolean::{BooleanOp, NoItems, boolean};
use crate::error::{BooleanError, BooleanRefusal};

/// A body of the fold: an operand as given, or an intermediate made on the way.
enum Held<'a> {
    Operand(&'a Brep),
    Made(Brep),
}

impl Held<'_> {
    fn body(&self) -> &Brep {
        match self {
            Held::Operand(b) => b,
            Held::Made(b) => b,
        }
    }
}

/// What one fold made: the body, the last step's changes (none for a lone operand) and the
/// work of every step so far.
struct Folded<'a> {
    body: Held<'a>,
    changes: Option<Changes>,
    work: u64,
}

/// The Boolean `op` over `first` and `rest`, in the order given.
///
/// - [`Union`](BooleanOp::Union) and [`Intersect`](BooleanOp::Intersect) fold all the
///   operands as a balanced tree: the operands split in halves (the left half the larger
///   when odd), each half folded, left then right, and the two results combined by
///   [`boolean`].
/// - [`Subtract`](BooleanOp::Subtract) is `first` less everything in `rest`: `rest` is
///   unioned as a balanced tree, then subtracted from `first` in one step.
/// - No `rest` makes no Boolean: the body is `first` unchanged, with no changes and no work.
///
/// Every step runs in a fixed order (left half, right half, then their combination), so the
/// same operands give the same body and the same work. The budget is the whole fold's: each
/// step is given what the earlier steps left, and the report's work is their sum. The body is
/// built in `first.edit()` when `rest` is empty and otherwise in the final step's left
/// operand.
///
/// **Changes** describe the final step only, against the body of its left operand (the fold
/// of the leading operands); the lineage of the earlier steps is not composed. For lineage
/// over every operand, select from a [`merge`](crate::merge()) of them: its changes are
/// against `first`, the others named as operands `1..`, at 1.4 to 2.3 times the work
/// on the cases measured (75 §13.64).
///
/// # Errors
///
/// - [`BooleanRefusal::OtherDocument`] for an operand finished under another resolution than
///   `cx.doc`'s, named by its place in the call (`first` is operand 0, `rest[i]` operand
///   `i + 1`), before any step runs.
/// - Any error of [`boolean`] for a step. Such an error names the step's own operands, which
///   past the first level are intermediate bodies; [`BooleanError::Exhausted`] carries the
///   whole fold's limit.
pub fn boolean_all(
    first: &Brep,
    rest: &[&Brep],
    op: BooleanOp,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, BooleanError> {
    let res = cx.doc.resolution();
    for (i, body) in core::iter::once(first)
        .chain(rest.iter().copied())
        .enumerate()
    {
        if body.resolution() != res {
            return Err(BooleanError::Refused(BooleanRefusal::OtherDocument {
                operand: Operand::from_raw(u32::try_from(i).unwrap_or(u32::MAX)),
            }));
        }
    }
    let limit = cx.settings.budget;
    let wired = core::iter::once(first)
        .chain(rest.iter().copied())
        .any(crate::wires::has_wires);
    if !wired
        && matches!(op, BooleanOp::Subtract | BooleanOp::Union)
        && rest.len() >= 2
        && let Some(split) = Split::of(rest)
    {
        return composed(first, &split, op, limit, cx);
    }
    folded(first, rest, op, limit, cx)
}

/// The balanced fold of `first` and `rest` (BO11): `rest` unioned then subtracted for a
/// subtraction, every operand folded otherwise.
pub(crate) fn folded(
    first: &Brep,
    rest: &[&Brep],
    op: BooleanOp,
    limit: u64,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, BooleanError> {
    let folded = if op == BooleanOp::Subtract && !rest.is_empty() {
        let tools = fold(rest, BooleanOp::Union, limit, cx)?;
        join(&fold(&[first], op, limit, cx)?, &tools, op, limit, cx)?
    } else {
        let all: Vec<&Brep> = core::iter::once(first)
            .chain(rest.iter().copied())
            .collect();
        fold(&all, op, limit, cx)?
    };
    let Folded {
        body,
        changes,
        work,
    } = folded;
    let (body, changes) = match (body, changes) {
        (Held::Made(b), Some(c)) => (b, c),
        (held, _) => held
            .body()
            .edit()
            .finish(cx.doc)
            .map_err(|_| build_defect())?,
    };
    Ok(Done::new(body, changes, Report::empty(work)))
}

const fn build_defect() -> BooleanError {
    BooleanError::Defect(crate::error::BooleanDefect::Build)
}

/// The tools split by their boxes: those meeting no other tool's box, and the rest.
pub(crate) struct Split<'a> {
    /// The tools whose box meets no other's, in the order of their boxes ([`corner`]).
    pub(crate) apart: Vec<&'a Brep>,
    /// The others: those with no box first, then in the same order.
    pub(crate) overlapping: Vec<&'a Brep>,
}

/// A total order of boxes: the low corner, then the high, each by `total_cmp`. Two boxes
/// that do not meet differ in their low corners (a shared corner is a shared point).
fn corner(a: &Extent3d, b: &Extent3d) -> core::cmp::Ordering {
    let key = |e: &Extent3d| {
        [
            e.min().x,
            e.min().y,
            e.min().z,
            e.max().x,
            e.max().y,
            e.max().z,
        ]
    };
    let (ka, kb) = (key(a), key(b));
    ka.iter()
        .zip(&kb)
        .map(|(p, q)| p.total_cmp(q))
        .find(|o| o.is_ne())
        .unwrap_or(core::cmp::Ordering::Equal)
}

impl<'a> Split<'a> {
    /// `tools` split by their boxes, or `None` when no tool's box is apart from every
    /// other's. A tool with no box (empty, or reaching infinity) counts as overlapping.
    ///
    /// The boxes are swept along `x` in the order of their low `x`: each box is tested
    /// against the later boxes whose low `x` is within its own `x` span, so the tests are
    /// the pairs overlapping in `x`, after an `n log n` sort.
    pub(crate) fn of(tools: &[&'a Brep]) -> Option<Self> {
        let mut boxed: Vec<(Extent3d, &'a Brep)> = Vec::with_capacity(tools.len());
        let mut overlapping: Vec<(Option<Extent3d>, &'a Brep)> = Vec::new();
        for &t in tools {
            match t.bounding_box() {
                Some(b) => boxed.push((b, t)),
                None => overlapping.push((None, t)),
            }
        }
        boxed.sort_by(|(a, _), (b, _)| corner(a, b));
        let mut meets = vec![!overlapping.is_empty(); boxed.len()];
        for i in 0..boxed.len() {
            let Some(&(bi, _)) = boxed.get(i) else { break };
            for j in (i + 1)..boxed.len() {
                let Some(&(bj, _)) = boxed.get(j) else { break };
                if bj.min().x > bi.max().x {
                    break;
                }
                if !bi.are_disjoint(&bj, 0.0) {
                    for k in [i, j] {
                        if let Some(m) = meets.get_mut(k) {
                            *m = true;
                        }
                    }
                }
            }
        }
        let mut apart = Vec::new();
        for (&(b, t), &m) in boxed.iter().zip(&meets) {
            if m {
                overlapping.push((Some(b), t));
            } else {
                apart.push(t);
            }
        }
        if apart.is_empty() {
            return None;
        }
        // Boxless tools first, then by box: a fixed order whatever the call's.
        overlapping.sort_by(|(a, _), (b, _)| match (a, b) {
            (Some(a), Some(b)) => corner(a, b),
            (a, b) => a.is_some().cmp(&b.is_some()),
        });
        Some(Self {
            apart,
            overlapping: overlapping.into_iter().map(|(_, t)| t).collect(),
        })
    }
}

/// `first` op the tools of `split`: the overlapping tools unioned by the fold, composed
/// with the tools apart into one body, and that body taken from or added to `first` in one
/// step.
fn composed(
    first: &Brep,
    split: &Split<'_>,
    op: BooleanOp,
    limit: u64,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, BooleanError> {
    let mut work = 0;
    let union = match split.overlapping.as_slice() {
        [] => None,
        [one, more @ ..] => {
            let done = folded(one, more, BooleanOp::Union, limit, cx)?;
            work = done.report.work;
            Some(done.body)
        }
    };
    let mut parts = split.apart.clone();
    if let Some(u) = &union {
        parts.push(u);
    }
    // One unit per face copied into the composed body.
    let copied: u64 = parts
        .iter()
        .skip(1)
        .map(|p| u64::try_from(p.faces().len()).unwrap_or(u64::MAX))
        .sum();
    work = work.saturating_add(copied);
    if work > limit {
        return Err(BooleanError::Exhausted { limit });
    }
    let tools = compose(&parts, cx)?;
    let settings = cx.settings.with_budget(limit.saturating_sub(work));
    let done = {
        let mut step = Cx::new(cx.doc, &settings, cx.scratch, cx.stop, cx.trace);
        boolean(first, &tools, op, &mut step)
    };
    let done = done.map_err(|e| match e {
        BooleanError::Exhausted { .. } => BooleanError::Exhausted { limit },
        other => other,
    })?;
    let work = work.saturating_add(done.report.work);
    Ok(Done::new(done.body, done.changes, Report::empty(work)))
}

/// The bodies of `parts` as one body, with no Boolean: `parts[0]`'s edit, and every region
/// but the outside, shell, vertex, edge and face of each later part copied in, in id order,
/// with its records and its edges' radial orders. The parts' boxes must not meet (the
/// caller's [`Split`]), so no part's faces touch another's and none lies in another's
/// cavity: a nested part's box lies in the other's.
fn compose(parts: &[&Brep], cx: &Cx<'_>) -> Result<Brep, BooleanError> {
    let Some((&base, more)) = parts.split_first() else {
        return Err(build_defect());
    };
    let mut draft = base.edit();
    for &part in more {
        cx.stop.check()?;
        append(&mut draft, part)?;
    }
    let (body, _) = draft.finish(cx.doc).map_err(|_| build_defect())?;
    Ok(body)
}

/// Copies every entity of `part` into `draft`, the outside region onto the draft's.
fn append(draft: &mut Draft, part: &Brep) -> Result<(), BooleanError> {
    let full = |_| build_defect();
    let mut regions: BTreeMap<RegionId, RegionId> = BTreeMap::new();
    for r in part.regions() {
        let id = if r.is_outside() {
            RegionId::OUTSIDE
        } else {
            draft.add_region(r.is_solid()).map_err(full)?
        };
        regions.insert(r.id(), id);
    }
    let mut vertices: BTreeMap<VertexId, VertexId> = BTreeMap::new();
    for v in part.vertices() {
        vertices.insert(v.id(), draft.add_vertex(v.record().clone()).map_err(full)?);
    }
    let vertex = |v: VertexId| vertices.get(&v).copied().ok_or_else(build_defect);
    let mut edges: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
    for e in part.edges() {
        let mut geom = e.geometry().clone();
        geom.ends = [vertex(geom.ends[0])?, vertex(geom.ends[1])?];
        edges.insert(e.id(), draft.add_edge(geom).map_err(full)?);
    }
    let edge = |e: EdgeId| edges.get(&e).copied().ok_or_else(build_defect);
    let mut shells: BTreeMap<ShellId, ShellId> = BTreeMap::new();
    for s in part.shells() {
        let mut rec = s.record().clone();
        rec.region = regions.get(&rec.region).copied().ok_or_else(build_defect)?;
        for w in &mut rec.wires {
            *w = edge(*w)?;
        }
        for v in &mut rec.lone_vertices {
            *v = vertex(*v)?;
        }
        shells.insert(s.id(), draft.add_shell(rec).map_err(full)?);
    }
    let shell = |s: ShellId| shells.get(&s).copied().ok_or_else(build_defect);
    let mut faces = BTreeMap::new();
    for f in part.faces() {
        let mut rec = f.record().clone();
        rec.sides = [shell(rec.sides[0])?, shell(rec.sides[1])?];
        for u in rec.loops.iter_mut().flat_map(|l| &mut l.uses) {
            u.edge = edge(u.edge)?;
        }
        faces.insert(f.id(), draft.add_face(rec).map_err(full)?);
    }
    // `add_face` appends fins loop by loop; the radial order is the part's.
    for e in part.edges() {
        let fins = e
            .fins()
            .map(|fin| {
                faces
                    .get(&fin.face)
                    .map(|&face| Fin::new(face, fin.sense))
                    .ok_or_else(build_defect)
            })
            .collect::<Result<Vec<_>, _>>()?;
        let adj = draft
            .adjacency_mut(edge(e.id())?)
            .ok_or_else(build_defect)?;
        adj.fins = fins;
    }
    Ok(())
}

/// `operands` folded by `op` as a balanced tree.
fn fold<'a>(
    operands: &[&'a Brep],
    op: BooleanOp,
    limit: u64,
    cx: &mut Cx<'_>,
) -> Result<Folded<'a>, BooleanError> {
    if let [one] = operands {
        return Ok(Folded {
            body: Held::Operand(one),
            changes: None,
            work: 0,
        });
    }
    let (l, r) = operands.split_at(operands.len().div_ceil(2));
    let left = fold(l, op, limit, cx)?;
    let right = fold(r, op, limit, cx)?;
    join(&left, &right, op, limit, cx)
}

/// One step: `left` op `right`, given what the work so far leaves of the budget.
fn join<'a>(
    left: &Folded<'a>,
    right: &Folded<'a>,
    op: BooleanOp,
    limit: u64,
    cx: &mut Cx<'_>,
) -> Result<Folded<'a>, BooleanError> {
    let before = left.work.saturating_add(right.work);
    let settings = cx.settings.with_budget(limit.saturating_sub(before));
    let done = {
        let mut step = Cx::new(cx.doc, &settings, cx.scratch, cx.stop, cx.trace);
        boolean(left.body.body(), right.body.body(), op, &mut step)
    };
    let done = done.map_err(|e| match e {
        BooleanError::Exhausted { .. } => BooleanError::Exhausted { limit },
        other => other,
    })?;
    Ok(Folded {
        work: before.saturating_add(done.report.work),
        changes: Some(done.changes),
        body: Held::Made(done.body),
    })
}
