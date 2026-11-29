// Written for solidcorex. Apache-2.0. Ported from solidcore at
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8, `mesh_reduce.rs` (task ME7, research 78 §3.6).
// Changes: the input is a `TriMesh`, so its topology checks are the constructor's; the cancel
// closure is a `Budget` and a `Stop`; the guards' predicates are exact (`orient3d`,
// `orient2d`), the box tree is `scx_algo::box_tree` refitted as faces change, and the
// incidence lists remove in constant time; the star of a vertex has no 128-face limit and
// is computed once per vertex taken from the queue; `propose`'s out-parameter and `star`'s
// mode flag went with the restructure; a degenerate face protects its corners rather than
// refusing the mesh; a deviation is reported on request (ruling J, Q11).
//! Mesh reduction by endpoint collapses ([`reduce`]).
//!
//! An interior vertex merges into a neighbour, and the triangles around it follow, while the
//! guards hold:
//!
//! - **Kept vertices.** Boundary edges, creases (faces turning by 30° or more, or by an angle
//!   the arithmetic cannot tell from that) and corner-normal seams keep both endpoints; so do
//!   the corners of a degenerate triangle. A kept vertex may receive a collapse, never make
//!   one.
//! - **Topology.** The two endpoints share exactly the two neighbours across their edge, so
//!   the result stays manifold.
//! - **Normals.** Each endpoint's corner normals point one way; the merged corners take the
//!   kept endpoint's.
//! - **Folds.** No changed triangle turns by about 18.2° or more (cosine 0.95).
//! - **Crossings.** No changed triangle meets any other anywhere but at their shared vertices
//!   and edge, decided exactly over the box tree; and a patch already crossing another is
//!   left alone, so no crossing is erased either.
//!
//! The collapses are taken cheapest first by Garland and Heckbert's area-weighted quadrics,
//! and the target is a lower limit: the result can keep more triangles when the guards stop
//! it. Every position of the result is one of the input's, in input order. The quadrics
//! order the work and bound nothing; a deviation is the distance proof's (`Report`).

mod guard;
mod protect;
mod quadric;

use core::cmp::Reverse;
use std::collections::BinaryHeap;

use scx_algo::box_tree::{BoxTree, Overlaps};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

use crate::distance::{Aim, Proof, mesh_hausdorff};
use crate::error::{Corner, MeshError, MeshRefusal};
use crate::mesh::{TriMesh, TriangleId, VertexId};

use guard::{Tri, conflicts};
use protect::{FaceNormal, protected, same_direction};
use quadric::Quadric;

/// The cosine of the largest turn a collapse may give a changed triangle: 0.95, about 18.2°.
/// A quality limit of the pin's, apart from the crease angle; the quadric ranks collapses
/// but does not measure turns.
const FOLD_COS: f64 = 0.95;

/// How far a cost's bits are shifted to give its queue band: the sign, the exponent and the
/// top two mantissa bits. Costs within a band are taken in arrival order, so flat regions,
/// all cost zero, do not grow one long fan in vertex order.
const BAND_SHIFT: u32 = 50;

/// Each triangle's three corner normals.
type CornerNormals = Vec<[Vec3; 3]>;

/// How far [`reduce`] goes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Target {
    /// Collapse while at least this many triangles would remain: a lower limit.
    Triangles(usize),
}

/// What [`reduce`] reports beside the mesh (R8).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum Report {
    /// Nothing: [`Reduced::deviation`] is `None`.
    #[default]
    Nothing,
    /// A certified upper bound on the Hausdorff distance, both ways, between the input and
    /// the result, by the branch and bound of [`mesh_hausdorff`], enclosed to `within`.
    Deviation {
        /// How far the bound may exceed the distance: positive.
        within: Length,
    },
}

/// What [`reduce`] made.
#[derive(Debug, Clone, PartialEq)]
pub struct Reduced {
    /// The reduced mesh: the input's positions that remain, in input order, and the
    /// remaining triangles, in input order.
    pub mesh: TriMesh,
    /// The corner normals of [`Reduced::mesh`]'s triangles, when normals were given.
    pub normals: Option<Vec<[Vec3; 3]>>,
    /// With [`Report::Deviation`], a certified upper bound on the Hausdorff distance between
    /// the input and the result; zero when nothing collapsed. `None` with [`Report::Nothing`]
    /// or when the proof ends unproven within the budget (ruling J).
    pub deviation: Option<Length>,
}

/// Reduce `mesh` towards `target` by endpoint collapses under the guards of the module.
/// `normals`, when given, holds each triangle's three corner normals.
///
/// Charges `budget` one unit for each vertex taken from the queue and one for each exact
/// pair test, and polls `stop` as often; [`Report::Deviation`]'s proof then runs on what is
/// left. The result does not depend on the budget unless it runs out.
///
/// # Errors
///
/// [`MeshRefusal::NormalsCount`] for normals not one per triangle,
/// [`MeshRefusal::NormalNotFinite`] for a normal with a coordinate that is not finite,
/// [`MeshRefusal::PrecisionNotPositive`] for a `within` that is not positive and finite;
/// [`MeshError::Exhausted`] when the budget runs out during the reduction, and
/// [`MeshError::Stopped`].
pub fn reduce(
    mesh: &TriMesh,
    normals: Option<&[[Vec3; 3]]>,
    target: Target,
    report: Report,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Reduced, MeshError> {
    stop.check()?;
    let within = match report {
        Report::Nothing => None,
        Report::Deviation { within } => {
            let w = within.mm();
            if !(w > 0.0 && w.is_finite()) {
                return Err(MeshError::Refused(MeshRefusal::PrecisionNotPositive));
            }
            Some(within)
        }
    };
    if let Some(n) = normals {
        check_normals(mesh, n)?;
    }
    let Target::Triangles(target) = target;
    let mut work = Work::new(mesh, normals)?;
    work.run(target, budget, stop)?;
    let collapsed = work.remaining != mesh.triangles().len();
    let (out, out_normals) = work.finish()?;
    let deviation = match within {
        None => None,
        Some(_) if !collapsed => Some(Length::ZERO),
        Some(w) => match mesh_hausdorff(mesh, &out, Aim::Within(w), budget, stop)? {
            Proof::Proven { deviation, .. } => Some(deviation),
            Proof::Exceeds { .. } | Proof::Unproven { .. } => None,
        },
    };
    Ok(Reduced {
        mesh: out,
        normals: out_normals,
        deviation,
    })
}

fn check_normals(mesh: &TriMesh, normals: &[[Vec3; 3]]) -> Result<(), MeshError> {
    if normals.len() != mesh.triangles().len() {
        return Err(MeshError::Refused(MeshRefusal::NormalsCount {
            triangles: mesh.triangles().len(),
            normals: normals.len(),
        }));
    }
    for (t, corners) in (0_u32..).zip(normals) {
        for (c, n) in (0_u8..).zip(corners) {
            if !n.is_finite() {
                return Err(MeshError::Refused(MeshRefusal::NormalNotFinite {
                    at: Corner {
                        triangle: TriangleId(t),
                        corner: c,
                    },
                }));
            }
        }
    }
    Ok(())
}

/// Where a vertex is in the queue.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Queued {
    /// Not queued.
    Idle,
    /// Queued.
    Ready,
    /// Queued, and its star changed by a zero-cost collapse since: taken again only after
    /// the stars queued behind it.
    Deferred,
}

/// A queue entry: band, arrival ticket, vertex; the least first.
type Entry = Reverse<(u16, u64, u32)>;

/// A candidate collapse's rank: cost bits, squared length bits, the kept vertex.
type Rank = (u64, u64, u32);

/// One changed triangle of a candidate collapse.
#[derive(Debug, Clone, Copy)]
struct Change {
    id: u32,
    face: [u32; 3],
    points: Tri,
    bounds: Extent3d,
}

/// The mesh as reduction edits it.
struct Work<'a> {
    positions: &'a [Point3],
    origin: Point3,
    faces: Vec<Option<[u32; 3]>>,
    /// Each vertex's faces, in no order.
    incident: Vec<Vec<u32>>,
    /// Where each face's corner sits in its vertex's `incident` list.
    slot: Vec<[u32; 3]>,
    normals: Option<Vec<[Vec3; 3]>>,
    quadrics: Vec<Quadric>,
    kept: Vec<bool>,
    /// Each face's box; a removed face's stays, and its `faces` slot says it is gone.
    tree: BoxTree<Extent3d>,
    /// Faces proven to cross nothing; an unchanged face stays clear, and every changed one is
    /// checked against all others before the change.
    clear: Vec<bool>,
    space: Overlaps,
    queue: BinaryHeap<Entry>,
    queued: Vec<Queued>,
    ticket: u64,
    remaining: usize,
    /// The link of the vertex being collapsed: per face, the next and the last corner after
    /// it, sorted by the next.
    link: Vec<(u32, u32)>,
    /// The candidate collapse's changed triangles, in `incident` order.
    fan: Vec<Change>,
    /// The candidate's common neighbours.
    common: Vec<u32>,
}

/// Whether a collapse may go ahead, and the corner normal the merged corners take.
struct Collapse {
    normal: Option<Vec3>,
}

fn bounds(t: Tri) -> Option<Extent3d> {
    Extent3d::hull(t)
}

impl<'a> Work<'a> {
    fn new(mesh: &'a TriMesh, normals: Option<&[[Vec3; 3]]>) -> Result<Self, MeshError> {
        let positions = mesh.positions();
        let faces: Vec<[u32; 3]> = mesh.triangles().iter().map(|t| t.map(|v| v.0)).collect();
        let origin = positions
            .first()
            .copied()
            .unwrap_or(Point3::new(0.0, 0.0, 0.0));
        let mut kept = protected(positions, &faces, normals);
        let mut quadrics = vec![Quadric::default(); positions.len()];
        let mut incident: Vec<Vec<u32>> = vec![Vec::new(); positions.len()];
        let mut slot = Vec::with_capacity(faces.len());
        let mut boxes = Vec::with_capacity(faces.len());
        for (id, f) in (0_u32..).zip(&faces) {
            let t = corners(positions, *f);
            let b = t
                .and_then(bounds)
                .ok_or(MeshError::Refused(MeshRefusal::NotFinite {
                    at: Corner {
                        triangle: TriangleId(id),
                        corner: 0,
                    },
                }))?;
            boxes.push(b);
            let q =
                t.and_then(|[a, b, c]| Quadric::from_triangle(a - origin, b - origin, c - origin));
            let mut s = [0; 3];
            for (k, &v) in s.iter_mut().zip(f) {
                let i = v as usize;
                match (q, quadrics.get(i)) {
                    (Some(q), Some(total)) => match total.merge(&q) {
                        Some(sum) => {
                            if let Some(t) = quadrics.get_mut(i) {
                                *t = sum;
                            }
                        }
                        None => set(&mut kept, i),
                    },
                    _ => set(&mut kept, i),
                }
                if let Some(list) = incident.get_mut(i) {
                    *k = u32::try_from(list.len()).unwrap_or(u32::MAX);
                    list.push(id);
                }
            }
            slot.push(s);
        }
        let n = faces.len();
        let mut work = Self {
            positions,
            origin,
            faces: faces.into_iter().map(Some).collect(),
            incident,
            slot,
            normals: normals.map(<[_]>::to_vec),
            quadrics,
            kept,
            tree: BoxTree::new(&boxes),
            clear: vec![false; n],
            space: Overlaps::default(),
            queue: BinaryHeap::new(),
            queued: vec![Queued::Idle; positions.len()],
            ticket: 0,
            remaining: n,
            link: Vec::new(),
            fan: Vec::new(),
            common: Vec::new(),
        };
        for v in (0_u32..).take(positions.len()) {
            if work.kept.get(v as usize).copied().unwrap_or(true) || !work.load_interior(v) {
                continue;
            }
            let best = work.link_ranks(v).min();
            if let Some(cost) = best {
                work.enqueue(v, band(cost.0));
            }
        }
        Ok(work)
    }

    fn run(&mut self, target: usize, budget: &mut Budget, stop: &Stop) -> Result<(), MeshError> {
        let mut ranks: Vec<Rank> = Vec::new();
        while self.remaining >= target.saturating_add(2) {
            let Some(Reverse((priority, _, from))) = self.queue.pop() else {
                break;
            };
            stop.check()?;
            budget.charge(1)?;
            let Some(state) = self.queued.get_mut(from as usize) else {
                continue;
            };
            let previous = core::mem::replace(state, Queued::Idle);
            if priority == 0 && previous == Queued::Deferred {
                self.enqueue(from, priority);
                continue;
            }
            if !self.load_interior(from) {
                continue;
            }
            ranks.clear();
            ranks.extend(self.link_ranks(from));
            ranks.sort_unstable();
            for &(cost, _, to) in &ranks {
                let next = band(cost);
                if next > priority {
                    self.enqueue(from, next);
                    break;
                }
                let Some(merged) = self.quadric(from).merge(&self.quadric(to)) else {
                    continue;
                };
                // The cost orders candidates; it never overrides a guard.
                let Some(collapse) = self.candidate(from, to, budget, stop)? else {
                    continue;
                };
                self.apply(from, to, merged, &collapse, priority)?;
                break;
            }
        }
        Ok(())
    }

    fn quadric(&self, v: u32) -> Quadric {
        self.quadrics.get(v as usize).copied().unwrap_or_default()
    }

    fn position(&self, v: u32) -> Option<Point3> {
        self.positions.get(v as usize).copied()
    }

    fn face(&self, id: u32) -> Option<[u32; 3]> {
        self.faces.get(id as usize).copied().flatten()
    }

    fn incident(&self, v: u32) -> &[u32] {
        self.incident.get(v as usize).map_or(&[], Vec::as_slice)
    }

    /// Loads `v`'s link into `self.link`; whether it is one cycle of at least three faces
    /// (an interior vertex of the manifold).
    fn load_interior(&mut self, v: u32) -> bool {
        self.link.clear();
        let Some(ids) = self.incident.get(v as usize) else {
            return false;
        };
        if ids.len() < 3 {
            return false;
        }
        for &id in ids {
            let Some(f) = self.faces.get(id as usize).copied().flatten() else {
                return false;
            };
            match f {
                [a, b, c] if a == v => self.link.push((b, c)),
                [a, b, c] if b == v => self.link.push((c, a)),
                [a, b, _] => self.link.push((a, b)),
            }
        }
        self.link.sort_unstable();
        if self
            .link
            .windows(2)
            .any(|w| matches!(w, [x, y] if x.0 == y.0))
        {
            return false;
        }
        let Some(&(start, _)) = self.link.first() else {
            return false;
        };
        let mut next = start;
        for step in 1..=self.link.len() {
            let Ok(i) = self.link.binary_search_by_key(&next, |&(a, _)| a) else {
                return false;
            };
            let Some(&(_, after)) = self.link.get(i) else {
                return false;
            };
            next = after;
            if next == start {
                return step == self.link.len();
            }
        }
        false
    }

    /// The ranks of collapsing `from` into each vertex of the loaded link.
    fn link_ranks(&self, from: u32) -> impl Iterator<Item = Rank> + '_ {
        self.link
            .iter()
            .filter_map(move |&(to, _)| self.rank(from, to))
    }

    fn rank(&self, from: u32, to: u32) -> Option<Rank> {
        let a = self.position(from)?;
        let b = self.position(to)?;
        let cost = self
            .quadric(from)
            .merge(&self.quadric(to))?
            .at(b - self.origin)?;
        let d = b - a;
        Some((cost.to_bits(), d.dot(d).to_bits(), to))
    }

    fn enqueue(&mut self, v: u32, priority: u16) {
        if let Some(state) = self.queued.get_mut(v as usize)
            && *state == Queued::Idle
        {
            *state = Queued::Ready;
            self.queue.push(Reverse((priority, self.ticket, v)));
            self.ticket += 1;
        }
    }

    /// The one corner normal of `v`, the lowest face's, when all its corners point one way.
    fn uniform_normal(&self, normals: &[[Vec3; 3]], v: u32) -> Option<Vec3> {
        let mut first: Option<(u32, Vec3)> = None;
        let mut agree = true;
        for &id in self.incident(v) {
            let f = self.face(id)?;
            let corner = f.iter().position(|&x| x == v)?;
            let n = *normals.get(id as usize)?.get(corner)?;
            match first {
                None => first = Some((id, n)),
                Some((low, m)) => {
                    agree &= same_direction(m, n);
                    if id < low {
                        first = Some((id, n));
                    }
                }
            }
        }
        first.filter(|_| agree).map(|(_, n)| n)
    }

    /// Whether collapsing `from` (its link loaded) into `to` passes every guard.
    fn candidate(
        &mut self,
        from: u32,
        to: u32,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Collapse>, MeshError> {
        // Topology: exactly the two neighbours across the edge in common.
        self.common.clear();
        for &id in self
            .incident
            .get(to as usize)
            .map_or(&[][..], Vec::as_slice)
        {
            let Some(f) = self.faces.get(id as usize).copied().flatten() else {
                return Ok(None);
            };
            for v in f {
                if v != to && v != from && self.link.binary_search_by_key(&v, |&(a, _)| a).is_ok() {
                    self.common.push(v);
                }
            }
        }
        self.common.sort_unstable();
        self.common.dedup();
        if self.common.len() != 2 {
            return Ok(None);
        }
        // Normals: each endpoint's corners point one way.
        let normal = match &self.normals {
            None => None,
            Some(normals) => {
                if self.uniform_normal(normals, from).is_none() {
                    return Ok(None);
                }
                let Some(n) = self.uniform_normal(normals, to) else {
                    return Ok(None);
                };
                Some(n)
            }
        };
        // Folds: each changed triangle turns by less than the fold angle.
        self.fan.clear();
        for &id in self
            .incident
            .get(from as usize)
            .map_or(&[][..], Vec::as_slice)
        {
            let Some(f) = self.faces.get(id as usize).copied().flatten() else {
                return Ok(None);
            };
            if f.contains(&to) {
                continue;
            }
            let face = f.map(|v| if v == from { to } else { v });
            let (Some(old), Some(new)) =
                (corners(self.positions, f), corners(self.positions, face))
            else {
                return Ok(None);
            };
            let turned = FaceNormal::of(old)
                .zip(FaceNormal::of(new))
                .is_none_or(|(n, m)| !n.within(m, FOLD_COS));
            let Some(b) = bounds(new).filter(|_| !turned) else {
                return Ok(None);
            };
            self.fan.push(Change {
                id,
                face,
                points: new,
                bounds: b,
            });
        }
        let Some(patch) = self.fan.iter().map(|c| c.bounds).reduce(Extent3d::union) else {
            return Ok(None);
        };
        // Crossings: each changed triangle against every face outside `from`'s star.
        let near = self.tree.overlapping_in(&patch, 0.0, &mut self.space);
        for &other in near {
            let Some(g) = u32::try_from(other)
                .ok()
                .and_then(|o| self.faces.get(o as usize).copied().flatten())
            else {
                continue;
            };
            if g.contains(&from) {
                continue;
            }
            let Some(gp) = corners(self.positions, g) else {
                return Ok(None);
            };
            let Some(gb) = bounds(gp) else {
                return Ok(None);
            };
            for c in &self.fan {
                if c.bounds.are_disjoint(&gb, 0.0) {
                    continue;
                }
                stop.check()?;
                budget.charge(1)?;
                if conflicts(c.face, c.points, g, gp) {
                    return Ok(None);
                }
            }
        }
        for (i, c) in self.fan.iter().enumerate() {
            for d in self.fan.iter().take(i) {
                if c.bounds.are_disjoint(&d.bounds, 0.0) {
                    continue;
                }
                budget.charge(1)?;
                if conflicts(c.face, c.points, d.face, d.points) {
                    return Ok(None);
                }
            }
        }
        // No crossing erased: each face of the star, once, against every other face.
        for i in 0..self.incident(from).len() {
            let Some(&id) = self.incident(from).get(i) else {
                return Ok(None);
            };
            if self.clear.get(id as usize).copied().unwrap_or(false) {
                continue;
            }
            let Some(f) = self.face(id) else {
                return Ok(None);
            };
            let Some(fp) = corners(self.positions, f) else {
                return Ok(None);
            };
            let Some(fb) = bounds(fp) else {
                return Ok(None);
            };
            let near = self.tree.overlapping_in(&fb, 0.0, &mut self.space);
            for &other in near {
                let Some(g) = u32::try_from(other)
                    .ok()
                    .filter(|&o| o != id)
                    .and_then(|o| self.faces.get(o as usize).copied().flatten())
                else {
                    continue;
                };
                let Some(gp) = corners(self.positions, g) else {
                    return Ok(None);
                };
                if bounds(gp).is_none_or(|gb| fb.are_disjoint(&gb, 0.0)) {
                    continue;
                }
                stop.check()?;
                budget.charge(1)?;
                if conflicts(f, fp, g, gp) {
                    return Ok(None);
                }
            }
            if let Some(c) = self.clear.get_mut(id as usize) {
                *c = true;
            }
        }
        Ok(Some(Collapse { normal }))
    }

    /// Removes face `id` from `v`'s list, at the slot of `id`'s corner `corner`.
    fn unlink(&mut self, v: u32, id: u32, corner: usize) {
        let Some(at) = self
            .slot
            .get(id as usize)
            .and_then(|s| s.get(corner))
            .map(|&s| s as usize)
        else {
            return;
        };
        let Some(list) = self.incident.get_mut(v as usize) else {
            return;
        };
        if list.get(at) != Some(&id) {
            return;
        }
        list.swap_remove(at);
        let Some(&moved) = list.get(at) else {
            return;
        };
        let Some(f) = self.faces.get(moved as usize).copied().flatten() else {
            return;
        };
        if let Some(k) = f.iter().position(|&x| x == v)
            && let Some(s) = self.slot.get_mut(moved as usize).and_then(|s| s.get_mut(k))
        {
            *s = u32::try_from(at).unwrap_or(u32::MAX);
        }
    }

    /// Collapses `from` into `to`: the two faces on their edge go, the rest of `from`'s
    /// star follows `to`, and the touched vertices are queued again.
    fn apply(
        &mut self,
        from: u32,
        to: u32,
        merged: Quadric,
        collapse: &Collapse,
        priority: u16,
    ) -> Result<(), MeshError> {
        if let Some(q) = self.quadrics.get_mut(to as usize) {
            *q = merged;
        }
        let star = self
            .incident
            .get_mut(from as usize)
            .map_or_else(Vec::new, core::mem::take);
        let fan = core::mem::take(&mut self.fan);
        let mut changes = fan.iter();
        for id in star {
            let Some(f) = self.faces.get(id as usize).copied().flatten() else {
                continue;
            };
            let removed = f.contains(&to);
            if removed {
                if let Some(slot) = self.faces.get_mut(id as usize) {
                    *slot = None;
                }
                for (k, &v) in f.iter().enumerate() {
                    if v != from {
                        self.unlink(v, id, k);
                    }
                }
                self.remaining -= 1;
            } else if let Some(change) = changes.next().filter(|c| c.id == id) {
                let Some(k) = f.iter().position(|&x| x == from) else {
                    continue;
                };
                let at = self.incident(to).len();
                if let Some(list) = self.incident.get_mut(to as usize) {
                    list.push(id);
                }
                if let Some(s) = self.slot.get_mut(id as usize).and_then(|s| s.get_mut(k)) {
                    *s = u32::try_from(at).unwrap_or(u32::MAX);
                }
                if let (Some(normals), Some(n)) = (&mut self.normals, collapse.normal)
                    && let Some(c) = normals.get_mut(id as usize).and_then(|c| c.get_mut(k))
                {
                    *c = n;
                }
                if let Some(slot) = self.faces.get_mut(id as usize) {
                    *slot = Some(change.face);
                }
                if !self.tree.refit(id as usize, change.bounds) {
                    return Err(MeshError::Refused(MeshRefusal::NotFinite {
                        at: Corner {
                            triangle: TriangleId(id),
                            corner: 0,
                        },
                    }));
                }
                if let Some(c) = self.clear.get_mut(id as usize) {
                    *c = true;
                }
            }
            for v in f {
                if v == from || self.kept.get(v as usize).copied().unwrap_or(true) {
                    continue;
                }
                // Flat regions have many zero-cost ties: let untouched stars go first
                // rather than growing one long fan in vertex order.
                if priority == 0
                    && let Some(state) = self.queued.get_mut(v as usize)
                    && *state == Queued::Ready
                {
                    *state = Queued::Deferred;
                }
                self.enqueue(v, priority);
            }
        }
        self.fan = fan;
        Ok(())
    }

    /// The reduced mesh: used positions in input order, live faces in id order.
    fn finish(self) -> Result<(TriMesh, Option<CornerNormals>), MeshError> {
        let mut remap = vec![None; self.positions.len()];
        let mut positions = Vec::new();
        for ((p, list), r) in self.positions.iter().zip(&self.incident).zip(&mut remap) {
            if !list.is_empty() {
                *r = Some(VertexId(u32::try_from(positions.len()).unwrap_or(u32::MAX)));
                positions.push(*p);
            }
        }
        let mut triangles = Vec::with_capacity(self.remaining);
        let mut normals = self
            .normals
            .as_ref()
            .map(|_| Vec::with_capacity(self.remaining));
        for (id, f) in self.faces.iter().enumerate() {
            let Some(f) = f else { continue };
            let mut t = [VertexId(0); 3];
            for (out, &v) in t.iter_mut().zip(f) {
                if let Some(&Some(r)) = remap.get(v as usize) {
                    *out = r;
                }
            }
            triangles.push(t);
            if let (Some(out), Some(all)) = (&mut normals, &self.normals)
                && let Some(&n) = all.get(id)
            {
                out.push(n);
            }
        }
        Ok((TriMesh::checked(positions, triangles)?, normals))
    }
}

fn corners(positions: &[Point3], f: [u32; 3]) -> Option<Tri> {
    Some([
        *positions.get(f[0] as usize)?,
        *positions.get(f[1] as usize)?,
        *positions.get(f[2] as usize)?,
    ])
}

fn set(flags: &mut [bool], i: usize) {
    if let Some(f) = flags.get_mut(i) {
        *f = true;
    }
}

fn band(cost: u64) -> u16 {
    u16::try_from(cost >> BAND_SHIFT).unwrap_or(u16::MAX)
}
