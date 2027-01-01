// Written for solidcorex. Apache-2.0.
//! A Boolean or a split on a body that holds one place twice: two pieces (solids, or whole
//! sheets) that touch and share nothing there, as two boxes stitched flush against each other are.
//!
//! The stages read an operand's faces, edges and vertices as the one thing at their place: the
//! imprint joins the points of both operands that coincide and walks each face round them. A wall
//! that two pieces of one operand both have gives every tool across it each cut twice, and no walk
//! is right. Keeping the walls apart inside the imprint would need a vertex, an edge and a tool's
//! piece for each of the two at every step after it (a cut's edge in the tool's face is an edge of
//! two bodies there), so the operation is asked of the pieces instead: each is a body of its own,
//! for which every stage is right as it stands, and the answers are put into one body again.
//!
//! - **When.** Only where two pieces that share no face, edge, vertex or solid come within the
//!   coincidence of each other, and the boxes of both meet the other operand's. It is found before
//!   any stage runs. Every other operand goes the one way it did, with the same result and the same
//!   work in its report: the look over the faces is no part of that, a search for the distance
//!   between two pieces is.
//! - **Groups.** The pieces are put into as few bodies as the touches ask for (two for any row of
//!   boxes), the pieces that touch none in the first. So a body of many solids costs one operation
//!   more, not one for each solid.
//! - **Cut and intersection.** Each group of the first operand with each group of the second. The
//!   results hold the pieces, touching where they touched.
//! - **Union.** The pieces that the other operand reaches over an area join with it into one solid:
//!   a wall between two of them is then inside and goes, whatever part of it the other operand
//!   covered. Whether a piece is reached is read from its union with the other operand's piece: it
//!   has a solid fewer than the two. A piece that is not reached stays as it is, touching. One that
//!   the other operand meets along a line or at a point alone shares it, as in any union, unless a
//!   wall of its own operand would go with that: then it stays as it is too.
//! - **Split.** Each group by itself.
//! - **Ids and lineage.** The result is an edit of the first operand, as one Boolean's: what a piece
//!   keeps, keeps its id, and new entities name the operands' own. In a union the pieces of the first
//!   operand that join another one's body get new ids with their own as origin, as in
//!   [`crate::rejoin`].
//!
//! Not taken, and refused by name where the one way fails ([`BooleanUnsupported::TouchingPieces`]):
//! a piece in another's hollow, a union with sheets that touch, wires beside them, and stated facts.

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};

use scx_algo::box_tree::{BoxTree, Overlaps};
use scx_base::union_find;
use scx_bodyq::{ContactError, PointClass, classify_point, contact};
use scx_brep::op::{Cx, Done, MergeFaces, Report};
use scx_brep::{
    Brep, Changes, Draft, EdgeId, Entity, EntityChanges, FaceId, Fin, Operand, Origin, Origins,
    RegionId, ShellId, Tracked, VertexId,
};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_surface::{Aim, Short};

use crate::boolean::{BooleanOp, Failed, NoItems, one_way};
use crate::error::{BooleanDefect, BooleanError, BooleanUnsupported};
use crate::geom::pay;
use crate::given::Incidences;
use crate::interference::query;

/// How near the coincidence a distance is called equal to it, as a share of it. Two pieces at the
/// coincidence count as touching: taken by themselves they are right either way.
const BESIDE: f64 = 0.25;

const fn defect() -> BooleanError {
    BooleanError::Defect(BooleanDefect::Build)
}

/// An operand that holds one place twice, taken apart.
pub(crate) struct Apart {
    /// Which of the operation's operands it is.
    operand: Operand,
    /// Each piece's faces.
    pieces: Vec<BTreeSet<FaceId>>,
    /// The pieces whose boxes meet the other operand's.
    near: Vec<usize>,
    /// The pairs of `near` that touch, each once.
    touching: BTreeSet<[usize; 2]>,
    /// The group of each piece.
    group: Vec<usize>,
}

impl Apart {
    /// The refusal that names both pieces of the first pair.
    pub(crate) fn refusal(&self) -> BooleanError {
        let pair = self.touching.first().copied().unwrap_or_default();
        let face = |i: usize| self.pieces.get(i).and_then(BTreeSet::first).copied();
        match pair.map(face) {
            [Some(a), Some(b)] => BooleanError::Unsupported(BooleanUnsupported::TouchingPieces {
                operand: self.operand,
                faces: [a, b],
            }),
            _ => defect(),
        }
    }

    /// `error` of the one way, named as the pieces' where it is an internal one: no stage answers for
    /// an operand that holds one place twice.
    pub(crate) fn named(&self, error: BooleanError) -> BooleanError {
        match error {
            BooleanError::Defect(_) => self.refusal(),
            other => other,
        }
    }

    /// Whether `body`'s groups can be worked on one at a time ([`each`]).
    pub(crate) fn takes(&self, body: &Brep) -> bool {
        !crate::wires::has_wires(body) && self.hollows_whole(body, &self.group)
    }

    /// The faces of each group, the first the one of the pieces that touch none.
    fn groups(&self) -> Vec<BTreeSet<FaceId>> {
        let count = self.group.iter().max().map_or(0, |g| g + 1);
        let mut out = vec![BTreeSet::new(); count];
        for (faces, &g) in self.pieces.iter().zip(&self.group) {
            if let Some(all) = out.get_mut(g) {
                all.extend(faces);
            }
        }
        out
    }

    /// Which of [`nodes`]' bodies each piece is in: those that touch none and are near, those that
    /// are not near, and each that touches another by itself.
    fn node(&self) -> Vec<usize> {
        let single: BTreeSet<usize> = self.touching.iter().flatten().copied().collect();
        let near: BTreeSet<usize> = self.near.iter().copied().collect();
        (0..self.pieces.len())
            .map(|i| match (single.contains(&i), near.contains(&i)) {
                (true, _) => i + 2,
                (false, near) => usize::from(!near),
            })
            .collect()
    }

    /// Whether the pieces of every hollow of `body` go into one body as `into` says, a number for
    /// each piece: a piece taken out of the hollow it stands in would have no space round it.
    fn hollows_whole(&self, body: &Brep, into: &[usize]) -> bool {
        let of: BTreeMap<FaceId, usize> = (self.pieces.iter().zip(into))
            .flat_map(|(faces, &g)| faces.iter().map(move |&f| (f, g)))
            .collect();
        let mut seen: BTreeMap<RegionId, usize> = BTreeMap::new();
        body.faces().all(|f| {
            let Some(&g) = of.get(&f.id()) else {
                return true;
            };
            f.record().sides.into_iter().all(|s| {
                let Some(r) = body.shell(s).map(scx_brep::Shell::region) else {
                    return true;
                };
                r.is_solid() || r.is_outside() || *seen.entry(r.id()).or_insert(g) == g
            })
        })
    }
}

/// The pieces of `body`: faces joined by an edge, a vertex or a solid between them. `None` for a body
/// of one.
fn pieces(body: &Brep, stop: &Stop) -> Result<Option<Vec<BTreeSet<FaceId>>>, BooleanError> {
    // A piece has a shell of its own in the space round it.
    let void = |s: &scx_brep::Shell<'_>| !s.region().is_solid();
    if body.shells().filter(void).nth(1).is_none() {
        return Ok(None);
    }
    stop.check()?;
    let faces: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
    let mut parent: Vec<usize> = (0..faces.len()).collect();
    let mut at: BTreeMap<Entity, usize> = BTreeMap::new();
    for (i, f) in body.faces().enumerate() {
        stop.check()?;
        let solids = (f.record().sides.into_iter())
            .filter_map(|s| body.shell(s).map(scx_brep::Shell::region))
            .filter(|r| r.is_solid())
            .map(|r| Entity::Region(r.id()));
        let edges = f.uses().flat_map(|u| {
            let e = u.edge();
            let ends = e.geometry().ends.map(Entity::Vertex);
            core::iter::once(Entity::Edge(e.id())).chain(ends)
        });
        for x in solids.chain(edges) {
            let first = *at.entry(x).or_insert(i);
            union_find::join(&mut parent, first, i);
        }
    }
    let groups = union_find::groups(&mut parent, faces.into_iter().enumerate());
    Ok((groups.len() > 1).then(|| {
        groups
            .into_iter()
            .map(|g| g.into_iter().collect())
            .collect()
    }))
}

/// What [`look`] finds of an operand: taken apart, or that no piece of it touches another near the
/// other operand. `reach` is the other operand's box, `None` for one without an end. The distances
/// are searched on `budget`.
pub(crate) fn look(
    body: &Brep,
    operand: Operand,
    reach: Option<Extent3d>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Apart>, BooleanError> {
    let Some(pieces) = pieces(body, cx.stop)? else {
        return Ok(None);
    };
    let coin = body.resolution().zone().mm();
    let of: BTreeMap<FaceId, usize> = (pieces.iter().enumerate())
        .flat_map(|(i, faces)| faces.iter().map(move |&f| (f, i)))
        .collect();
    let mut boxes: BTreeMap<usize, Extent3d> = BTreeMap::new();
    let mut sides = Vec::with_capacity(of.len());
    for f in body.faces() {
        cx.stop.check()?;
        let (Some(&i), Some(b)) = (of.get(&f.id()), f.bounding_box()) else {
            continue;
        };
        sides.push((i, b));
        boxes.entry(i).and_modify(|o| *o = o.union(b)).or_insert(b);
    }
    boxes.retain(|_, b| reach.is_none_or(|r| !b.are_disjoint(&r, coin)));
    if boxes.len() < 2 {
        return Ok(None);
    }
    sides.retain(|(i, _)| boxes.contains_key(i));
    // The pairs with two faces whose boxes meet: no other can touch.
    let tree = BoxTree::new(&sides.iter().map(|&(_, b)| b).collect::<Vec<_>>());
    let mut space = Overlaps::new();
    let mut maybe: BTreeSet<[usize; 2]> = BTreeSet::new();
    for (i, b) in &sides {
        cx.stop.check()?;
        for &k in tree.overlapping_in(b, coin, &mut space) {
            if let Some((j, _)) = sides.get(k)
                && i < j
            {
                maybe.insert([*i, *j]);
            }
        }
    }
    let mut bodies: BTreeMap<usize, Option<Brep>> = BTreeMap::new();
    let mut touching = BTreeSet::new();
    for pair in maybe {
        for i in pair {
            if let std::collections::btree_map::Entry::Vacant(e) = bodies.entry(i) {
                let faces = pieces.get(i).ok_or_else(defect)?;
                e.insert(alone(body, faces, budget, cx)?);
            }
        }
        // a piece that makes no body of its own is not taken apart
        let [Some(Some(a)), Some(Some(b))] = pair.map(|i| bodies.get(&i)) else {
            continue;
        };
        if touch(a, b, coin, budget, cx.stop)? {
            touching.insert(pair);
        }
    }
    if touching.is_empty() {
        return Ok(None);
    }
    // Each piece in the first group that none it touches is in.
    let mut group = vec![0; pieces.len()];
    let mut beside: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for &[i, j] in &touching {
        beside.entry(j).or_default().push(i);
    }
    for (j, before) in beside {
        pay(before.len() as u64, budget, cx.stop)?;
        let used: BTreeSet<usize> = (before.iter())
            .filter_map(|&i| group.get(i).copied())
            .collect();
        // one more than the neighbours are in is enough
        let free = (0..=used.len()).find(|g| !used.contains(g)).unwrap_or(0);
        if let Some(g) = group.get_mut(j) {
            *g = free;
        }
    }
    Ok(Some(Apart {
        operand,
        near: boxes.into_keys().collect(),
        pieces,
        touching,
        group,
    }))
}

/// Whether `a` and `b` come within the coincidence `coin` of each other. Pieces whose distance is not
/// told count as touching: each by itself is right wherever they stand.
fn touch(
    a: &Brep,
    b: &Brep,
    coin: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let aim = Aim::Decide {
        allowance: coin,
        width: coin * BESIDE,
    };
    match contact(a, b, aim, budget, stop) {
        Ok(met) => Ok(met.closest.gap.lower() <= coin),
        Err(ContactError::Short { why, .. }) => match why {
            Short::Exhausted(e) => Err(BooleanError::of_budget(e)),
            Short::Stopped => Err(BooleanError::Cancelled),
            _ => Ok(true),
        },
        Err(ContactError::Query(e)) => match query(e) {
            e @ (BooleanError::Exhausted { .. } | BooleanError::Cancelled) => Err(e),
            _ => Ok(true),
        },
    }
}

/// The body of `faces` alone, under its own ids. `rest` also keeps the wires and lone vertices and
/// what the body records as left out.
fn part(
    body: &Brep,
    faces: &BTreeSet<FaceId>,
    rest: bool,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Brep, BooleanError> {
    let d = part_draft(body, faces, rest, budget, cx.stop)?;
    d.finish(cx.doc).map(|(b, _)| b).map_err(|_| defect())
}

/// The body of the piece `faces`, to measure from: one that stands in another's hollow stands in the
/// open here. `None` where it makes no body.
fn alone(
    body: &Brep,
    faces: &BTreeSet<FaceId>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Brep>, BooleanError> {
    let mut d = part_draft(body, faces, false, budget, cx.stop)?;
    let held: Vec<ShellId> = (d.shells())
        .map(|s| s.record().region)
        .zip(d.shells().map(scx_brep::Shell::id))
        .filter(|(r, _)| *r != RegionId::OUTSIDE && d.region(*r).is_some_and(|r| !r.is_solid()))
        .map(|(_, s)| s)
        .collect();
    if !held.is_empty() {
        pay(faces.len() as u64, budget, cx.stop)?;
        let mut left = BTreeSet::new();
        // a shell that closes round no space of its own is a piece's outside
        for (&s, inward) in held.iter().zip(d.shells_enclose(&held)) {
            if inward == Some(false)
                && let Some(rec) = d.shell_mut(s)
            {
                left.insert(core::mem::replace(&mut rec.region, RegionId::OUTSIDE));
            }
        }
        let used: BTreeSet<RegionId> = d.shells().map(|s| s.record().region).collect();
        for r in left.difference(&used) {
            d.remove_region(*r);
        }
    }
    Ok(d.finish(cx.doc).ok().map(|(b, _)| b))
}

/// [`part`]'s draft.
fn part_draft(
    body: &Brep,
    faces: &BTreeSet<FaceId>,
    rest: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Draft, BooleanError> {
    let size = body.faces().len() + body.edges().len() + body.vertices().len();
    pay(size as u64, budget, stop)?;
    let mut d = body.edit();
    let (mut edges, mut ends) = (BTreeSet::new(), BTreeSet::new());
    let mut shells = BTreeSet::new();
    for f in body.faces().filter(|f| !faces.contains(&f.id())) {
        edges.extend(f.uses().map(|u| u.record().edge));
        shells.extend(f.record().sides);
        d.remove_face(f.id());
    }
    if !rest {
        d.retain_removed(|_| false);
        for s in body.shells() {
            let (wires, lone) = (&s.record().wires, &s.record().lone_vertices);
            if wires.is_empty() && lone.is_empty() {
                continue;
            }
            edges.extend(wires);
            ends.extend(lone);
            shells.insert(s.id());
            if let Some(s) = d.shell_mut(s.id()) {
                s.wires.clear();
                s.lone_vertices.clear();
            }
        }
    }
    drop_unused(&mut d, edges, ends, shells);
    Ok(d)
}

/// Takes out of `d` those of `edges`, `vertices`, `shells` and their regions that nothing in it uses.
fn drop_unused(
    d: &mut Draft,
    edges: BTreeSet<EdgeId>,
    mut vertices: BTreeSet<VertexId>,
    shells: BTreeSet<ShellId>,
) {
    for e in edges {
        if d.edge(e).is_some_and(|e| e.fins().len() == 0)
            && let Some((g, _)) = d.remove_edge(e)
        {
            vertices.extend(g.ends);
        }
    }
    let used: BTreeSet<VertexId> = (d.edges().flat_map(|e| e.geometry().ends))
        .chain(d.shells().flat_map(|s| s.record().lone_vertices.clone()))
        .collect();
    for v in vertices {
        if !used.contains(&v) {
            d.remove_vertex(v);
        }
    }
    let used: BTreeSet<ShellId> = d.faces().flat_map(|f| f.record().sides).collect();
    let mut regions = BTreeSet::new();
    for s in shells {
        let bare = |s: scx_brep::Shell<'_, scx_brep::Drafting<'_>>| {
            s.record().wires.is_empty() && s.record().lone_vertices.is_empty()
        };
        if !used.contains(&s)
            && d.shell(s).is_some_and(bare)
            && let Some(rec) = d.remove_shell(s)
        {
            regions.insert(rec.region);
        }
    }
    let used: BTreeSet<RegionId> = d.shells().map(|s| s.record().region).collect();
    for r in regions {
        if r != RegionId::OUTSIDE && !used.contains(&r) {
            d.remove_region(r);
        }
    }
}

/// Where a result's entities went in the body they are put into.
#[derive(Default)]
struct Moved {
    regions: BTreeMap<RegionId, RegionId>,
    shells: BTreeMap<ShellId, ShellId>,
    faces: BTreeMap<FaceId, FaceId>,
    edges: BTreeMap<EdgeId, EdgeId>,
    vertices: BTreeMap<VertexId, VertexId>,
}

impl Moved {
    fn entity(&self, x: Entity) -> Entity {
        match x {
            Entity::Region(r) => self.regions.get(&r).copied().unwrap_or(r).into(),
            Entity::Shell(s) => self.shells.get(&s).copied().unwrap_or(s).into(),
            Entity::Face(f) => self.faces.get(&f).copied().unwrap_or(f).into(),
            Entity::Edge(e) => self.edges.get(&e).copied().unwrap_or(e).into(),
            Entity::Vertex(v) => self.vertices.get(&v).copied().unwrap_or(v).into(),
        }
    }
}

/// The results of the groups, put into one edit of the first operand.
struct Joined<'a> {
    body: &'a Brep,
    draft: Draft,
    /// The operand's entities a result has put back already.
    placed: BTreeSet<Entity>,
    /// Merges and coincidences of the results, under the ids here.
    merged: Changes,
    report: Report<NoItems>,
}

impl<'a> Joined<'a> {
    fn new(body: &'a Brep) -> Self {
        Self {
            body,
            draft: body.edit(),
            placed: BTreeSet::new(),
            merged: Changes::default(),
            report: Report::empty(0),
        }
    }

    /// The id `x` of a result is put under, where it is one of the operand's that no result before
    /// has put back.
    fn keeps(&mut self, x: Entity) -> bool {
        let own = match x {
            Entity::Region(r) => self.body.region(r).is_some(),
            Entity::Shell(s) => self.body.shell(s).is_some(),
            Entity::Face(f) => self.body.face(f).is_some(),
            Entity::Edge(e) => self.body.edge(e).is_some(),
            Entity::Vertex(v) => self.body.vertex(v).is_some(),
        };
        own && self.placed.insert(x)
    }

    /// Names where the new entity `to` came from: `x`'s origins in `c`, or `x` itself, an entity of
    /// the operand that another result kept.
    fn derive<I: Tracked>(
        &mut self,
        x: I,
        to: I,
        c: &EntityChanges<I>,
    ) -> Result<(), BooleanError> {
        let own = [x.origin()];
        let origins = c.origins(x).map_or(own.as_slice(), Origins::as_slice);
        for &o in origins.iter().filter(|&&o| o != Origin::Free) {
            self.draft.derive(to, o).map_err(|_| defect())?;
        }
        Ok(())
    }

    /// Puts the result `done` of an operation on a part of the operand into the body, and says where
    /// its entities went. The ids of a `foreign` one are another body's: all of it is new here.
    fn put(
        &mut self,
        done: Done<NoItems>,
        foreign: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Moved, BooleanError> {
        let Done {
            body: made,
            changes,
            report,
        } = done;
        let size = made.faces().len() + made.edges().len() + made.vertices().len();
        pay(size as u64, budget, stop)?;
        let full = |_| defect();
        let mut to = Moved::default();
        for r in made.regions() {
            let id = r.id();
            let new = if id == RegionId::OUTSIDE || !foreign && self.keeps(id.into()) {
                if let Some(rec) = self.draft.region_mut(id) {
                    *rec = r.record().clone();
                }
                id
            } else {
                self.draft.add_region(r.is_solid()).map_err(full)?
            };
            to.regions.insert(id, new);
        }
        for v in made.vertices() {
            let id = v.id();
            let new = if !foreign && self.keeps(id.into()) {
                if self.draft.vertex(id).map(scx_brep::Vertex::record) != Some(v.record())
                    && let Some(rec) = self.draft.vertex_mut(id)
                {
                    *rec = v.record().clone();
                }
                id
            } else {
                let new = (self.draft.add_vertex(v.record().clone())).map_err(full)?;
                self.derive(id, new, &changes.vertices)?;
                new
            };
            to.vertices.insert(id, new);
        }
        for e in made.edges() {
            let id = e.id();
            let mut g = e.geometry().clone();
            g.ends = g.ends.map(|v| to.vertices.get(&v).copied().unwrap_or(v));
            let new = if !foreign && self.keeps(id.into()) {
                if self.draft.edge(id).map(scx_brep::Edge::geometry) != Some(&g)
                    && let Some(rec) = self.draft.edge_mut(id)
                {
                    *rec = g;
                }
                id
            } else {
                let new = self.draft.add_edge(g).map_err(full)?;
                self.derive(id, new, &changes.edges)?;
                new
            };
            to.edges.insert(id, new);
        }
        let edge = |to: &Moved, e: EdgeId| to.edges.get(&e).copied().unwrap_or(e);
        for s in made.shells() {
            let id = s.id();
            let mut rec = s.record().clone();
            rec.region = (to.regions.get(&rec.region).copied()).unwrap_or(rec.region);
            rec.wires.iter_mut().for_each(|e| *e = edge(&to, *e));
            rec.lone_vertices
                .iter_mut()
                .for_each(|v| *v = to.vertices.get(v).copied().unwrap_or(*v));
            let new = if !foreign && self.keeps(id.into()) {
                if self.draft.shell(id).map(scx_brep::Shell::record) != Some(&rec)
                    && let Some(old) = self.draft.shell_mut(id)
                {
                    *old = rec;
                }
                id
            } else {
                self.draft.add_shell(rec).map_err(full)?
            };
            to.shells.insert(id, new);
        }
        for f in made.faces() {
            stop.check()?;
            let id = f.id();
            let mut rec = f.record().clone();
            rec.sides = (rec.sides).map(|s| to.shells.get(&s).copied().unwrap_or(s));
            for u in rec.loops.iter_mut().flat_map(|l| &mut l.uses) {
                u.edge = edge(&to, u.edge);
            }
            let new = if !foreign && self.keeps(id.into()) {
                if self.draft.face(id).map(scx_brep::Face::record) != Some(&rec) {
                    self.draft.edit_face(id, |old| *old = rec);
                }
                id
            } else {
                let new = self.draft.add_face(rec).map_err(full)?;
                self.derive(id, new, &changes.faces)?;
                new
            };
            to.faces.insert(id, new);
        }
        // Where more than two faces meet, their order round the edge is the result's.
        for e in made.edges().filter(|e| e.fins().len() > 2) {
            let fins = (e.fins())
                .map(|f| Fin::new(to.faces.get(&f.face).copied().unwrap_or(f.face), f.sense))
                .collect();
            if let Some(adj) = self.draft.adjacency_mut(edge(&to, e.id())) {
                adj.fins = fins;
            }
        }
        self.draft.carry(&made);
        said(&mut self.merged.faces, &changes.faces, &to);
        said(&mut self.merged.edges, &changes.edges, &to);
        said(&mut self.merged.vertices, &changes.vertices, &to);
        for mut w in report.warnings {
            w.entity = to.entity(w.entity);
            self.report.warnings.push(w);
        }
        for mut r in report.raised {
            r.entity = to.entity(r.entity);
            self.report.raised.push(r);
        }
        Ok(to)
    }

    /// The body, with everything of the faces `asked` that no result put back taken out.
    fn finish(
        mut self,
        asked: &BTreeSet<FaceId>,
        operands: &[&Brep],
        cx: &Cx<'_>,
    ) -> Result<Done<NoItems>, BooleanError> {
        let (mut edges, mut shells) = (BTreeSet::new(), BTreeSet::new());
        for &id in asked {
            let Some(f) = self.body.face(id) else {
                continue;
            };
            edges.extend(f.uses().map(|u| u.record().edge));
            shells.extend(f.record().sides);
            if !self.placed.contains(&id.into()) {
                self.draft.remove_face(id);
            }
        }
        // an edge a result kept may end elsewhere now
        let ends = (edges.iter().filter_map(|&e| self.body.edge(e)))
            .flat_map(|e| e.geometry().ends)
            .collect();
        drop_unused(&mut self.draft, edges, ends, shells);
        let (body, mut changes) = self.draft.finish(cx.doc).map_err(|_| defect())?;
        settle(&mut changes.faces, self.merged.faces, |f| {
            body.face(f).is_some()
        });
        settle(&mut changes.edges, self.merged.edges, |e| {
            body.edge(e).is_some()
        });
        settle(&mut changes.vertices, self.merged.vertices, |v| {
            body.vertex(v).is_some()
        });
        // the splits found again with what the merges took in
        let changes = changes.then(Changes::default(), &body, |k| k);
        Ok(Done::new(body, changes, self.report).say_pinched(operands))
    }
}

/// Adds what `of` says of merges and coincidences to `all`, under the ids `to` gives.
fn said<I: Tracked>(all: &mut EntityChanges<I>, of: &EntityChanges<I>, to: &Moved) {
    let at = |x: I| I::of(to.entity(x.into())).unwrap_or(x);
    for m in &of.merged {
        let mut m = m.clone();
        m.survivor = at(m.survivor);
        all.merged.push(m);
    }
    for c in &of.coincident {
        let mut c = *c;
        c.onto = at(c.onto);
        all.coincident.push(c);
    }
}

/// Writes the merges and coincidences `of` into the finished edit's changes `c`.
fn settle<I: Tracked>(c: &mut EntityChanges<I>, of: EntityChanges<I>, live: impl Fn(I) -> bool) {
    let mut gone: BTreeSet<I> = BTreeSet::new();
    for mut m in of.merged {
        // one result may have taken in what another kept
        m.absorbed.retain(|&x| !live(x));
        if let Ok(at) = c.created.binary_search_by(|(x, _)| x.cmp(&m.survivor)) {
            // a survivor that stands here under a new id: what it took in are its origins
            if let Some((_, origins)) = c.created.get_mut(at) {
                let all = (origins.iter().copied())
                    .chain(m.absorbed.iter().map(|x| x.origin()))
                    .chain(m.taken);
                *origins = Origins::new(all.collect());
            }
        } else if live(m.survivor) && !(m.absorbed.is_empty() && m.taken.is_empty()) {
            m.absorbed.retain(|&x| gone.insert(x));
            c.merged.push(m);
        }
    }
    c.merged.sort();
    c.removed.retain(|x| !gone.contains(x));
    c.coincident
        .extend(of.coincident.into_iter().filter(|x| live(x.onto)));
    c.coincident.sort();
    c.coincident.dedup();
}

/// The steps of one operation, each on what the ones before left of its budget.
struct Steps {
    limit: u64,
    budget: Budget,
}

impl Steps {
    /// `a` and `b` combined by `op` the one way.
    fn one(
        &mut self,
        a: &Brep,
        b: &Brep,
        op: BooleanOp,
        across: MergeFaces,
        cx: &mut Cx<'_>,
    ) -> Result<Done<NoItems>, Failed> {
        let limit = self.limit;
        let settings = (cx.settings).with_budget(limit.saturating_sub(self.budget.used()));
        let mut step = Cx::new(cx.doc, &settings, cx.scratch, cx.stop, cx.trace);
        let done = one_way(a, b, op, across, &Incidences::NONE, &mut step).map_err(|mut f| {
            if matches!(f.error, BooleanError::Exhausted { .. }) {
                f.error = BooleanError::Exhausted { limit };
            }
            f
        })?;
        self.budget
            .charge(done.report.work)
            .map_err(|_| steps(BooleanError::Exhausted { limit }))?;
        Ok(done)
    }
}

/// `error` of a step between bodies the caller doesn't have.
fn steps(error: BooleanError) -> Failed {
    Failed {
        error,
        entities: Vec::new(),
    }
}

/// `first` and then `next`, a step on its result.
fn then(first: Done<NoItems>, next: Done<NoItems>) -> Done<NoItems> {
    let changes = first.changes.then(next.changes, &next.body, |k| k);
    let mut report = first.report;
    report.warnings.extend(next.report.warnings);
    report.raised.extend(next.report.raised);
    Done::new(next.body, changes, report)
}

/// The Boolean `op` of `a` and `b`, one of them or both taken apart; `None` where that isn't taken
/// (module docs). `spent` is what [`look`] spent.
///
/// perf: one Boolean for each group of `a` with each of `b`; a union is asked once for each near
/// piece with each of the other operand's, and once more for each that joins.
///
/// # Errors
///
/// Any error of a step, and [`BooleanUnsupported::TouchingPieces`].
pub(crate) fn apart(
    [a, b]: [&Brep; 2],
    found: [Option<&Apart>; 2],
    op: BooleanOp,
    across: MergeFaces,
    spent: u64,
    cx: &mut Cx<'_>,
) -> Option<Result<Done<NoItems>, Failed>> {
    let whole = |x: Option<&Apart>, body: &Brep| {
        x.is_none_or(|x| match op {
            BooleanOp::Union => x.hollows_whole(body, &x.node()),
            _ => x.hollows_whole(body, &x.group),
        })
    };
    if !(whole(found[0], a) && whole(found[1], b)) {
        return None;
    }
    if [a, b].into_iter().any(crate::wires::has_wires)
        || op == BooleanOp::Union && [a, b].into_iter().any(has_sheet)
    {
        return None;
    }
    let limit = cx.settings.budget;
    let mut budget = Budget::new(limit);
    let mut steps = match budget.charge(spent) {
        Ok(()) => Steps { limit, budget },
        Err(_) => return Some(Err(steps(BooleanError::Exhausted { limit }))),
    };
    let made = if op == BooleanOp::Union {
        union(a, b, found, across, &mut steps, cx)
    } else {
        by_groups(a, b, found, op, across, &mut steps, cx)
    };
    Some(match made {
        Ok(mut done) => {
            done.report.work = steps.budget.used();
            Ok(done)
        }
        Err(f) => {
            cx.scratch.note_unreported(steps.budget.used());
            Err(f)
        }
    })
}

/// Whether `body` has a face with no solid on either side.
fn has_sheet(body: &Brep) -> bool {
    body.faces().any(|f| {
        let solid = |s: ShellId| body.shell(s).is_some_and(|s| s.region().is_solid());
        !f.record().sides.into_iter().any(solid)
    })
}

/// The bodies of `body`'s groups, or `body` alone where it is not taken apart. What `body` records as
/// left out goes with the first, where `carries`, and with none else: a result lists it once.
fn bodies<'a>(
    body: &'a Brep,
    found: Option<&Apart>,
    carries: bool,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<Cow<'a, Brep>>, BooleanError> {
    let Some(found) = found else {
        if carries || body.removed().is_empty() {
            return Ok(vec![Cow::Borrowed(body)]);
        }
        let all = body.faces().map(scx_brep::Face::id).collect();
        return Ok(vec![Cow::Owned(part(body, &all, false, budget, cx)?)]);
    };
    (found.groups().iter().enumerate())
        .map(|(i, faces)| part(body, faces, carries && i == 0, budget, cx).map(Cow::Owned))
        .collect()
}

/// A cut or an intersection, group by group.
fn by_groups(
    a: &Brep,
    b: &Brep,
    found: [Option<&Apart>; 2],
    op: BooleanOp,
    across: MergeFaces,
    steps: &mut Steps,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, Failed> {
    // the edit the results are put into has what `a` records
    let of_a = bodies(a, found[0], false, &mut steps.budget, cx).map_err(self::steps)?;
    let mut of_b = bodies(b, found[1], true, &mut steps.budget, cx).map_err(self::steps)?;
    let mut all = Joined::new(a);
    for (i, x) in of_a.iter().enumerate() {
        if i == 1 && !b.removed().is_empty() {
            of_b = bodies(b, found[1], false, &mut steps.budget, cx).map_err(self::steps)?;
        }
        if op == BooleanOp::Intersect {
            for y in &of_b {
                let done = steps.one(x, y, op, across, cx)?;
                (all.put(done, false, &mut steps.budget, cx.stop)).map_err(self::steps)?;
            }
            continue;
        }
        let mut made: Option<Done<NoItems>> = None;
        for y in &of_b {
            let next = match &made {
                None => steps.one(x, y, op, across, cx)?,
                // the first operand of a later step is the step's before, not the caller's
                Some(m) => {
                    (steps.one(&m.body, y, op, across, cx)).map_err(|f| self::steps(f.error))?
                }
            };
            made = Some(match made {
                None => next,
                Some(m) => then(m, next),
            });
        }
        let done = made.ok_or_else(|| self::steps(defect()))?;
        (all.put(done, false, &mut steps.budget, cx.stop)).map_err(self::steps)?;
    }
    let asked = a.faces().map(scx_brep::Face::id).collect();
    all.finish(&asked, &[a, b], cx).map_err(self::steps)
}

/// A body a union is asked of, and the operand it is a part of.
struct Node {
    first: bool,
    faces: BTreeSet<FaceId>,
    body: Brep,
    /// Whether the other operand's box meets it.
    near: bool,
}

/// The nodes of one operand: its near pieces that touch none as one, each that touches another by
/// itself, and the pieces that the other operand's box doesn't meet as one.
fn nodes(
    body: &Brep,
    found: Option<&Apart>,
    first: bool,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<Node>, BooleanError> {
    let Some(found) = found else {
        let one = bodies(body, None, !first, budget, cx)?;
        return Ok(one
            .into_iter()
            .map(|b| Node {
                first,
                faces: body.faces().map(scx_brep::Face::id).collect(),
                body: b.into_owned(),
                near: true,
            })
            .collect());
    };
    let (mut plain, mut far, mut lists) = (BTreeSet::new(), BTreeSet::new(), Vec::new());
    for (faces, at) in found.pieces.iter().zip(found.node()) {
        match at {
            0 => plain.extend(faces),
            1 => far.extend(faces),
            _ => lists.push((faces.clone(), true)),
        }
    }
    let mut out = Vec::with_capacity(lists.len() + 2);
    let lists = [(plain, true), (far, false)].into_iter().chain(lists);
    for (i, (faces, near)) in lists.filter(|(f, _)| !f.is_empty()).enumerate() {
        out.push(Node {
            first,
            // what the operand records as left out goes with one part of it
            body: part(body, &faces, i == 0 && !first, budget, cx)?,
            faces,
            near,
        });
    }
    Ok(out)
}

fn solids(body: &Brep) -> usize {
    body.regions().filter(|r| r.is_solid()).count()
}

/// How many pieces `body` has.
fn count(body: &Brep, stop: &Stop) -> Result<usize, Failed> {
    Ok(pieces(body, stop)
        .map_err(steps)?
        .map_or(1, |found| found.len()))
}

/// The nodes joined to `from`, itself among them, by way of any others.
fn reached(from: usize, joins: &BTreeMap<usize, Vec<usize>>) -> BTreeSet<usize> {
    let (mut out, mut todo) = (BTreeSet::new(), vec![from]);
    while let Some(k) = todo.pop() {
        if out.insert(k) {
            todo.extend(joins.get(&k).into_iter().flatten());
        }
    }
    out
}

/// The union: the nodes that join another's over an area, joined; the others as they are.
fn union(
    a: &Brep,
    b: &Brep,
    found: [Option<&Apart>; 2],
    across: MergeFaces,
    steps: &mut Steps,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, Failed> {
    let coin = a.resolution().zone().mm();
    let mut all_nodes = nodes(a, found[0], true, &mut steps.budget, cx).map_err(self::steps)?;
    all_nodes.extend(nodes(b, found[1], false, &mut steps.budget, cx).map_err(self::steps)?);
    let boxes: Vec<Option<Extent3d>> = all_nodes.iter().map(|n| n.body.bounding_box()).collect();
    let meet = |i: usize, j: usize| match (boxes.get(i), boxes.get(j)) {
        (Some(Some(p)), Some(Some(q))) => !p.are_disjoint(q, coin),
        _ => true,
    };
    // Which of the first operand's nodes joins which of the second's, with their unions; those that
    // only share an edge or a vertex in theirs are looked at once the bodies are known.
    let mut slight: Vec<[usize; 2]> = Vec::new();
    let mut joins: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    let mut held: BTreeMap<[usize; 2], Done<NoItems>> = BTreeMap::new();
    for (i, x) in all_nodes.iter().enumerate().filter(|(_, n)| n.first) {
        for (j, y) in all_nodes.iter().enumerate().filter(|(_, n)| !n.first) {
            pay(1, &mut steps.budget, cx.stop).map_err(self::steps)?;
            if !(x.near && y.near && meet(i, j)) {
                continue;
            }
            let done = steps.one(&x.body, &y.body, BooleanOp::Union, across, cx)?;
            if solids(&done.body) < solids(&x.body) + solids(&y.body) {
                joins.entry(i).or_default().push(j);
                joins.entry(j).or_default().push(i);
            } else if count(&done.body, cx.stop)?
                < count(&x.body, cx.stop)? + count(&y.body, cx.stop)?
            {
                slight.push([i, j]);
            } else {
                continue;
            }
            held.insert([i, j], done);
        }
    }
    // A line or a point the two share is one in the union, as of any two operands, where joining them
    // takes no wall of an operand's own away.
    for [i, j] in slight {
        let [p, q] = [i, j].map(|k| reached(k, &joins));
        if p.contains(&j) {
            continue;
        }
        let mut wall = false;
        for (&m, &n) in p.iter().flat_map(|m| q.iter().map(move |n| (m, n))) {
            pay(1, &mut steps.budget, cx.stop).map_err(self::steps)?;
            let (Some(x), Some(y)) = (all_nodes.get(m), all_nodes.get(n)) else {
                return Err(self::steps(defect()));
            };
            if wall || x.first != y.first || !meet(m, n) {
                continue;
            }
            let both = (steps.one(&x.body, &y.body, BooleanOp::Union, across, cx))
                .map_err(|f| self::steps(f.error))?;
            wall = solids(&both.body) < solids(&x.body) + solids(&y.body);
        }
        if !wall {
            joins.entry(i).or_default().push(j);
            joins.entry(j).or_default().push(i);
        }
    }
    let mut all = Joined::new(a);
    let mut asked: BTreeSet<FaceId> = BTreeSet::new();
    let mut seen: BTreeSet<usize> = BTreeSet::new();
    // What stands in the body: each as made, and whether a union made it.
    let mut standing: Vec<(Brep, bool)> = Vec::new();
    for (i, x) in all_nodes.iter().enumerate() {
        if !seen.insert(i) {
            continue;
        }
        let Some(&j) = joins.get(&i).and_then(|l| l.first()) else {
            if !x.first {
                (all.put(copied(&x.body), true, &mut steps.budget, cx.stop))
                    .map_err(self::steps)?;
            }
            standing.push((x.body.clone(), false));
            continue;
        };
        // `i` is the first operand's: its nodes come first, and each of the second's that joins is
        // reached from one.
        let mut made = held.remove(&[i, j]).ok_or_else(|| self::steps(defect()))?;
        seen.insert(j);
        asked.extend(&x.faces);
        let mut todo: Vec<usize> = [i, j]
            .iter()
            .filter_map(|k| joins.get(k))
            .flatten()
            .copied()
            .collect();
        while let Some(k) = todo.pop() {
            if !seen.insert(k) {
                continue;
            }
            let n = all_nodes.get(k).ok_or_else(|| self::steps(defect()))?;
            let mut next = (steps.one(&made.body, &n.body, BooleanOp::Union, across, cx))
                .map_err(|f| self::steps(f.error))?;
            if n.first {
                asked.extend(&n.faces);
                let one = Operand::from_raw(1);
                next.changes = crate::rejoin::own(next.changes, one, &BTreeMap::new(), true);
            }
            made = then(made, next);
            todo.extend(joins.get(&k).into_iter().flatten());
        }
        made.changes = crate::rejoin::settled(made.changes, &made.body);
        standing.push((made.body.clone(), true));
        (all.put(made, false, &mut steps.budget, cx.stop)).map_err(self::steps)?;
    }
    if closed_in(&standing, &mut steps.budget, cx.stop).map_err(self::steps)? {
        let named = found.into_iter().flatten().next().map(Apart::refusal);
        return Err(self::steps(named.unwrap_or_else(defect)));
    }
    all.finish(&asked, &[a, b], cx).map_err(self::steps)
}

/// `body`, a part of the second operand, as a result of its own.
fn copied(body: &Brep) -> Done<NoItems> {
    let mut changes = Changes::default();
    let one = Operand::from_raw(1);
    let from = |x: Entity| Origins::new(vec![Origin::Operand(one, x)]);
    changes.faces.created = body
        .faces()
        .map(|f| (f.id(), from(f.id().into())))
        .collect();
    changes.edges.created = body
        .edges()
        .map(|e| (e.id(), from(e.id().into())))
        .collect();
    changes.vertices.created = (body.vertices())
        .map(|v| (v.id(), from(v.id().into())))
        .collect();
    Done::new(body.clone(), changes, Report::empty(0))
}

/// Whether a union closed a hollow round another body that stands beside it, or may have: that body
/// would be in the hollow's space, where nothing here puts it.
fn closed_in(
    standing: &[(Brep, bool)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    for (i, (made, _)) in standing.iter().enumerate().filter(|(_, (_, m))| *m) {
        pay(made.faces().len() as u64, budget, stop)?;
        let mut hollows: BTreeMap<RegionId, Extent3d> = BTreeMap::new();
        for f in made.faces() {
            for s in f.record().sides {
                let Some(r) = made.shell(s).map(scx_brep::Shell::region) else {
                    continue;
                };
                if r.is_solid() || r.is_outside() {
                    continue;
                }
                if let Some(b) = f.bounding_box() {
                    (hollows.entry(r.id()).and_modify(|o| *o = o.union(b))).or_insert(b);
                }
            }
        }
        if hollows.is_empty() {
            continue;
        }
        let coin = made.resolution().zone().mm();
        for (_, (other, _)) in standing.iter().enumerate().filter(|(j, _)| *j != i) {
            pay(hollows.len() as u64, budget, stop)?;
            let Some(b) = other.bounding_box() else {
                continue;
            };
            let holds =
                |h: &Extent3d| h.contains_point(b.min(), coin) && h.contains_point(b.max(), coin);
            if !hollows.values().any(holds) {
                continue;
            }
            // Where a corner of it stands off the made body says which space it is in.
            let mut out = false;
            for v in other.vertices() {
                match classify_point(made, v.record().point, budget, stop).map_err(query)? {
                    PointClass::On(_) => {}
                    PointClass::In(r) => {
                        out = r == RegionId::OUTSIDE;
                        break;
                    }
                    // not told: as closed in
                    _ => break,
                }
            }
            if !out {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// Where a result's regions went, and what was said beside it.
pub(crate) type Told<T> = (BTreeMap<RegionId, RegionId>, T);

/// Each group of `body` by itself under `f`, put into one body, and what `f` says beside each
/// result: for an operation that edits one operand, as a split.
///
/// # Errors
///
/// `f`'s.
pub(crate) fn each<T>(
    body: &Brep,
    found: &Apart,
    spent: u64,
    cx: &mut Cx<'_>,
    mut f: impl FnMut(&Brep, &mut Cx<'_>) -> Result<(Done<NoItems>, T), BooleanError>,
) -> Result<(Done<NoItems>, Vec<Told<T>>), BooleanError> {
    let limit = cx.settings.budget;
    cx.own_budget(|budget, cx| {
        budget.charge(spent)?;
        let mut all = Joined::new(body);
        let mut told = Vec::new();
        for x in bodies(body, Some(found), false, budget, cx)? {
            let settings = cx.settings.with_budget(limit.saturating_sub(budget.used()));
            let mut step = Cx::new(cx.doc, &settings, cx.scratch, cx.stop, cx.trace);
            let (done, tells) = f(&x, &mut step).map_err(|e| match e {
                BooleanError::Exhausted { .. } => BooleanError::Exhausted { limit },
                other => other,
            })?;
            budget.charge(done.report.work)?;
            told.push((all.put(done, false, budget, cx.stop)?.regions, tells));
        }
        let asked = body.faces().map(scx_brep::Face::id).collect();
        let mut done = all.finish(&asked, &[body], cx)?;
        done.report.work = budget.used();
        Ok((done, told))
    })
}
