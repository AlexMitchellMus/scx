// Written for solidcorex. Apache-2.0.
//! [`remove_faces`]: faces taken away with the gap left open (research 78 LO2; the pin's
//! `remove_faces` over `p5::remove_faces_notified`, `A/surfaces.rs:2355`, and its
//! `DeleteFace` with region nesting, `brep::p3::delete_face` and the batch
//! `delete_faces_batch`).
//!
//! **What is built.** One [`Draft`] of the input body, with no copy:
//!
//! 1. the named faces go, with their fins ([`Draft::remove_face`]);
//! 2. an edge only the named faces used goes, unless [`remove_faces_keeping`] was asked to
//!    keep it as a wire edge, and so does a vertex only such edges ended at;
//! 3. the regions on the two sides of each named face become one region, as the pin's
//!    `DeleteFace` merges them: the outside where it is one of them, else the lowest; it is
//!    solid when both were. So a solid opened to the outside joins the outside and its faces
//!    left become sheet faces, while a wall between two solid cells goes and the two cells
//!    become one solid;
//! 4. each shell splits into its connected pieces (faces that share an edge or a vertex,
//!    the two sides of a face in one region, wires and lone vertices at their vertices), and
//!    the shells of regions merged are joined where a face between them went.
//!
//! **The open edges** are the edges that bounded a named face and a face left: exactly the
//! named faces' boundary with the rest. Each is now used by the faces left alone on one side.
//!
//! **What is kept.** Every face left keeps its surface, loops, edges and pcurves; only the
//! shells of its two sides may change, and each piece keeps the lowest shell it was in that no
//! other piece took, so a shell that is still what it was is not rewritten. A solid that no
//! named face bounded is left as it is, and so are the body's wires and lone vertices.
//!
//! **Difference from the pin: one void.** Two void regions that a face left parts are made
//! one too, so the face becomes a sheet face: a cavity whose solid was opened to the outside
//! is a closed sheet in the outside, not a void region in the outside, as the pin leaves it.
//! The space is the same; one void region is the form this crate's sheets take. A region is
//! merged whole: a region with two outer shells (a build gives each lump its own region) is
//! one region on both.
//!
//! **Why not heal.** The gap is left open on purpose; closing it is `delete_faces` (LO5).

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done, Outcome, Report};
use scx_brep::{
    Brep, Changes, Draft, EdgeId, Face, FaceId, FaceRecord, FaceSide, Region, RegionId, Shell,
    ShellId, ShellRecord, VertexId,
};

use crate::error::{LocalDefect, LocalError, LocalRefusal};

/// A local operation has no items to skip: it finishes whole or fails.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NoItems {}

/// The body with faces taken away, and the edges left open.
#[derive(Debug, Clone)]
pub struct Removal {
    /// The body, what changed and the work done.
    pub done: Done<NoItems>,
    /// The open edges, ascending: the edges that bounded both a removed face and a face left.
    pub open: Vec<EdgeId>,
}

impl Outcome for Removal {
    fn body(&self) -> &Brep {
        &self.done.body
    }

    fn changes(&self) -> Cow<'_, Changes> {
        Cow::Borrowed(&self.done.changes)
    }

    fn into_body(self) -> Brep {
        self.done.body
    }
}

/// `body` less `faces`, built in `body.edit()`: [`remove_faces_keeping`] with no wire kept.
///
/// # Errors
///
/// Those of [`remove_faces_keeping`].
pub fn remove_faces(body: &Brep, faces: &[FaceId], cx: &mut Cx<'_>) -> Result<Removal, LocalError> {
    remove_faces_keeping(body, faces, &[], cx)
}

/// `body` less `faces` (module docs), the edges of `wires` that only the removed faces used
/// kept as wire edges; built in `body.edit()`.
///
/// `faces` and `wires` may list an id twice and in any order. The result is the same for
/// every order. An edge of `wires` that a face left still uses stays as it is.
///
/// # Errors
///
/// - [`LocalRefusal::OtherDocument`] for a body finished under another resolution than
///   `cx.doc`'s, [`LocalRefusal::NoFaces`] for none, [`LocalRefusal::NoFace`] for an id the
///   body does not hold, [`LocalRefusal::EveryFace`] when nothing would be left and
///   [`LocalRefusal::NoEdge`] for a wire the body does not hold.
/// - A [`LocalDefect`] when the body does not finish, or an id table is full.
pub fn remove_faces_keeping(
    body: &Brep,
    faces: &[FaceId],
    wires: &[EdgeId],
    cx: &mut Cx<'_>,
) -> Result<Removal, LocalError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(LocalError::Refused(LocalRefusal::OtherDocument));
    }
    if faces.is_empty() {
        return Err(LocalError::Refused(LocalRefusal::NoFaces));
    }
    let mut removed = BTreeSet::new();
    for &f in faces {
        if body.face(f).is_none() {
            return Err(LocalError::Refused(LocalRefusal::NoFace(f)));
        }
        removed.insert(f);
    }
    if removed.len() == body.faces().len() {
        return Err(LocalError::Refused(LocalRefusal::EveryFace));
    }
    let mut keep = BTreeSet::new();
    for &e in wires {
        if body.edge(e).is_none() {
            return Err(LocalError::Refused(LocalRefusal::NoEdge(e)));
        }
        keep.insert(e);
    }
    let mut draft = body.edit();
    let open = open_up(&mut draft, body, &removed, &keep)?;
    let (out, changes) = draft
        .finish(cx.doc)
        .map_err(|u| LocalError::Defect(LocalDefect::Finish(u.cause)))?;
    Ok(Removal {
        done: Done::new(out, changes, Report::empty(0)),
        open,
    })
}

/// Takes `removed` out of `draft` (made from `body`, unwritten), keeps the edges of `keep`
/// they alone used as wires, merges the regions they parted and splits the shells into their
/// pieces. The caller has checked that `removed` holds live faces and not all of them.
/// Returns the open edges, ascending.
pub(crate) fn open_up(
    draft: &mut Draft,
    body: &Brep,
    removed: &BTreeSet<FaceId>,
    keep: &BTreeSet<EdgeId>,
) -> Result<Vec<EdgeId>, LocalError> {
    // Edges of the removed faces: open when a face left uses them, else a wire or gone.
    let mut edges = BTreeSet::new();
    for &f in removed {
        if let Some(face) = body.face(f) {
            edges.extend(
                face.record()
                    .loops
                    .iter()
                    .flat_map(|l| &l.uses)
                    .map(|u| u.edge),
            );
        }
    }
    let (mut open, mut wired, mut gone) = (Vec::new(), Vec::new(), BTreeSet::new());
    for &e in &edges {
        let Some(edge) = body.edge(e) else { continue };
        if edge.fins().any(|fin| !removed.contains(&fin.face)) {
            open.push(e);
        } else if keep.contains(&e) {
            wired.push(e);
        } else {
            gone.insert(e);
        }
    }
    // A vertex goes when every edge that ends at it goes.
    let mut gone_vertices = BTreeSet::<VertexId>::new();
    for &e in &gone {
        let Some(edge) = body.edge(e) else { continue };
        for v in edge.ends() {
            let alone = body
                .vertex(v)
                .is_some_and(|v| v.edges().all(|other| gone.contains(&other.id())));
            if alone {
                gone_vertices.insert(v);
            }
        }
    }

    let regions = Regions::merged(body, removed);
    for &f in removed {
        draft.remove_face(f);
    }
    for &e in &gone {
        draft.remove_edge(e);
    }
    for &v in &gone_vertices {
        draft.remove_vertex(v);
    }
    reshell(draft, body, removed, &wired, &regions)?;
    Ok(open)
}

/// Disjoint sets over `0..n`, each named by its lowest member.
struct Sets(Vec<usize>);

impl Sets {
    fn new(n: usize) -> Self {
        Self((0..n).collect())
    }

    fn root(&mut self, mut i: usize) -> usize {
        while let Some(&p) = self.0.get(i) {
            if p == i {
                break;
            }
            let up = self.0.get(p).copied().unwrap_or(p);
            if let Some(slot) = self.0.get_mut(i) {
                *slot = up;
            }
            i = up;
        }
        i
    }

    /// Joins the sets of `a` and `b`; whether they were apart.
    fn join(&mut self, a: usize, b: usize) -> bool {
        let (ra, rb) = (self.root(a), self.root(b));
        if ra == rb {
            return false;
        }
        if let Some(slot) = self.0.get_mut(ra.max(rb)) {
            *slot = ra.min(rb);
        }
        true
    }
}

/// The body's regions merged across the removed faces: each region's survivor, and whether
/// each survivor is solid.
pub(crate) struct Regions {
    to: BTreeMap<RegionId, RegionId>,
    solid: BTreeMap<RegionId, bool>,
}

impl Regions {
    /// The regions on the two sides of each removed face are one; so, repeatedly, are two
    /// void regions on the two sides of a face left. The survivor of each set is the outside
    /// where it holds it, else its lowest region; it is solid when every region of the set
    /// was.
    pub(crate) fn merged(body: &Brep, removed: &BTreeSet<FaceId>) -> Self {
        // In id order, so the outside is first and each set's root its lowest region.
        let ids: Vec<RegionId> = body.regions().map(Region::id).collect();
        let at: BTreeMap<RegionId, usize> = ids.iter().enumerate().map(|(i, &r)| (r, i)).collect();
        let region_at = |s: ShellId| {
            body.shell(s)
                .and_then(|s| at.get(&s.record().region).copied())
        };
        let sides = |f: &Face<'_>| {
            let [a, b] = f.record().sides;
            Some((region_at(a)?, region_at(b)?))
        };
        let mut sets = Sets::new(ids.len());
        for face in body.faces().filter(|f| removed.contains(&f.id())) {
            if let Some((a, b)) = sides(&face) {
                sets.join(a, b);
            }
        }
        loop {
            let mut void = vec![false; ids.len()];
            for (i, r) in body.regions().enumerate() {
                if !r.is_solid() {
                    let root = sets.root(i);
                    if let Some(slot) = void.get_mut(root) {
                        *slot = true;
                    }
                }
            }
            let mut joined = false;
            for face in body.faces().filter(|f| !removed.contains(&f.id())) {
                if let Some((a, b)) = sides(&face) {
                    let (ra, rb) = (sets.root(a), sets.root(b));
                    let both_void = void.get(ra).copied().unwrap_or(false)
                        && void.get(rb).copied().unwrap_or(false);
                    if both_void {
                        joined |= sets.join(ra, rb);
                    }
                }
            }
            if !joined {
                break;
            }
        }
        let (mut to, mut solid) = (BTreeMap::new(), BTreeMap::new());
        for (i, r) in body.regions().enumerate() {
            let root = sets.root(i);
            let Some(&survivor) = ids.get(root) else {
                continue;
            };
            to.insert(r.id(), survivor);
            *solid.entry(survivor).or_insert(true) &= r.is_solid();
        }
        Self { to, solid }
    }

    fn of(&self, r: RegionId) -> RegionId {
        self.to.get(&r).copied().unwrap_or(r)
    }
}

/// The reads [`reshell`] makes, from a finished body or from a draft whose closure is built
/// (`delete`'s loops left open, PF2132).
pub(crate) trait Topo {
    /// The live shells in id order, with their records.
    fn shells_in(&self) -> Vec<(ShellId, &ShellRecord)>;
    /// The shell `s`'s record.
    fn shell_in(&self, s: ShellId) -> Option<&ShellRecord>;
    /// The live faces in id order, with their records.
    fn faces_in(&self) -> Vec<(FaceId, &FaceRecord)>;
    /// The face `f`'s record.
    fn face_in(&self, f: FaceId) -> Option<&FaceRecord>;
    /// The edge `e`'s ends.
    fn ends_in(&self, e: EdgeId) -> Option<[VertexId; 2]>;
    /// The face of the edge `e`'s first fin.
    fn fin_face_in(&self, e: EdgeId) -> Option<FaceId>;
    /// The live regions in id order, and whether each is solid.
    fn regions_in(&self) -> Vec<(RegionId, bool)>;
}

impl Topo for Brep {
    fn shells_in(&self) -> Vec<(ShellId, &ShellRecord)> {
        self.shells().map(|s| (s.id(), s.record())).collect()
    }
    fn shell_in(&self, s: ShellId) -> Option<&ShellRecord> {
        self.shell(s).map(Shell::record)
    }
    fn faces_in(&self) -> Vec<(FaceId, &FaceRecord)> {
        self.faces().map(|f| (f.id(), f.record())).collect()
    }
    fn face_in(&self, f: FaceId) -> Option<&FaceRecord> {
        self.face(f).map(Face::record)
    }
    fn ends_in(&self, e: EdgeId) -> Option<[VertexId; 2]> {
        self.edge(e).map(scx_brep::Edge::ends)
    }
    fn fin_face_in(&self, e: EdgeId) -> Option<FaceId> {
        self.edge(e)?.fins().next().map(|f| f.face)
    }
    fn regions_in(&self) -> Vec<(RegionId, bool)> {
        self.regions().map(|r| (r.id(), r.is_solid())).collect()
    }
}

impl Topo for Draft {
    fn shells_in(&self) -> Vec<(ShellId, &ShellRecord)> {
        self.shells().map(|s| (s.id(), s.record())).collect()
    }
    fn shell_in(&self, s: ShellId) -> Option<&ShellRecord> {
        self.shell(s).map(Shell::record)
    }
    fn faces_in(&self) -> Vec<(FaceId, &FaceRecord)> {
        self.faces().map(|f| (f.id(), f.record())).collect()
    }
    fn face_in(&self, f: FaceId) -> Option<&FaceRecord> {
        self.face(f).map(Face::record)
    }
    fn ends_in(&self, e: EdgeId) -> Option<[VertexId; 2]> {
        self.edge(e).map(scx_brep::Edge::ends)
    }
    fn fin_face_in(&self, e: EdgeId) -> Option<FaceId> {
        self.edge(e)?.fins().next().map(|f| f.face)
    }
    fn regions_in(&self) -> Vec<(RegionId, bool)> {
        self.regions().map(|r| (r.id(), r.is_solid())).collect()
    }
}

/// A piece of a shell: one side of a face left, a wire edge or a lone vertex.
#[derive(Clone, Copy)]
enum Piece {
    Side(FaceId, FaceSide),
    Wire(EdgeId),
    Lone(VertexId),
}

/// What joins two pieces of one shell group: a face (its two sides), an edge or a vertex.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Key {
    Face(FaceId),
    Edge(EdgeId),
    Vertex(VertexId),
}

/// Gives every piece left its shell: the shells joined across a face whose two sides are now
/// one region are one group, and each group splits into its connected pieces. Each piece
/// keeps the lowest shell it was in that no earlier piece took, so a shell that is still
/// what it was is not rewritten. The regions merged away go, and the survivors are solid or
/// void as merged.
fn reshell(
    draft: &mut Draft,
    body: &Brep,
    removed: &BTreeSet<FaceId>,
    wired: &[EdgeId],
    regions: &Regions,
) -> Result<(), LocalError> {
    let plan = shells_of(body, removed, wired, regions)?;
    write_shells(draft, plan)
}

/// [`reshell`] read from `draft` itself, whose faces are those left, its closures built: the
/// regions as `regions` merged them (a deletion with loops left open, PF2132).
pub(crate) fn reshell_draft(draft: &mut Draft, regions: &Regions) -> Result<(), LocalError> {
    let plan = shells_of(&*draft, &BTreeSet::new(), &[], regions)?;
    write_shells(draft, plan)
}

/// A shell [`reshell`] writes: the old one it reuses (else a new one), its record and the
/// face sides on it.
type NewShell = (Option<ShellId>, ShellRecord, Vec<(FaceId, FaceSide)>);

/// What [`reshell`] writes.
struct NewShells {
    /// Each shell.
    shells: Vec<NewShell>,
    /// The shells read.
    old: Vec<ShellId>,
    /// The regions read: id, whether solid, whether it survives and whether it is solid now.
    regions: Vec<(RegionId, bool, bool, Option<bool>)>,
}

/// The shells [`reshell`] gives the pieces of `t` less `removed`, read only.
fn shells_of<T: Topo>(
    t: &T,
    removed: &BTreeSet<FaceId>,
    wired: &[EdgeId],
    regions: &Regions,
) -> Result<NewShells, LocalError> {
    let all = t.shells_in();
    let shells: Vec<ShellId> = all.iter().map(|s| s.0).collect();
    let at: BTreeMap<ShellId, usize> = shells.iter().enumerate().map(|(i, &s)| (s, i)).collect();
    let region_of = |s: ShellId| t.shell_in(s).map(|s| regions.of(s.region));
    let mut groups = Sets::new(shells.len());
    let faces = t.faces_in();
    for (_, face) in &faces {
        let [a, b] = face.sides;
        if region_of(a) == region_of(b)
            && let (Some(&i), Some(&j)) = (at.get(&a), at.get(&b))
        {
            groups.join(i, j);
        }
    }

    // Each piece, with its old shell (none for a new wire).
    let mut pieces: Vec<(Piece, Option<ShellId>)> = Vec::new();
    for (f, face) in faces.iter().filter(|f| !removed.contains(&f.0)) {
        for side in FaceSide::BOTH {
            pieces.push((Piece::Side(*f, side), Some(face.side(side))));
        }
    }
    for (id, rec) in &all {
        pieces.extend(rec.wires.iter().map(|&e| (Piece::Wire(e), Some(*id))));
        pieces.extend(
            rec.lone_vertices
                .iter()
                .map(|&v| (Piece::Lone(v), Some(*id))),
        );
    }
    pieces.extend(wired.iter().map(|&e| (Piece::Wire(e), None)));

    // A new wire is in the group of the removed faces it bounded (one region on both sides).
    let wire_shell = |e: EdgeId| Some(t.face_in(t.fin_face_in(e)?)?.sides[0]);
    let mut group_of = |piece: Piece, old: Option<ShellId>| {
        let s = match (piece, old) {
            (_, Some(s)) => Some(s),
            (Piece::Wire(e), None) => wire_shell(e),
            _ => None,
        }?;
        Some((groups.root(*at.get(&s)?), s))
    };
    let mut links = Sets::new(pieces.len());
    let mut first: BTreeMap<(usize, Key), usize> = BTreeMap::new();
    let mut home: Vec<Option<ShellId>> = Vec::with_capacity(pieces.len());
    for (i, &(piece, old)) in pieces.iter().enumerate() {
        let Some((group, shell)) = group_of(piece, old) else {
            // Every piece was read from the body: a face's side, a shell's wire or lone
            // vertex, or an edge of a removed face.
            let entity = match piece {
                Piece::Side(f, _) => f.into(),
                Piece::Wire(e) => e.into(),
                Piece::Lone(v) => v.into(),
            };
            return Err(LocalDefect::Absent(scx_brep::Absent { entity }).into());
        };
        home.push(Some(shell));
        for key in keys(t, piece) {
            match first.get(&(group, key)) {
                Some(&j) => {
                    links.join(i, j);
                }
                None => {
                    first.insert((group, key), i);
                }
            }
        }
    }

    // The pieces of each shell, by their lowest piece.
    let mut parts: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for i in 0..pieces.len() {
        parts.entry(links.root(i)).or_default().push(i);
    }
    let mut claimed: BTreeSet<ShellId> = BTreeSet::new();
    let mut bounded: BTreeSet<RegionId> = BTreeSet::new();
    let mut out = Vec::new();
    for members in parts.values() {
        let olds: BTreeSet<ShellId> = members
            .iter()
            .filter_map(|&i| pieces.get(i).and_then(|p| p.1))
            .collect();
        let Some(region) = members
            .first()
            .and_then(|&i| home.get(i).copied().flatten())
            .and_then(region_of)
        else {
            continue;
        };
        bounded.insert(region);
        let mut rec = ShellRecord::new(region);
        let mut sides = Vec::new();
        for &i in members {
            match pieces.get(i).map(|p| p.0) {
                Some(Piece::Wire(e)) => rec.wires.push(e),
                Some(Piece::Lone(v)) => rec.lone_vertices.push(v),
                Some(Piece::Side(f, side)) => sides.push((f, side)),
                None => {}
            }
        }
        let reuse = olds.iter().copied().find(|s| !claimed.contains(s));
        if let Some(s) = reuse {
            claimed.insert(s);
        }
        out.push((reuse, rec, sides));
    }
    let regions = t
        .regions_in()
        .into_iter()
        .map(|(id, solid)| {
            let survives =
                regions.of(id) == id && (id == RegionId::OUTSIDE || bounded.contains(&id));
            (id, solid, survives, regions.solid.get(&id).copied())
        })
        .collect();
    Ok(NewShells {
        shells: out,
        old: shells,
        regions,
    })
}

/// Writes `plan` into `draft`: what [`shells_of`] read.
fn write_shells(draft: &mut Draft, plan: NewShells) -> Result<(), LocalError> {
    let mut claimed: BTreeSet<ShellId> = BTreeSet::new();
    let mut sides: BTreeMap<FaceId, [ShellId; 2]> = BTreeMap::new();
    for (reuse, rec, members) in plan.shells {
        let shell = if let Some(s) = reuse {
            if draft.shell(s).map(Shell::record) != Some(&rec) {
                *draft
                    .shell_mut(s)
                    .ok_or_else(|| scx_brep::Absent { entity: s.into() })? = rec;
            }
            s
        } else {
            draft.add_shell(rec)?
        };
        claimed.insert(shell);
        for (f, side) in members {
            let slot = sides.entry(f).or_insert([shell; 2]);
            if let Some(at) = slot.get_mut(side as usize) {
                *at = shell;
            }
        }
    }
    for (f, want) in sides {
        if draft
            .face(f)
            .is_some_and(|face| face.record().sides != want)
        {
            draft
                .face_mut(f)
                .ok_or_else(|| scx_brep::Absent { entity: f.into() })?
                .sides = want;
        }
    }
    for &s in &plan.old {
        if !claimed.contains(&s) {
            draft.remove_shell(s);
        }
    }
    for (id, was, survives, now) in plan.regions {
        if !survives {
            draft.remove_region(id);
        } else if let Some(solid) = now
            && solid != was
        {
            draft
                .region_mut(id)
                .ok_or_else(|| scx_brep::Absent { entity: id.into() })?
                .solid = solid;
        }
    }
    Ok(())
}

/// What joins `piece` to the others of its group.
fn keys<T: Topo>(t: &T, piece: Piece) -> Vec<Key> {
    let edge_keys = |e: EdgeId| {
        let ends = t.ends_in(e);
        core::iter::once(Key::Edge(e)).chain(ends.into_iter().flatten().map(Key::Vertex))
    };
    match piece {
        Piece::Side(f, _) => {
            let mut keys = vec![Key::Face(f)];
            if let Some(face) = t.face_in(f) {
                for u in face.loops.iter().flat_map(|l| &l.uses) {
                    keys.extend(edge_keys(u.edge));
                }
            }
            keys
        }
        Piece::Wire(e) => edge_keys(e).collect(),
        Piece::Lone(v) => vec![Key::Vertex(v)],
    }
}
