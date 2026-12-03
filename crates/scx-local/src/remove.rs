// Written for solidcorex. Apache-2.0.
//! [`remove_faces`]: faces taken away with the gap left open (research 78 LO2; the pin's
//! `remove_faces` over `p5::remove_faces_notified`, `A/surfaces.rs:2355`). A solid becomes a
//! sheet.
//!
//! **What is built.** One [`Draft`] of the input body, with no copy:
//!
//! 1. the named faces go, with their fins ([`Draft::remove_face`]);
//! 2. an edge only the named faces used goes, and so does a vertex only such edges ended at;
//! 3. every face left becomes a sheet face: both of its sides are put in one shell of the
//!    outside region, one shell for each connected piece (faces that share a vertex), and the
//!    solid and void regions and the shells that bounded them go.
//!
//! **The open edges** are the edges that bounded a named face and a face left: exactly the
//! named faces' boundary with the rest. Each is now used by the faces left alone on one side.
//!
//! **What is kept.** Every face left keeps its surface, loops, edges and pcurves; only its
//! two sides are rewritten, and a face of a body that was a sheet already, whose piece is
//! still the shell it was in, is not written at all.
//!
//! **Flattened whole.** The body is a sheet after the call, every piece of it: a body of
//! several solids loses all of them, not only the one the named faces bounded. The pin's
//! kernel has one body kind at a time and does the same. A body with a wire edge or a lone
//! vertex is [`LocalCause::WireOrVertex`]: the sheet would have to place them.
//!
//! **Why not heal.** The gap is left open on purpose; closing it is `delete_faces` (LO5).

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done, Outcome, Report};
use scx_brep::{
    Brep, Changes, Draft, EdgeId, Face, FaceId, Region, RegionId, Shell, ShellId, ShellRecord,
    VertexId,
};

use crate::error::{LocalCause, LocalDefect, LocalError, LocalRefusal};

/// A local operation has no items to skip: it finishes whole or fails.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NoItems {}

/// The body with faces taken away, and the edges left open.
#[derive(Debug, Clone)]
pub struct Removal {
    /// The sheet (the body, what changed and the work done).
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

/// The sheet of `body` less `faces`, built in `body.edit()`.
///
/// `faces` may list a face twice and in any order. The result is the same for every order.
///
/// # Errors
///
/// - [`LocalRefusal::OtherDocument`] for a body finished under another resolution than
///   `cx.doc`'s, [`LocalRefusal::NoFaces`] for none, [`LocalRefusal::NoFace`] for an id the
///   body does not hold and [`LocalRefusal::EveryFace`] when nothing would be left.
/// - [`LocalCause::WireOrVertex`] for a body with a wire edge or a lone vertex.
/// - A [`LocalDefect`] when the sheet does not finish, or an id table is full.
pub fn remove_faces(body: &Brep, faces: &[FaceId], cx: &mut Cx<'_>) -> Result<Removal, LocalError> {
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
    let mut draft = body.edit();
    let open = open_up(&mut draft, body, &removed)?;
    let (sheet, changes) = draft
        .finish(cx.doc)
        .map_err(|u| LocalError::Defect(LocalDefect::Finish(u.cause)))?;
    Ok(Removal {
        done: Done::new(sheet, changes, Report::empty(0)),
        open,
    })
}

/// Takes `removed` out of `draft` (made from `body`, unwritten) and makes what is left a
/// sheet. The caller has checked that `removed` holds live faces and not all of them.
/// Returns the open edges, ascending.
pub(crate) fn open_up(
    draft: &mut Draft,
    body: &Brep,
    removed: &BTreeSet<FaceId>,
) -> Result<Vec<EdgeId>, LocalError> {
    let wired = body
        .shells()
        .any(|s| s.wires().next().is_some() || s.lone_vertices().next().is_some());
    if wired {
        return Err(LocalError::Unsupported(LocalCause::WireOrVertex));
    }
    // Edges of the removed faces: open when a face left uses them, else gone.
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
    let (mut open, mut orphans) = (Vec::new(), BTreeSet::new());
    for &e in &edges {
        let Some(edge) = body.edge(e) else { continue };
        if edge.fins().any(|fin| !removed.contains(&fin.face)) {
            open.push(e);
        } else {
            orphans.insert(e);
        }
    }
    // A vertex goes when every edge that ends at it goes.
    let mut gone_vertices = BTreeSet::<VertexId>::new();
    for &e in &orphans {
        let Some(edge) = body.edge(e) else { continue };
        for v in edge.ends() {
            let alone = body
                .vertex(v)
                .is_some_and(|v| v.edges().all(|other| orphans.contains(&other.id())));
            if alone {
                gone_vertices.insert(v);
            }
        }
    }

    let pieces = pieces_of(body, removed);
    for &f in removed {
        draft.remove_face(f);
    }
    for &e in &orphans {
        draft.remove_edge(e);
    }
    for &v in &gone_vertices {
        draft.remove_vertex(v);
    }
    flatten(draft, body, &pieces)?;
    Ok(open)
}

/// The faces left, in connected pieces (two faces that share a vertex are one piece), each
/// piece's faces ascending and the pieces by their lowest face.
fn pieces_of(body: &Brep, removed: &BTreeSet<FaceId>) -> Vec<Vec<FaceId>> {
    fn find(root: &mut [usize], mut i: usize) -> usize {
        while let Some(&p) = root.get(i) {
            if p == i {
                break;
            }
            let up = root.get(p).copied().unwrap_or(p);
            if let Some(slot) = root.get_mut(i) {
                *slot = up;
            }
            i = up;
        }
        i
    }
    let kept: Vec<FaceId> = body
        .faces()
        .map(Face::id)
        .filter(|f| !removed.contains(f))
        .collect();
    let mut root: Vec<usize> = (0..kept.len()).collect();
    let mut first: BTreeMap<VertexId, usize> = BTreeMap::new();
    for (i, &f) in kept.iter().enumerate() {
        let Some(face) = body.face(f) else { continue };
        for u in face.uses() {
            let Some(edge) = body.edge(u.record().edge) else {
                continue;
            };
            for v in edge.ends() {
                match first.get(&v) {
                    Some(&j) => {
                        let (a, b) = (find(&mut root, i), find(&mut root, j));
                        if let Some(slot) = root.get_mut(a.max(b)) {
                            *slot = a.min(b);
                        }
                    }
                    None => {
                        first.insert(v, i);
                    }
                }
            }
        }
    }
    let mut by_root: BTreeMap<usize, Vec<FaceId>> = BTreeMap::new();
    for (i, &f) in kept.iter().enumerate() {
        let r = find(&mut root, i);
        by_root.entry(r).or_default().push(f);
    }
    // The root of a piece is its lowest face's index, so the map is in piece order.
    by_root.into_values().collect()
}

/// Puts both sides of every face of each piece in one shell of the outside region, and drops
/// the regions and shells that bounded solids.
fn flatten(draft: &mut Draft, body: &Brep, pieces: &[Vec<FaceId>]) -> Result<(), LocalError> {
    // The shell a sheet face is in already: both sides, and the outside.
    let sheet_shell = |f: FaceId| -> Option<ShellId> {
        let [a, b] = body.face(f)?.record().sides;
        (a == b && body.shell(a)?.region().is_outside()).then_some(a)
    };
    let mut claimed: BTreeMap<ShellId, BTreeSet<usize>> = BTreeMap::new();
    for (i, piece) in pieces.iter().enumerate() {
        for &f in piece {
            if let Some(s) = sheet_shell(f) {
                claimed.entry(s).or_default().insert(i);
            }
        }
    }
    let mut keep: BTreeSet<ShellId> = BTreeSet::new();
    for (i, piece) in pieces.iter().enumerate() {
        let shared = piece.first().and_then(|&f| sheet_shell(f)).filter(|s| {
            piece.iter().all(|&f| sheet_shell(f) == Some(*s))
                && claimed
                    .get(s)
                    .is_some_and(|c| c.len() == 1 && c.contains(&i))
        });
        let shell = if let Some(s) = shared {
            s
        } else {
            let s = draft.add_shell(ShellRecord::new(RegionId::OUTSIDE))?;
            for &f in piece {
                let face = draft
                    .face_mut(f)
                    .ok_or_else(|| scx_brep::Absent { entity: f.into() })?;
                face.sides = [s, s];
            }
            s
        };
        keep.insert(shell);
    }
    for s in body.shells().map(Shell::id) {
        if !keep.contains(&s) {
            draft.remove_shell(s);
        }
    }
    for r in body.regions().map(Region::id) {
        if r != RegionId::OUTSIDE {
            draft.remove_region(r);
        }
    }
    Ok(())
}
