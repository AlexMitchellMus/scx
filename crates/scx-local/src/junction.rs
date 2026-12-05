// Written for solidcorex. Apache-2.0.
//! A round junction or a crossing pair taken off by its neighbours: the pin's
//! `solidcore-ops/src/trim.rs` `remove_round_junction` and
//! `remove_feature_with_crossing_patches`, both `remove_extended_feature` over its feature
//! executive (`blend/feature_executive.rs`, `add_feature` with `ExtendSurface`, then
//! `do_defeature`).
//!
//! Each states the pin's preconditions as typed refusals, then runs
//! [`delete_faces`](crate::delete_faces), the one deletion:
//! - the faces are one connected group ([`DeleteRefusal::Disconnected`]: the pin's feature
//!   grows from the first face and is refused when it falls short of the selection);
//! - their boundary has one loop for a round junction, two for a crossing pair
//!   ([`DeleteRefusal::LoopCount`], the pin's `boundary_count`).
//!
//! The pin then removes the rims between its patches and the faces they extend
//! (`remove_patch_rims`); scx's closures grow the neighbours in place, so there are no such
//! rims. The pin's crossing pair also asks that the patches were trimmed at their crossing
//! (`trimmed_crossing_base_patches`); scx closes two rims whose extended supports cross by one
//! ring closure ([`delete_faces`](crate::delete_faces), PF1112), and refuses typed where it
//! does not close.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, FaceId, VertexId};

use crate::delete::{DeleteRefusal, Deleted, delete_faces};
use crate::error::{LocalError, LocalRefusal};
use crate::replace::absent;

/// `body` less the rolling-ball faces `faces` of one round junction, its single boundary loop
/// closed by the neighbours running on (module docs; the pin's `remove_round_junction`).
///
/// # Errors
///
/// [`LocalRefusal::NoFaces`] and [`LocalRefusal::NoFace`] for an empty selection or a face not
/// in `body`; [`DeleteRefusal::RepeatedFace`], [`DeleteRefusal::Disconnected`] and
/// [`DeleteRefusal::LoopCount`] (want 1); then those of [`delete_faces`](crate::delete_faces).
pub fn remove_round_junction(
    body: &Brep,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Done<Deleted>, LocalError> {
    remove_extended(body, faces, 1, cx)
}

/// `body` less the connected feature `faces` whose two boundary loops close by neighbours whose
/// extensions cross (module docs; the pin's `remove_feature_with_crossing_patches`).
///
/// # Errors
///
/// As [`remove_round_junction`], with [`DeleteRefusal::LoopCount`] (want 2).
pub fn remove_crossing_pair(
    body: &Brep,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Done<Deleted>, LocalError> {
    remove_extended(body, faces, 2, cx)
}

/// The pin's `remove_extended_feature`: its preconditions, then the deletion.
fn remove_extended(
    body: &Brep,
    faces: &[FaceId],
    loops: usize,
    cx: &mut Cx<'_>,
) -> Result<Done<Deleted>, LocalError> {
    let Some(&first) = faces.iter().min() else {
        return Err(LocalRefusal::NoFaces.into());
    };
    let mut picked = BTreeSet::new();
    for &f in faces {
        if body.face(f).is_none() {
            return Err(LocalRefusal::NoFace(f).into());
        }
        if !picked.insert(f) {
            return Err(DeleteRefusal::RepeatedFace { face: f }.into());
        }
    }
    let joined = joined_from(body, &picked, first)?;
    if let Some(&face) = picked.difference(&joined).next() {
        return Err(DeleteRefusal::Disconnected { face }.into());
    }
    let got = boundary_loops(body, &picked)?;
    if got != loops {
        return Err(DeleteRefusal::LoopCount { want: loops, got }.into());
    }
    delete_faces(body, faces, cx)
}

/// The faces of `group` reached from `seed` across edges both of whose sides are in `group`.
fn joined_from(
    body: &Brep,
    group: &BTreeSet<FaceId>,
    seed: FaceId,
) -> Result<BTreeSet<FaceId>, LocalError> {
    let mut reached = BTreeSet::from([seed]);
    let mut todo = vec![seed];
    while let Some(f) = todo.pop() {
        let face = body.face(f).ok_or_else(|| absent(f.into()))?;
        for u in face.uses() {
            let e = u.record().edge;
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            for fin in edge.fins() {
                if group.contains(&fin.face) && reached.insert(fin.face) {
                    todo.push(fin.face);
                }
            }
        }
    }
    Ok(reached)
}

/// The number of loops of the boundary of `group`: its edges with a side off the group, in
/// chains joined at their vertices. An edge inside the group (a seam, or between two of its
/// faces) is not on the boundary.
fn boundary_loops(body: &Brep, group: &BTreeSet<FaceId>) -> Result<usize, LocalError> {
    fn root(parent: &mut BTreeMap<VertexId, VertexId>, v: VertexId) -> VertexId {
        let mut r = v;
        while let Some(&p) = parent.get(&r) {
            if p == r {
                break;
            }
            r = p;
        }
        parent.insert(v, r);
        r
    }
    // Union-find over the boundary edges' vertices.
    let mut parent: BTreeMap<VertexId, VertexId> = BTreeMap::new();
    let mut seen = BTreeSet::new();
    for &f in group {
        let face = body.face(f).ok_or_else(|| absent(f.into()))?;
        for u in face.uses() {
            let e = u.record().edge;
            if !seen.insert(e) {
                continue;
            }
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            if edge.fins().all(|fin| group.contains(&fin.face)) {
                continue;
            }
            let [a, b] = edge.ends();
            parent.entry(a).or_insert(a);
            parent.entry(b).or_insert(b);
            let (ra, rb) = (root(&mut parent, a), root(&mut parent, b));
            if ra != rb {
                parent.insert(ra.max(rb), ra.min(rb));
            }
        }
    }
    let vertices: Vec<VertexId> = parent.keys().copied().collect();
    let roots: BTreeSet<VertexId> = vertices.into_iter().map(|v| root(&mut parent, v)).collect();
    Ok(roots.len())
}
