// Written for solidcorex. Apache-2.0.
//! A boss taken off its support and made a solid of its own (rows `PF10803`, `PF10851`).
//!
//! A concave blend only adds material, so a boss it runs into stays as it is: the blend of the body
//! without the boss, united with the boss. Both are read off the body with no geometry computed. The body
//! without it is the body less the boss's faces, its foot's loop dropped from the support. The boss is its
//! own faces, closed by the support's surface inside that loop. So a boss on a net stays on its net, one
//! that leans or widens is put back as it is and not by the column of its foot, and what is left of its foot
//! is told as pieces of the foot's edges.

use std::collections::BTreeSet;

use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, FaceId, FaceRecord, FaceSide, LoopRecord, RegionId};

use crate::InsertError;
use crate::pole_fault::unfinished;

/// The place on `support` of the one inner loop the boss `faces` meets it along, where the two meet nothing
/// else: every edge of the boss is between two of its faces, or in that loop, every corner has only its
/// edges, and the same material and air lie on both sides of the whole. `None` else.
fn foot(body: &Brep, support: FaceId, faces: &BTreeSet<FaceId>) -> Option<usize> {
    let base = body.face(support)?;
    let shells = |f: scx_brep::Face<'_>| [FaceSide::Front, FaceSide::Back].map(|s| f.shell(s).id());
    let held: BTreeSet<_> = shells(base).into_iter().collect();
    let (mut rim, mut own) = (BTreeSet::new(), BTreeSet::new());
    for &f in faces {
        let face = body.face(f)?;
        if !shells(face).iter().all(|s| held.contains(s)) {
            return None;
        }
        for u in face.uses() {
            let e = u.edge();
            own.insert(e.id());
            for fin in e.fins() {
                if fin.face == support {
                    rim.insert(e.id());
                } else if !faces.contains(&fin.face) {
                    return None;
                }
            }
        }
    }
    for &e in &own {
        for v in body.edge(e)?.ends() {
            if body.vertex(v)?.edges().any(|x| !own.contains(&x.id())) {
                return None;
            }
        }
    }
    let at = base
        .loops()
        .position(|l| l.uses().any(|u| rim.contains(&u.edge().id())))?;
    let l = base.record().loops.get(at)?;
    let whole = l.uses.len() == rim.len() && l.uses.iter().all(|u| rim.contains(&u.edge));
    (whole && l.is_outer(base.surface()) == Some(false) && cap(body, support, at).is_some())
        .then_some(at)
}

/// The support's surface inside its loop `at`, as the face that closes the boss there.
fn cap(body: &Brep, support: FaceId, at: usize) -> Option<FaceRecord> {
    let rec = body.face(support)?.record();
    let turned = rec.loops.get(at)?.uses.iter().rev().map(|u| {
        let mut u = u.clone();
        u.sense = u.sense.reversed();
        u
    });
    let made = FaceRecord::new(
        rec.surface.clone(),
        [rec.sides[1], rec.sides[0]],
        vec![LoopRecord::new(turned.collect())],
    );
    (made.is_bounded_region() == Some(true)).then_some(made)
}

/// Whether the boss `faces` on `support` can be taken off as the module says.
pub(super) fn stands(body: &Brep, support: FaceId, faces: &BTreeSet<FaceId>) -> bool {
    foot(body, support, faces).is_some()
}

/// `body` without the `bosses`, each its support and its faces; `None` where one does not stand so
/// ([`stands`]).
///
/// # Errors
///
/// [`InsertError::Finish`] where what is left is no body.
pub(super) fn without(
    body: &Brep,
    bosses: &[(FaceId, BTreeSet<FaceId>)],
    cx: &Cx<'_>,
) -> Result<Option<(Brep, Changes)>, InsertError> {
    let mut draft = body.edit();
    let mut gone: Vec<(FaceId, usize)> = Vec::new();
    for (support, faces) in bosses {
        let Some(at) = foot(body, *support, faces) else {
            return Ok(None);
        };
        gone.push((*support, at));
        let (mut edges, mut vertices) = (BTreeSet::new(), BTreeSet::new());
        for &f in faces {
            for u in body.face(f).into_iter().flat_map(scx_brep::Face::uses) {
                edges.insert(u.edge().id());
                vertices.extend(u.edge().ends());
            }
            draft.remove_face(f);
        }
        for e in edges {
            draft.remove_edge(e);
        }
        for v in vertices {
            draft.remove_vertex(v);
        }
    }
    // the last loops first, so that the places before them stay
    gone.sort_unstable();
    for &(support, at) in gone.iter().rev() {
        draft.edit_face(support, |f| f.loops.remove(at));
    }
    let done = draft.finish(cx.doc);
    done.map(Some).map_err(unfinished(cx.doc.resolution()))
}

/// The boss `faces` on `support` of `body` as a solid; `None` where it does not stand so ([`stands`]). Its
/// entities keep the body's ids.
///
/// # Errors
///
/// [`InsertError::Finish`] where it is no solid.
pub(super) fn solid(
    body: &Brep,
    support: FaceId,
    faces: &BTreeSet<FaceId>,
    cx: &Cx<'_>,
) -> Result<Option<(Brep, Changes)>, InsertError> {
    let Some(made) = foot(body, support, faces).and_then(|at| cap(body, support, at)) else {
        return Ok(None);
    };
    let sides = made.sides;
    let (mut edges, mut vertices) = (BTreeSet::new(), BTreeSet::new());
    for &f in faces {
        for u in body.face(f).into_iter().flat_map(scx_brep::Face::uses) {
            edges.insert(u.edge().id());
            vertices.extend(u.edge().ends());
        }
    }
    let mut draft = body.edit();
    for f in body.faces().filter(|f| !faces.contains(&f.id())) {
        draft.remove_face(f.id());
    }
    for e in body.edges().filter(|e| !edges.contains(&e.id())) {
        draft.remove_edge(e.id());
    }
    for v in body.vertices().filter(|v| !vertices.contains(&v.id())) {
        draft.remove_vertex(v.id());
    }
    let mut held = BTreeSet::new();
    for s in body.shells() {
        if !sides.contains(&s.id()) {
            draft.remove_shell(s.id());
            continue;
        }
        if s.region().is_solid() {
            held.insert(s.region().id());
        }
        if let Some(rec) = draft.shell_mut(s.id()) {
            rec.wires.clear();
            rec.lone_vertices.clear();
            if !s.region().is_solid() {
                rec.region = RegionId::OUTSIDE;
            }
        }
    }
    for r in body.regions().filter(|r| !r.is_outside()) {
        if !held.contains(&r.id()) {
            draft.remove_region(r.id());
        }
    }
    if draft.add_face(made).is_err() {
        return Ok(None);
    }
    let done = draft.finish(cx.doc);
    done.map(Some).map_err(unfinished(cx.doc.resolution()))
}
