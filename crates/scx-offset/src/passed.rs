// Written for solidcorex. Apache-2.0.
//! Features a draft passes whole (the pin's #18252: `offset_faces::passed_features`,
//! `neighbours`, `outward_normal` and `offset_executive::reach::beyond_surface`).
//!
//! A notch through the rim of a side drafted to lean in past it lies wholly in what the draft
//! takes away: the right body is the draft made without it. Its corner with the side has no
//! image (the new surface and the notch's wall share no point there), which the replacement
//! refuses ([`scx_local::DraftRefusal::MissesWall`]). [`passed_features`] finds such features:
//! faces that stay, joined through their edges, one of them sharing an edge with a drafted
//! face, every one of them past that face's new surface on the side away from the material,
//! proved over its box by [`beyond_surface`] (in scx-local, shared with the draft's covered
//! recesses). A face of a surface the proof does not cover (a
//! net, a torus), or a feature only partly past the surface, is not taken.

use std::collections::BTreeMap;

use scx_brep::{Brep, FaceId};
use scx_local::{beyond_surface, outward_normal};
use scx_surface::Surface;

/// The faces of `body` that share an edge with face `f` (not `f`), the pin's `neighbours`.
fn neighbours(body: &Brep, f: FaceId) -> Vec<FaceId> {
    let mut out = Vec::new();
    if let Some(face) = body.face(f) {
        for u in face.uses() {
            for fin in u.edge().fins() {
                if fin.face != f && !out.contains(&fin.face) {
                    out.push(fin.face);
                }
            }
        }
    }
    out
}

/// The features the move of each face onto its surface in `moved` passes whole (module
/// docs), the faces of `excluded` (the blends that follow) never among them; in the order
/// found, each feature's faces from the one beside the moved face outward (the pin's
/// `passed_features`).
pub(crate) fn passed_features(
    body: &Brep,
    moved: &[(FaceId, Surface)],
    excluded: &[FaceId],
) -> Vec<Vec<FaceId>> {
    let tolerance = body.resolution().zone().mm();
    let mut found: Vec<Vec<FaceId>> = Vec::new();
    for (m, surface) in moved {
        let Some((at, outward)) = outward_normal(body, *m) else {
            continue;
        };
        // Each face's proof is made when the walk from the moved face's neighbours reaches
        // it, once: the features are the pin's, which proves every face of the body first.
        let mut proved: BTreeMap<FaceId, bool> = BTreeMap::new();
        let mut beyond = |f: FaceId, found: &[Vec<FaceId>]| -> bool {
            if moved.iter().any(|(g, _)| *g == f)
                || excluded.contains(&f)
                || found.iter().any(|c| c.contains(&f))
            {
                return false;
            }
            // perf: one box proof per face beside a drafted face (and per face joined to one
            // past it), on every draft through scx-offset (PF1748).
            *proved.entry(f).or_insert_with(|| {
                body.face(f)
                    .and_then(scx_brep::Face::bounding_box)
                    .is_some_and(|b| beyond_surface(surface, at, outward, &b, tolerance))
            })
        };
        let beside = neighbours(body, *m);
        // joined through their edges, from those beside the moved face
        let mut seen: Vec<FaceId> = Vec::new();
        for start in body.faces().map(scx_brep::Face::id) {
            if !beside.contains(&start) || seen.contains(&start) || !beyond(start, &found) {
                continue;
            }
            let mut feature = vec![start];
            seen.push(start);
            let mut next = 0;
            while let Some(&f) = feature.get(next) {
                next += 1;
                for g in neighbours(body, f) {
                    if !seen.contains(&g) && beyond(g, &found) {
                        seen.push(g);
                        feature.push(g);
                    }
                }
            }
            found.push(feature);
        }
    }
    found
}
