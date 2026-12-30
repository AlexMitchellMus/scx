// Written for solidcorex. Apache-2.0.
//! A blend that takes everything a boss, a post or a peg stands on (row `PF8065`), refused by name
//! ([`KeepError::SupportTaken`]).
//!
//! A blend takes a corner off a solid or fills one; it never parts the solid. Where it takes the whole
//! of what a feature stands on, though, the feature is left as a piece of its own beside the part. The
//! pin counts the solids of a strip's blend and refuses it so (`ChamferUnderBoss`, or as too large).
//!
//! **The proof is the topology's.** Each solid of the result is asked which solid of the body as given
//! it is of. Where the body had more than one, a corner of the piece that is a corner of the body tells;
//! where none does, its faces do: a face that kept its id is that face, a new one names its origins,
//! and the solid is in all of them. Each solid is judged by itself: two pieces of one mean that it came
//! apart, whatever becomes of another. Only pieces that neither tells are judged together, by their
//! number against that of the solids they can be of. No volume is read.
//!
//! Solids that were loose before, and one of them that the blend does not reach, each hold their own
//! faces alone and are not concerned; nor is a feature still held elsewhere, being one solid with
//! the part.
//!
//! perf: PF8065: a result of one solid is counted and no more; one of several has each of its
//! faces' two sides and origins read once. Where the body had several solids too, a piece's corners are
//! held against the body's until one tells.

use std::collections::BTreeSet;

use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, Face, FaceId, FaceSide, Origin, RegionId, Vertex};
use scx_num::budget::{Budget, Stop};

use crate::keep_features::KeepError;
use crate::{BlendAsk, Blended, InsertError};

/// A solid of the result.
#[derive(Default)]
struct Piece {
    /// The solids of the body it can be of.
    of: BTreeSet<RegionId>,
    /// The body's faces it holds something of.
    faces: BTreeSet<FaceId>,
    /// Whether the blend made a face of it.
    made: bool,
}

impl Piece {
    /// Something of the piece is of one of `told`. Nothing is learnt from one that names none of the
    /// solids it can still be of.
    fn narrow(&mut self, told: &BTreeSet<RegionId>) {
        if !self.of.is_disjoint(told) {
            self.of.retain(|r| told.contains(r));
        }
    }
}

/// The solid on one side of `f`; `None` where neither side is solid, or both are.
fn solid_of(f: Face<'_>) -> Option<RegionId> {
    let on = |side| Some(f.shell(side).region()).filter(|r| r.is_solid() && !r.is_outside());
    match (on(FaceSide::Front), on(FaceSide::Back)) {
        (Some(r), None) | (None, Some(r)) => Some(r.id()),
        _ => None,
    }
}

/// Refuses `done`, the blend of `asks` on `body`, where a solid of the body came apart (module docs).
/// The work done.
///
/// # Errors
///
/// [`InsertError::Kept`] naming the feature left loose and the face it stood on; a spent budget and a
/// stop.
pub(crate) fn refused(
    body: &Brep,
    asks: &[BlendAsk],
    done: &Blended,
    cx: &mut Cx<'_>,
) -> Result<u64, InsertError> {
    let made: BTreeSet<FaceId> = crate::room::new_faces(&done.made, &done.corners)
        .into_iter()
        .map(|(f, _)| f)
        .collect();
    let mut budget = cx.budget();
    let out = &done.done.body;
    let read = parted(body, out, &done.done.changes, &made, &mut budget, cx.stop);
    cx.scratch.note_charged(budget.used());
    let Some([loose, part]) = read? else {
        return Ok(budget.used());
    };
    // a pick's own face is what the feature stands on, though all that is left of it is the
    // feature's foot
    let picks = faces_of_picks(body, asks);
    let own: Vec<FaceId> = (loose.difference(&part).copied())
        .filter(|f| !picks.contains(f))
        .collect();
    let feature = if own.is_empty() {
        loose.iter().copied().collect()
    } else {
        own
    };
    taken(body, &picks, feature).map_or(Ok(budget.used()), Err)
}

/// The faces of `body` that a loose piece holds something of, and those of the part it came off, where a
/// solid of `body` is more than one in `out` (module docs). `made` are the blend's own faces.
///
/// # Errors
///
/// A spent budget and a stop.
fn parted(
    body: &Brep,
    out: &Brep,
    changes: &Changes,
    made: &BTreeSet<FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[BTreeSet<FaceId>; 2]>, InsertError> {
    let solids: Vec<RegionId> = out.lumps().collect();
    if solids.len() < 2 {
        return Ok(None);
    }
    let given: BTreeSet<RegionId> = body.lumps().collect();
    let mut pieces: Vec<Piece> = solids
        .iter()
        .map(|_| Piece {
            of: given.clone(),
            ..Piece::default()
        })
        .collect();
    let mut pay = |units: usize| {
        stop.check()?;
        budget.charge(units as u64).map_err(InsertError::Exhausted)
    };
    // a corner first: a step that closes a cut and opens it again joins faces of two solids, and what it
    // names as a face's origin afterwards can be the other solid's
    if given.len() > 1 {
        pay(body.vertices().count())?;
        let corners: Vec<Vertex<'_>> = body.vertices().collect();
        let zone = body.resolution().zone().mm();
        for f in out.faces() {
            let Some(piece) = solid_of(f)
                .and_then(|r| solids.iter().position(|&s| s == r))
                .and_then(|k| pieces.get_mut(k))
            else {
                continue;
            };
            for v in f.uses().map(|u| u.edge().start()) {
                if piece.of.len() < 2 {
                    break;
                }
                pay(corners.len())?;
                let mut there: BTreeSet<RegionId> = BTreeSet::new();
                for c in (corners.iter()).filter(|c| (c.point() - v.point()).length() <= zone) {
                    for e in c.edges() {
                        pay(1)?;
                        let faces = e.fins().filter_map(|x| body.face(x.face));
                        there.extend(faces.filter_map(solid_of));
                    }
                }
                piece.narrow(&there);
            }
        }
    }
    for f in out.faces() {
        pay(1)?;
        let Some(piece) = solid_of(f)
            .and_then(|r| solids.iter().position(|&s| s == r))
            .and_then(|k| pieces.get_mut(k))
        else {
            continue;
        };
        piece.made |= made.contains(&f.id());
        let from: Vec<FaceId> = match changes.faces.origins(f.id()) {
            None => vec![f.id()],
            Some(from) => from
                .iter()
                .filter_map(|o| match *o {
                    Origin::Face(w) => Some(w),
                    _ => None,
                })
                .collect(),
        };
        let from: Vec<Face<'_>> = from.into_iter().filter_map(|w| body.face(w)).collect();
        piece.faces.extend(from.iter().map(|w| w.id()));
        if piece.of.len() > 1 {
            piece.narrow(&from.into_iter().filter_map(solid_of).collect());
        }
    }
    // the pieces that share a solid they can be of, each such set against its solids
    let mut groups: Vec<(BTreeSet<RegionId>, Vec<&Piece>)> = Vec::new();
    for piece in &pieces {
        let (mut of, mut with) = (piece.of.clone(), vec![piece]);
        groups.retain(|(solids, others)| {
            let apart = solids.is_disjoint(&piece.of);
            if !apart {
                of.extend(solids);
                with.extend(others);
            }
            apart
        });
        groups.push((of, with));
    }
    Ok(groups.into_iter().find_map(|(of, mut with)| {
        if of.is_empty() || with.len() <= of.len() {
            return None;
        }
        // the part last: it has the blend's faces, and the most of its own
        with.sort_by_key(|p| (p.made, p.faces.len()));
        Some([with.first()?.faces.clone(), with.last()?.faces.clone()])
    }))
}

/// The faces the picks of `asks` lie between.
fn faces_of_picks(body: &Brep, asks: &[BlendAsk]) -> BTreeSet<FaceId> {
    asks.iter()
        .flat_map(|a| &a.edges)
        .filter_map(|&e| body.edge(e))
        .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
        .collect()
}

/// The refusal of a blend between the faces `picks` of `body`, which takes all that `feature` stands
/// on. The face it stands on is one across its foot: a pick's, where one of those is. `None` for no
/// pick with a face, which no blend is asked with.
fn taken(body: &Brep, picks: &BTreeSet<FaceId>, feature: Vec<FaceId>) -> Option<InsertError> {
    let under: BTreeSet<FaceId> = feature
        .iter()
        .filter_map(|&f| body.face(f))
        .flat_map(|f| {
            f.uses()
                .flat_map(|u| u.edge().fins().map(|x| x.face).collect::<Vec<_>>())
                .collect::<Vec<_>>()
        })
        .filter(|f| !feature.contains(f))
        .collect();
    let support = under
        .intersection(picks)
        .next()
        .or_else(|| under.first())
        .copied();
    // a loose piece of the blend's own faces alone has no face of the body: a pick's names it
    let face = support
        .or_else(|| feature.first().copied())
        .or_else(|| picks.first().copied())?;
    Some(InsertError::Kept {
        face,
        cause: KeepError::SupportTaken { support, feature },
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
mod tests {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};

    use super::*;

    fn block([x, y, z]: [f64; 3], size: [f64; 3]) -> Brep {
        let at = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        let doc = Document::default();
        let mut plain = PlainCx::new();
        scx_make::block(&at, size.map(Length::from_mm), &mut plain.cx(&doc))
            .unwrap()
            .body
    }

    fn both(a: &Brep, b: &Brep, how: BooleanOp) -> (Brep, Changes) {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let done = boolean(a, b, how, &mut plain.cx(&doc)).unwrap();
        // the cut's own faces have no origin in the body, as a blend's have none
        let changes = crate::keep_features::operand_origins(done.changes, |_| Vec::new());
        (done.body, changes)
    }

    fn came_apart(body: &Brep, tools: &Brep) -> (usize, bool) {
        let (out, changes) = both(body, tools, BooleanOp::Subtract);
        let mut budget = Budget::new(1_000_000);
        let read = parted(
            body,
            &out,
            &changes,
            &BTreeSet::new(),
            &mut budget,
            &Stop::new(),
        );
        (out.lumps().count(), read.unwrap().is_some())
    }

    /// Each solid is judged by itself: a bar cut in two came apart, also where the block beside it goes in
    /// the same step and the number of solids stays; a bar and a block that each lose an end did not.
    #[test]
    fn a_solid_is_judged_whatever_becomes_of_another() {
        let bar = block([0.0; 3], [12.0, 2.0, 2.0]);
        let other = block([0.0, 5.0, 0.0], [3.0, 2.0, 2.0]);
        let two = both(&bar, &other, BooleanOp::Union).0;
        assert_eq!(two.lumps().count(), 2);
        let middle = block([5.0, -1.0, -1.0], [2.0, 4.0, 4.0]);
        let all = block([-1.0, 4.0, -1.0], [5.0, 4.0, 4.0]);
        let ends = block([-1.0, -1.0, -1.0], [2.0, 9.0, 4.0]);
        assert_eq!(came_apart(&two, &middle), (3, true));
        let and_gone = both(&middle, &all, BooleanOp::Union).0;
        assert_eq!(came_apart(&two, &and_gone), (2, true));
        assert_eq!(came_apart(&two, &ends), (2, false));
        assert_eq!(came_apart(&bar, &middle), (2, true));
    }
}
