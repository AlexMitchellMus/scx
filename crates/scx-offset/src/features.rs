// Written for solidcorex. Apache-2.0.
//! The feature split (row `PF1277`, rulings 12-06 "PF1277 feature split"): an inward closed
//! shell whose offset changes topology because a pocket's grown walls break through the
//! body's own offset (a hole close to a rim, rig 19692).
//!
//! **Why it holds.** A body with pockets is `A \ B`: `A` is the body with the pockets filled,
//! `B` is the material they take away. A point lies at least the wall inside `A \ B` exactly
//! when it lies at least the wall inside `A` and at least the wall away from `B`, so the
//! eroded body is `erode(A) \ dilate(B)`. The joins match the offset's: a pocket's concave
//! edges in the body (its floor's) are convex edges of `B`, which `B`'s outward offset joins
//! sharp as the body's inward offset does; its rim's convex edges are where `A`'s moved face
//! meets `B`'s moved walls, as in the body's offset. `A`'s own edges keep their sides. So the cavity is `A`'s
//! inward offset less `B`'s outward offset, both by `offset_faces` with the shell's join, and
//! the shell is the body less the cavity, by the Boolean. No face is offset by a distance
//! other than the wall, and no new constant is used.
//!
//! **The pockets.** A pocket is the faces reached across one loop of a face `F`, flooding
//! without crossing `F`. It counts only when every edge it shares with the rest of the body
//! lies on that loop, every such edge is convex along its whole length (the pocket opens
//! through `F`; a boss's rim is concave), something of the body stays beside `F`, and the
//! pocket's deletion closes: it drops that loop from `F` (`scx_local`'s loop drop). A piece
//! whose deletion refuses (the rest of a body beyond its rim) is not a pocket. `B` is the union of each pocket's material: the body with that pocket alone
//! deleted, less the body, by the Boolean. Each is grown alone and taken off the cavity in
//! turn, so grown pockets that run into each other (six holes on a ring) need no union of
//! their own.
//!
//! **Where.** It is tried only where the shell's offset refuses with `TopologyChanges` and
//! the shell's other routes declined. Only a closed shell (no open face) takes this route.
//! Bodies that build today keep their route. A step that refuses returns `None`, and the
//! caller's refusal stands. The pin resolves the same bodies by merging its raw offset with
//! itself (`SmMerge::PiecewiseMerge`). That self-merge is the route not taken here: it is
//! row PF1491.

use std::collections::BTreeSet;

use scx_bodyq::{ConvexAlong, convex_along};
use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, FaceId};
use scx_local::LocalError;
use scx_num::budget::Budget;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::units::Length;

use crate::error::OffsetError;
use crate::join::{Join, offset_faces_by};
use crate::shell::{Shelled, solid_boolean};

/// The faces of each pocket of `body` (module docs); empty where there is none.
pub(crate) fn pockets(body: &Brep, cx: &Cx<'_>) -> Vec<Vec<FaceId>> {
    let mut found: Vec<Vec<FaceId>> = Vec::new();
    let mut budget = Budget::unlimited();
    let mut taken: BTreeSet<FaceId> = BTreeSet::new();
    let total = body.faces().len();
    for f in body.faces() {
        let fid = f.id();
        if taken.contains(&fid) {
            continue;
        }
        let loops = f.loops().count();
        for lp in f.loops() {
            let rim: BTreeSet<_> = lp.uses().map(|u| u.edge().id()).collect();
            let mut seeds: Vec<FaceId> = Vec::new();
            for u in lp.uses() {
                for x in u.edge().fins() {
                    if x.face != fid {
                        seeds.push(x.face);
                    }
                }
            }
            if seeds.is_empty() || seeds.iter().any(|s| taken.contains(s)) {
                continue;
            }
            // Flood from across the loop without crossing `F`.
            let mut piece: BTreeSet<FaceId> = seeds.iter().copied().collect();
            let mut stack = seeds;
            let mut bounded = true;
            while let Some(g) = stack.pop() {
                let Some(gf) = body.face(g) else {
                    bounded = false;
                    break;
                };
                for u in gf.uses() {
                    let e = u.edge();
                    for x in e.fins() {
                        if x.face == fid {
                            // An edge shared with `F` must lie on this loop.
                            bounded &= rim.contains(&e.id());
                        } else if piece.insert(x.face) {
                            stack.push(x.face);
                        }
                    }
                }
            }
            // Something of the body stays beside `F`: another loop of it, or another face.
            let stays = loops > 1 || piece.len() + 1 < total;
            if !bounded || !stays || piece.contains(&fid) {
                continue;
            }
            let opens = rim.iter().all(|&e| {
                matches!(
                    convex_along(body, e, EFF_ZERO_RAD, &mut budget, cx.stop),
                    Ok(ConvexAlong::Convex)
                )
            });
            if opens {
                taken.extend(piece.iter().copied());
                found.push(piece.into_iter().collect());
            }
        }
    }
    found
}

/// The inward closed shell of `body` by the wall `thickness` (negative), built as the body
/// less `A`'s inward offset less `B`'s outward offset (module docs). `None` where the body has
/// no pocket, a face is open, or a step refuses (the caller's refusal stands). A stop or an
/// exhausted budget is returned.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`] from any step.
pub(crate) fn shell_by_features(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    thickness: Length,
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Shelled>>, OffsetError> {
    if thickness.mm() >= 0.0 || !opened.is_empty() {
        return Ok(None);
    }
    let kept = |e: OffsetError| match e {
        OffsetError::Stopped | OffsetError::Exhausted => Err(e),
        _ => Ok(None),
    };
    let pieces = pockets(body, cx);
    let delete = |faces: &[FaceId], cx: &mut Cx<'_>| match scx_local::delete_faces(body, faces, cx)
    {
        Ok(d) => Ok(Some(d)),
        Err(LocalError::Stopped) => Err(OffsetError::Stopped),
        Err(_) => Ok(None),
    };
    // Each pocket's deletion alone, kept for its material; a piece whose deletion refuses is
    // not a pocket.
    let mut alone = Vec::new();
    for piece in pieces {
        if let Some(one) = delete(&piece, cx)? {
            alone.push((piece, one));
        }
    }
    if alone.is_empty() {
        return Ok(None);
    }
    let all_faces: Vec<FaceId> = alone.iter().flat_map(|(p, _)| p.iter().copied()).collect();
    let Some(filled) = delete(&all_faces, cx)? else {
        return Ok(None);
    };
    let a = filled.body;
    let mut work = filled.report.work;
    // perf: per pocket a deletion, a Boolean, an offset and a Boolean, and one offset of `A`
    // and a Boolean for the shell, against the one offset and one Boolean of the shell's own
    // route; taken only where that route refused (`TopologyChanges`).
    let a_asks: Vec<(FaceId, Length)> = a.faces().map(|f| (f.id(), thickness)).collect();
    let inner = match offset_faces_by(&a, &a_asks, join, cx) {
        Ok(o) => o,
        Err(e) => return kept(e),
    };
    let inner = match crate::apex::capped(&a, &a_asks, join, inner, cx) {
        Ok(o) => o,
        Err(e) => return kept(e),
    };
    work = work.saturating_add(inner.report.work);
    let mut cavity = inner.body;
    let out = Length::from_mm(-thickness.mm());
    // Each pocket grown alone: grown pockets may run into each other, which their union
    // (taken here as one subtraction after another) settles.
    for (_, one) in alone {
        work = work.saturating_add(one.report.work);
        let b = match solid_boolean(&one.body, body, BooleanOp::Subtract, cx) {
            Ok(d) => d,
            Err(e) => return kept(OffsetError::Boolean(e)),
        };
        work = work.saturating_add(b.report.work);
        let b_asks: Vec<(FaceId, Length)> = b.body.faces().map(|f| (f.id(), out)).collect();
        let grown = match offset_faces_by(&b.body, &b_asks, join, cx) {
            Ok(o) => o,
            Err(e) => return kept(e),
        };
        let grown = match crate::apex::capped(&b.body, &b_asks, join, grown, cx) {
            Ok(o) => o,
            Err(e) => return kept(e),
        };
        work = work.saturating_add(grown.report.work);
        cavity = match solid_boolean(&cavity, &grown.body, BooleanOp::Subtract, cx) {
            Ok(d) => {
                work = work.saturating_add(d.report.work);
                d.body
            }
            Err(e) => return kept(OffsetError::Boolean(e)),
        };
    }
    let done = match solid_boolean(body, &cavity, BooleanOp::Subtract, cx) {
        Ok(d) => d,
        Err(e) => return kept(OffsetError::Boolean(e)),
    };
    Ok(Some(Done::new(
        done.body,
        done.changes,
        Report::empty(work.saturating_add(done.report.work)),
    )))
}
