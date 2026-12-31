// Written for solidcorex. Apache-2.0.
//! Flats moved beside a round that runs into the next in an S, no wall between them (#3771).
//!
//! The round has no edge to be taken off to, so the move is the offset of the flats, which keeps such a
//! round on the body ([`crate::blends`]). A round picked with its flat goes with it at its radius, as one
//! that is not: moved apart both slide down the wall that opens, moved together it rolls on the next round.
//! Each face moved along its own normal ([`Motion::Offset`]), a round picked without the one it runs into
//! would part from that; as beside a wall, where it would part from the wall, that is refused by name.

use std::collections::BTreeSet;

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, FaceId};
use scx_local::{LocalError, Meter, Motion, MoveRefusal, Moved};
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

use crate::error::OffsetError;
use crate::join::{Join, offset_unsaid};
use crate::thin::outward_plane;

/// The move `by` of `faces`, flats and rounds beside them, where one of the flats rests on a round of an S;
/// `None` for any other pick.
///
/// **Cost.** A step for each use of a picked flat and of a round beside it.
///
/// # Errors
///
/// Those of the offset; [`MoveRefusal::TouchesBlend`] for a round that would part from the one it runs into;
/// stopped or exhausted.
pub(super) fn s_step(
    body: &Brep,
    faces: &[FaceId],
    by: Motion,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    // a turned flat makes no S
    if !matches!(by, Motion::Offset(_)) && by.translation().is_none() {
        return Ok(None);
    }
    let mut budget = cx.budget();
    let read = crate::blends::read_in_s(body, faces.iter().copied(), &mut budget, cx)?;
    let body = read.as_ref().unwrap_or(body);
    let before = budget.used();
    let asks = asked(body, faces, by, &mut Meter::new(&mut budget, cx.stop));
    cx.scratch.note_charged(budget.used() - before);
    let Some(asks) = asks? else {
        return Ok(None);
    };
    let made = cx.metered(&mut budget, |cx| {
        offset_unsaid(body, &asks, Join::Extend, cx)
    })?;
    Ok(Some(made.kind()))
}

/// The flats of [`s_step`] with how far each goes out of the material.
fn asked(
    body: &Brep,
    faces: &[FaceId],
    by: Motion,
    meter: &mut Meter<'_>,
) -> Result<Option<Vec<(FaceId, Length)>>, OffsetError> {
    // how far a flat with this normal goes out of the material
    let out = |n: Vec3| match by {
        Motion::Offset(d) => Some(d),
        _ => by.translation().map(|t| Length::from_mm(n.dot(t))),
    };
    let along = matches!(by, Motion::Offset(d) if d.mm() != 0.0);
    let mut asks = Vec::new();
    let mut picked: BTreeSet<FaceId> = BTreeSet::new();
    let mut others = false;
    let round = |f: FaceId| {
        let s = body.face(f).map(scx_brep::Face::surface);
        matches!(s, Some(Surface::Cylinder(_) | Surface::Torus(_)))
    };
    for &f in faces {
        meter.spend(1).map_err(OffsetError::of_read)?;
        match body.face(f).and_then(outward_plane) {
            Some((_, n)) => match out(n) {
                Some(d) => asks.push((f, d)),
                None => return Ok(None),
            },
            None if round(f) => {
                picked.insert(f);
            }
            None => others = true,
        }
    }
    if along {
        for &r in &picked {
            for u in body.face(r).into_iter().flat_map(scx_brep::Face::uses) {
                meter.spend(1).map_err(OffsetError::of_read)?;
                for far in u.edge().fins().map(|n| n.face) {
                    if far == r || !round(far) || picked.contains(&far) {
                        continue;
                    }
                    let s = scx_local::s_joint(body, r, far, meter);
                    if s.map_err(OffsetError::of_read)?.is_some() {
                        let torn = MoveRefusal::TouchesBlend { faces: vec![r] };
                        return Err(OffsetError::Local(LocalError::from(torn)));
                    }
                }
            }
        }
    }
    // (offset, a round picked goes the general move's way)
    if others || matches!(by, Motion::Offset(_)) && !picked.is_empty() {
        return Ok(None);
    }
    let flats: BTreeSet<FaceId> = asks.iter().map(|a| a.0).collect();
    // the rounds of an S beside a picked flat, and the pairs read
    let mut near: BTreeSet<FaceId> = BTreeSet::new();
    let mut read: BTreeSet<[FaceId; 3]> = BTreeSet::new();
    for &flat in &flats {
        let Some(face) = body.face(flat) else {
            continue;
        };
        for u in face.uses() {
            meter.spend(1).map_err(OffsetError::of_read)?;
            for r in u.edge().fins().map(|n| n.face).filter(|&r| round(r)) {
                for v in body.face(r).into_iter().flat_map(scx_brep::Face::uses) {
                    meter.spend(1).map_err(OffsetError::of_read)?;
                    for far in v.edge().fins().map(|n| n.face) {
                        if far == r || !round(far) || !read.insert([flat, r, far]) {
                            continue;
                        }
                        let s = scx_local::s_joint(body, r, far, meter);
                        let s = s.map_err(OffsetError::of_read)?;
                        if s.is_some_and(|s| s.rests_on(face).is_some()) {
                            near.insert(r);
                        }
                    }
                }
            }
        }
    }
    let ours = !near.is_empty() && picked.is_subset(&near);
    Ok(ours.then_some(asks))
}
