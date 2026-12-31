// Written for solidcorex. Apache-2.0.
//! Flats moved beside a round that runs into the next in an S, no wall between them (#3771).
//!
//! The round has no edge to be taken off to, so the move is the offset of the flats, which keeps such a
//! round on the body ([`crate::blends`]). A round picked with its flat goes with it at its radius, as one
//! that is not: moved apart both slide down the wall that opens, moved together it rolls on the next round.

use std::collections::BTreeSet;

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, FaceId};
use scx_local::{Meter, Motion, Moved};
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
/// Those of the offset; stopped or exhausted.
pub(super) fn s_step(
    body: &Brep,
    faces: &[FaceId],
    by: Motion,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let (read, asks) = cx.own_budget(|budget, cx| {
        let read = crate::blends::read_in_s(body, faces.iter().copied(), budget, cx)?;
        let mut meter = Meter::new(budget, cx.stop);
        let asks = asked(read.as_ref().unwrap_or(body), faces, by, &mut meter)?;
        Ok::<_, OffsetError>((read, asks))
    })?;
    let body = read.as_ref().unwrap_or(body);
    let Some(asks) = asks else {
        return Ok(None);
    };
    Ok(Some(offset_unsaid(body, &asks, Join::Extend, cx)?.kind()))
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
    let mut asks = Vec::new();
    let mut picked: BTreeSet<FaceId> = BTreeSet::new();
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
            // (offset, a picked round takes another radius: the general move's)
            None if round(f) && !matches!(by, Motion::Offset(_)) => {
                picked.insert(f);
            }
            None => return Ok(None),
        }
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
                for v in body.face(r).into_iter().flat_map(|r| r.uses()) {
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
