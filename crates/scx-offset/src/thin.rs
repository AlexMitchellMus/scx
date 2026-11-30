// Written for solidcorex. Apache-2.0.
//! Thin pins (research 80 `OF8`): an inward shell of a body with a pin no wider than twice
//! the wall.
//!
//! A pin whose radius the wall reaches holds no cavity: its side's inset collapses, and the
//! offset refuses. The shell is still defined: with the pin's side and caps taken off (the
//! footprint dropped from the face it stands on, [`scx_local::delete_faces`]) the body's
//! offset is the cavity, the face under the pin running on across its footprint as a mitred
//! offset does; the shell is the whole body, the pin left solid, less that cavity.
//!
//! **Certificate.** A pin is taken off only where every point in it lies within the wall of
//! the body's boundary, so no cavity is lost:
//!
//! - its side is one cylinder face whose inset by the wall collapses (radius `r <= |t|`, the
//!   offset's own test, which also proves the material is inside the cylinder);
//! - its other faces are planes bounded by the side alone (the caps);
//! - every other edge of the side lies on one plane face (the base), whose normal is the
//!   cylinder's axis, and none of the pin's faces is open.
//!
//! Then the pin is `{ρ <= r}` between the base plane, across the axis, and the caps: from any
//! point in it the ray straight out from the axis, along which the base plane does not
//! change, leaves the pin within `r` through the side or a cap, both on the body's boundary.
//!
//! The pin's lesson (`thin_features.rs`, solidcore#3353): every pin whose inset collapses is
//! taken off together, before one offset of what is left, never one shell per pin. Not
//! built (Open in research 80 `OF8 as built`): bosses that are not cylinders, pins on curved
//! faces or across a tilted base, pins on an open face, outward shells (an outward wall never
//! collapses a convex pin).

use std::collections::BTreeSet;

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, FaceId};
use scx_local::LocalError;
use scx_num::budget::Budget;
use scx_num::units::Length;
use scx_surface::Surface;

use crate::error::{OffsetError, OffsetFacesError, OffsetSurfaceError};
use crate::faces::offset_surfaces;
use crate::join::{Join, offset_faces};
use crate::shell::{Shelled, by_boolean};

/// How close the base's normal is to the pin's axis (the sine of their angle).
const AXIAL: f64 = 1.0e-9;

/// The faces of every pin of `body` the inward wall `t < 0` collapses (module docs), the
/// sides and their caps, ascending; empty when there is none.
pub(crate) fn thin_pins(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    t: Length,
    cx: &Cx<'_>,
) -> Vec<FaceId> {
    let mut out: BTreeSet<FaceId> = BTreeSet::new();
    for face in body.faces() {
        if let Some(pin) = pin(body, face.id(), opened, t, cx) {
            out.extend(pin);
        }
    }
    out.into_iter().collect()
}

/// The pin whose side is `side` (the side and its caps), when it is one the wall `t`
/// collapses.
fn pin(
    body: &Brep,
    side: FaceId,
    opened: &BTreeSet<FaceId>,
    t: Length,
    cx: &Cx<'_>,
) -> Option<Vec<FaceId>> {
    let face = body.face(side)?;
    let Surface::Cylinder(c) = face.surface() else {
        return None;
    };
    if t.mm() >= 0.0 || opened.contains(&side) {
        return None;
    }
    // The offset's own test: the side's inset collapses (a closed form, no box read).
    let collapses = matches!(
        offset_surfaces(body, &[(side, t)], 0.0, &mut Budget::unlimited(), cx.stop),
        Err(OffsetFacesError::Face {
            cause: OffsetSurfaceError::Collapses { .. },
            ..
        })
    );
    if !collapses {
        return None;
    }
    let axis = c.frame().z().as_vec();
    let mut caps: BTreeSet<FaceId> = BTreeSet::new();
    let mut base: Option<FaceId> = None;
    for u in face.uses() {
        let others: Vec<FaceId> = u
            .edge()
            .fins()
            .map(|f| f.face)
            .filter(|&f| f != side)
            .collect();
        // A seam (both fins on the side) borders nothing else.
        let Some(&n) = others.first() else { continue };
        if others.len() != 1 || opened.contains(&n) {
            return None;
        }
        let neighbour = body.face(n)?;
        let Surface::Plane(pl) = neighbour.surface() else {
            return None;
        };
        let bounded_by_side = neighbour
            .uses()
            .all(|w| w.edge().fins().all(|f| f.face == n || f.face == side));
        if bounded_by_side {
            caps.insert(n);
        } else {
            match base {
                None => base = Some(n),
                Some(b) if b == n => {}
                Some(_) => return None,
            }
            if pl.frame().z().as_vec().cross(axis).length() > AXIAL {
                return None;
            }
        }
    }
    if caps.is_empty() || base.is_none() {
        return None;
    }
    Some(core::iter::once(side).chain(caps).collect())
}

/// The inward shell of `body` by the wall `thickness` with `opened` open, its thin pins
/// ([`thin_pins`]) left solid (module docs): the body less the offset of the body without
/// them. `None` when there is no such pin, or a step refuses (the caller's refusal stands);
/// a stop or an exhausted budget is returned.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`] from any step.
pub(crate) fn shell_without_pins(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    thickness: Length,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Shelled>>, OffsetError> {
    let pins = thin_pins(body, opened, thickness, cx);
    if pins.is_empty() {
        return Ok(None);
    }
    let kept = |e: OffsetError| match e {
        OffsetError::Stopped | OffsetError::Exhausted => Err(e),
        _ => Ok(None),
    };
    let base = match scx_local::delete_faces(body, &pins, cx) {
        Ok(d) => d,
        Err(LocalError::Stopped) => return Err(OffsetError::Stopped),
        Err(_) => return Ok(None),
    };
    let asks: Vec<(FaceId, Length)> = base
        .body
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| !opened.contains(f))
        .map(|f| (f, thickness))
        .collect();
    let other = match offset_faces(&base.body, &asks, Join::Extend, cx) {
        Ok(o) => o,
        Err(e) => return kept(e),
    };
    let work = base.report.work.saturating_add(other.report.work);
    match by_boolean(body, &other, opened, thickness.mm(), work, cx) {
        Ok(done) => Ok(Some(done)),
        Err(e) => kept(e),
    }
}
