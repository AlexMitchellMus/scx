// Written for solidcorex. Apache-2.0.
//! A flat open face smooth to a face that stays (#25032): a box open at its top, with the
//! top's edge rounded. The round's offset is nowhere nearer the open plane than the wall is
//! thick, so the cavity's wall never meets it, and the wall ends in a flat face instead: along
//! the smooth edge the cavity goes up to the open plane square to it, and the wall's thickness
//! under the edge is the thickness asked.
//!
//! **How.** The body is shelled with such a face closed, which leaves its offset as the
//! cavity's ceiling, and the opening is cut through from there: the solid between the ceiling
//! and the open plane, each of its sides on the ceiling's neighbour there (the wall's offset,
//! extended as for any open face), or square to the plane where the neighbour is smooth to the
//! ceiling.
//!
//! **Which faces** ([`crests`]). Only where the whole surface of the face that stays lies on
//! the material's side of the open plane and touches it: a cylinder, a sphere or a torus read
//! from its stored parameters. Its offset is then at the wall's thickness from the plane or
//! further, everywhere. A round that passes through the plane is not bridged, and neither is
//! one on a surface of another kind, whose reach is not read.

use std::collections::BTreeSet;

use scx_boolean::{BooleanOp, Fact, Incidences, boolean_given};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, Entity, FaceId, Operand, Origin};
use scx_num::error::ErrorKind;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::error::OffsetError;
use crate::join::Join;
use crate::regions::outward;
use crate::sheets::offset_sheets;
use crate::shell::{Shelled, hollow};
use crate::thicken::{Thicken, thicken};

/// Whether the whole of `s` lies behind the plane through `p` with the unit normal `n`, to
/// within `zone`, and touches it: the plane is tangent to `s` along its crest.
fn crests(s: &Surface, p: Point3, n: Vec3, zone: f64) -> bool {
    let top = match s {
        // Only a cylinder along the plane has a highest line.
        Surface::Cylinder(c) => {
            let axis = c.frame().z().as_vec();
            if axis.dot(n).abs() > 1e-12 {
                return false;
            }
            (c.frame().origin() - p).dot(n) + c.radius().mm()
        }
        Surface::Sphere(c) => (c.frame().origin() - p).dot(n) + c.radius().mm(),
        Surface::Torus(c) => {
            let across = c.frame().z().as_vec().cross(n).length();
            (c.frame().origin() - p).dot(n) + c.major().mm() * across + c.minor().mm()
        }
        _ => return false,
    };
    top.abs() <= zone
}

/// The open faces to bridge: flat, with a neighbour that stays and [`crests`] at its plane.
fn bridged(body: &Brep, opened: &BTreeSet<FaceId>) -> Vec<FaceId> {
    let zone = body.resolution().zone().mm();
    opened
        .iter()
        .copied()
        .filter(|&o| {
            let Some(face) = body.face(o) else {
                return false;
            };
            if !matches!(face.surface(), Surface::Plane(_)) {
                return false;
            }
            let Some((p, n)) = outward(face) else {
                return false;
            };
            face.uses().any(|u| {
                u.edge().fins().any(|fin| {
                    !opened.contains(&fin.face)
                        && body
                            .face(fin.face)
                            .is_some_and(|f| crests(f.surface(), p, n, zone))
                })
            })
        })
        .collect()
}

/// The inward shell of `body` by `thickness` (negative) with its flat open faces that a kept
/// face is smooth to bridged (module docs). `None` when there is no such face or a step
/// refuses, and the caller's refusal stands.
///
/// # Errors
///
/// A stop or an exhausted budget from any step.
pub(crate) fn shell_bridged(
    body: &Brep,
    open: &[FaceId],
    thickness: Length,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Shelled>>, OffsetError> {
    let opened: BTreeSet<FaceId> = open.iter().copied().collect();
    let flat = bridged(body, &opened);
    if flat.is_empty() {
        return Ok(None);
    }
    let rest: Vec<FaceId> = open.iter().copied().filter(|f| !flat.contains(f)).collect();
    let mut done = match hollow(body, &rest, thickness, Join::Extend, cx) {
        Ok(done) => done,
        Err(e @ (OffsetError::Stopped | OffsetError::Exhausted)) => return Err(e),
        Err(_) => return Ok(None),
    };
    // The cavity is operand 1 where the shell was a Boolean; each opening's tool is the next.
    for (o, tool) in flat.into_iter().zip(2..) {
        done = match opening(
            body,
            done,
            (o, Operand::from_raw(tool)),
            -thickness.mm(),
            cx,
        ) {
            Some(Ok(done)) => done,
            Some(Err(e)) if e.kind() == ErrorKind::Cancelled => return Err(e),
            _ => return Ok(None),
        };
    }
    Ok(Some(done))
}

/// `shelled`, the shell of `body` with its face `o` closed, cut through from the cavity's
/// ceiling under `o` to `o`. `None` where the ceiling is not one plane face.
fn opening(
    body: &Brep,
    shelled: Done<Shelled>,
    (o, tool): (FaceId, Operand),
    t: f64,
    cx: &mut Cx<'_>,
) -> Option<Result<Done<Shelled>, OffsetError>> {
    let (p, n) = outward(body.face(o)?)?;
    let zone = body.resolution().zone().mm();
    let mut under = shelled
        .changes
        .faces
        .created
        .iter()
        .filter(|(_, from)| {
            // Written directly, or kept from the cavity (operand 1) by the Boolean.
            from.contains(Origin::Offset(Entity::Face(o)))
                || from.contains(Origin::Operand(Operand::from_raw(1), Entity::Face(o)))
        })
        .map(|&(f, _)| f);
    let (ceiling, None) = (under.next()?, under.next()) else {
        return None;
    };
    let face = shelled.body.face(ceiling)?;
    let (q, down) = outward(face)?;
    let depth = (p - q).dot(n);
    if !matches!(face.surface(), Surface::Plane(_)) || (depth - t).abs() > zone || down.dot(n) > 0.0
    {
        return None;
    }
    // The ceiling as a sheet, its loops' uses in the ceiling's order.
    let sheet = offset_sheets(&shelled.body, &[(ceiling, Length::from_mm(0.0))], zone, cx).ok()?;
    let bottom = sheet.faces.first()?.face;
    let plug = match thicken(
        &sheet.done.body,
        Thicken::Toward {
            point: p,
            thickness: Length::from_mm(depth),
        },
        Join::Extend,
        cx,
    ) {
        Ok(plug) => plug,
        Err(e) => return Some(Err(e)),
    };
    let made = |from: Entity| {
        plug.changes
            .faces
            .created
            .iter()
            .filter(move |(_, o)| match from {
                Entity::Face(_) => o.contains(Origin::Offset(from)),
                _ => o.contains(Origin::Edge(match from {
                    Entity::Edge(e) => e,
                    _ => return false,
                })),
            })
            .map(|&(f, _)| f)
    };
    let top = made(Entity::Face(bottom)).next()?;
    // Each side on the ceiling's neighbour there, unless that is smooth to the ceiling.
    let own = sheet.done.body.face(bottom)?;
    if own.uses().count() != face.uses().count() {
        return None;
    }
    let mut sides = Vec::new();
    for (u, w) in face.uses().zip(own.uses()) {
        let next = u
            .edge()
            .fins()
            .find(|fin| fin.face != ceiling)
            .and_then(|fin| shelled.body.face(fin.face))?;
        if crests(next.surface(), q, n, zone) {
            continue;
        }
        if let Some(side) = made(Entity::Edge(w.edge().id())).next() {
            sides.push((side, next.surface().clone()));
        }
    }
    let plug = match scx_local::replace_faces(&plug.body, &sides, cx) {
        Ok(plug) => plug.body,
        Err(e) => return Some(Err(OffsetError::Local(e))),
    };
    let facts: Incidences = [
        Fact::FaceOnFace { a: o, b: top },
        Fact::FaceOnFace {
            a: ceiling,
            b: bottom,
        },
    ]
    .into_iter()
    .collect();
    let cut = match boolean_given(&shelled.body, &plug, BooleanOp::Subtract, &facts, cx) {
        Ok(cut) => cut,
        Err(e) => return Some(Err(OffsetError::Boolean(e))),
    };
    if let Err(e) = scx_boolean::manifold(&cut.body) {
        return Some(Err(OffsetError::Boolean(e)));
    }
    let work = shelled.report.work.saturating_add(cut.report.work);
    let changes = shelled.changes.then(cut.changes, &cut.body, |_| tool);
    Some(Ok(Done::new(cut.body, changes, Report::empty(work))))
}
