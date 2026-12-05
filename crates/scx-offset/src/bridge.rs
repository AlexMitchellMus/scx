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
//! one side of the open plane and touches it: a cylinder, a sphere or a torus read from its
//! stored parameters. Behind the plane (a convex round under the open face) its offset is then
//! at the wall's thickness from the plane or further, everywhere. In front of it (a concave
//! round beside the open face, PF771) its offset comes back through the plane, and the pin
//! ends that wall flat at the round's edge too: the cavity steps square up from the round's
//! offset to the opening. A round that passes through the plane is not bridged, and neither
//! is one on a surface of another kind, whose reach is not read.

use std::collections::BTreeSet;

use scx_boolean::{BooleanOp, Fact, Incidences, boolean_given};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, Entity, FaceId, Operand, Origin};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::error::{OffsetError, OffsetUnsupported, ShellWhy};
use crate::join::Join;
use crate::regions::outward;
use crate::sheets::offset_sheets;
use crate::shell::{Shelled, hollow};
use crate::thicken::{Thicken, thicken};

/// Whether the whole of `s` lies on one side of the plane through `p` with the unit normal
/// `n`, to within `zone`, and touches it: the plane is tangent to `s` along its crest (a
/// convex round under an open face, behind the plane) or its trough (a concave round beside
/// one, in front of it; its offset comes back through the plane, PF771).
fn crests(s: &Surface, p: Point3, n: Vec3, zone: f64) -> bool {
    // The surface's centre's height over the plane, and its half-extent along `n`.
    let (height, reach) = match s {
        // Only a cylinder along the plane has a highest or lowest line.
        Surface::Cylinder(c) => {
            let axis = c.frame().z().as_vec();
            if axis.dot(n).abs() > 1e-12 {
                return false;
            }
            ((c.frame().origin() - p).dot(n), c.radius().mm())
        }
        Surface::Sphere(c) => ((c.frame().origin() - p).dot(n), c.radius().mm()),
        Surface::Torus(c) => {
            let across = c.frame().z().as_vec().cross(n).length();
            (
                (c.frame().origin() - p).dot(n),
                c.major().mm() * across + c.minor().mm(),
            )
        }
        _ => return false,
    };
    (height + reach).abs() <= zone || (height - reach).abs() <= zone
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
/// face is smooth to bridged (module docs). `None` when there is no such face; where there is,
/// the bridge is the route, and its steps' refusals are the shell's.
///
/// # Errors
///
/// The shell with those faces closed ([`hollow`]), each opening's refusal: [`ShellWhy::Opening`]
/// where the ceiling is not there to bridge from, [`OffsetError::Ceiling`],
/// the plug's thicken and replacement, the cut's [`OffsetError::Boolean`].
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
    let mut done = hollow(body, &rest, thickness, Join::Extend, cx)?;
    // The cavity is operand 1 where the shell was a Boolean; each opening's tool is the next.
    for (o, tool) in flat.into_iter().zip(2..) {
        done = opening(
            body,
            done,
            (o, Operand::from_raw(tool)),
            -thickness.mm(),
            cx,
        )?;
    }
    Ok(Some(done))
}

/// `shelled`, the shell of `body` with its face `o` closed, cut through from the cavity's
/// ceiling under `o` to `o`.
///
/// # Errors
///
/// [`ShellWhy::Opening`] where the ceiling is not one plane face at depth `t` facing away
/// from `o`, or its sheet does not keep its loops; each step's own refusal.
fn opening(
    body: &Brep,
    shelled: Done<Shelled>,
    (o, tool): (FaceId, Operand),
    t: f64,
    cx: &mut Cx<'_>,
) -> Result<Done<Shelled>, OffsetError> {
    let missing =
        || OffsetError::Unsupported(OffsetUnsupported::Shell(ShellWhy::Opening { face: o }));
    let (p, n) = body.face(o).and_then(outward).ok_or_else(missing)?;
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
    let (Some(ceiling), None) = (under.next(), under.next()) else {
        return Err(missing());
    };
    let face = shelled.body.face(ceiling).ok_or_else(missing)?;
    let (q, down) = outward(face).ok_or_else(missing)?;
    let depth = (p - q).dot(n);
    if !matches!(face.surface(), Surface::Plane(_)) || (depth - t).abs() > zone || down.dot(n) > 0.0
    {
        return Err(missing());
    }
    // The ceiling as a sheet, its loops' uses in the ceiling's order.
    let sheet = offset_sheets(&shelled.body, &[(ceiling, Length::from_mm(0.0))], zone, cx)
        .map_err(OffsetError::Ceiling)?;
    let bottom = sheet.faces.first().ok_or_else(missing)?.face;
    let plug = thicken(
        &sheet.done.body,
        Thicken::Toward {
            point: p,
            thickness: Length::from_mm(depth),
        },
        Join::Extend,
        cx,
    )?;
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
    let top = made(Entity::Face(bottom)).next().ok_or_else(missing)?;
    // Each side on the ceiling's neighbour there, unless that is smooth to the ceiling.
    let own = sheet.done.body.face(bottom).ok_or_else(missing)?;
    if own.uses().count() != face.uses().count() {
        return Err(missing());
    }
    let mut sides = Vec::new();
    for (u, w) in face.uses().zip(own.uses()) {
        let next = u
            .edge()
            .fins()
            .find(|fin| fin.face != ceiling)
            .and_then(|fin| shelled.body.face(fin.face))
            .ok_or_else(missing)?;
        if crests(next.surface(), q, n, zone) {
            continue;
        }
        if let Some(side) = made(Entity::Edge(w.edge().id())).next() {
            sides.push((side, next.surface().clone()));
        }
    }
    let plug = scx_local::replace_faces(&plug.body, &sides, cx)
        .map_err(OffsetError::Local)?
        .body;
    let facts: Incidences = [
        Fact::FaceOnFace { a: o, b: top },
        Fact::FaceOnFace {
            a: ceiling,
            b: bottom,
        },
    ]
    .into_iter()
    .collect();
    let cut = boolean_given(&shelled.body, &plug, BooleanOp::Subtract, &facts, cx)
        .map_err(OffsetError::Boolean)?;
    scx_boolean::manifold(&cut.body).map_err(OffsetError::Boolean)?;
    let work = shelled.report.work.saturating_add(cut.report.work);
    let changes = shelled.changes.then(cut.changes, &cut.body, |_| tool);
    Ok(Done::new(cut.body, changes, Report::empty(work)))
}
