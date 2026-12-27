// Written for solidcorex. Apache-2.0.
//! The foot of a boss left hanging (row PF10364, the pin's `hanging_feet`, #39443 and #41009). A
//! plate's rounded corner can come off from under the foot blend of a boss that runs over it, and
//! go back where its side moves to, with the foot staying on. The new round takes the plate away
//! from under the foot and does not cut the foot: it is left whole, with an underside of its own on
//! the plate's plane, where the part made in that place has it cut by the corner.
//!
//! Read off the result's faces, as the cuts of a round are ([`super::cuts::held`]): what the blend
//! leaves under a foot is known only once it is made. It stands until such a foot comes off with
//! its corner and goes back last.

use std::collections::BTreeSet;

use scx_brep::{Brep, Changes, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{Carried, is_foot_shape, neighbours, rules, unsupported};
use crate::error::{BlendWhy, OffsetError};
use crate::thin::outward_plane;

/// Whether `edge` runs along the blend `round` where it touches a face: a rail of a cylinder or a
/// torus, or a circle of a cone square to its axis (a chamfer's side). Any edge of a net, whose
/// rails are not told from its form.
fn rail(round: &Surface, edge: &EdgeShape) -> bool {
    match (round, edge) {
        (
            Surface::Cone(cone),
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            },
        ) => {
            let (n, axis) = (c.frame().z().as_vec(), cone.frame().z().as_vec());
            n.cross(axis).length() <= scx_local::TANGENT_ANGLE
        }
        (Surface::Nurbs(_) | Surface::Procedural(_), _) => true,
        _ => rules(round, edge),
    }
}

/// Whether the foot blend `f` of `b` hangs over an edge of what it stands on: along its rails it
/// has two planes that are one, facing opposite ways, the plate and its own underside.
fn hangs(b: &Brep, f: FaceId, (budget, stop): (&mut Budget, &Stop)) -> Result<bool, OffsetError> {
    let Some(face) = b.face(f) else {
        return Ok(false);
    };
    let tol = b.resolution().zone().mm();
    let mut planes: Vec<(Point3, Vec3)> = Vec::new();
    for u in face.uses() {
        stop.check().map_err(|_| OffsetError::Stopped)?;
        budget.charge(1).map_err(|_| OffsetError::Exhausted)?;
        if !rail(face.surface(), u.edge().shape()) {
            continue;
        }
        for n in u.edge().fins().filter(|n| n.face != f) {
            planes.extend(b.face(n.face).and_then(outward_plane));
        }
    }
    let against = |&(p, n): &(Point3, Vec3)| {
        planes.iter().any(|&(q, m)| {
            n.dot(m) < 0.0
                && n.cross(m).length() <= scx_local::TANGENT_ANGLE
                && n.dot(p - q).abs() <= tol
        })
    };
    Ok(planes.iter().any(against))
}

/// Refuses a result that leaves the foot blend of a boss hanging where it did not hang before. The
/// feet read are the blends of `carried` that are feet and those a round of `carried` ends on; `new`
/// holds the faces made again, each with the rounds it stands for.
///
/// # Errors
///
/// [`BlendWhy::Hanging`], naming the foot. Stopped or exhausted.
///
/// **Cost.** A walk of the edges of each carried round, and of each foot before and after.
pub(super) fn refused(
    body: &Brep,
    carried: &[Carried],
    new: &[(FaceId, Vec<FaceId>)],
    (out, changes): (&Brep, &Changes),
    (budget, stop): (&mut Budget, &Stop),
) -> Result<(), OffsetError> {
    let mut feet: BTreeSet<FaceId> = BTreeSet::new();
    for c in carried {
        for f in neighbours(body, c.face).chain([c.face]) {
            stop.check().map_err(|_| OffsetError::Stopped)?;
            budget.charge(1).map_err(|_| OffsetError::Exhausted)?;
            if !c.supports.contains(&f) && is_foot_shape(body, f) {
                feet.insert(f);
            }
        }
    }
    for f in feet {
        if hangs(body, f, (&mut *budget, stop))? {
            continue;
        }
        let made = new.iter().filter(|(_, of)| of.contains(&f)).map(|n| n.0);
        let now: BTreeSet<FaceId> = changes.faces.kept(f).into_iter().chain(made).collect();
        for g in now {
            if hangs(out, g, (&mut *budget, stop))? {
                return Err(unsupported(f, BlendWhy::Hanging));
            }
        }
    }
    Ok(())
}
