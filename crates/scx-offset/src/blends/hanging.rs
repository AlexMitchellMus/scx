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

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, Changes, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{Carried, beside, is_foot_shape, rules, unsupported};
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
    // (a rail in many pieces runs along one face)
    let mut along: BTreeSet<FaceId> = BTreeSet::new();
    for u in face.uses() {
        stop.check().map_err(|_| OffsetError::Stopped)?;
        budget.charge(1).map_err(|_| OffsetError::Exhausted)?;
        if rail(face.surface(), u.edge().shape()) {
            along.extend(u.edge().fins().map(|n| n.face).filter(|&g| g != f));
        }
    }
    let planes: Vec<(Point3, Vec3)> = along
        .into_iter()
        .filter_map(|g| b.face(g).and_then(outward_plane))
        .collect();
    opposed(&planes, b.resolution().zone().mm(), (budget, stop))
}

/// Whether two of `planes` (a point, the way out) are one within `tol`, facing opposite ways.
///
/// **Cost.** A unit a pair: each two once.
fn opposed(
    planes: &[(Point3, Vec3)],
    tol: f64,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<bool, OffsetError> {
    let mut rest = planes.iter();
    while let Some(&(p, n)) = rest.next() {
        for &(q, m) in rest.clone() {
            stop.check().map_err(|_| OffsetError::Stopped)?;
            budget.charge(1).map_err(|_| OffsetError::Exhausted)?;
            // read either way, as the two normals differ by the rounding of a tangency
            let off = n.dot(p - q).abs().min(m.dot(p - q).abs());
            if n.dot(m) < 0.0 && n.cross(m).length() <= scx_local::TANGENT_ANGLE && off <= tol {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// Refuses a result that leaves the foot blend of a boss hanging where it did not hang before. The
/// feet read are the blends of `carried` that are feet and those a round of `carried` ends on; `new`
/// holds the faces made again, each with the rounds it stands for.
///
/// # Errors
///
/// [`BlendWhy::Hanging`], naming the foot. Stopped or exhausted.
///
/// **Cost.** A walk of the edges of each carried round, of each cone beside one, and of each foot
/// before and after, and the pairs of planes beside a foot.
pub(super) fn refused(
    body: &Brep,
    carried: &[Carried],
    new: &[(FaceId, Vec<FaceId>)],
    (out, changes): (&Brep, &Changes),
    (budget, stop): (&mut Budget, &Stop),
) -> Result<(), OffsetError> {
    // each face beside the rounds asked once
    let mut asked: BTreeMap<FaceId, bool> = BTreeMap::new();
    for c in carried {
        let around = beside(body, c.face, (&mut *budget, stop))?;
        for f in around.into_iter().chain([c.face]) {
            if !c.supports.contains(&f) && !asked.contains_key(&f) {
                asked.insert(f, is_foot_shape(body, f, (&mut *budget, stop))?);
            }
        }
    }
    let feet: Vec<FaceId> = asked.into_iter().filter(|a| a.1).map(|a| a.0).collect();
    if feet.is_empty() {
        return Ok(());
    }
    let mut made: BTreeMap<FaceId, BTreeSet<FaceId>> = BTreeMap::new();
    for (n, of) in new {
        for f in of {
            stop.check().map_err(|_| OffsetError::Stopped)?;
            budget.charge(1).map_err(|_| OffsetError::Exhausted)?;
            made.entry(*f).or_default().insert(*n);
        }
    }
    for f in feet {
        if hangs(body, f, (&mut *budget, stop))? {
            continue;
        }
        let mut now: BTreeSet<FaceId> = changes.faces.kept(f).into_iter().collect();
        now.extend(made.remove(&f).unwrap_or_default());
        for g in now {
            if hangs(out, g, (&mut *budget, stop))? {
                return Err(unsupported(f, BlendWhy::Hanging));
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Many planes that face one way are compared pair by pair, a unit each: all of it on enough
    /// budget, short of it `Exhausted`, and a stop ends the scan. One facing back is found, on its
    /// plane alone.
    #[test]
    fn the_planes_beside_a_foot_are_compared_on_the_budget() {
        let up = |x: f64| (Point3::new(x, 0.0, 8.0), Vec3::Z);
        let mut planes: Vec<(Point3, Vec3)> = (0..100).map(|i| up(f64::from(i))).collect();
        let go = Stop::new();
        let scan = |planes: &[(Point3, Vec3)], limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let found = opposed(planes, 1e-5, (&mut budget, stop));
            (found, budget.used())
        };
        assert_eq!(scan(&planes, 4950, &go), (Ok(false), 4950));
        for limit in [0, 1, 99, 100, 4949] {
            assert_eq!(scan(&planes, limit, &go).0, Err(OffsetError::Exhausted));
        }
        let halt = Stop::new();
        halt.set();
        assert_eq!(scan(&planes, 4950, &halt), (Err(OffsetError::Stopped), 0));
        planes.push((Point3::new(3.0, 4.0, 7.0), -Vec3::Z));
        assert_eq!(scan(&planes, 10_000, &go).0, Ok(false));
        planes.push((Point3::new(3.0, 4.0, 8.0), -Vec3::Z));
        assert_eq!(scan(&planes, 10_000, &go).0, Ok(true));
    }
}
