// Written for solidcorex. Apache-2.0.
//! A gap whose cycles each close by themselves, a cone at one of them (row `PF11984`): the wall of a
//! hole under its chamfer or countersink, where the cone comes to its point before it reaches what the
//! wall ended on.
//!
//! The two neighbours never meet: the cone's side ends at the point, and the flat face the hole came
//! out through lies beyond it. So the cone runs on to its point ([`extended::pole`]), and the flat
//! face covers the loop it loses. Between two cones, each has its own point.
//!
//! **What is decided, not tried**, before the plan is touched:
//! - each cycle is a whole hole loop of a plane, or one closed circle on a cone that is a hole's,
//!   its outward side towards its axis, narrowing into the gap. A boss's cone run to its point
//!   would hang loose;
//! - the closures keep clear of each other. What a cone adds lies in the hull of its rim and its
//!   point. That hull stands behind each plane, on the material's side, and two cones are parted by
//!   the plane square to one's axis at its point; each by more than the tolerance.
//!
//! A cone that reaches the plane before its point meets it, and is the ring's ([`super::ring`]).
//! Other faces in the way are the gate's to name, as for every closure.

use std::collections::BTreeMap;

use scx_brep::op::Cx;
use scx_brep::{EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{
    Bound, DeleteRefusal, NoClosure, Plan, Reach, bound_use, extended, loop_cover, nth,
    out_reversed, outer_loop, whole_loop,
};
use crate::error::{LocalDefect, LocalError};
use crate::replace::{Work, absent};

/// The hull of a cone's rim and its point: what the cone gains lies in it.
struct Tip {
    centre: Point3,
    /// The unit normal of the rim's plane.
    axis: Vec3,
    radius: f64,
    apex: Point3,
}

impl Tip {
    /// The farthest the hull reaches along the unit direction `n` past `p`.
    fn past(&self, p: Point3, n: Vec3) -> f64 {
        let rim = (self.centre - p).dot(n) + self.radius * n.cross(self.axis).length();
        rim.max((self.apex - p).dot(n))
    }

    /// Whether the plane square to the axis at this hull's point parts it from `other`.
    fn parts(&self, other: &Self, tol: f64) -> bool {
        (self.apex - self.centre)
            .normalized()
            .is_some_and(|d| other.past(self.apex, -d.as_vec()) < -tol)
    }
}

/// The hull the cycle `c` closes in where it is one closed circle round a hole's cone, narrowing
/// into the gap.
fn tip(work: &Work<'_, '_>, c: &[Bound]) -> Result<Option<Tip>, LocalError> {
    let [b] = c else { return Ok(None) };
    let face = work
        .body
        .face(b.face)
        .ok_or_else(|| absent(b.face.into()))?;
    let Surface::Cone(cone) = face.surface() else {
        return Ok(None);
    };
    let sides = face.record().sides;
    if sides[0] == sides[1] || (cone.sense() == Sense::Forward) != out_reversed(work.body, b.face)?
    {
        return Ok(None);
    }
    let edge = bound_use(work.body, b)?.edge;
    let edge = work.body.edge(edge).ok_or_else(|| absent(edge.into()))?;
    let EdgeShape::Curve {
        curve: Curve::Circle(circle),
        ..
    } = edge.shape()
    else {
        return Ok(None);
    };
    Ok(Some(Tip {
        centre: circle.frame().origin(),
        axis: circle.frame().z().as_vec(),
        radius: circle.radius().mm(),
        apex: cone.pole().point,
    }))
}

/// Whether the cycle `c` lies on a plane, the points of its spline edges paid for before
/// [`hole_in_plane`] reads them.
fn paid_uses(work: &mut Work<'_, '_>, c: &[Bound]) -> Result<bool, LocalError> {
    for b in c {
        let body = work.body;
        let face = body.face(b.face).ok_or_else(|| absent(b.face.into()))?;
        if !matches!(face.surface(), Surface::Plane(_)) {
            return Ok(false);
        }
        let edge = bound_use(body, b)?.edge;
        let edge = body.edge(edge).ok_or_else(|| absent(edge.into()))?;
        if let EdgeShape::Curve {
            curve: Curve::Nurbs(n),
            ..
        } = edge.shape()
        {
            super::pay(work, n.points().len())?;
        }
    }
    Ok(true)
}

/// The plane whose whole hole loop the cycle `c` is: a point of it and its normal out of the
/// material.
fn hole_in_plane(work: &Work<'_, '_>, c: &[Bound]) -> Result<Option<(Point3, Vec3)>, LocalError> {
    let b = *nth(c, 0)?;
    let face = work
        .body
        .face(b.face)
        .ok_or_else(|| absent(b.face.into()))?;
    if !matches!(face.surface(), Surface::Plane(_))
        || !whole_loop(work.body, c)
        || outer_loop(work.body, b)?
    {
        return Ok(None);
    }
    Ok(crate::outward_normal(work.body, b.face).map(|(p, out)| (p.to_point(), out)))
}

/// Plans the closure of `cycles` one by one (module docs); `None` where they are not that shape.
///
/// # Errors
///
/// The refusals of [`extended::pole`]'s reach, a cone cut so that its point is not reached from
/// this rim alone, the stop and the budget.
pub(super) fn close(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    cycles: &[Vec<Bound>],
    limits: &BTreeMap<FaceId, Length>,
    plan: &mut Plan,
    cx: &mut Cx<'_>,
) -> Result<Option<Reach>, LocalError> {
    if cycles.len() < 2 {
        return Ok(None);
    }
    let (mut tips, mut planes) = (Vec::new(), Vec::new());
    for c in cycles {
        super::pay(work, c.len())?;
        if let Some(t) = tip(work, c)? {
            tips.push((c, t));
        } else if !paid_uses(work, c)? {
            return Ok(None);
        } else if let Some(p) = hole_in_plane(work, c)? {
            planes.push((c, p));
        } else {
            return Ok(None);
        }
    }
    if tips.is_empty() {
        return Ok(None);
    }
    let tol = work.tol;
    for (i, (_, t)) in tips.iter().enumerate() {
        for (_, (p, out)) in &planes {
            super::pay(work, 1)?;
            if t.past(*p, *out) >= -tol {
                return Ok(None);
            }
        }
        for (_, o) in tips.iter().skip(i + 1) {
            super::pay(work, 1)?;
            if !(t.parts(o, tol) || o.parts(t, tol)) {
                return Ok(None);
            }
        }
    }
    let mut patch: Option<Extent3d> = None;
    for (k, (c, _)) in tips.iter().enumerate() {
        let Some(run) = extended::pole(work, faces, c, limits, plan, cx)? else {
            if k == 0 {
                return Ok(None);
            }
            return Err(DeleteRefusal::GapDoesNotClose {
                faces: faces.to_vec(),
                why: NoClosure::NoMeet,
            }
            .into());
        };
        for p in run.parts {
            patch = Some(patch.map_or(p, |x| x.union(p)));
        }
    }
    for (c, _) in &planes {
        let b = *nth(c, 0)?;
        let rec = work
            .body
            .face(b.face)
            .ok_or_else(|| absent(b.face.into()))?
            .record();
        let lp = rec.loops.get(b.lp).ok_or(LocalDefect::Boundary)?;
        plan.drops.entry(b.face).or_default().insert(b.lp);
        plan.filled.insert((b.face, b.lp));
        let cover = loop_cover(work.body, work.held, &rec.surface, lp)?;
        patch = Some(patch.map_or(cover, |x| x.union(cover)));
    }
    Ok(Some(Reach::whole(patch.ok_or(LocalDefect::Boundary)?)))
}
