// Written for solidcorex. Apache-2.0.
//! What stands in the corner a flat bevel leaves. Taking it out runs its two walls on to the line
//! where they meet, however far the move then goes. A pocket, another solid or a boss inside that
//! wedge would be swallowed or crossed, though the moved walls may never come to it. So a caller
//! that may choose its route asks here first.

use std::collections::BTreeSet;
use std::ops::ControlFlow;

use scx_algo::box_tree::{BoxTree, Overlaps};
use scx_brep::{Brep, EdgeShape, Face, FaceId};
use scx_curve::circle_gap::distance_range;
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::{Extent3d, Hull3d};
use scx_num::tol::rounding_of_copies;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::LocalError;
use crate::motion::TANGENT_ANGLE;

/// The faces of one body by their boxes: read once for every wedge of a request.
pub struct Faces<'a> {
    body: &'a Brep,
    ids: Vec<FaceId>,
    /// Those without a box, which may be anywhere.
    open: Vec<FaceId>,
    tree: BoxTree<Extent3d>,
}

/// `n` units of work asked for before they are done.
///
/// # Errors
///
/// The stop, or the budget spent.
pub fn pay(n: usize, budget: &mut Budget, stop: &Stop) -> Result<(), LocalError> {
    stop.check().map_err(|_| LocalError::Stopped)?;
    Ok(budget.charge(n as u64).map_err(CurveError::Exhausted)?)
}

fn tick(budget: &mut Budget, stop: &Stop) -> Result<(), LocalError> {
    pay(1, budget, stop)
}

impl<'a> Faces<'a> {
    /// One unit for each face.
    ///
    /// # Errors
    ///
    /// The stop, or the budget spent.
    pub fn of(body: &'a Brep, budget: &mut Budget, stop: &Stop) -> Result<Self, LocalError> {
        let (mut ids, mut open, mut boxes) = (Vec::new(), Vec::new(), Vec::new());
        for f in body.faces() {
            tick(budget, stop)?;
            match f.bounding_box() {
                Some(b) => {
                    ids.push(f.id());
                    boxes.push(b);
                }
                None => open.push(f.id()),
            }
        }
        let tree = BoxTree::new(&boxes);
        Ok(Self {
            body,
            ids,
            open,
            tree,
        })
    }

    /// Whether every face but those of `own` is told apart, by more than the zone, from the
    /// convex body over `corners`. `axes` are the directions it is asked along, of any length:
    /// the body's own sides and edges; a flat face adds its normal. A `false` says only that
    /// none of them parts the two. One unit for each face whose box comes near, for each edge
    /// read of one, and for each point laid on an axis.
    ///
    /// # Errors
    ///
    /// The stop, or the budget spent.
    pub fn keep_clear(
        &self,
        corners: &[Point3],
        axes: &[Vec3],
        own: &BTreeSet<FaceId>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, LocalError> {
        let mut hull = Hull3d::EMPTY;
        for &c in corners {
            let Some(e) = Extent3d::from_corners(c, c) else {
                return Ok(false);
            };
            hull.add_extent(e);
        }
        let Some(over) = hull.finish() else {
            return Ok(false);
        };
        let zone = self.body.resolution().zone().mm();
        let solid = Convex {
            points: corners.to_vec(),
            arcs: Vec::new(),
            size: largest(&[over.min(), over.max()]),
        };
        let clear = |i: usize, budget: &mut Budget| {
            tick(budget, stop)?;
            let Some(&id) = self.ids.get(i) else {
                return Ok(false);
            };
            if own.contains(&id) {
                return Ok(true);
            }
            let Some(face) = self.body.face(id) else {
                return Ok(false);
            };
            apart(face, &solid, axes, zone, budget, stop)
        };
        let met = self.tree.visit(&over, zone, &mut Overlaps::new(), |i, _| {
            match clear(i, budget) {
                Ok(true) => ControlFlow::Continue(()),
                found => ControlFlow::Break(found),
            }
        });
        match met {
            ControlFlow::Break(found) => found,
            ControlFlow::Continue(()) => Ok(self.open.iter().all(|f| own.contains(f))),
        }
    }
}

/// The convex body over some points and arcs.
struct Convex<'a> {
    points: Vec<Point3>,
    arcs: Vec<(&'a Curve, Extent1d)>,
    /// The largest coordinate near it.
    size: f64,
}

impl Convex<'_> {
    /// Where it lies along the unit vector `n`, from `at`; `None` where an arc is not read.
    fn along(
        &self,
        at: Point3,
        n: Vec3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(f64, f64)>, LocalError> {
        let (mut lo, mut hi) = laid(&self.points, at, n, budget, stop)?;
        for &(c, t) in &self.arcs {
            tick(budget, stop)?;
            let Some((a, b)) = distance_range(c, t, at, n) else {
                return Ok(None);
            };
            if !a.is_finite() || !b.is_finite() {
                return Ok(None);
            }
            (lo, hi) = (lo.min(a), hi.max(b));
        }
        Ok(Some((lo, hi)))
    }
}

/// The least and the greatest height of `points` along `n` from `at`: one unit each. Where one is
/// not finite, everywhere, which nothing is parted from.
fn laid(
    points: &[Point3],
    at: Point3,
    n: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(f64, f64), LocalError> {
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for &p in points {
        tick(budget, stop)?;
        let h = (p - at).dot(n);
        if !h.is_finite() {
            return Ok((f64::NEG_INFINITY, f64::INFINITY));
        }
        (lo, hi) = (lo.min(h), hi.max(h));
    }
    Ok((lo, hi))
}

fn largest(points: &[Point3]) -> f64 {
    points
        .iter()
        .flat_map(|p| [p.x.abs(), p.y.abs(), p.z.abs()])
        .fold(0.0, f64::max)
}

/// Where three planes, each by a point and its unit normal, meet; `None` where they are too near
/// a common direction to say, though they may meet in one point.
#[must_use]
pub fn meet(p: (Point3, Vec3), q: (Point3, Vec3), r: (Point3, Vec3)) -> Option<Point3> {
    let (a, b, c) = (p.1, q.1, r.1);
    let whole = a.dot(b.cross(c));
    if whole.abs() <= TANGENT_ANGLE {
        return None;
    }
    let (y, z) = (b.dot(q.0 - p.0), c.dot(r.0 - p.0));
    Some(p.0 + (c.cross(a) * y + a.cross(b) * z) * (1.0 / whole))
}

/// Whether one of `axes`, or the normal of a flat face, parts `face` from `solid` by more
/// than `gap`.
fn apart(
    face: Face<'_>,
    solid: &Convex<'_>,
    axes: &[Vec3],
    gap: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    let Some(b) = face.bounding_box() else {
        return Ok(false);
    };
    // A flat face bounded by lines and arcs lies between their extremes along any axis, each to
    // the rim's accuracy; any other face within its box.
    let normal = match face.surface() {
        Surface::Plane(p) => Some(p.frame().z().as_vec()),
        _ => None,
    };
    let mut points = Vec::new();
    let mut arcs = Vec::new();
    let mut read = normal.is_some() && face.record().is_bounded_region() == Some(true);
    for u in face.uses() {
        tick(budget, stop)?;
        points.push(u.start().point());
        match u.edge().shape() {
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            } => {}
            EdgeShape::Curve {
                curve: curve @ (Curve::Circle(_) | Curve::Ellipse(_)),
                interval,
            } => arcs.push((curve, *interval)),
            _ => read = false,
        }
    }
    let mut slack = gap;
    if read {
        slack += face.rim_accuracy().map_or(0.0, |a| a.length().mm());
    } else {
        points = b.corners().to_vec();
        arcs.clear();
    }
    let flat = Convex {
        points,
        arcs,
        size: largest(&b.corners()),
    };
    slack += rounding_of_copies(solid.size.max(flat.size)).mm();
    let Some(&at) = solid.points.first() else {
        return Ok(false);
    };
    for n in axes.iter().copied().chain(normal) {
        let Some(n) = n.normalized() else {
            continue;
        };
        let Some((a, b)) = solid.along(at, *n, budget, stop)? else {
            continue;
        };
        let Some((c, d)) = flat.along(at, *n, budget, stop)? else {
            continue;
        };
        if c - b > slack || a - d > slack {
            return Ok(true);
        }
    }
    Ok(false)
}
