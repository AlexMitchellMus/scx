// Written for solidcorex. Apache-2.0.
//! What stands in the corner a flat bevel leaves. Taking it out runs its two walls on to the line
//! where they meet, however far the move then goes. A pocket, another solid or a boss inside that
//! wedge would be swallowed or crossed, though the moved walls may never come to it. So a caller
//! that may choose its route asks here first.

use std::collections::BTreeSet;
use std::ops::ControlFlow;

use scx_algo::box_tree::{BoxTree, Overlaps};
use scx_brep::{Brep, EdgeShape, Face, FaceId, Loop, UseGeom};
use scx_curve::circle_gap::distance_range;
use scx_curve::{Curve, Curve2, CurveError};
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
    /// The body's own box.
    bounds: Option<Extent3d>,
    ids: Vec<FaceId>,
    boxes: Vec<Extent3d>,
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

/// How many knots a curve holds: none for a line or a conic.
fn knots(curve: &Curve) -> usize {
    match curve {
        Curve::Nurbs(n) => n.knots().len(),
        _ => 0,
    }
}

fn knots_of(on: &UseGeom) -> usize {
    match on {
        UseGeom::Pcurve {
            curve: Curve2::Nurbs(n),
            ..
        } => n.knots().len(),
        UseGeom::Pcurve {
            curve: Curve2::OnChart(c),
            ..
        } => knots(c.curve()),
        _ => 0,
    }
}

fn tick(budget: &mut Budget, stop: &Stop) -> Result<(), LocalError> {
    pay(1, budget, stop)
}

impl<'a> Faces<'a> {
    /// The boxes are filled on first read, from every use, edge and vertex of the body and the
    /// knots and poles under them, a procedural surface's net and definition included
    /// ([`Surface::box_work`]). All of that is asked of `pay` before it is read, face by face,
    /// and asked the same where the boxes are at hand already. One surface's box is one call: a
    /// stop set while it runs is seen at the next request.
    ///
    /// # Errors
    ///
    /// The first one of `pay`.
    pub fn of<E>(body: &'a Brep, pay: &mut dyn FnMut(usize) -> Result<(), E>) -> Result<Self, E> {
        let mut read = 0;
        for f in body.faces() {
            pay(1 + f.loops().len())?;
            let uses: usize = f.loops().map(Loop::len).sum();
            pay(uses)?;
            pay(f.uses().map(|u| knots_of(u.geom())).sum())?;
            // Over which part of the surface is told by the trims alone.
            pay(f.uv_box().map_or(0, |uv| f.surface().box_work(uv)))?;
            let _filled = f.surface_box();
            read += 1 + uses;
        }
        for e in body.edges() {
            pay(1)?;
            if let EdgeShape::Curve { curve, .. } = e.shape() {
                pay(knots(curve))?;
            }
            let _filled = e.curve_box();
        }
        // What is left grows those boxes by the accuracies and lays them in one tree.
        pay(read + body.edges().len() + body.vertices().len())?;
        let bounds = body.bounding_box();
        let index = body.face_tree();
        let all = index.root().map_or(&[][..], |r| r.faces());
        let (ids, boxes): (Vec<_>, Vec<_>) = all.iter().copied().unzip();
        let tree = BoxTree::new(&boxes);
        Ok(Self {
            body,
            bounds,
            ids,
            boxes,
            open: index.unboxed().to_vec(),
            tree,
        })
    }

    /// The body's own box, as [`Brep::bounding_box`].
    #[must_use]
    pub const fn bounds(&self) -> Option<Extent3d> {
        self.bounds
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
            let (Some(&id), Some(b)) = (self.ids.get(i), self.boxes.get(i)) else {
                return Ok(false);
            };
            if own.contains(&id) {
                return Ok(true);
            }
            let Some(face) = self.body.face(id) else {
                return Ok(false);
            };
            apart((face, b), &solid, axes, zone, budget, stop)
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

/// Whether one of `axes`, or the normal of a flat face, parts `face`, which lies in the box `b`,
/// from `solid` by more than `gap`.
fn apart(
    (face, b): (Face<'_>, &Extent3d),
    solid: &Convex<'_>,
    axes: &[Vec3],
    gap: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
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
        pay(points.len(), budget, stop)?;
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
