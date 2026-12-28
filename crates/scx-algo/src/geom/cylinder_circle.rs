// Written for solidcorex. Apache-2.0.
// A port of solidcore `solidcore/crates/solidcore-kernel/src/surface/cylinder_circle.rs`
// (its plain-number facade `solidcore-ops/src/cylinder_circle.rs`) at pin 303f928276, and
// the upstream line/circle meeting it calls (`smgu_LineCoPlanarCircleIntersect`, the pin's
// `geom_utility::p1::line_coplanar_circle_intersect`).
// Changes: points are `Point3` and axes `UnitVec3`, so a non-unit axis cannot be passed;
// `frame_at` gives `None` for a point on the axis (the pin divides by zero there); the
// line/circle meeting's zero-direction error is an empty answer, as the pin's caller
// already made it. Results unchanged otherwise.
//! The circles and rulings of a cylinder that a gap in its face closes over: the
//! delete-face helpers SolidCraft calls on plain numbers.
//!
//! | Rust | Pin |
//! |---|---|
//! | [`Cylinder`] and its methods | `surface::cylinder_circle::Cylinder` |
//! | [`plane_pair_line`] | `surface::cylinder_circle::plane_pair_line` |
//! | [`Arc`], [`arc_toward`], [`circle_arc_through`] | the same names |
//! | [`three_planes_meet`] | `geom::plane_height::three_planes_meet` (ops `cap::three_planes_point`) |
//!
//! Every `tol` is a length the caller states, except [`plane_pair_line`]'s, a sine.

use core::f64::consts::TAU;

use scx_num::fmath;
use scx_num::math::EFF_ZERO;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

use super::plane::{Plane, PlanesIntersection, intersect_three_planes, intersect_two_planes};

/// A cylinder: a point of its axis, its unit axis and its radius.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Cylinder {
    /// A point of the axis.
    pub origin: Point3,
    /// The unit axis.
    pub axis: UnitVec3,
    /// The radius.
    pub radius: f64,
}

impl Cylinder {
    /// How far `p` lies along the axis from [`Cylinder::origin`].
    #[must_use]
    pub fn height(&self, p: Point3) -> f64 {
        (p - self.origin).dot(*self.axis)
    }

    /// The point of the axis level with `p`.
    #[must_use]
    pub fn centre_at(&self, p: Point3) -> Point3 {
        self.origin + *self.axis * self.height(p)
    }

    /// The circle frame at `p`: `x_axis` radial to `p`, `y_axis` the axis crossed with it.
    /// `None` for a point on the axis, which has no radial direction.
    #[must_use]
    pub fn frame_at(&self, p: Point3) -> Option<(UnitVec3, UnitVec3)> {
        let x_axis = (p - self.centre_at(p)).normalized()?;
        let y_axis = self.axis.cross(*x_axis).normalized()?;
        Some((x_axis, y_axis))
    }

    /// Whether `p` lies within `tol` of the cylinder's circle at `height`.
    #[must_use]
    pub fn on_circle(&self, p: Point3, height: f64, tol: f64) -> bool {
        (self.height(p) - height).abs() <= tol && self.on_wall(p, tol)
    }

    /// Whether the circle of centre `origin`, frame `x_axis` and `y_axis` and `radius` is this
    /// cylinder's circle at `height` within `tol` (a tilt `s` moves its rim `radius * s`).
    /// `x_axis` and `y_axis` must be unit vectors square to each other: this is not checked, and
    /// two parallel ones pass.
    #[must_use]
    pub fn is_circle_at(
        &self,
        origin: Point3,
        frame: (Vec3, Vec3),
        radius: f64,
        height: f64,
        tol: f64,
    ) -> bool {
        let (x_axis, y_axis) = frame;
        x_axis.cross(y_axis).cross(*self.axis).length() <= tol / radius.max(1.0)
            && origin.distance(self.centre_at(origin)) <= tol
            && (self.height(origin) - height).abs() <= tol
            && (radius - self.radius).abs() <= tol
    }

    /// Whether `p` and `q` lie on one circle of the cylinder's: the same height within `tol`.
    #[must_use]
    pub fn same_circle(&self, p: Point3, q: Point3, tol: f64) -> bool {
        (self.height(p) - self.height(q)).abs() <= tol
    }

    /// Whether the line from `start` to `end` runs along the axis within `tol`, as a ruling
    /// does: `|(end − start) × axis| <= tol`. The pin's `is_ruling` and `runs_along_axis`
    /// are this one test.
    #[must_use]
    pub fn is_ruling(&self, start: Point3, end: Point3, tol: f64) -> bool {
        (end - start).cross(*self.axis).length() <= tol
    }

    /// The centre of the circle where the plane `normal · x = d`, square to the axis, cuts the
    /// cylinder, when `a` and `b` both lie on that circle within `tol`.
    #[must_use]
    pub fn plane_circle(
        &self,
        normal: Vec3,
        d: f64,
        ends: (Point3, Point3),
        tol: f64,
    ) -> Option<Point3> {
        let across = normal.dot(*self.axis);
        if normal.cross(*self.axis).length() * self.radius > tol || across == 0.0 {
            return None;
        }
        let c = self.origin + *self.axis * ((d - normal.dot(self.origin.to_vec())) / across);
        let on = |p: Point3| {
            (p.distance(c) - self.radius).abs() <= tol && (normal.dot(p.to_vec()) - d).abs() <= tol
        };
        (on(ends.0) && on(ends.1)).then_some(c)
    }

    /// Whether `other` is this cylinder: the same radius and axis within `tol`, a tilt counted
    /// at the rim (`|a × b| · radius <= tol`).
    #[must_use]
    pub fn same_cylinder(&self, other: &Self, tol: f64) -> bool {
        let across = other.origin - self.origin;
        (self.radius - other.radius).abs() <= tol
            && self.axis.cross(*other.axis).length() * self.radius <= tol
            && (across - *self.axis * across.dot(*self.axis)).length() <= tol
    }

    /// Whether `p` lies within `tol` of the cylinder's wall: its distance from the axis is
    /// the radius.
    #[must_use]
    pub fn on_wall(&self, p: Point3, tol: f64) -> bool {
        (p.distance(self.centre_at(p)) - self.radius).abs() <= tol
    }

    /// Where the line `p0 + u·t` meets the cylinder, in ascending `t`; empty when it misses or
    /// runs along it (`tol` is a length: `|u × axis| · radius <= tol`).
    #[must_use]
    pub fn line_hits(&self, p0: Point3, u: UnitVec3, tol: f64) -> Vec<Point3> {
        let u = *u;
        if (u - *self.axis * u.dot(*self.axis)).length() * self.radius <= tol {
            return Vec::new();
        }
        // The line and the cylinder's circle, both seen along the axis.
        let mut ts = line_coplanar_circle_hits(p0, u, self.origin, *self.axis, self.radius, tol);
        ts.sort_by(f64::total_cmp);
        ts.into_iter().map(|t| p0 + u * t).collect()
    }

    /// The centre and outward side of an edge from `a` to `b` round the cylinder, its samples
    /// `pts` and `b` on the circle at `a`'s height within `tol`; the side is the middle
    /// sample's.
    #[must_use]
    pub fn round_side(
        &self,
        pts: &[Point3],
        a: Point3,
        b: Point3,
        tol: f64,
    ) -> Option<(Point3, Vec3)> {
        let h = self.height(a);
        let on = |p: Point3| self.on_circle(p, h, tol);
        let mid = *pts.get(pts.len() / 2)?;
        (pts.iter().all(|p| on(*p)) && (self.height(b) - h).abs() <= tol)
            .then(|| (self.centre_at(a), mid - a.midpoint(b)))
    }
}

/// `smgu_LineCoPlanarCircleIntersect` as the pin's `line_coplanar_circle_intersect` runs
/// it (one tolerance for the band and the point identity, no contact tolerance): the
/// parameters along `line_vec` where the line, dropped into the circle's plane, meets the
/// circle. Empty when the dropped direction is shorter than `EFF_ZERO` times the radius
/// (the pin's error, which its only caller here made empty).
// dup: scx-ssi analytic::coaxial::line_circle, scx-planar placement::line_circle and
// boolean::line_circle. Kept apart: those are 2D, and the scx-ssi one also classifies
// touches against its own tolerance and slack; this is the pin's 3D band rule.
fn line_coplanar_circle_hits(
    line_pnt: Point3,
    line_vec: Vec3,
    centre: Point3,
    normal: Vec3,
    radius: f64,
    tol: f64,
) -> Vec<f64> {
    let line_pnt = line_pnt.project_point_to_plane(centre, normal);
    let along = line_vec.project_to_plane(normal);
    let scale = along.length();
    if scale.is_nan() || scale < EFF_ZERO * radius || scale == 0.0 {
        return Vec::new();
    }
    let dir = along * (1.0 / scale);
    let t = (centre - line_pnt).dot(dir);
    let foot = line_pnt + dir * t;
    let off = foot.distance(centre);
    if off > radius + tol {
        return Vec::new();
    }
    if off >= radius {
        return vec![t / scale];
    }
    let half = f64::sqrt((radius + off) * (radius - off));
    if off <= radius - tol {
        return vec![(t - half) / scale, (t + half) / scale];
    }
    if half * 2.0 <= tol {
        return vec![t / scale];
    }
    // Within the band: one touch or two crossings, whichever lands nearer the circle.
    let (t0, t1) = (t - half, t + half);
    let at0 = (line_pnt + dir * t0).distance(centre);
    if (radius - off).abs() < (radius - at0).abs() {
        vec![t / scale]
    } else {
        vec![t0 / scale, t1 / scale]
    }
}

/// The line where planes `n1·x = d1` and `n2·x = d2` meet: a point and its unit direction;
/// `None` when `|n1 × n2| <= parallel_sine`, a sine, not a length.
#[must_use]
pub fn plane_pair_line(
    n1: UnitVec3,
    d1: f64,
    n2: UnitVec3,
    d2: f64,
    parallel_sine: f64,
) -> Option<(Point3, UnitVec3)> {
    if n1.cross(*n2).length() <= parallel_sine {
        return None;
    }
    let a = Plane::new((*n1 * d1).to_point(), n1);
    let b = Plane::new((*n2 * d2).to_point(), n2);
    match intersect_two_planes(&a, &b)? {
        PlanesIntersection::Line { point, direction } => Some((point, direction)),
        PlanesIntersection::Parallel { .. } => None,
    }
}

/// The pin's `DEPENDENT`: the triple product of three unit normals under which their planes
/// share a line (or two are parallel) instead of meeting in one point.
const DEPENDENT: f64 = 1.0e-9;

/// Where the planes `n · x = d` of `planes` meet: one point when the normals' triple product
/// is at least the pin's `1e-9` ([`intersect_three_planes`]), else `None`. Delete Face's
/// corner across a gap, where three neighbours' planes meet.
#[must_use]
pub fn three_planes_meet(planes: [(UnitVec3, f64); 3]) -> Option<Point3> {
    let [a, b, c] = planes.map(|(n, d)| Plane::new((*n * d).to_point(), n));
    if a.normal.triple_product(*b.normal, *c.normal).abs() < DEPENDENT {
        return None;
    }
    intersect_three_planes(&a, &b, &c)
}

/// An arc about a centre: from its start along `x_axis`, through `sweep` radians towards
/// `y_axis`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Arc {
    /// From the centre towards the start, unit.
    pub x_axis: Vec3,
    /// A quarter turn on from `x_axis`, unit.
    pub y_axis: Vec3,
    /// The radius.
    pub radius: f64,
    /// The angle swept, in (0, 2π].
    pub sweep: f64,
}

impl Arc {
    /// The point `fraction` of the way along the arc from its start, about `centre`.
    #[must_use]
    pub fn at(&self, centre: Point3, fraction: f64) -> Point3 {
        let a = self.sweep * fraction;
        centre + (self.x_axis * fmath::cos(a) + self.y_axis * fmath::sin(a)) * self.radius
    }
}

/// The arc from `a` to `b` about `centre` in the plane normal to `axis`, the way round whose
/// middle lies on the side `out` points to from the chord `a`–`b`. `None` for a radius of
/// `tol` or less, or when neither way's middle lies more than `tol` to that side. An end less
/// than `tol` along the circle from the start makes a full turn.
#[must_use]
pub fn arc_toward(
    a: Point3,
    b: Point3,
    centre: Point3,
    axis: UnitVec3,
    out: Vec3,
    tol: f64,
) -> Option<Arc> {
    let radius = a.distance(centre);
    if radius.is_nan() || radius <= tol {
        return None;
    }
    let x_axis = (a - centre) * (1.0 / radius);
    let chord = a.midpoint(b);
    let side = out * (1.0 / out.length());
    let way = |n: Vec3| {
        let y_axis = n.cross(x_axis);
        let mut sweep = fmath::atan2((b - centre).dot(y_axis), (b - centre).dot(x_axis));
        // An arc length, not an angle, against the length tolerance.
        if sweep * radius <= tol {
            sweep += TAU;
        }
        let arc = Arc {
            x_axis,
            y_axis,
            radius,
            sweep,
        };
        let side = (arc.at(centre, 0.5) - chord).dot(side);
        (arc, side)
    };
    let (one, s1) = way(*axis);
    let (other, s2) = way(-*axis);
    (s1.max(s2) > tol).then_some(if s1 >= s2 { one } else { other })
}

/// The arc from `a` to `b` about `centre` whose middle lies on `mid`'s side ([`arc_toward`]).
#[must_use]
pub fn circle_arc_through(
    ends: (Point3, Point3),
    mid: Point3,
    centre: Point3,
    axis: UnitVec3,
    tol: f64,
) -> Option<Arc> {
    let (a, b) = ends;
    arc_toward(a, b, centre, axis, mid - a.midpoint(b), tol)
}
