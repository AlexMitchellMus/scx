// Written for solidcorex. Apache-2.0.
//! The distance past which a knife edge's equal chamfer keeps nothing of the body (pin
//! #15250: `fit_size::knife_chamfer_keeps_nothing` and its helpers), read off the geometry.
//!
//! A knife edge between a plane and a circular cylinder tangent to it along the edge has no
//! wedge; its equal chamfer of distance `d` is the chord between the contacts of the ball of
//! radius `d` that touches both faces ([`crate::trace`]'s cusp seed, and past the faces the
//! crease trim's wall, [`crate::crease`]). In the profile square to the edge, the tip at the
//! origin, the plane along `y = 0` with the body on one side of `x = 0` and the circle of
//! radius `r` about `(0, -r)`, the contacts are `(-2s, 0)` and
//! `(-2r²s / (r² + s²), -2rs² / (r² + s²))` with `s = sqrt(r d)`. Every such chord passes
//! through `A = (0, -2r)`, the circle's point opposite the tip, so the chord through `(x, y)`
//! (`y > -2r`) has `d = r (x / (2r + y))²` ([`distance_through`]). The chord takes the whole
//! body once `d` passes the largest such distance over the body; that quotient of linear
//! functions is extreme on the body's boundary: at vertices, along line edges at their ends,
//! and on an arc of a cylinder across its axis at its ends and where the chord through `A`
//! is tangent to it ([`arc_candidates`]).
//!
//! **Taken** (as the pin): every face a plane or a cylinder along the edge, each edge where
//! its faces meet (two planes, a plane along the axis and a cylinder, two cylinders or two
//! faces of one cylinder at a seam along it: a line; a plane square to the axis and a
//! cylinder, or one cylinder split across its axis: an arc of its circle); the body within
//! the edge's length along it, on one side of the edge, on the material side of the plane,
//! outside the cylinder and above `A`. Anything else gives no limit, never a guess, and the
//! blend goes on (a chamfer that then keeps nothing is refused by the crease trim, naming the
//! faces' fit).
//!
//! **Refused** ([`keeps_nothing`]): an equal chamfer on a knife edge at or past the limit,
//! less the edge's accuracy, before the blend: [`InsertError::TooLarge`] naming the limit less
//! the pin's fit margin (open: the limit itself keeps a point). The pin names it after its
//! overflow build keeps nothing (`OverflowKeepsNothing`); the bound is the same, decided
//! from the geometry up front.
//!
//! **Differs from the pin.** The pin also reads a cone that is a cylinder and a circle
//! extruded along its normal as cylinders; scx makes those cylinders exactly, and reads no
//! other surface kind as one.

// the pin's NaN-safe tests (`!(a > b)`) are kept as written
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use std::collections::BTreeMap;

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::plan::FIT_MARGIN;
use crate::{BlendAsk, Chamfer, InsertError, Size};

/// The pin's `EFF_ZERO`: a length or norm below it is none.
const EFF_ZERO: f64 = 1.0e-12;

/// The refusal of `asks` on `body` where an equal chamfer of a knife edge keeps nothing
/// (module docs): [`InsertError::TooLarge`] on the first such edge, naming its limit less the
/// fit margin. `None` where no chamfer reaches its limit.
pub(crate) fn keeps_nothing(
    body: &Brep,
    asks: &[BlendAsk],
    cx: &Cx<'_>,
) -> Result<Option<InsertError>, InsertError> {
    let mut budget = cx.budget();
    for ask in asks {
        let Size::Chamfer(Chamfer::Equal(d)) = ask.size else {
            continue;
        };
        if ask.section != Section::Chord {
            continue;
        }
        for &e in &ask.edges {
            budget.charge(1)?;
            let Some(edge) = body.edge(e) else {
                continue;
            };
            let Some(most) = limit(body, e) else {
                continue;
            };
            let accuracy = crate::chain::accuracy(body, edge);
            if d.mm() >= most - accuracy {
                return Ok(Some(InsertError::too_large(
                    e,
                    (most - FIT_MARGIN * accuracy).max(0.0),
                )));
            }
        }
    }
    Ok(None)
}

/// The distance `d` of a knife edge's equal chamfer whose chord passes through the profile
/// point `(x, y)` (module docs): `s = -r x / (2r + y)`, `d = s² / r`.
#[must_use]
pub(crate) fn distance_through(r: f64, x: f64, y: f64) -> f64 {
    let s = x / (2.0 * r + y);
    r * s * s
}

/// A face's surface as [`limit`] reads it: a plane (a point and its normal) or a circular
/// cylinder (a point of its axis, the axis and the radius).
#[derive(Clone, Copy)]
enum Support {
    Plane(Point3, Vec3),
    Cylinder(Point3, Vec3, f64),
}

/// The face's surface when it is a plane or a circular cylinder.
fn support_of(body: &Brep, f: FaceId) -> Option<Support> {
    match body.face(f)?.surface() {
        Surface::Plane(p) => {
            let frame = p.frame();
            Some(Support::Plane(frame.origin(), frame.z().into()))
        }
        Surface::Cylinder(c) => {
            let frame = c.frame();
            Some(Support::Cylinder(
                frame.origin(),
                frame.z().into(),
                c.radius().mm(),
            ))
        }
        _ => None,
    }
}

/// The profile frame of a knife edge between a plane and a circular cylinder tangent to it
/// along the edge: the tip, the edge's direction and length, the unit vector from the edge
/// toward the cylinder's axis, the radius and the edge's accuracy.
struct KnifeFrame {
    tip: Point3,
    along: Vec3,
    length: f64,
    toward_axis: Vec3,
    radius: f64,
    tol: f64,
}

impl KnifeFrame {
    /// A point's height along the edge from the tip and its two profile components: along
    /// the plane (square to the edge, one way) and up out of the plane, away from the axis.
    fn profile(&self, p: Point3) -> (f64, f64, f64) {
        let q = p - self.tip;
        let up = -self.toward_axis;
        (q.dot(self.along), q.dot(self.along.cross(up)), q.dot(up))
    }

    /// Whether a direction is parallel to the edge, to the edge's accuracy over its length.
    fn parallel(&self, v: Vec3) -> bool {
        let n = v.length();
        n > EFF_ZERO && v.cross(self.along).length() <= n * self.tol / self.length
    }

    /// Whether a direction is square to the edge, to the edge's accuracy over its length.
    fn square(&self, v: Vec3) -> bool {
        let n = v.length();
        n > EFF_ZERO && v.dot(self.along).abs() <= n * self.tol / self.length
    }
}

/// The edge's curve points at its start, middle and end.
fn ends_of(body: &Brep, e: EdgeId) -> Option<[Point3; 3]> {
    let EdgeShape::Curve { curve, interval } = body.edge(e)?.shape() else {
        return None;
    };
    Some([
        curve.point(interval.min()),
        curve.point(interval.mid()),
        curve.point(interval.max()),
    ])
}

/// The edge's two faces.
fn faces_of(body: &Brep, e: EdgeId) -> Vec<FaceId> {
    body.edge(e)
        .map_or_else(Vec::new, |edge| edge.fins().map(|f| f.face).collect())
}

/// The knife edge `e`'s frame when it lies between a plane and a circular cylinder tangent
/// to the plane along it (the plane parallel to the axis, at the radius from it, the edge on
/// both); `None` otherwise.
fn knife_frame(body: &Brep, e: EdgeId) -> Option<KnifeFrame> {
    let edge = body.edge(e)?;
    let [p0, _, p1] = ends_of(body, e)?;
    let tol = crate::chain::accuracy(body, edge);
    let faces = faces_of(body, e);
    let (Some(&f0), Some(&f1), 2) = (faces.first(), faces.get(1), faces.len()) else {
        return None;
    };
    let ((plane_point, normal), (axis_point, axis, radius)) =
        match (support_of(body, f0)?, support_of(body, f1)?) {
            (Support::Plane(p, n), Support::Cylinder(a, t, r))
            | (Support::Cylinder(a, t, r), Support::Plane(p, n)) => ((p, n), (a, t, r)),
            _ => return None,
        };
    let (n, t) = (normal.length(), axis.length());
    if !(n > EFF_ZERO && t > EFF_ZERO && radius > tol) {
        return None;
    }
    let (normal, mut along) = (normal / n, axis / t);
    let length = (p1 - p0).dot(along);
    if length < 0.0 {
        along = -along;
    }
    let length = length.abs();
    if !(length > tol) {
        return None;
    }
    // the plane's side the axis lies on, at the radius
    let height = (axis_point - plane_point).dot(normal);
    if (height.abs() - radius).abs() > tol {
        return None;
    }
    let frame = KnifeFrame {
        tip: p0,
        along,
        length,
        toward_axis: if height > 0.0 { normal } else { -normal },
        radius,
        tol,
    };
    // the plane parallel to the axis; the edge's ends on the plane and on the cylinder
    let off_axis = |p: Point3| {
        let w = p - axis_point;
        (w - along * w.dot(along)).length()
    };
    let on_both = |p: Point3| {
        (p - plane_point).dot(normal).abs() <= tol && (off_axis(p) - radius).abs() <= tol
    };
    (frame.square(normal) && on_both(p0) && on_both(p1)).then_some(frame)
}

/// The points of an arc of the circle about `(ox, oy)` of radius `radius` in the knife's
/// profile, from `ends[0]` through `ends[1]` to `ends[2]`, whose components are extreme for
/// the conditions of [`limit`]: the tangent points from `A` (where the chord's distance is
/// extreme on the circle), the points farthest each way along and out of the plane, and the
/// point nearest the knife's axis; those on the arc.
fn arc_candidates(
    frame: &KnifeFrame,
    (ox, oy): (f64, f64),
    radius: f64,
    ends: [(f64, f64); 3],
) -> Vec<(f64, f64)> {
    let angle = |(x, y): (f64, f64)| fmath::atan2(y - oy, x - ox);
    let turn = |a: f64, from: f64| (a - from).rem_euclid(std::f64::consts::TAU);
    let [s, m, f] = ends.map(angle);
    let [(sx, sy), _, (fx, fy)] = ends;
    let closed = fmath::hypot(sx - fx, sy - fy) <= frame.tol;
    let (to_mid, to_end) = (turn(m, s), turn(f, s));
    let on_arc = |a: f64| {
        closed || {
            let t = turn(a, s);
            if to_mid <= to_end {
                t <= to_end
            } else {
                t >= to_end || t == 0.0
            }
        }
    };
    let r = frame.radius;
    let mut points = vec![
        (ox + radius, oy),
        (ox - radius, oy),
        (ox, oy + radius),
        (ox, oy - radius),
    ];
    // the point nearest the axis, at (0, -r)
    let (cx, cy) = (-ox, -r - oy);
    let to_axis = fmath::hypot(cx, cy);
    if to_axis > EFF_ZERO {
        points.push((ox + radius * cx / to_axis, oy + radius * cy / to_axis));
    }
    // the tangent points from A = (0, -2r)
    let (vx, vy) = (-ox, -2.0 * r - oy);
    let l = fmath::hypot(vx, vy);
    if l > radius {
        let phi = fmath::acos(radius / l);
        let (ux, uy) = (vx / l, vy / l);
        for sign in [1.0, -1.0] {
            let (sn, cs) = (fmath::sin(sign * phi), fmath::cos(sign * phi));
            points.push((
                ox + radius * (ux * cs - uy * sn),
                oy + radius * (ux * sn + uy * cs),
            ));
        }
    }
    points.retain(|&p| on_arc(angle(p)));
    points
}

/// The distance beyond which knife edge `e`'s equal chamfer keeps nothing of `body` (module
/// docs); `None` unless `e` is a knife edge and the body one the chord's sweep covers whole.
pub(crate) fn limit(body: &Brep, e: EdgeId) -> Option<f64> {
    let frame = knife_frame(body, e)?;
    let mut supports = BTreeMap::new();
    for face in body.faces() {
        let f = face.id();
        let support = match support_of(body, f)? {
            p @ Support::Plane(..) => p,
            c @ Support::Cylinder(_, axis, _) => frame.parallel(axis).then_some(c)?,
        };
        supports.insert(f, support);
    }
    let (r, tol) = (frame.radius, frame.tol);
    // profile points (height, x, y) and the profile segments of the line edges
    let mut points: Vec<(f64, f64, f64)> =
        body.vertices().map(|v| frame.profile(v.point())).collect();
    let mut segments: Vec<[(f64, f64); 2]> = Vec::new();
    for edge in body.edges() {
        let ei = edge.id();
        let ends = ends_of(body, ei)?.map(|p| frame.profile(p));
        let [e0, _, e2] = ends;
        points.extend([e0, e2]);
        let mut planes = Vec::new();
        let mut cylinders = Vec::new();
        for f in faces_of(body, ei) {
            match supports.get(&f)? {
                Support::Plane(_, n) => planes.push(*n),
                &Support::Cylinder(a, _, rho) => cylinders.push((a, rho)),
            }
        }
        // a plane across the axis (its normal along it), or neither along nor across it
        let plane_across = planes.iter().any(|&n| frame.parallel(n));
        let plane_oblique = planes
            .iter()
            .any(|&n| !frame.parallel(n) && !frame.square(n));
        let line = [(e0.1, e0.2), (e2.1, e2.2)];
        let arc = ends.map(|(_, x, y)| (x, y));
        match (planes.len(), cylinders.as_slice()) {
            (2, []) => segments.push(line),
            (1, [_]) if !plane_across && !plane_oblique => segments.push(line),
            (0, [_, _] | [_]) => {
                let &(a, rho) = cylinders.first()?;
                let same = cylinders.iter().all(|&(b, s)| {
                    (s - rho).abs() <= tol && {
                        let w = b - a;
                        (w - frame.along * w.dot(frame.along)).length() <= tol
                    }
                });
                // an edge whose three points share one profile point runs along the axis:
                // a seam between two faces of one cylinder split along its length, a line
                let along_axis = ends
                    .iter()
                    .all(|&(_, x, y)| fmath::hypot(x - e0.1, y - e0.2) <= tol);
                if same && !along_axis {
                    // on one cylinder, across its axis: an arc of its circle
                    let (_, ox, oy) = frame.profile(a);
                    points.extend(
                        arc_candidates(&frame, (ox, oy), rho, arc)
                            .into_iter()
                            .map(|(x, y)| (e0.0, x, y)),
                    );
                } else {
                    // two cylinders along the axis meet in lines along it, and so do two
                    // faces of one cylinder at a seam along it
                    segments.push(line);
                }
            }
            (1, [(a, rho)]) if plane_across => {
                let (_, ox, oy) = frame.profile(*a);
                points.extend(
                    arc_candidates(&frame, (ox, oy), *rho, arc)
                        .into_iter()
                        .map(|(x, y)| (e0.0, x, y)),
                );
            }
            _ => return None,
        }
    }
    // the side of the edge the body lies on
    let sign = if points.iter().all(|&(_, x, _)| x <= tol) {
        1.0
    } else if points.iter().all(|&(_, x, _)| x >= -tol) {
        -1.0
    } else {
        return None;
    };
    // no line edge runs into the cylinder (an arc's nearest point is among its points)
    for [(x0, y0), (x1, y1)] in segments {
        let (dx, dy) = (x1 - x0, y1 - y0);
        let len2 = dx * dx + dy * dy;
        let t = if len2 > 0.0 {
            ((-x0 * dx + (-r - y0) * dy) / len2).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let (px, py) = (x0 + t * dx, y0 + t * dy);
        if fmath::hypot(px, py + r) < r - tol {
            return None;
        }
    }
    let mut most = 0.0_f64;
    for &(z, x, y) in &points {
        let off_axis = fmath::hypot(x, y + r);
        if z < -tol
            || z > frame.length + tol
            || y > tol
            || !(y + 2.0 * r > tol)
            || off_axis < r - tol
        {
            return None;
        }
        most = most.max(distance_through(r, sign * x, y));
    }
    (most > 0.0).then_some(most)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
    use super::distance_through;

    /// The contacts of the ball of radius `d` touching the plane `y = 0` from below and the
    /// circle of radius `r` about `(0, -r)` from outside: its centre `(-b, -d)` with
    /// `b² + (r - d)² = (r + d)²`, the plane contact above it, the circle contact on the
    /// line between the two centres. Built from the ball, not from the chord's closed form.
    fn contacts(r: f64, d: f64) -> ([f64; 2], [f64; 2]) {
        let b = ((r + d) * (r + d) - (r - d) * (r - d)).sqrt();
        let centre = [-b, -d];
        let to = [centre[0], centre[1] + r];
        let n = (to[0] * to[0] + to[1] * to[1]).sqrt();
        ([-b, 0.0], [r * to[0] / n, -r + r * to[1] / n])
    }

    /// Every chord passes through `A = (0, -2r)`, the circle's point opposite the tip, and
    /// the distance through any point of it, `r (x / (2r + y))²`, is the chord's own (the
    /// pin's `the_chord_pivots_about_the_point_opposite_the_tip`).
    #[test]
    fn the_chord_pivots_about_the_point_opposite_the_tip() {
        for r in [0.5, 21.0, 1000.0] {
            for d in [1e-3 * r, 0.3 * r, r, 4.0 * r, 9.0 * r] {
                let (flat, wall) = contacts(r, d);
                let a = [0.0, -2.0 * r];
                let u = [flat[0] - a[0], flat[1] - a[1]];
                let v = [wall[0] - a[0], wall[1] - a[1]];
                let cross = u[0] * v[1] - u[1] * v[0];
                let scale = (u[0] * u[0] + u[1] * u[1]).sqrt() * (v[0] * v[0] + v[1] * v[1]).sqrt();
                assert!(cross.abs() <= 1e-12 * scale, "r {r} d {d}: {cross}");
                // the closed form of the contacts, s = sqrt(r d)
                let s = (r * d).sqrt();
                assert!((flat[0] + 2.0 * s).abs() <= 1e-12 * s);
                let q = r * r + s * s;
                assert!((wall[0] + 2.0 * r * r * s / q).abs() <= 1e-12 * r);
                assert!((wall[1] + 2.0 * r * s * s / q).abs() <= 1e-12 * r);
                for t in [0.0, 0.25, 0.5, 1.0] {
                    let p = [
                        flat[0] + t * (wall[0] - flat[0]),
                        flat[1] + t * (wall[1] - flat[1]),
                    ];
                    let got = distance_through(r, p[0], p[1]);
                    assert!((got - d).abs() <= 1e-12 * d, "r {r} d {d} t {t}: {got}");
                }
            }
        }
    }

    /// The issue's part (#15250): R 21, tip 62 1/6 from the far side. Its far bottom corner
    /// is reached at TIP² / R, its far top corner at TIP² / 4R, the arc's foot at R (the
    /// pin's `the_issue_parts_corners_are_reached_in_closed_form`).
    #[test]
    fn the_issue_parts_corners_are_reached_in_closed_form() {
        const R: f64 = 21.0;
        const TIP: f64 = 62.0 + 1.0 / 6.0;
        let at = |x: f64, y: f64| distance_through(R, x, y);
        assert!((at(-TIP, -R) - TIP * TIP / R).abs() <= 1e-12 * TIP * TIP / R);
        assert!((at(-TIP, 0.0) - TIP * TIP / (4.0 * R)).abs() <= 1e-12 * TIP * TIP);
        assert!((at(-R, -R) - R).abs() <= 1e-12 * R);
        assert!((at(-TIP, -R) - 184.033_068_783_068_8).abs() < 1e-9);
    }
}
