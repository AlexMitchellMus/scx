// Written for solidcorex. Apache-2.0.
//! A free cap where a round ends at a crowded vertex (row `BL14i`, research 80's
//! "`BL14i` as built").
//!
//! At an [`EndKind::OnEndFace`](crate::EndKind::OnEndFace) end whose vertex holds more edges
//! than the one end face (two others) or the two end faces of row `BL14h` (three) take, the
//! sides of the end need not lie on one face the rib could be put in. Where both supports
//! are bounded at the vertex by a line that runs through their rail's foot (a "split" spoke
//! of row `BL10`), the end is the pin's free cap ("an End whose sides do not lie on the same
//! extended face builds a free cap bounded by its end rib and side edges"): the plane
//! through the vertex square to the edge, bounded by the rib at the vertex's station and the
//! two side lines from the feet to the vertex. It is [`corner::cap`]'s cap, built by the
//! same step.
//!
//! **Why the cap is the body's boundary.** The round's section at the vertex's station is
//! the region `C` between the rib and the two spokes, inside the triangle `T` of the vertex
//! and the two feet (the rib bows toward the vertex). Where no face of the body meets the
//! open triangle `T`, the body's indicator is the same on both sides of every point of open
//! `C`: the region the round takes (material for a convex round, void for a concave one)
//! continues past the vertex's station, so `C` is the boundary between what the round
//! changes and what it leaves. A face meeting open `T` (a lip across the end, a face of the
//! corner reaching over the section) makes the cap wrong, and the end stays refused as
//! [`SetbackWhy::Crowded`](crate::SetbackWhy::Crowded).
//!
//! **The proof.** Every face whose box meets `T`'s box ([`Brep::faces_meeting`]: every
//! face with a point within the resolution of it) is shown clear of open `T`, in closed
//! form against the cap plane `P`: a plane meets `P` in a line (or not at all, parallel; a
//! plane on `P` is refused); a cylinder whose axis lies along `P` in at most two lines of
//! its axis direction; a sphere in at most a point where it touches `P`; a NURBS surface
//! whose control net lies on one closed side of `P` (positive weights, the face within the
//! net's domain) in the hull of its control points on `P`, which must lie across a line
//! from `T`. Each line or point must miss open `T` by more than the resolution's
//! approximation tolerance. Anything else (a cone, a torus, a procedural face, a cylinder
//! tilted to `P`, a sphere or net through `P`) is not proved and refused.
//!
//! **Cost.** Only an end that was refused before reaches it: the vertex's edge count first,
//! then row `BL14h`'s test, the cap, one box query and one closed-form test per face found.

use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::corner::{self, Cap};
use crate::{CornerKind, EndKind, Plan};

/// The cosine under which two directions are square (a cylinder's axis along the plane).
const ALONG: f64 = 1e-9;

/// The free cap where the round of `e` ends at `v`, `None` where the end is no crowded
/// [`EndKind::OnEndFace`] end of a plane round, its supports' edges at `v` are no lines
/// through the feet, or a face of the body is not proved clear of the cap's triangle.
pub(crate) fn free_cap(body: &Brep, plan: &Plan, v: VertexId, e: EdgeId) -> Option<Cap> {
    let c = plan.corner(v)?;
    if c.kind() != CornerKind::End(EndKind::OnEndFace) || c.others().len() <= 2 {
        return None;
    }
    let [b] = c.blended() else { return None };
    if *b != e || !corner::plane_round(body, e) {
        return None;
    }
    // two plane end faces are row BL14h's cut; the free cap takes a two-end-face end only
    // where an end face is curved (row BL38a)
    let faces: Vec<FaceId> = body.edge(e)?.fins().map(|f| f.face).collect();
    let supports: [FaceId; 2] = faces.try_into().ok()?;
    if let Some((_, ends)) = corner::two_end_faces(body, c.others(), supports) {
        let planar = |f: FaceId| {
            body.face(f)
                .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
        };
        if ends.iter().all(|&f| planar(f)) {
            return None;
        }
    }
    let cap = corner::cap(body, plan, v, e)?;
    let tol = body.resolution().approx().mm();
    // a spoke that is no edge runs across its support from the vertex to the foot: no other
    // edge of that face may come near it (row BL38a)
    for s in cap.spokes.iter().filter(|s| !s.split) {
        let seg = Extent3d::hull([cap.point, s.foot])?.expanded(tol)?;
        let face = body.face(s.face)?;
        for u in face.loops().flat_map(scx_brep::Loop::uses) {
            let g = u.edge();
            if g.id() == e || g.id() == s.next {
                continue;
            }
            if g.bounding_box().is_none_or(|b| b.intersect(seg).is_some()) {
                return None;
            }
        }
    }
    let Surface::Plane(p) = &cap.plane else {
        return None;
    };
    let frame = p.frame();
    let tri = Triangle {
        o: cap.point,
        n: Vec3::from(frame.z()),
        u: Vec3::from(frame.x()),
        w: Vec3::from(frame.y()),
        feet: cap.spokes.map(|s| s.foot),
        tol,
    };
    let bx = Extent3d::hull([cap.point, tri.feet[0], tri.feet[1]])?;
    for f in body.faces_meeting(bx) {
        if !tri.clear_of(f.surface(), f.uv_box()) {
            return None;
        }
    }
    Some(cap)
}

/// The cap's triangle: the vertex `o`, the plane's unit normal `n` and in-plane axes `u`,
/// `w`, the two feet, and the tolerance.
struct Triangle {
    o: Point3,
    n: Vec3,
    u: Vec3,
    w: Vec3,
    feet: [Point3; 2],
    tol: f64,
}

impl Triangle {
    /// `q` in the plane's axes about the vertex.
    fn flat(&self, q: Point3) -> [f64; 2] {
        let d = q - self.o;
        [d.dot(self.u), d.dot(self.w)]
    }

    /// The triangle's corners in the plane's axes.
    fn corners(&self) -> [[f64; 2]; 3] {
        [[0.0, 0.0], self.flat(self.feet[0]), self.flat(self.feet[1])]
    }

    /// Whether the surface (over `uv`, the face's box in its parameters) misses the open
    /// triangle, as proved in closed form; `false` where it is not proved.
    fn clear_of(&self, s: &Surface, uv: Option<scx_num::extent2d::Extent2d>) -> bool {
        let tol = self.tol;
        match s {
            Surface::Plane(p) => {
                let m = Vec3::from(p.frame().z());
                let dir = self.n.cross(m);
                let len2 = dir.dot(dir);
                if len2 <= ALONG * ALONG {
                    // parallel: clear off the plane; on it, where the face's uv box lies
                    // across a line from the triangle (row BL38a)
                    if (p.frame().origin() - self.o).dot(self.n).abs() > tol {
                        return true;
                    }
                    let Some(b) = uv else { return false };
                    let corners = [
                        (b.x_min(), b.y_min()),
                        (b.x_max(), b.y_min()),
                        (b.x_max(), b.y_max()),
                        (b.x_min(), b.y_max()),
                    ]
                    .map(|(x, y)| self.flat(p.point(Point2::new(x, y))));
                    return self.apart(&corners);
                }
                // a point of both planes: `n.y = 0`, `m.y = b` about the vertex
                let b = (p.frame().origin() - self.o).dot(m);
                let x0 = dir.cross(self.n) * (b / len2);
                self.line_clear(self.flat(self.o + x0), [dir.dot(self.u), dir.dot(self.w)])
            }
            Surface::Cylinder(c) => {
                let a = Vec3::from(c.frame().z());
                if a.dot(self.n).abs() >= 1.0 - ALONG {
                    return self.arc_clear(c, uv);
                }
                if a.dot(self.n).abs() > ALONG {
                    return false;
                }
                let rho = c.radius().mm();
                let d = (c.frame().origin() - self.o).dot(self.n);
                if d.abs() > rho + tol {
                    return true;
                }
                let foot = c.frame().origin() - self.n * d;
                let h = (rho * rho - d * d).max(0.0).sqrt();
                let Some(side) = a.cross(self.n).normalized() else {
                    return false;
                };
                let side = Vec3::from(side);
                let dir = [a.dot(self.u), a.dot(self.w)];
                [h, -h]
                    .iter()
                    .all(|&k| self.line_clear(self.flat(foot + side * k), dir))
            }
            Surface::Sphere(sp) => {
                let rho = sp.radius().mm();
                let d = (sp.frame().origin() - self.o).dot(self.n);
                if d.abs() > rho + tol {
                    return true;
                }
                if d.abs() < rho - tol {
                    return false;
                }
                !self.holds(self.flat(sp.frame().origin() - self.n * d))
            }
            Surface::Nurbs(ns) => {
                let (Some(uv), dom) = (uv, ns.domain()) else {
                    return false;
                };
                let slack = 1e-9 * (1.0 + dom.x_max().abs().max(dom.y_max().abs()));
                let within = uv.x_min() >= dom.x_min() - slack
                    && uv.x_max() <= dom.x_max() + slack
                    && uv.y_min() >= dom.y_min() - slack
                    && uv.y_max() <= dom.y_max() + slack;
                let positive = ns
                    .weights()
                    .is_none_or(|w| w.points().iter().all(|&x| x > 0.0));
                if !(within && positive) {
                    return false;
                }
                let pts: Vec<Point3> = ns
                    .points()
                    .points()
                    .iter()
                    .map(|q| Point3::new(q[0], q[1], q[2]))
                    .collect();
                let side: Vec<f64> = pts.iter().map(|&q| (q - self.o).dot(self.n)).collect();
                let one_side = side.iter().all(|&x| x >= -tol) || side.iter().all(|&x| x <= tol);
                if !one_side {
                    return false;
                }
                let on: Vec<[f64; 2]> = pts
                    .iter()
                    .zip(&side)
                    .filter(|(_, x)| x.abs() <= tol)
                    .map(|(&q, _)| self.flat(q))
                    .collect();
                self.apart(&on)
            }
            _ => false,
        }
    }

    /// Whether a cylinder face whose axis is square to the plane misses the open triangle
    /// (row `BL38a`): off the plane over its uv box's axial range, or its circle's arc over
    /// the box's angular range on the far closed side of one of [`Self::apart`]'s lines.
    /// The arc is read from three points (its ends and middle); the most a line's signed
    /// distance reaches on it is at an end, or at the circle's point farthest along the
    /// line's normal where that lies on the arc's side of its chord.
    fn arc_clear(
        &self,
        c: &scx_surface::Cylinder,
        uv: Option<scx_num::extent2d::Extent2d>,
    ) -> bool {
        let tol = self.tol;
        let Some(b) = uv else { return false };
        let along = |v: f64| (c.point(Point2::new(b.x_min(), v)) - self.o).dot(self.n);
        let (lo, hi) = (along(b.y_min()), along(b.y_max()));
        if (lo > tol && hi > tol) || (lo < -tol && hi < -tol) {
            return true;
        }
        let rho = c.radius().mm();
        let centre = self.flat(c.frame().origin());
        let at = |u: f64| self.flat(c.point(Point2::new(u, b.y_min())));
        let (u0, u1) = (b.x_min(), b.x_max());
        let whole = c.domain().u.period().is_some_and(|t| u1 - u0 >= t);
        let ends = [at(u0), at(0.5 * (u0 + u1)), at(u1)];
        let [p0, pm, p1] = ends;
        // the arc holds the circle's point `q` where `q` is on its middle's side of the chord
        let on_arc = |q: [f64; 2]| {
            whole || {
                let s = side_of(p0, p1, pm);
                s.abs() > tol && side_of(p0, p1, q) * s.signum() >= -tol
            }
        };
        // the most `g(p) = k.p + k0` reaches on the arc
        let most = |k: [f64; 2], k0: f64| {
            let g = |p: [f64; 2]| k[0] * p[0] + k[1] * p[1] + k0;
            let kl = fmath::hypot(k[0], k[1]);
            let far = [centre[0] + rho * k[0] / kl, centre[1] + rho * k[1] / kl];
            let mut m = g(p0).max(g(p1));
            if kl.is_nan() || kl <= 0.0 || on_arc(far) {
                m = m.max(g(far));
            }
            m
        };
        let [_, f0, f1] = self.corners();
        let by_side = sides(self.corners()).iter().any(|&(a, bb, cc)| {
            let inward = side_of(a, bb, cc).signum();
            let d = [bb[0] - a[0], bb[1] - a[1]];
            let l = fmath::hypot(d[0], d[1]);
            if inward == 0.0 || l.is_nan() || l <= 0.0 {
                return false;
            }
            // `inward * side_of(a, b, p)`, linear in `p`
            let k = [-d[1] * inward / l, d[0] * inward / l];
            let k0 = -(k[0] * a[0] + k[1] * a[1]);
            most(k, k0) <= tol
        });
        let unit = |p: [f64; 2]| {
            let l = fmath::hypot(p[0], p[1]);
            (l > 0.0).then(|| [p[0] / l, p[1] / l])
        };
        let by_corner = match (unit(f0), unit(f1)) {
            (Some(a), Some(bb)) => {
                unit([a[0] + bb[0], a[1] + bb[1]]).is_some_and(|m| most(m, 0.0) <= tol)
            }
            _ => false,
        };
        by_side || by_corner
    }

    /// Whether the line through `p` along `d` misses the open triangle.
    fn line_clear(&self, p: [f64; 2], d: [f64; 2]) -> bool {
        let len = fmath::hypot(d[0], d[1]);
        if len.is_nan() || len <= 0.0 {
            return false;
        }
        let s = self
            .corners()
            .map(|t| (d[0] * (t[1] - p[1]) - d[1] * (t[0] - p[0])) / len);
        let hi = s.iter().copied().fold(f64::MIN, f64::max);
        let lo = s.iter().copied().fold(f64::MAX, f64::min);
        !(hi > self.tol && lo < -self.tol)
    }

    /// Whether `q` lies in the open triangle farther than the tolerance from its sides.
    fn holds(&self, q: [f64; 2]) -> bool {
        sides(self.corners()).iter().all(|&(a, b, c)| {
            let inward = side_of(a, b, c).signum();
            inward != 0.0 && inward * side_of(a, b, q) > self.tol
        })
    }

    /// Whether the points' hull misses the open triangle: a side's line of the triangle, or
    /// the line through the vertex square to the bisector of its corner, has every point on
    /// its far closed side.
    fn apart(&self, q: &[[f64; 2]]) -> bool {
        if q.is_empty() {
            return true;
        }
        let [_, f0, f1] = self.corners();
        let by_side = sides(self.corners()).iter().any(|&(a, b, c)| {
            let inward = side_of(a, b, c).signum();
            inward != 0.0 && q.iter().all(|&p| inward * side_of(a, b, p) <= self.tol)
        });
        let unit = |p: [f64; 2]| {
            let l = fmath::hypot(p[0], p[1]);
            (l > 0.0).then(|| [p[0] / l, p[1] / l])
        };
        let by_corner = match (unit(f0), unit(f1)) {
            (Some(a), Some(b)) => unit([a[0] + b[0], a[1] + b[1]])
                .is_some_and(|m| q.iter().all(|p| p[0] * m[0] + p[1] * m[1] <= self.tol)),
            _ => false,
        };
        by_side || by_corner
    }
}

/// Each side of the triangle `t` with the corner across it.
fn sides(t: [[f64; 2]; 3]) -> [([f64; 2], [f64; 2], [f64; 2]); 3] {
    let [a, b, c] = t;
    [(a, b, c), (b, c, a), (c, a, b)]
}

/// The signed distance of `p` from the line through `a` and `b` (positive on its left).
fn side_of(a: [f64; 2], b: [f64; 2], p: [f64; 2]) -> f64 {
    let d = [b[0] - a[0], b[1] - a[1]];
    let len = fmath::hypot(d[0], d[1]);
    if len.is_nan() || len <= 0.0 {
        return 0.0;
    }
    (d[0] * (p[1] - a[1]) - d[1] * (p[0] - a[0])) / len
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The cap triangle of a 2 mm round on the corner `x, z >= 0` at the origin, its plane
    /// `y = 0`: the feet at `(2, 0, 0)` and `(0, 0, 2)`.
    fn tri() -> Triangle {
        Triangle {
            o: Point3::new(0.0, 0.0, 0.0),
            n: Vec3::new(0.0, 1.0, 0.0),
            u: Vec3::new(1.0, 0.0, 0.0),
            w: Vec3::new(0.0, 0.0, 1.0),
            feet: [Point3::new(2.0, 0.0, 0.0), Point3::new(0.0, 0.0, 2.0)],
            tol: 1e-6,
        }
    }

    #[test]
    fn a_line_on_a_side_or_beside_is_clear_and_one_across_is_not() {
        let t = tri();
        // a spoke's own line, and a line through the vertex outside the corner
        assert!(t.line_clear([0.0, 0.0], [1.0, 0.0]));
        assert!(t.line_clear([0.0, 0.0], [1.0, -1.0]));
        // the line through the triangle's middle
        assert!(!t.line_clear([0.5, 0.5], [1.0, -1.0]));
        // beyond the chord
        assert!(t.line_clear([2.0, 2.0], [1.0, -1.0]));
    }

    #[test]
    fn a_point_inside_is_held_and_one_on_a_side_is_not() {
        let t = tri();
        assert!(t.holds([0.5, 0.5]));
        assert!(!t.holds([1.0, 0.0]));
        assert!(!t.holds([-0.5, 0.5]));
    }

    #[test]
    fn points_behind_the_vertex_are_apart_and_one_inside_is_not() {
        let t = tri();
        // a sphere corner's tangent row, in the quarter opposite the triangle
        assert!(t.apart(&[[0.0, 0.0], [-1.0, 0.0], [0.0, -1.0], [-0.7, -0.7]]));
        assert!(t.apart(&[]));
        assert!(!t.apart(&[[0.0, 0.0], [0.5, 0.5]]));
    }

    #[test]
    fn a_cylinder_tangent_along_a_spoke_is_clear_and_one_through_the_cap_is_not() {
        let t = tri();
        let cyl = |origin: Point3, axis: Vec3| {
            let frame =
                scx_num::frame::Frame::new(origin, axis, Vec3::new(0.0, 0.0, 1.0)).expect("frame");
            Surface::Cylinder(
                scx_surface::Cylinder::new(
                    frame,
                    scx_num::units::Length::from_mm(5.0),
                    scx_num::frame::Sense::Forward,
                )
                .expect("cylinder"),
            )
        };
        // axis along x at y = 5: tangent to y = 0 along the x axis (spoke 0's line)
        assert!(t.clear_of(
            &cyl(Point3::new(0.0, 5.0, 0.0), Vec3::new(1.0, 0.0, 0.0)),
            None
        ));
        // axis along x at y = 4: cuts y = 0 in the lines z = +-3, z = 3 misses the cap
        // but its twin z = -3 too, so it is clear
        assert!(t.clear_of(
            &cyl(Point3::new(0.0, 4.0, 0.0), Vec3::new(1.0, 0.0, 0.0)),
            None
        ));
        // axis along x at y = 4, z = 4: the line z = 1 crosses the cap
        assert!(!t.clear_of(
            &cyl(Point3::new(0.0, 4.0, 4.0), Vec3::new(1.0, 0.0, 0.0)),
            None
        ));
        // tilted to the plane: not proved
        assert!(!t.clear_of(
            &cyl(Point3::new(0.0, 9.0, 0.0), Vec3::new(0.0, 1.0, 0.0)),
            None
        ));
    }

    #[test]
    fn a_cylinder_square_to_the_cap_is_clear_off_its_corner_and_not_around_it() {
        let t = tri();
        let cyl = |origin: Point3| {
            let frame = scx_num::frame::Frame::new(
                origin,
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .expect("frame");
            scx_surface::Cylinder::new(
                frame,
                scx_num::units::Length::from_mm(5.0),
                scx_num::frame::Sense::Forward,
            )
            .expect("cylinder")
        };
        let whole = |c: &scx_surface::Cylinder, v0: f64, v1: f64| {
            let p = c.domain().u.period().expect("periodic");
            scx_num::extent2d::Extent2d::from_bounds(0.0, v0, p, v1)
        };
        // the whole circle behind the vertex: clear by the corner's line
        let behind = cyl(Point3::new(-6.0, -1.0, -6.0));
        assert!(t.arc_clear(&behind, whole(&behind, 0.0, 2.0)));
        // the whole circle about the cap: not proved
        let about = cyl(Point3::new(1.0, -1.0, 1.0));
        assert!(!t.arc_clear(&about, whole(&about, 0.0, 2.0)));
        // the same, its face wholly on one side of the cap's plane: clear
        assert!(t.arc_clear(&about, whole(&about, 2.0, 3.0)));
        // no box: not proved
        assert!(!t.arc_clear(&about, None));
    }

    #[test]
    fn a_coplanar_plane_is_clear_only_when_its_box_is_apart() {
        let t = tri();
        let frame = scx_num::frame::Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .expect("frame");
        let plane = Surface::Plane(scx_surface::Plane::new(frame));
        let bx =
            |a: f64, b: f64, c: f64, d: f64| scx_num::extent2d::Extent2d::from_bounds(a, b, c, d);
        // a box wholly behind the vertex
        let behind = bx(-5.0, -5.0, -1.0, -1.0);
        assert!(t.clear_of(&plane, behind));
        // a box over the cap
        assert!(!t.clear_of(&plane, bx(-1.0, -1.0, 1.0, 1.0)));
        assert!(!t.clear_of(&plane, None));
    }
}
