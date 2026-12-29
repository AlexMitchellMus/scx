// Written for solidcorex. Apache-2.0.
//! What lies past a straight edge's end on a curved face (row `PF12133`), for the ball that rests on
//! a far edge ([`crate::on_edge`]: **At rest**).
//!
//! A plane end cuts the ball's sweep. A curved surface carried on past its face may cross the sweep
//! again, so it cuts nothing; what the sweep meets is read against it instead. A cylinder, a sphere
//! and one nappe of a cone each bound a convex solid, and the end's point is on it. The strip ends
//! where it leaves that solid (a rounded end), or where it comes to it (an end hollowed out):
//!
//! | end | the sweep need go no farther than | a box is past the end where |
//! |---|---|---|
//! | rounded | the solid's tangent plane at the end, which has the whole solid behind it | a tangent plane of the solid has the box on its far side |
//! | hollow | the farthest first crossing of the section's corners, as the solid is convex; where one misses it, the farthest of their places nearest the axis | the box's corners are all in the solid |
//!
//! Neither answer is an estimate; a box neither line tells is not past the end. Any other surface (a
//! torus, a net that is none of these over its face) tells nothing: the sweep runs on as far as the
//! body does and nothing is past it.

use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

/// A convex solid a surface bounds.
#[derive(Clone, Copy, Debug)]
enum Solid {
    /// Behind the plane at a point, by its unit normal.
    Half(Point3, Vec3),
    Ball(Point3, f64),
    /// A point of the axis, its unit direction, the radius.
    Rod(Point3, Vec3, f64),
    /// The apex, the unit direction it opens along, the cosine and the sine of its half-angle.
    Nappe(Point3, Vec3, [f64; 2]),
}

/// An edge's end on a face that does not cut the sweep.
#[derive(Clone, Copy, Debug)]
pub(crate) struct PastEnd {
    solid: Solid,
    /// The end's point, and the unit direction out of the edge there.
    at: Point3,
    out: Vec3,
    /// Whether the strip is in the solid, a rounded end; else the end is hollow.
    within: bool,
}

impl PastEnd {
    /// The end at `at` of an edge that leaves it along unit `out`, on a face with the surface `by`, the body in
    /// `front` of it or behind. `None` for a surface that bounds no such solid, or an edge along it.
    pub(crate) fn new(by: &Surface, front: bool, at: Point3, out: Vec3) -> Option<Self> {
        // the side the body is on is the same all over the face: read at a point that is no pole, as the end's
        // own may be one
        let uv = match by {
            Surface::Cone(c) => Point2::new(0.0, c.slope().signum()),
            // a sphere's middle: its poles are `v` 0 and 1
            Surface::Plane(_) | Surface::Cylinder(_) | Surface::Sphere(_) => Point2::new(0.0, 0.5),
            _ => return None,
        };
        let j = by.jet::<1>(uv, [Approach::Above, Approach::Above]);
        let away = *j.get(1, 0)?.cross(j.get(0, 1)?).normalized()?;
        let normal = if front { -away } else { away };
        let read = Point3::ORIGIN + j.get(0, 0)?;
        let solid = match by {
            Surface::Plane(_) => Solid::Half(at, normal),
            Surface::Sphere(s) => Solid::Ball(s.frame().origin(), s.radius().mm()),
            Surface::Cylinder(c) => {
                Solid::Rod(c.frame().origin(), c.frame().z().into(), c.radius().mm())
            }
            Surface::Cone(c) => {
                let (z, k): (Vec3, f64) = (c.frame().z().into(), c.slope_along_z());
                let apex = c.frame().origin() - z * (c.radius().mm() / k);
                let long = fmath::hypot(1.0, k);
                Solid::Nappe(apex, z * k.signum(), [1.0 / long, k.abs() / long])
            }
            _ => return None,
        };
        let leaves = solid.wall(at)?.1.dot(out);
        // the edge's way out and the face's material tell the same side
        let within = solid.wall(read)?.1.dot(normal) > 0.0;
        (leaves.abs() > 1e-9 && within == (leaves > 0.0)).then_some(Self {
            solid,
            at,
            out,
            within,
        })
    }

    /// How far past the end the end's surface may cross the lines along the edge through `corners` and
    /// any point between them, places in the section at the end; `None` where it has no such bound.
    pub(crate) fn reach(&self, corners: &[Point3]) -> Option<f64> {
        let (mut far, mut nearest, mut misses) = (0.0_f64, 0.0_f64, false);
        for x in corners {
            if self.within {
                let (p, n) = self.solid.wall(self.at)?;
                far = far.max((p - *x).dot(n) / self.out.dot(n));
            } else {
                let (first, middle) = self.solid.first(*x, self.out)?;
                nearest = nearest.max(middle);
                misses |= first.is_none();
                far = far.max(first.unwrap_or(0.0));
            }
        }
        // a line between one that hits and one that misses may come to the solid later than either
        let far = if misses { nearest } else { far };
        far.is_finite().then_some(far)
    }

    /// Whether all of `b` is past the end's surface.
    pub(crate) fn has_past(&self, b: &Extent3d) -> bool {
        let corners = b.corners();
        if !self.within {
            return corners.iter().all(|x| self.solid.holds(*x));
        }
        [b.evaluate(0.5, 0.5, 0.5), self.at]
            .into_iter()
            .filter_map(|x| self.solid.wall(x))
            .any(|(p, n)| corners.iter().all(|x| (*x - p).dot(n) >= 0.0))
    }
}

impl Solid {
    /// The tangent plane the solid is behind on the side of `x`: a point and the unit normal.
    fn wall(&self, x: Point3) -> Option<(Point3, Vec3)> {
        let across = |o: Point3, a: Vec3| {
            let d = x - o;
            (d - a * d.dot(a)).normalized().map(|n| *n)
        };
        Some(match *self {
            Self::Half(p, n) => (p, n),
            Self::Ball(o, r) => {
                let n = *(x - o).normalized()?;
                (o + n * r, n)
            }
            Self::Rod(o, a, r) => {
                let n = across(o, a)?;
                (o + n * r, n)
            }
            Self::Nappe(o, a, [cos, sin]) => (o, across(o, a)? * cos - a * sin),
        })
    }

    fn holds(&self, x: Point3) -> bool {
        match *self {
            Self::Half(p, n) => (x - p).dot(n) <= 0.0,
            Self::Ball(o, r) => (x - o).length() <= r,
            Self::Rod(o, a, r) => (x - o).cross(a).length() <= r,
            Self::Nappe(o, a, [cos, sin]) => {
                let d = x - o;
                d.cross(a).length() * cos <= d.dot(a) * sin
            }
        }
    }

    /// How far along unit `out` from `x` the line comes to the solid first, below nothing where `x` is in
    /// it or past it, `None` where it misses; and how far to the middle of its run in the solid, or to its
    /// place nearest it by the solid's own form. `None` for a line that may stay in the solid without end.
    fn first(&self, x: Point3, out: Vec3) -> Option<(Option<f64>, f64)> {
        // the surface as `k p.p - (p.a)^2 = r^2` about `o`
        let (o, a, k, r) = match *self {
            Self::Half(..) => return None,
            Self::Ball(o, r) => (o, Vec3::ZERO, 1.0, r),
            Self::Rod(o, a, r) => (o, a, 1.0, r),
            Self::Nappe(o, a, [cos, _]) => (o, a, cos * cos, 0.0),
        };
        let by = |p: Vec3, q: Vec3| k * p.dot(q) - p.dot(a) * q.dot(a);
        let d = x - o;
        let (square, half, rest) = (by(out, out), by(d, out), by(d, d) - r * r);
        if square <= 1e-9 {
            return None;
        }
        let root = half * half - square * rest;
        let first = if root < 0.0 {
            None
        } else if half < 0.0 {
            Some(rest / (root.sqrt() - half))
        } else {
            Some((-half - root.sqrt()) / square)
        };
        Some((first, -half / square))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_surface::{Cone, Cylinder, Sphere, Torus};

    fn at(x: f64, y: f64, z: f64) -> Point3 {
        Point3::new(x, y, z)
    }

    fn boxed(lo: Point3, hi: Point3) -> Extent3d {
        Extent3d::hull([lo, hi]).unwrap()
    }

    /// Ends on a cylinder, a sphere and a cone, the edge along `z` up to the origin: how far each
    /// crosses the lines 3 beside the edge, by hand, and what is past it.
    #[test]
    fn what_is_past_a_rounded_and_a_hollow_end_is_told_by_the_surface() {
        let mm = Length::from_mm;
        let beside = [at(3.0, 0.0, 0.0), at(-3.0, 0.0, 0.0)];
        // the solid below the end, its top at the origin, then above it
        for (below, sign) in [(true, 1.0), (false, -1.0)] {
            let out = Vec3::Z;
            let o = at(0.0, 0.0, -10.0 * sign);
            let along_y = Frame::new(o, Vec3::Y, Vec3::X).unwrap();
            let rod: Surface = Cylinder::new(along_y, mm(10.0), Sense::Forward)
                .unwrap()
                .into();
            let ball: Surface = Sphere::new(along_y, mm(10.0), Sense::Forward)
                .unwrap()
                .into();
            // and with its pole at the end
            let up = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
            let poled: Surface = Sphere::new(up, mm(10.0), Sense::Forward).unwrap().into();
            for s in [rod, ball, poled] {
                let end = PastEnd::new(&s, !below, Point3::ORIGIN, out).unwrap();
                assert_eq!(end.within, below);
                let reach = end.reach(&beside).unwrap();
                let truth = if below { 0.0 } else { 10.0 - 91.0_f64.sqrt() };
                assert!((reach - truth).abs() < 1e-12, "{reach} {truth}");
                // 2 beside the edge the surface is 10 - sqrt(96) = 0.202 from the end's level
                let over = boxed(at(1.0, -0.1, 0.21), at(2.0, 0.1, 1.0));
                assert!(end.has_past(&over));
                let under = boxed(at(1.0, -0.1, -0.3), at(2.0, 0.1, 1.0));
                assert!(!end.has_past(&under));
            }
        }
        // a cone about y whose side leans 45 degrees: the edge comes to it at (0, 0, 0), 5 from the axis
        let frame = Frame::new(at(0.0, 0.0, 5.0), Vec3::Y, Vec3::X).unwrap();
        let cone: Surface = Cone::new(frame, mm(5.0), core::f64::consts::FRAC_PI_4, Sense::Forward)
            .unwrap()
            .into();
        let end = PastEnd::new(&cone, true, Point3::ORIGIN, Vec3::Z).unwrap();
        assert!(!end.within);
        // 2 down the axis the cone is 3 wide, 2 farther from the end
        let reach = end.reach(&[at(0.0, -2.0, 0.0)]).unwrap();
        assert!((reach - 2.0).abs() < 1e-12, "{reach}");
        assert!(!end.has_past(&boxed(at(-0.1, -2.1, 1.9), at(0.1, -1.9, 3.0))));
        assert!(end.has_past(&boxed(at(-0.1, -2.1, 2.2), at(0.1, -1.9, 3.0))));
        // a post 2 wide at the end misses the line 3 beside it: read on to the post's middle
        let post = Frame::new(at(0.0, 0.0, 1.0), Vec3::Y, Vec3::X).unwrap();
        let post: Surface = Cylinder::new(post, mm(1.0), Sense::Forward).unwrap().into();
        let end = PastEnd::new(&post, true, Point3::ORIGIN, Vec3::Z).unwrap();
        let reach = end.reach(&[Point3::ORIGIN, at(3.0, 0.0, 0.0)]).unwrap();
        assert!((reach - 1.0).abs() < 1e-12, "{reach}");
        // a torus bounds no convex solid, and the body on the wrong side is no end
        let ring: Surface = Torus::new(frame, mm(4.0), mm(1.0), Sense::Forward)
            .unwrap()
            .into();
        assert!(PastEnd::new(&ring, true, Point3::ORIGIN, Vec3::Z).is_none());
        assert!(PastEnd::new(&cone, false, Point3::ORIGIN, Vec3::Z).is_none());
    }
}
