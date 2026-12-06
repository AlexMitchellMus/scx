// Written for solidcorex. Apache-2.0.
//! A circle centred on a revolution's axis, in a plane through that axis, against the
//! revolution of a NURBS generator: the meridian reduction (row PF1551, brep-bench BB3).
//!
//! **The reduction.** Such a circle is a meridian of the sphere `S` about its centre `c` with
//! its radius `R`. Turning about the axis moves no point's distance from `c` (the centre is on
//! the axis), and a generator point `P`, at the distance `rho` from the axis and the height
//! `h` above `c`, turns through the circle's plane at the two points `c + (+-rho) e + h a`
//! (`a` the axis, `e` the plane's direction square to it), both at `|P - c|` from `c`. So:
//!
//! - the circle meets the surface exactly at the images of the generator's points on `S`;
//! - a circle point `Q` within `d` of the surface has a generator point within `d` of `S`
//!   (the surface point nearest `Q`, turned into `Q`'s half of the plane, is no farther from
//!   `Q` and is the image of a generator point at its distance from `c`), and a generator
//!   point within `d` of `S` has its images within `d` of the circle (the circle point on the
//!   ray from `c` through the image).
//!
//! The circle's answer at the tolerance is therefore [`intersect_curve`](super::intersect_curve)
//! of the generator (the definition's own NURBS curve, exact) against `S`, an analytic pair
//! with certified roots (`nurbs_curve`), read in the generator's parameter and placed on the
//! circle at the angle of each image. Where the pair is tangent to high order (a ball resting
//! in a paraboloid of the same curvature at its tip, whose meridians part as `r^4`), the
//! surface net's patch search cannot decide the band near the touch; the generator's
//! polynomial against the sphere's implicit form can.
//!
//! **Where it is taken.** Decided up front from the geometry: a whole-turn revolution of a
//! NURBS generator, and a circle whose centre lies on the axis and whose plane holds it to
//! the rounding of their coordinates, over a whole turn or an arc whose two ends lie on the
//! axis (a sphere's seam). Every end of such an arc is the image of the axis, so no run the
//! circle's ends would cut is lost. Any other pair takes the surface's net as before.
//!
//! **Contacts.** A generator crossing or touch away from the axis is the circle's, at each
//! image. A hit on the axis (`rho` within the tolerance) is one place; inside the arc the
//! circle passes through it from one image to its mirror, which see the generator on the same
//! side, so it touches ([`Contact::Tangent`]); at an end of the arc it is the generator's.
//! A generator lying on `S` over a range (the surface holds a zone of the sphere) is not
//! placed yet: [`SurfaceError::NurbsIntersection`], never an empty answer.

use core::f64::consts::TAU;
use std::sync::Arc;

use scx_curve::Circle;
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Resolution;
use scx_num::vector3d::{Point3, Vec3};

use super::{Contact, CurveSurfaceHit};
use crate::error::SurfaceError;
use crate::invert::Inversion;
use crate::procedural::{Definition, Generator, Procedural, Revolution};
use crate::sphere::Sphere;
use crate::surface::Surface;

/// The rounding of a coordinate of size `size`: a few units of its last place, the slack
/// within which a centre is on the axis and a plane holds it.
fn rounding(size: f64) -> f64 {
    8.0 * f64::EPSILON * size
}

/// The pair, decided up front: the circle, its axis frame and the generator.
pub(super) struct Meridian<'a> {
    circle: &'a Circle,
    revolution: &'a Revolution,
    /// The axis, a unit.
    a: Vec3,
    /// The plane's unit direction square to the axis.
    e: Vec3,
}

impl<'a> Meridian<'a> {
    /// The pair when `c` over `ce` and the procedural surface `q` take this route.
    pub(super) fn of(c: &'a Curve, ce: &Extent1d, q: &'a Procedural) -> Option<Self> {
        let (Curve::Circle(circle), Definition::Revolution(revolution)) = (c, q.definition())
        else {
            return None;
        };
        if !matches!(revolution.generator(), Generator::Nurbs(_)) {
            return None;
        }
        let a = revolution.axis().as_vec();
        let o = revolution.origin();
        let f = circle.frame();
        let centre = f.origin();
        let r = circle.radius().mm();
        let w = centre - o;
        let size = w.length() + r + (o - Point3::ORIGIN).length();
        let eps = rounding(size);
        let n = f.z().as_vec();
        // The centre on the axis, the plane holding it: the normal square to the axis.
        if (w - a * w.dot(a)).length() > eps || n.dot(a).abs() * r > eps {
            return None;
        }
        let on_axis = |t: f64| {
            let p = circle.point(t) - o;
            (p - a * p.dot(a)).length() <= eps
        };
        if ce.length() < TAU && !(on_axis(ce.min()) && on_axis(ce.max())) {
            return None;
        }
        let e = n.cross(a).normalized()?.as_vec();
        Some(Self {
            circle,
            revolution,
            a,
            e,
        })
    }

    /// Every place where the circle over `ce` meets `s` (the procedural surface the pair was
    /// read from) inside `se`, within `res.zone()`, sorted by `t`.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn hits(
        &self,
        c: &Curve,
        ce: &Extent1d,
        s: &Surface,
        se: &Extent2d,
        res: Resolution,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<CurveSurfaceHit>, SurfaceError> {
        let tol = res.zone().mm();
        let generator = self
            .revolution
            .generator_nurbs()
            .ok_or(SurfaceError::NurbsIntersection)?;
        let ve = se
            .y_interval()
            .intersect(self.revolution.range())
            .ok_or(SurfaceError::NurbsIntersection)?;
        let f = self.circle.frame();
        let centre = f.origin();
        let r = self.circle.radius();
        let sphere = Sphere::new(
            Frame::new(centre, self.a, self.e).ok_or(SurfaceError::NurbsIntersection)?,
            r,
            Sense::Forward,
        )?;
        let whole = Extent2d::from_intervals(
            Extent1d::new(0.0, 1.0).ok_or(SurfaceError::NurbsIntersection)?,
            Extent1d::new(0.0, 1.0).ok_or(SurfaceError::NurbsIntersection)?,
        );
        let g = Curve::Nurbs(Arc::new(generator));
        let found =
            super::intersect_curve(&g, &ve, &Surface::Sphere(sphere), &whole, res, budget, stop)?;
        let mut hits = Vec::with_capacity(2 * found.len());
        for h in found {
            let CurveSurfaceHit::Point { point, contact, .. } = h else {
                return Err(SurfaceError::NurbsIntersection);
            };
            let w: Vec3 = point.to_vec() - centre.to_vec();
            let height = w.dot(self.a);
            let rho = (w - self.a * height).length();
            let pole = rho <= tol;
            let sides: &[f64] = if pole { &[1.0] } else { &[1.0, -1.0] };
            for &side in sides {
                let d = self.e * (side * rho) + self.a * height;
                let Some(t) = self.angle(d, ce, tol) else {
                    continue;
                };
                let at = c.point(t);
                let end = t == ce.min() || t == ce.max();
                let contact = if pole && !end {
                    Contact::Tangent
                } else {
                    contact
                };
                let Inversion::Inside(foot) = s.invert(at, None, Some(se), budget, stop)? else {
                    continue;
                };
                hits.push(CurveSurfaceHit::Point {
                    t,
                    uv: foot.at,
                    point: at,
                    contact,
                });
            }
        }
        hits.sort_by(|p, q| p.order_t().total_cmp(&q.order_t()));
        hits.dedup_by(|q, p| match (p, q) {
            (CurveSurfaceHit::Point { point: a, .. }, CurveSurfaceHit::Point { point: b, .. }) => {
                (*a - *b).length() <= tol
            }
            _ => false,
        });
        Ok(hits)
    }

    /// The circle's parameter in `ce` along the direction `d` from its centre, an end of `ce`
    /// where the circle's point there is within `tol` of that place; `None` where it lies
    /// off the arc.
    fn angle(&self, d: Vec3, ce: &Extent1d, tol: f64) -> Option<f64> {
        let f = self.circle.frame();
        let y = f.y().as_vec() * self.circle.sense().sign();
        let mut t = fmath::atan2(d.dot(y), d.dot(f.x().as_vec()));
        let lo = ce.min();
        t += TAU * ((lo - t) / TAU).ceil();
        let r = self.circle.radius().mm();
        let place = self.circle.frame().origin() + d * (r / d.length());
        for end in [ce.min(), ce.max()] {
            if (self.circle.point(end) - place).length() <= tol {
                return Some(end);
            }
        }
        (t <= ce.max()).then_some(t)
    }
}

#[cfg(test)]
mod tests;
