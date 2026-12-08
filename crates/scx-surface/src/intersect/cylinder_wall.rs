// Written for solidcorex. Apache-2.0.
//! A circle or ellipse against the wall a screw sweeps from a line along its axis, in closed
//! form: the rims of a curved body's screw prisms against the walls of its upright edges (row
//! PF1917, the half rod's end rim touching the wall of its flat face's inner edge at their
//! corner; row PF2053, the slanted rod's elliptic rim so).
//!
//! **The surface.** As in [`screw_wall`](super::screw_wall): the screw about the axis through
//! `A` along the unit `k`, lift `lambda` per radian, no radial law, sweeps the line
//! `g(v) = O + D v` along the axis at the distance `r` from it, so every point of the wall
//! lies on the cylinder `C` of radius `r` about the axis, and a point `x` of `C` at the angle
//! `phi` about the axis and the height `h` lies on the wall where some turn `theta = phi -
//! phi_O` (a whole number of turns on) in the screw's turn has `v = (h - h_O - lambda theta) /
//! (D . k)` in the generator's range.
//!
//! **The answer.** The conic against `C` by its own closed form (an analytic pair:
//! crossings, touches within the tolerance), each point placed on the wall at every such
//! `(theta, v)` the face's window holds, `u` the net's at `theta`
//! ([`Screw::param_at`]; `theta` itself at an end). The wall is a part of `C`, so a crossing
//! or a touch of `C` is one of the wall where the wall holds the point. A point a whole turn
//! on is the same place on another sheet of the wall: each is reported.
//!
//! **Where it is taken.** Decided up front: a screw that rises, with no radial law, of a line
//! along the axis off it (to the rounding of the coordinates), and a circle not centred on the
//! axis or not square to it, or an ellipse not centred on it (a circle about the axis, or an
//! ellipse centred on it, may lie on `C` and so on the wall over runs the turn and the range
//! bound together: not taken). Any other pair takes the other routes
//! as before. Closed forms: nothing is sampled.

// `!(x <= bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::f64::consts::TAU;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};

use super::{CurveSurfaceHit, intersect_curve};
use crate::cylinder::Cylinder;
use crate::error::SurfaceError;
use crate::procedural::{Definition, Generator, Motion, Procedural, Screw};
use crate::surface::Surface;

/// The rounding of a coordinate of size `size` (as [`screw_wall`](super::screw_wall) reads it).
fn rounding(size: f64) -> f64 {
    32.0 * f64::EPSILON * size
}

/// The pair, decided up front.
pub(super) struct CylinderWall<'a> {
    screw: &'a Screw,
    a: Point3,
    k: Vec3,
    lambda: f64,
    origin: Point3,
    direction: Vec3,
    /// The wall's radius.
    r: f64,
    range: Extent1d,
    turn: Extent1d,
}

impl<'a> CylinderWall<'a> {
    /// The pair when `c` and the procedural surface `q` take this route.
    pub(super) fn of(c: &'a Curve, q: &'a Procedural) -> Option<Self> {
        let Definition::Sweep(w) = q.definition() else {
            return None;
        };
        // The conic's centre, its greatest semi-diameter, and whether it may lie on a
        // cylinder about the axis: a circle square to it, or an ellipse (a plane's section of
        // such a cylinder) centred on it.
        let (cc, rc, square) = match c {
            Curve::Circle(circle) => (
                circle.frame().origin(),
                circle.radius().mm(),
                Some(circle.frame().z().as_vec()),
            ),
            Curve::Ellipse(e) => (
                e.frame().origin(),
                e.semi_x().mm().max(e.semi_y().mm()),
                None,
            ),
            _ => return None,
        };
        let Motion::Screw(m) = w.motion() else {
            return None;
        };
        if m.law().is_some_and(|l| !l.is_nought()) {
            return None;
        }
        let Generator::Line { origin, direction } = w.generator() else {
            return None;
        };
        let (a, k) = (m.origin(), m.axis().as_vec());
        let lambda = m.pitch() / TAU;
        let dl = direction.length();
        if !(lambda != 0.0 && lambda.is_finite() && dl > 0.0) {
            return None;
        }
        let size = |p: Point3| (p - Point3::ORIGIN).length();
        let range = w.range();
        let turn = m.turn();
        let reach = range.min().abs().max(range.max().abs()) * dl;
        let eps = rounding(
            size(origin)
                + reach
                + size(a)
                + size(cc)
                + rc
                + (lambda * turn.min().abs().max(turn.max().abs())).abs(),
        );
        if !((direction - k * direction.dot(k)).length() / dl * reach <= eps) {
            return None;
        }
        let flat = |x: Vec3| x - k * x.dot(k);
        let r = flat(origin - a).length();
        if !(r > eps) {
            return None;
        }
        let about =
            flat(cc - a).length() <= eps && square.is_none_or(|z| z.cross(k).length() * rc <= eps);
        if about {
            return None;
        }
        Some(Self {
            screw: m,
            a,
            k,
            lambda,
            origin,
            direction,
            r,
            range,
            turn,
        })
    }

    /// Every place where the circle or ellipse `c` over `ce` meets the surface inside `se`, within
    /// `res.zone()` (module docs).
    #[allow(clippy::too_many_arguments)]
    pub(super) fn hits(
        &self,
        c: &Curve,
        ce: &Extent1d,
        se: &Extent2d,
        res: Resolution,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<CurveSurfaceHit>, SurfaceError> {
        let tol = res.zone().mm();
        let o_flat = {
            let x = self.origin - self.a;
            x - self.k * x.dot(self.k)
        };
        let frame = Frame::new(self.a, self.k, o_flat).ok_or(SurfaceError::NurbsIntersection)?;
        let cyl = Cylinder::new(frame, Length::from_mm(self.r), Sense::Forward)?;
        // The cylinder over a whole turn, and over every height the circle reaches.
        let cc = c.point(ce.min()) - self.a;
        let h = cc.dot(self.k);
        let span = 4.0 * (cc.length() + self.r + 1.0) + tol;
        let window = Extent2d::from_intervals(
            Extent1d::new(0.0, TAU * self.r).ok_or(SurfaceError::NurbsIntersection)?,
            Extent1d::new(h - span, h + span).ok_or(SurfaceError::NurbsIntersection)?,
        );
        let found = intersect_curve(c, ce, &Surface::Cylinder(cyl), &window, res, budget, stop)?;
        let rate = self.direction.dot(self.k);
        let h_o = (self.origin - self.a).dot(self.k);
        let ue = se.x_interval();
        let Some(ve) = se.y_interval().intersect(self.range) else {
            return Ok(Vec::new());
        };
        let (t0, t1) = (self.turn.min(), self.turn.max());
        let tslack = tol / self.r;
        let vslack = tol / rate.abs();
        let mut hits = Vec::new();
        for hit in found {
            let CurveSurfaceHit::Point {
                t, point, contact, ..
            } = hit
            else {
                return Err(SurfaceError::NurbsIntersection);
            };
            let x = point - self.a;
            let xf = x - self.k * x.dot(self.k);
            let phi = fmath::atan2(o_flat.cross(xf).dot(self.k), o_flat.dot(xf));
            let mut theta = phi + TAU * ((t0 - tslack - phi) / TAU).ceil();
            while theta <= t1 + tslack {
                let th = theta.clamp(t0, t1);
                theta += TAU;
                let v = (x.dot(self.k) - h_o - self.lambda * th) / rate;
                if !(v >= ve.min() - vslack && v <= ve.max() + vslack) {
                    continue;
                }
                let u = if th == t0 || th == t1 {
                    th
                } else {
                    self.screw.param_at(th)
                };
                if !ue.contains_value(u, 8.0 * f64::EPSILON * (1.0 + u.abs())) {
                    continue;
                }
                hits.push(CurveSurfaceHit::Point {
                    t,
                    uv: Point2::new(u.clamp(ue.min(), ue.max()), v.clamp(ve.min(), ve.max())),
                    point,
                    contact,
                });
            }
        }
        hits.sort_by(|p, q| p.order_t().total_cmp(&q.order_t()));
        Ok(hits)
    }
}

#[cfg(test)]
mod tests;
