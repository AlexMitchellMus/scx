// Written for solidcorex. Apache-2.0.
//! A line along a screw's axis against the wall the screw sweeps from a circle or ellipse, in
//! closed form: a curved body's upright edges against its tilted rims' screw walls (row
//! PF2053: the slanted rod screwed downward, its upright edge ending on the rim it leans away
//! from).
//!
//! **The surface.** The screw about the axis through `A` along the unit `k`, lift `lambda`
//! per radian, no radial law, sweeps the conic `g(w) = o + a cos w + b sin w` (`w` the angle
//! at the generator's quarter-arc `v`) into
//! `S(theta, v) = A + k lambda theta + R(theta) (g(w) - A)`. The screw keeps every point's
//! distance from the axis.
//!
//! **The answer.** A line along the axis at the distance `rho` from it meets the wall only at
//! turns of the generator's points at `rho` from the axis: the conic against the cylinder of
//! radius `rho` about the axis, by that pair's own closed form (crossings, touches within the
//! tolerance; a conic lying on the cylinder is not answered here). Each such point `g` lies on
//! the line at the turn `theta` carrying `g` onto the line's angle, a whole number of turns
//! on, at the height `h(g) + lambda theta`; the line crosses the wall there, or touches it
//! where the conic touches the cylinder, as [`level_wall`](super::level_wall) reads an upright
//! line against a level circle's wall (whose circle it is the special case of).
//!
//! **Where it is taken.** Decided up front: a screw that rises, with no radial law, of a
//! circle or ellipse generator, and a line along the axis off it (to the rounding of the
//! coordinates), the conic not centred on the axis. A circle square to the axis takes
//! `level_wall` first. Closed forms: nothing is sampled.

// `!(x <= bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::f64::consts::TAU;

use scx_curve::{Curve, Ellipse};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};

use super::screw_wall::rounding;
use super::{CurveSurfaceHit, intersect_curve};
use crate::cylinder::Cylinder;
use crate::error::SurfaceError;
use crate::procedural::{Definition, Generator, Motion, Procedural, Screw, TURN};
use crate::surface::Surface;

/// The pair, decided up front.
pub(super) struct UprightWall<'a> {
    screw: &'a Screw,
    a: Point3,
    k: Vec3,
    lambda: f64,
    /// The generator's centre and conjugate semi-diameters.
    origin: Point3,
    ga: Vec3,
    gb: Vec3,
    range: Extent1d,
    turn: Extent1d,
    /// The line's point at its extent's start, and its direction.
    p: Point3,
    d: Vec3,
}

impl<'a> UprightWall<'a> {
    /// The pair when `c` over `ce` and the procedural surface `q` take this route.
    pub(super) fn of(c: &Curve, ce: &Extent1d, q: &'a Procedural) -> Option<Self> {
        let (Curve::Line(line), Definition::Sweep(w)) = (c, q.definition()) else {
            return None;
        };
        let Motion::Screw(m) = w.motion() else {
            return None;
        };
        if m.law().is_some_and(|l| !l.is_nought()) {
            return None;
        }
        let Generator::Conic {
            origin,
            a: ga,
            b: gb,
        } = w.generator()
        else {
            return None;
        };
        let (a, k) = (m.origin(), m.axis().as_vec());
        let lambda = m.pitch() / TAU;
        let d = line.direction();
        let dl = d.length();
        if !(lambda != 0.0 && lambda.is_finite() && dl > 0.0) {
            return None;
        }
        let (x0, x1) = (line.point(ce.min()), line.point(ce.max()));
        let size = |p: Point3| (p - Point3::ORIGIN).length();
        let turn = m.turn();
        let rise = (lambda * turn.min().abs().max(turn.max().abs())).abs();
        let eps = rounding(
            size(x0) + size(x1) + size(origin) + size(a) + ga.length() + gb.length() + rise,
        );
        let span = (x1 - x0).length();
        if !(d.cross(k).length() / dl * span <= eps) {
            return None;
        }
        if !((x0 - a).cross(k).length() > eps) {
            return None;
        }
        // A conic centred on the axis may lie on the line's cylinder (a circle about the axis
        // square to it): left to the other routes, as `cylinder_wall` leaves it.
        let flat = |v: Vec3| v - k * v.dot(k);
        if !(ga.cross(gb).length() > 0.0 && flat(origin - a).length() > eps) {
            return None;
        }
        Some(Self {
            screw: m,
            a,
            k,
            lambda,
            origin,
            ga,
            gb,
            range: w.range(),
            turn,
            p: x0,
            d,
        })
    }

    fn flat(&self, x: Vec3) -> Vec3 {
        x - self.k * x.dot(self.k)
    }

    /// The generator as an ellipse in its own axes over the angles `window`, and the angle
    /// `t0` its parameter is behind the generator's (`w = t + t0`).
    fn generator(&self) -> Option<(Curve, f64)> {
        let (a, b) = (self.ga, self.gb);
        // Principal axes of the conjugate pair: `a cos t0 + b sin t0` and its conjugate.
        let t0 = 0.5 * fmath::atan2(2.0 * a.dot(b), a.dot(a) - b.dot(b));
        let (s, c) = fmath::sin_cos(t0);
        let (x, y) = (a * c + b * s, b * c - a * s);
        let z = x.cross(y).normalized()?.as_vec();
        let frame = Frame::new(self.origin, z, x)?;
        let e = Ellipse::new(
            frame,
            Length::from_mm(x.length()),
            Length::from_mm(y.length()),
            Sense::Forward,
        )
        .ok()?;
        Some((Curve::Ellipse(e), t0))
    }

    /// Every place where the line over `ce` meets the surface inside `se`, within
    /// `res.zone()` (module docs).
    ///
    /// # Errors
    ///
    /// [`SurfaceError::NurbsIntersection`] where the generator lies on the line's cylinder,
    /// and the conic-cylinder pair's errors.
    pub(super) fn hits(
        &self,
        ce: &Extent1d,
        se: &Extent2d,
        res: Resolution,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<CurveSurfaceHit>, SurfaceError> {
        let tol = res.zone().mm();
        let Some(ve) = se.y_interval().intersect(self.range) else {
            return Ok(Vec::new());
        };
        let (g, t0) = self.generator().ok_or(SurfaceError::NurbsIntersection)?;
        let window = (TURN.angle(ve.min()), TURN.angle(ve.max()));
        let q = self.flat(self.p - self.a);
        let rho = q.length();
        let frame = Frame::new(self.a, self.k, q).ok_or(SurfaceError::NurbsIntersection)?;
        let cyl = Cylinder::new(frame, Length::from_mm(rho), Sense::Forward)?;
        let reach = (self.origin - self.a).length() + self.ga.length() + self.gb.length();
        let h = (self.origin - self.a).dot(self.k);
        let cyl_window = Extent2d::from_intervals(
            Extent1d::new(0.0, TAU * rho).ok_or(SurfaceError::NurbsIntersection)?,
            Extent1d::new(h - 2.0 * reach - tol, h + 2.0 * reach + tol)
                .ok_or(SurfaceError::NurbsIntersection)?,
        );
        let ge =
            Extent1d::new(window.0 - t0, window.1 - t0).ok_or(SurfaceError::NurbsIntersection)?;
        let found = intersect_curve(
            &g,
            &ge,
            &Surface::Cylinder(cyl),
            &cyl_window,
            res,
            budget,
            stop,
        )?;
        let hp = (self.p - self.a).dot(self.k);
        let rate = self.d.dot(self.k);
        let (u0, u1) = (self.turn.min(), self.turn.max());
        let tslack = tol / rho;
        let lreach = tol / self.d.length();
        let ue = se.x_interval();
        let mut hits = Vec::new();
        for hit in found {
            let CurveSurfaceHit::Point {
                t, point, contact, ..
            } = hit
            else {
                return Err(SurfaceError::NurbsIntersection);
            };
            let w = (t + t0).clamp(window.0, window.1);
            let v = TURN.parameter(w).clamp(ve.min(), ve.max());
            let gf = self.flat(point - self.a);
            // The turn carrying `g` onto the line's angle, a whole number of turns on.
            let phi = fmath::atan2(gf.cross(q).dot(self.k), gf.dot(q));
            let hg = (point - self.a).dot(self.k);
            let mut theta = phi + TAU * ((u0 - tslack - phi) / TAU).ceil();
            while theta <= u1 + tslack {
                let th = theta.clamp(u0, u1);
                theta += TAU;
                let u = if th == u0 || th == u1 {
                    th
                } else {
                    self.screw.param_at(th)
                };
                if !ue.contains_value(u, 8.0 * f64::EPSILON * (1.0 + u.abs())) {
                    continue;
                }
                let lt = ce.min() + (hg + self.lambda * th - hp) / rate;
                if !(lt >= ce.min() - lreach && lt <= ce.max() + lreach) {
                    continue;
                }
                let lt = lt.clamp(ce.min(), ce.max());
                hits.push(CurveSurfaceHit::Point {
                    t: lt,
                    uv: Point2::new(u.clamp(ue.min(), ue.max()), v),
                    point: self.p + self.d * (lt - ce.min()),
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
}

#[cfg(test)]
mod tests;
