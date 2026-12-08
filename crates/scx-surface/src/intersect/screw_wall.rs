// Written for solidcorex. Apache-2.0.
//! A line against the wall a screw sweeps from a line square to or along its axis, in closed
//! form: a body's edges against its screw prism's walls (row PF1577).
//!
//! **The surface.** As in [`ruling`](super::ruling): the screw sweep of `g(v) = O + D v`
//! about the axis through `A` along the unit `k`, lift `lambda = pitch / 2 pi` per radian,
//! no radial law. With `O - A = k h0 + o` (`o` square to `k`) its points are
//! `S(theta, v) = A + k (h0 + lambda theta) + R(theta) (o + D v)`, at the net's `u =
//! param_at(theta)` ([`Screw::param_at`]; `theta = u` at the stations only). Where `D` is
//! square to `k`, every point of the ruling at `theta` is at the height `h0 + lambda theta`;
//! where `D` is along `k`, the wall lies on the cylinder of radius `|o|` about the axis.
//!
//! **A line along the axis** (upright), `L(t) = L0 + l t`, at `q` from the axis across it.
//! It meets the wall where `R(theta) (o + D v) = q`. With `n` the unit `k x D / |D|`, the
//! generator's line across the axis is `{x : n . x = d0}`, `d0 = n . o`, so the condition on
//! `theta` alone is `(R(theta) n) . q = d0`, that is `rho cos(theta - phi) = d0` with
//! `rho cos phi = q . n`, `rho sin phi = q . (k x n)`: `theta = phi +- acos(d0 / rho)` a whole
//! number of turns on, each with one `v = (q . R(theta) D - o . D) / |D|^2` and one `t` (the
//! height of `S`). Where `|d0| = rho` the two roots are one: the line is in the wall's
//! tangent plane there and touches it (a box's upright edge at the corner where the wall of
//! the box's top edge starts). Two roots whose points lie within the tolerance of each other
//! are answered as that one touch ([`Contact::Tangent`]), as the hit type says. This lay is
//! taken only where `|d0| = rho` within the rounding (the touch) or the line misses the reach:
//! a crossing stays with the net, which is how the Boolean reads it beside the wall's own
//! edges (a thread's radial wall crossed next to its inner helix).
//!
//! **A line square to the axis** (level), at the height `hl`: only the ruling at
//! `theta = (hl - h0) / lambda` is at that height, so the line meets the wall where it meets
//! that ruling, a crossing of two lines in one plane (a box's top edge at the corner where the
//! wall of its front top edge starts). The wall's tangent plane holds the ruling and a
//! direction that rises, so a level line not along the ruling crosses it.
//!
//! **A generator along the axis** (the wall on a cylinder of radius `r`), any line not along
//! the axis: the line meets the cylinder where its distance from the axis is `r`, a quadratic
//! in `t` (a touch where the two roots lie within the tolerance of each other, or where the
//! line passes outside within the tolerance: a box's top edge at the corner where the wall of
//! its upright edge ends, tangent to that cylinder). Each such point is on the wall at its
//! angle a whole number of turns on, where its height less the rise there falls in the
//! generator's range.
//!
//! **Where it is taken.** Decided up front from the definitions: a screw that rises and a
//! generator square to the axis, with a line along the axis off it by more than the rounding
//! or square to it and not along the ruling at its height; or a generator along the axis off
//! it, with a line not along the axis. Each to the rounding of the coordinates. Any other pair
//! takes the other routes as before. Closed forms: nothing is sampled.

// `!(x > bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::f64::consts::{PI, TAU};

use scx_curve::Curve;
use scx_curve::Line;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};

use super::{Contact, CurveSurfaceHit};
use crate::error::SurfaceError;
use crate::procedural::{Definition, Generator, Motion, Procedural, Screw};

/// The rounding of a coordinate of size `size` (as [`ruling`](super::ruling) reads it).
pub(super) fn rounding(size: f64) -> f64 {
    32.0 * f64::EPSILON * size
}

/// `v` turned through `theta` about the unit `k`.
pub(super) fn turned(v: Vec3, k: Vec3, theta: f64) -> Vec3 {
    let along = k * v.dot(k);
    let w = v - along;
    let (s, c) = fmath::sin_cos(theta);
    along + w * c + k.cross(w) * s
}

/// How the line lies against the axis.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Lay {
    /// Along it, touching the wall or missing it: `phi` and `rho` of the module docs, and
    /// `d0 / rho`.
    Upright { phi: f64, rho: f64, cos: f64 },
    /// Square to it, at the ruling's angle `theta`.
    Level { theta: f64 },
    /// Any line not along the axis, the generator along it at the distance `r`.
    Cylinder { r: f64 },
}

/// The pair, decided up front.
pub(super) struct ScrewWall<'a> {
    line: &'a Line,
    /// The screw: its net's `u` is the definition's angle only at its stations
    /// ([`Screw::turn_at`], [`Screw::param_at`]).
    screw: &'a Screw,
    /// The axis point and direction, and the lift per radian.
    a: Point3,
    k: Vec3,
    lambda: f64,
    /// The generator's point and direction.
    origin: Point3,
    direction: Vec3,
    /// The generator's range in `v`, and the turn.
    range: Extent1d,
    turn: Extent1d,
    lay: Lay,
    eps: f64,
}

impl<'a> ScrewWall<'a> {
    /// The pair when `c` over `ce` and the procedural surface `q` take this route.
    pub(super) fn of(c: &'a Curve, ce: &Extent1d, q: &'a Procedural) -> Option<Self> {
        let (Curve::Line(line), Definition::Sweep(w)) = (c, q.definition()) else {
            return None;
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
        let turn = m.turn();
        let range = w.range();
        let (x0, x1) = (line.point(ce.min()), line.point(ce.max()));
        let dl = direction.length();
        let l = line.direction();
        let ll = l.length();
        if !(dl > 0.0 && ll > 0.0) {
            return None;
        }
        let size = |p: Point3| (p - Point3::ORIGIN).length();
        let reach = range.min().abs().max(range.max().abs()) * dl;
        let span = (x1 - x0).length();
        let big = size(x0)
            + size(x1)
            + size(origin)
            + reach
            + size(a)
            + (lambda * turn.min().abs().max(turn.max().abs())).abs();
        let eps = rounding(big);
        let far = span + reach;
        // The screw rising, the generator square to the axis or along it.
        if !(lambda.abs() * TAU > eps) {
            return None;
        }
        let o = origin - a;
        let h0 = o.dot(k);
        let o = o - k * h0;
        let rel = x0 - a;
        let upright = (l - k * l.dot(k)).length() / ll * far <= eps;
        let lay = if (direction - k * direction.dot(k)).length() / dl * far <= eps {
            let r = o.length();
            if upright || !(r > eps) {
                return None;
            }
            Lay::Cylinder { r }
        } else if (direction.dot(k) / dl).abs() * far > eps {
            return None;
        } else if upright {
            let qv = rel - k * rel.dot(k);
            let n = k.cross(direction * (1.0 / dl));
            let (ca, cb) = (qv.dot(n), qv.dot(k.cross(n)));
            let rho = fmath::hypot(ca, cb);
            let d0 = o.dot(n);
            let cos = d0 / rho;
            // Only where the line touches the wall's reach or misses it: a crossing stays with
            // the net, which the Boolean's edge readings at the wall's own edges agree with
            // (screw_boolean's threads). The touch is `|d0| = rho`, read as the line's
            // distance outside the circle the generator's line turns about, `rho - |d0|`,
            // against the rounding. The roots' half angle `acos(d0 / rho)` is no measure of
            // it: a rounding of `d0` moves it by about its square root (a box turned by an
            // edit before it is screwed, BB2).
            if !(rho > eps && cos.is_finite() && rho - d0.abs() <= eps) {
                return None;
            }
            Lay::Upright {
                phi: fmath::atan2(cb, ca),
                rho,
                cos,
            }
        } else if (l.dot(k) / ll).abs() * far <= eps {
            let theta = (rel.dot(k) - h0) / lambda;
            // Not along the ruling at that height (that is the ruling route's or the net's).
            let across = l.cross(turned(direction, k, theta)).dot(k) / (ll * dl);
            if !(theta.is_finite() && across.abs() * far > eps) {
                return None;
            }
            Lay::Level { theta }
        } else {
            return None;
        };
        Some(Self {
            line,
            screw: m,
            a,
            k,
            lambda,
            origin,
            direction,
            range,
            turn,
            lay,
            eps,
        })
    }

    /// Every place where the line over `ce` meets the surface inside `se`, within
    /// `res.zone()`: the roots of the module docs.
    pub(super) fn hits(
        &self,
        ce: &Extent1d,
        se: &Extent2d,
        res: Resolution,
    ) -> Result<Vec<CurveSurfaceHit>, SurfaceError> {
        let tol = res.zone().mm();
        let slack = |x: f64| 8.0 * f64::EPSILON * (1.0 + x.abs());
        let Some(ue) = se.x_interval().intersect(self.turn) else {
            return Ok(Vec::new());
        };
        // The roots are angles (`theta` of the module docs); the face's `u` is the net's,
        // whose angle is `turn_at(u)`, exactly the angle at the stations only (BB2: a root
        // read at `u = theta` placed its foot up to the lift's error times the turn's arm
        // off, 9e-5 on the fine thread). Monotone, so the window's angles are its ends'.
        let (t0, t1) = (self.screw.turn_at(ue.min()), self.screw.turn_at(ue.max()));
        let within = |theta: f64| theta >= t0 - slack(theta) && theta <= t1 + slack(theta);
        let u_at = |theta: f64| self.screw.param_at(theta).clamp(ue.min(), ue.max());
        let Some(ve) = se.y_interval().intersect(self.range) else {
            return Ok(Vec::new());
        };
        let dd = self.direction.dot(self.direction);
        let o = self.origin - self.a;
        let h0 = o.dot(self.k);
        let o = o - self.k * h0;
        let l = self.line.direction();
        // The wall's point at `theta`, `v`, and the line's `t` there.
        let at = |theta: f64, v: f64| {
            self.a
                + self.k * (h0 + self.lambda * theta)
                + turned(o + self.direction * v, self.k, theta)
        };
        let t_of = |p: Point3| (p - self.line.point(0.0)).dot(l) / l.dot(l);
        // A root inside the turn, the face's box and the line's extent, onto them.
        let hit = |theta: f64, v: f64, contact: Contact| -> Option<CurveSurfaceHit> {
            if !within(theta) {
                return None;
            }
            let theta = theta.clamp(t0, t1);
            if !ve.contains_value(v, self.eps / dd.sqrt() + slack(v)) {
                return None;
            }
            let v = v.clamp(ve.min(), ve.max());
            let t = t_of(at(theta, v));
            if !ce.contains_value(t, self.eps / l.length() + slack(t)) {
                return None;
            }
            let t = t.clamp(ce.min(), ce.max());
            Some(CurveSurfaceHit::Point {
                t,
                uv: Point2::new(u_at(theta), v),
                point: self.line.point(t),
                contact,
            })
        };
        // A root at the line's own `t` (the cylinder's): its angle is the wall's `u` a whole
        // number of turns on, its height less the rise there the generator's `v`.
        let dk = self.direction.dot(self.k);
        let x = if o.length() > 0.0 {
            o * (1.0 / o.length())
        } else {
            o
        };
        let y = self.k.cross(x);
        let on_cylinder = |t: f64, contact: Contact, out: &mut Vec<CurveSurfaceHit>| {
            if !ce.contains_value(t, self.eps / l.length() + slack(t)) {
                return;
            }
            let t = t.clamp(ce.min(), ce.max());
            let p = self.line.point(t);
            let rel = p - self.a;
            let alpha = fmath::atan2(rel.dot(y), rel.dot(x));
            let first = ((t0 - alpha) / TAU).floor();
            let last = ((t1 - alpha) / TAU).ceil();
            let mut j = first;
            while j <= last {
                let theta = alpha + j * TAU;
                j += 1.0;
                if !within(theta) {
                    continue;
                }
                let theta = theta.clamp(t0, t1);
                let v = (rel.dot(self.k) - h0 - self.lambda * theta) / dk;
                if !ve.contains_value(v, self.eps / dd.sqrt() + slack(v)) {
                    continue;
                }
                out.push(CurveSurfaceHit::Point {
                    t,
                    uv: Point2::new(u_at(theta), v.clamp(ve.min(), ve.max())),
                    point: p,
                    contact,
                });
            }
        };
        let mut out = Vec::new();
        match self.lay {
            Lay::Cylinder { r } => {
                // `|p0 + m t|^2 = r^2` across the axis; its least at `t*`.
                let m = l - self.k * l.dot(self.k);
                let rel = self.line.point(0.0) - self.a;
                let p0 = rel - self.k * rel.dot(self.k);
                let a2 = m.dot(m);
                let star = -p0.dot(m) / a2;
                let least = (p0 + m * star).length();
                if !(star.is_finite() && least.is_finite()) {
                    return Err(SurfaceError::NurbsIntersection);
                }
                if least > r + tol {
                    return Ok(Vec::new());
                }
                let w = if least < r {
                    ((r - least) * (r + least) / a2).sqrt()
                } else {
                    0.0
                };
                // The two roots within the tolerance of each other, or the line outside within
                // it: one touch at the least distance.
                if 2.0 * w * l.length() <= tol {
                    on_cylinder(star, Contact::Tangent, &mut out);
                } else {
                    on_cylinder(star - w, Contact::Crossing, &mut out);
                    on_cylinder(star + w, Contact::Crossing, &mut out);
                }
            }
            Lay::Upright { phi, rho, cos } => {
                // Past +-1 by more than the rounding of `d0 / rho`: the line misses the wall.
                if cos.abs() > 1.0 + self.eps / rho {
                    return Ok(Vec::new());
                }
                // Otherwise `|d0| = rho` within the rounding ([`ScrewWall::of`]): the two
                // roots a turn are one, a touch where `theta - phi` is 0 (`d0 > 0`) or a half
                // turn (`d0 < 0`).
                let touch = if cos < 0.0 { phi + PI } else { phi };
                let rel = self.line.point(ce.min()) - self.a;
                let qv = rel - self.k * rel.dot(self.k);
                let v_at = |theta: f64| {
                    (qv.dot(turned(self.direction, self.k, theta)) - o.dot(self.direction)) / dd
                };
                let first = ((t0 - touch) / TAU).floor() - 1.0;
                let last = ((t1 - touch) / TAU).ceil() + 1.0;
                if !(first.is_finite() && last.is_finite()) {
                    return Err(SurfaceError::NurbsIntersection);
                }
                let mut m = first;
                while m <= last {
                    let theta = touch + m * TAU;
                    out.extend(hit(theta, v_at(theta), Contact::Tangent));
                    m += 1.0;
                }
            }
            Lay::Level { theta } => {
                // The line and the ruling at `theta` in their plane: `L0 + l t = P + D' v`.
                let p = at(theta, 0.0);
                let d = turned(self.direction, self.k, theta);
                let w = p - self.line.point(0.0);
                let det = l.cross(d).dot(self.k);
                let v = -l.cross(w).dot(self.k) / det;
                if !v.is_finite() {
                    return Err(SurfaceError::NurbsIntersection);
                }
                out.extend(hit(theta, v, Contact::Crossing));
            }
        }
        out.sort_by(|p, q| p.order_t().total_cmp(&q.order_t()));
        Ok(out)
    }
}

#[cfg(test)]
mod tests;
