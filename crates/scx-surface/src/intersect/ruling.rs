// Written for solidcorex. Apache-2.0.
//! A line lying on a ruling of a screwed line: a body edge on the wall of the screw prism
//! swept from it (row PF1577, an end ruling), or on a ruling between the ends (PF1684: the
//! end face of one thread inside the wall of another on the same helix).
//!
//! **The surface.** A screw sweep of the line `g(v) = O + D v` about the axis through `A`
//! along the unit `k`, with the lift `lambda = pitch / 2 pi` per radian and no radial law,
//! holds the rulings `G(theta) = A + k lambda theta + R(theta) (g(v) - A)`,
//! `R(theta)` the turn about `k`. At each station the net's row is the definition's ruling
//! (`theta(t_i) = t_i`, [`Screw::turn_at`](crate::procedural::Screw::turn_at)), so the two
//! end rulings are exact to the rounding.
//!
//! **Where it is taken.** Decided up front from the definitions: a line whose two ends lie
//! on one ruling `G(theta_e)` to the rounding of their coordinates, `theta_e` an end of the
//! turn or, between the ends, the one ruling the line can lie on (the one at the line's
//! height for a generator square to the axis, the one at its angle about the axis for one
//! along it), and a generator that is
//!
//! - square to the axis: every point of `G(theta)` is at the height `lambda theta` above
//!   that of `G(0)`, so a ruling within `tol` of the line has `|lambda (theta - theta_e)|`
//!   within `tol`, and its points are within `tol` of the line's own ruling. The line meets
//!   the wall nowhere else.
//! - along the axis, over less than a whole turn: `G(theta)` is the parallel line at the
//!   chord `2 r |sin((theta - theta_e) / 2)|` from it (`r` its distance from the axis), which
//!   grows away from `theta_e` either way up to a half turn. Past a half turn the farther
//!   end's chord must exceed `tol`, else the answer is the general one (not taken: an error,
//!   never empty).
//!
//! Any other line or generator takes the surface's net as before.
//!
//! **The answer.** The line's stretch whose foot on `G(theta_e)` lies in the face's `v`
//! range, the net's parameter at `theta_e` (`theta_e` itself at an end, a station) in its `u`
//! range: one [`CurveSurfaceHit::Overlap`], or a point where the
//! stretch closes to one place (an end of the line on a corner of the face).

use core::f64::consts::{PI, TAU};

use scx_curve::Line;
use scx_curve::{Curve, Curve2, Line2};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};

use super::{Contact, CurveSurfaceHit};
use crate::error::SurfaceError;
use crate::procedural::{Definition, Generator, Motion, Procedural};

/// The rounding of a coordinate of size `size`: the slack within which the line's ends lie
/// on the ruling.
fn rounding(size: f64) -> f64 {
    32.0 * f64::EPSILON * size
}

/// How the generator lies against the axis.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Lay {
    /// Square to it.
    Square,
    /// Along it, at the distance `r` from it.
    Along { r: f64 },
}

/// The pair, decided up front.
pub(super) struct Ruling<'a> {
    line: &'a Line,
    /// The net's parameter `u` at the ruling's angle
    /// ([`Screw::param_at`](crate::procedural::Screw::param_at); an end's own angle).
    u: f64,
    /// A point of the ruling (the image of `O`) and its direction (the image of `D`).
    p: Point3,
    d: Vec3,
    /// The generator's range in `v`.
    range: Extent1d,
    /// The angle from the ruling to the farther end of the turn.
    far: f64,
    lay: Lay,
    eps: f64,
}

/// `v` turned through `theta` about the unit `k`.
fn turned(v: Vec3, k: Vec3, theta: f64) -> Vec3 {
    let along = k * v.dot(k);
    let w = v - along;
    let (s, c) = fmath::sin_cos(theta);
    along + w * c + k.cross(w) * s
}

impl<'a> Ruling<'a> {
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
        if dl.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
            return None;
        }
        let size = |p: Point3| (p - Point3::ORIGIN).length();
        let reach = range.min().abs().max(range.max().abs()) * dl;
        let big = size(x0)
            + size(x1)
            + size(origin)
            + reach
            + size(a)
            + (lambda * turn.min().abs().max(turn.max().abs())).abs();
        let eps = rounding(big);
        let span = (x1 - x0).length();
        let up = direction.dot(k) / dl;
        let off = origin - a - k * (origin - a).dot(k);
        let lay = if up.abs() * (span + reach) <= eps {
            Lay::Square
        } else if (direction - k * direction.dot(k)).length() / dl * (span + reach) <= eps {
            if turn.length() >= TAU {
                return None;
            }
            Lay::Along { r: off.length() }
        } else {
            return None;
        };
        // The end rulings first (PF1577), then the one ruling a line between them can lie on
        // (PF1684): for a square generator the one at the line's height, for one along the
        // axis the one at the line's angle about it.
        let between = match lay {
            Lay::Square if lambda != 0.0 => Some((x0 - origin).dot(k) / lambda),
            Lay::Square => None,
            Lay::Along { r } => {
                let w = x0 - a - k * (x0 - a).dot(k);
                let phi = fmath::atan2(off.cross(w).dot(k), off.dot(w));
                (r > 0.0).then(|| phi + TAU * ((turn.min() - phi) / TAU).ceil())
            }
        };
        let inside = between.filter(|t| turn.min() < *t && *t < turn.max());
        for theta in [Some(turn.min()), Some(turn.max()), inside]
            .into_iter()
            .flatten()
        {
            let p = a + k * (lambda * theta) + turned(origin - a, k, theta);
            let d = turned(direction, k, theta);
            let from = |x: Point3| (x - p).cross(d).length() / dl;
            if from(x0) <= eps && from(x1) <= eps {
                let u = if inside == Some(theta) {
                    m.param_at(theta)
                } else {
                    theta
                };
                return Some(Self {
                    line,
                    u,
                    p,
                    d,
                    range,
                    far: (theta - turn.min()).max(turn.max() - theta),
                    lay,
                    eps,
                });
            }
        }
        None
    }

    /// Every place where the line over `ce` meets the surface inside `se`, within
    /// `res.zone()`: its stretch on the end ruling (module docs).
    pub(super) fn hits(
        &self,
        ce: &Extent1d,
        se: &Extent2d,
        res: Resolution,
    ) -> Result<Vec<CurveSurfaceHit>, SurfaceError> {
        let tol = res.zone().mm();
        if let Lay::Along { r } = self.lay
            && self.far > PI
            && 2.0 * r * fmath::sin(0.5 * self.far) <= tol + self.eps
        {
            return Err(SurfaceError::NurbsIntersection);
        }
        let ue = se.x_interval();
        let slack = 8.0 * f64::EPSILON * (1.0 + self.u.abs());
        if !ue.contains_value(self.u, slack) {
            return Ok(Vec::new());
        }
        let Some(ve) = se.y_interval().intersect(self.range) else {
            return Ok(Vec::new());
        };
        // The foot's `v` on the ruling, affine in the line's `t`.
        let dd = self.d.dot(self.d);
        let v_at = |t: f64| (self.line.point(t) - self.p).dot(self.d) / dd;
        let (t0, t1) = (ce.min(), ce.max());
        let (v0, v1) = (v_at(t0), v_at(t1));
        let slope = (v1 - v0) / (t1 - t0);
        if !(slope.is_finite() && slope != 0.0) {
            return Err(SurfaceError::NurbsIntersection);
        }
        let t_of = |v: f64| t0 + (v - v0) / slope;
        let (a, b) = (t_of(ve.min()), t_of(ve.max()));
        let (lo, hi) = (a.min(b).max(t0), a.max(b).min(t1));
        if lo > hi {
            return Ok(Vec::new());
        }
        let u = self.u.clamp(ue.min(), ue.max());
        if lo == hi {
            let v = v_at(lo).clamp(ve.min(), ve.max());
            return Ok(vec![CurveSurfaceHit::Point {
                t: lo,
                uv: Point2::new(u, v),
                point: self.line.point(lo),
                contact: Contact::Tangent,
            }]);
        }
        let t = Extent1d::new(lo, hi).ok_or(SurfaceError::NurbsIntersection)?;
        Ok(vec![CurveSurfaceHit::Overlap { t }])
    }
}

/// The exact pcurve over `ce` of a line lying on a ruling of the screw wall `q` (module docs:
/// an end ruling, or the one between the ends it can lie on; PF1684, the end face of one
/// thread inside the wall of another on the same helix): `u` the net's at the ruling's
/// angle, `v` the foot's on the ruling, affine in the line's parameter. `None` where the
/// pair does not take this route.
pub(crate) fn ruling_pcurve(c: &Curve, ce: &Extent1d, q: &Procedural) -> Option<Curve2> {
    let r = Ruling::of(c, ce, q)?;
    let dd = r.d.dot(r.d);
    let v_at = |t: f64| (r.line.point(t) - r.p).dot(r.d) / dd;
    let (t0, t1) = (ce.min(), ce.max());
    let slope = (v_at(t1) - v_at(t0)) / (t1 - t0);
    if !(slope.is_finite() && slope != 0.0) {
        return None;
    }
    Line2::new(
        Point2::new(r.u, v_at(t0) - slope * t0),
        Vec2::new(0.0, slope),
    )
    .ok()
    .map(Curve2::Line)
}

#[cfg(test)]
mod tests;
