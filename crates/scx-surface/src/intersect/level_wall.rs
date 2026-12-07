// Written for solidcorex. Apache-2.0.
//! A level or upright curve against the wall a screw sweeps from a level circle, in closed
//! form: a body's
//! arcs and edges against the screw prism walls of its arcs beside the axis (row PF1917,
//! helical milling of a curved body).
//!
//! **The surface.** The screw about the axis through `A` along the unit `k`, lift `lambda =
//! pitch / 2 pi` per radian, no radial law, sweeps the circle `g(w) = O + a cos w + b sin w`
//! (`a`, `b` square to `k`, square to each other and of one length `R`; `w` the angle at
//! the generator's quarter-arc parameter `v`, `w = TURN.angle(v)`) into
//! `S(theta, v) = A + k lambda theta + R(theta) (g(w(v)) - A)`, `R(theta)` the turn about
//! `k`. Every point of the circle `G(theta) = S(theta, .)` is at the height
//! `h0 + lambda theta`, `h0` that of `O`, and the net's `u` there is
//! [`Screw::param_at`]`(theta)` (`theta` itself at a station).
//!
//! **A level curve** (a line square to the axis, or a circle whose plane is square to it), at
//! the height `hc`: only the circle at `theta_c = (hc - h0) / lambda` is at that height, so
//! the curve meets the wall exactly where it meets `G(theta_c)` in their common plane:
//!
//! - a circle (centre `c`, radius `r`) at `d` from `G`'s centre: the distance of its point at
//!   `t` from that centre is `sqrt(d^2 + r^2 + 2 r d cos(t - t0))`, so it meets `G` where
//!   `cos(t - t0) = (R^2 - r^2 - d^2) / (2 r d)`: two crossings, or one touch where the two
//!   lie within the tolerance of each other or the nearest approach is within it. With
//!   `d = 0` and `r = R` (to the tolerance) it lies on `G` over the angles the face's window
//!   holds: an overlap, closing to a point where the window and the curve's extent share an
//!   end only (an arc beside its own continuation, the rod's two half rims);
//! - a line: the quadratic of its distance from `G`'s centre, crossings or a touch alike.
//!
//! The wall's tangent plane holds `G`'s tangent and a direction that rises (`lambda != 0`), so
//! a curve crossing `G` in the plane crosses the wall, and one touching `G` touches it. A
//! point within the tolerance of `G` in the plane is within it of the wall (the wall is no
//! farther than `G`); the wall leans by its rise, so a point a little farther from `G` in the
//! plane may be nearer the wall than the tolerance, and is not reported: closed forms of the
//! geometry, the tolerance read in the level plane, as [`screw_wall`](super::screw_wall)
//! reads a level line against its ruling. A curve whose height is past the turn's end by no
//! more than `tol / |lambda|` is read against the end circle.
//!
//! **A line along the axis**, off it at the distance `rho`: the wall's points at `rho` from
//! the axis are the turns of the generator's points at `rho` from it, where the generator's
//! circle meets the circle of radius `rho` about the axis in the generator's plane (two
//! crossings, or one touch as above). Each such point `g` lies on the line at the turn
//! `theta` carrying `g` onto the line's angle, a whole number of turns on, at the height
//! `h0 + lambda theta`; the line crosses the wall there, or touches it where the two circles
//! touch (the wall's tangent plane then holds the axis). The rod's characteristic line
//! passes its front rim's wall so, at the rim's end.
//!
//! **Where it is taken.** Decided up front from the definitions: a screw that rises, with no
//! radial law, of a circle generator square to the axis (to the rounding of the coordinates),
//! and a line square to the axis or a circle whose plane is square to it, or a line along the
//! axis off it beside a generator whose centre is off it. Any other pair
//! takes the other routes as before. Closed forms: nothing is sampled.

// `!(x <= bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::f64::consts::TAU;

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};

use super::{Contact, CurveSurfaceHit};
use crate::error::SurfaceError;
use crate::procedural::{Definition, Generator, Motion, Procedural, Screw, TURN};

/// The rounding of a coordinate of size `size` (as [`screw_wall`](super::screw_wall) reads it).
fn rounding(size: f64) -> f64 {
    32.0 * f64::EPSILON * size
}

/// `v` turned through `theta` about the unit `k`.
fn turned(v: Vec3, k: Vec3, theta: f64) -> Vec3 {
    let along = k * v.dot(k);
    let w = v - along;
    let (s, c) = fmath::sin_cos(theta);
    along + w * c + k.cross(w) * s
}

/// The level curve.
#[derive(Clone, Copy, Debug)]
enum Level {
    /// A line: a point and its direction (square to the axis).
    Line { p: Point3, d: Vec3 },
    /// A line along the axis, off it: a point and its direction.
    Upright { p: Point3, d: Vec3 },
    /// A circle: its centre, radius, and the unit `x` and `y` its point at `t` is
    /// `c + r (x cos t + y sin t)` along (its sense folded into `y`).
    Circle { c: Point3, r: f64, x: Vec3, y: Vec3 },
}

/// The pair, decided up front.
pub(super) struct LevelWall<'a> {
    curve: &'a Curve,
    level: Level,
    screw: &'a Screw,
    a: Point3,
    k: Vec3,
    lambda: f64,
    /// The generator's centre and semi-diameters, and its radius.
    origin: Point3,
    ga: Vec3,
    gb: Vec3,
    radius: f64,
    /// The generator's range in `v`, and the turn.
    range: Extent1d,
    turn: Extent1d,
    /// The curve's height above `A` along `k`.
    height: f64,
}

/// A place on the curve: its `t`, and how it meets the wall.
type Place = (f64, Contact);

impl<'a> LevelWall<'a> {
    /// The pair when `c` over `ce` and the procedural surface `q` take this route.
    pub(super) fn of(c: &'a Curve, ce: &Extent1d, q: &'a Procedural) -> Option<Self> {
        let Definition::Sweep(w) = q.definition() else {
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
        if !(lambda != 0.0 && lambda.is_finite()) {
            return None;
        }
        let radius = ga.length();
        if !(radius > 0.0) {
            return None;
        }
        let size = |p: Point3| (p - Point3::ORIGIN).length();
        let turn = m.turn();
        let rise = (lambda * turn.min().abs().max(turn.max().abs())).abs();
        let (level, reach) = match c {
            Curve::Line(line) => {
                let (x0, x1) = (line.point(ce.min()), line.point(ce.max()));
                let d = line.direction();
                let span = (x1 - x0).length();
                let dl = d.length();
                if !(dl > 0.0) {
                    return None;
                }
                let eps = rounding(size(x0) + size(x1) + size(origin) + size(a) + radius + rise);
                if d.dot(k).abs() / dl * span <= eps {
                    (Level::Line { p: x0, d }, (eps, x0))
                } else if d.cross(k).length() / dl * span <= eps {
                    // Off the axis, beside a generator not centred on it.
                    let off = |x: Point3| (x - a).cross(k).length();
                    if off(x0) <= eps || off(origin) <= eps {
                        return None;
                    }
                    (Level::Upright { p: x0, d }, (eps, x0))
                } else {
                    return None;
                }
            }
            Curve::Circle(circle) => {
                let f = circle.frame();
                let r = circle.radius().mm();
                let z = f.z().as_vec();
                let cc = f.origin();
                let eps = rounding(size(cc) + r + size(origin) + size(a) + radius + rise);
                if !(z.cross(k).length() * r <= eps) {
                    return None;
                }
                let y = f.y().as_vec() * circle.sense().sign();
                (
                    Level::Circle {
                        c: cc,
                        r,
                        x: f.x().as_vec(),
                        y,
                    },
                    (eps, cc),
                )
            }
            _ => return None,
        };
        let (eps, at) = reach;
        // The generator: a circle square to the axis.
        let square = ga.dot(k).abs() <= eps
            && gb.dot(k).abs() <= eps
            && (gb.length() - radius).abs() <= eps
            && ga.dot(gb).abs() <= eps * radius;
        if !square {
            return None;
        }
        Some(Self {
            curve: c,
            level,
            screw: m,
            a,
            k,
            lambda,
            origin,
            ga,
            gb,
            radius,
            range: w.range(),
            turn,
            height: (at - a).dot(k),
        })
    }

    /// `x` with its part along the axis taken out.
    fn flat(&self, x: Vec3) -> Vec3 {
        x - self.k * x.dot(self.k)
    }

    /// Every place where the curve over `ce` meets the surface inside `se`, within
    /// `res.zone()` (module docs).
    pub(super) fn hits(
        &self,
        ce: &Extent1d,
        se: &Extent2d,
        res: Resolution,
    ) -> Result<Vec<CurveSurfaceHit>, SurfaceError> {
        let tol = res.zone().mm();
        if let Level::Upright { p, d } = self.level {
            return Ok(self.upright(p, d, ce, se, tol));
        }
        let h0 = (self.origin - self.a).dot(self.k);
        let raw = (self.height - h0) / self.lambda;
        let slack = tol / self.lambda.abs();
        let (t0, t1) = (self.turn.min(), self.turn.max());
        if !(raw >= t0 - slack && raw <= t1 + slack) {
            return Ok(Vec::new());
        }
        let theta = raw.clamp(t0, t1);
        let u = if theta == t0 || theta == t1 {
            theta
        } else {
            self.screw.param_at(theta)
        };
        let ue = se.x_interval();
        if !ue.contains_value(u, 8.0 * f64::EPSILON * (1.0 + u.abs())) {
            return Ok(Vec::new());
        }
        let u = u.clamp(ue.min(), ue.max());
        let Some(ve) = se.y_interval().intersect(self.range) else {
            return Ok(Vec::new());
        };
        // The generator's circle at `theta`: its centre, and the unit semi-diameters.
        let centre =
            self.a + self.k * (self.lambda * theta) + turned(self.origin - self.a, self.k, theta);
        let ea = turned(self.ga, self.k, theta) * (1.0 / self.radius);
        let eb = turned(self.gb, self.k, theta) * (1.0 / self.gb.length());
        let window = (TURN.angle(ve.min()), TURN.angle(ve.max()));
        let wslack = tol / self.radius;
        // The generator's angle `w` (in the window) at a point of the plane, and its `v`.
        let v_of = |p: Point3| -> Option<f64> {
            let q = self.flat(p - centre);
            let mut w = fmath::atan2(q.dot(eb), q.dot(ea));
            w += TAU * ((window.0 - wslack - w) / TAU).ceil();
            if w > window.1 + wslack {
                return None;
            }
            Some(
                TURN.parameter(w.clamp(window.0, window.1))
                    .clamp(ve.min(), ve.max()),
            )
        };
        let mut hits = Vec::new();
        let mut places: Vec<Place> = Vec::new();
        match self.level {
            Level::Line { p, d } => {
                let q = self.flat(p - centre);
                let dd = self.flat(d);
                let aa = dd.dot(dd);
                let tf = -q.dot(dd) / aa;
                let foot = (q + dd * tf).length();
                let (r, sl) = (self.radius, aa.sqrt());
                // `p` is the line's point at `ce.min()`: places in `t` from there.
                let at = |s: f64| ce.min() + s;
                if foot <= r {
                    let dt = (r * r - foot * foot).max(0.0).sqrt() / sl;
                    if 2.0 * dt * sl <= tol {
                        places.push((at(tf), Contact::Tangent));
                    } else {
                        places.push((at(tf - dt), Contact::Crossing));
                        places.push((at(tf + dt), Contact::Crossing));
                    }
                } else if foot - r <= tol {
                    places.push((at(tf), Contact::Tangent));
                }
                let reach = tol / sl;
                for (t, contact) in places {
                    if !(t >= ce.min() - reach && t <= ce.max() + reach) {
                        continue;
                    }
                    let t = t.clamp(ce.min(), ce.max());
                    self.place(t, contact, u, &v_of, &mut hits);
                }
            }
            Level::Upright { .. } => {}
            Level::Circle { c, r, x, y } => {
                let dv = self.flat(c - centre);
                let dist = dv.length();
                let big = self.radius;
                let reach = tol / r;
                if dist <= tol {
                    if (r - big).abs() > tol {
                        return Ok(Vec::new());
                    }
                    // On the generator's circle: `w(t) = sign t + off`.
                    let sign = if x.cross(y).dot(ea.cross(eb)) > 0.0 {
                        1.0
                    } else {
                        -1.0
                    };
                    let off = fmath::atan2(x.dot(eb), x.dot(ea));
                    let (lo, hi) = if sign > 0.0 {
                        (window.0 - off, window.1 - off)
                    } else {
                        (off - window.1, off - window.0)
                    };
                    let k0 = ((ce.min() - reach - hi) / TAU).ceil();
                    let mut n = k0;
                    while lo + TAU * n <= ce.max() + reach {
                        let (a, b) = ((lo + TAU * n).max(ce.min()), (hi + TAU * n).min(ce.max()));
                        if b - a > reach {
                            let t = Extent1d::new(a, b).ok_or(SurfaceError::NurbsIntersection)?;
                            hits.push(CurveSurfaceHit::Overlap { t });
                        } else if b - a >= -reach {
                            let t = (0.5 * (a + b)).clamp(ce.min(), ce.max());
                            self.place(t, Contact::Tangent, u, &v_of, &mut hits);
                        }
                        n += 1.0;
                    }
                } else {
                    let t0 = fmath::atan2(dv.dot(y), dv.dot(x));
                    let cv = (big * big - r * r - dist * dist) / (2.0 * r * dist);
                    if cv.abs() <= 1.0 {
                        let delta = fmath::acos(cv);
                        if 2.0 * r * fmath::sin(delta) <= tol {
                            let t = if cv > 0.0 {
                                t0
                            } else {
                                t0 + core::f64::consts::PI
                            };
                            places.push((t, Contact::Tangent));
                        } else {
                            places.push((t0 - delta, Contact::Crossing));
                            places.push((t0 + delta, Contact::Crossing));
                        }
                    } else if cv > 1.0 {
                        if big - (dist + r) <= tol {
                            places.push((t0, Contact::Tangent));
                        }
                    } else if (dist - r).abs() - big <= tol {
                        places.push((t0 + core::f64::consts::PI, Contact::Tangent));
                    }
                    for (t, contact) in places {
                        let Some(t) = self.on_extent(t, ce, tol) else {
                            continue;
                        };
                        self.place(t, contact, u, &v_of, &mut hits);
                    }
                }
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

    /// [`Self::hits`] of a line along the axis through `p` (the line's point at `ce.min()`)
    /// with the direction `d` (module docs).
    fn upright(
        &self,
        p: Point3,
        d: Vec3,
        ce: &Extent1d,
        se: &Extent2d,
        tol: f64,
    ) -> Vec<CurveSurfaceHit> {
        let Some(ve) = se.y_interval().intersect(self.range) else {
            return Vec::new();
        };
        let window = (TURN.angle(ve.min()), TURN.angle(ve.max()));
        let wslack = tol / self.radius;
        let q = self.flat(p - self.a);
        let rho = q.length();
        let gc = self.flat(self.origin - self.a);
        let dist = gc.length();
        let big = self.radius;
        let ea = self.ga * (1.0 / big);
        let eb = self.gb * (1.0 / self.gb.length());
        // The generator's points at `rho` from the axis: `|gc + R e(w)|^2 = rho^2`, `gc . e(w)
        // = dist cos(w - w0)`.
        let w0 = fmath::atan2(gc.dot(eb), gc.dot(ea));
        let cv = (rho * rho - dist * dist - big * big) / (2.0 * big * dist);
        let mut places: Vec<(f64, Contact)> = Vec::new();
        if cv.abs() <= 1.0 {
            let delta = fmath::acos(cv);
            if 2.0 * big * fmath::sin(delta) <= tol {
                let w = if cv > 0.0 {
                    w0
                } else {
                    w0 + core::f64::consts::PI
                };
                places.push((w, Contact::Tangent));
            } else {
                places.push((w0 - delta, Contact::Crossing));
                places.push((w0 + delta, Contact::Crossing));
            }
        } else if cv > 1.0 {
            if rho - (dist + big) <= tol {
                places.push((w0, Contact::Tangent));
            }
        } else if (dist - big).abs() - rho <= tol {
            places.push((w0 + core::f64::consts::PI, Contact::Tangent));
        }
        let h0 = (self.origin - self.a).dot(self.k);
        let hp = (p - self.a).dot(self.k);
        let rate = d.dot(self.k);
        let (t0, t1) = (self.turn.min(), self.turn.max());
        let tslack = tol / rho;
        let reach = tol / d.length();
        let ue = se.x_interval();
        let mut hits = Vec::new();
        for (w, contact) in places {
            let mut w = w + TAU * ((window.0 - wslack - w) / TAU).ceil();
            if w > window.1 + wslack {
                continue;
            }
            w = w.clamp(window.0, window.1);
            let v = TURN.parameter(w).clamp(ve.min(), ve.max());
            let (cw, sw) = (fmath::cos(w), fmath::sin(w));
            let g = gc + (ea * cw + eb * sw) * big;
            // The turn carrying `g` onto `q`, a whole number of turns on.
            let phi = fmath::atan2(g.cross(q).dot(self.k), g.dot(q));
            let mut theta = phi + TAU * ((t0 - tslack - phi) / TAU).ceil();
            while theta <= t1 + tslack {
                let th = theta.clamp(t0, t1);
                theta += TAU;
                let u = if th == t0 || th == t1 {
                    th
                } else {
                    self.screw.param_at(th)
                };
                if !ue.contains_value(u, 8.0 * f64::EPSILON * (1.0 + u.abs())) {
                    continue;
                }
                let t = ce.min() + (h0 + self.lambda * th - hp) / rate;
                if !(t >= ce.min() - reach && t <= ce.max() + reach) {
                    continue;
                }
                let t = t.clamp(ce.min(), ce.max());
                hits.push(CurveSurfaceHit::Point {
                    t,
                    uv: Point2::new(u.clamp(ue.min(), ue.max()), v),
                    point: self.curve.point(t),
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
        hits
    }

    /// The circle's angle `t` moved a whole number of turns into `ce`, or the end of `ce`
    /// whose point is within `tol` of the place; `None` where it lies off the arc.
    fn on_extent(&self, t: f64, ce: &Extent1d, tol: f64) -> Option<f64> {
        let place = self.curve.point(t);
        for end in [ce.min(), ce.max()] {
            if (self.curve.point(end) - place).length() <= tol {
                return Some(end);
            }
        }
        let t = t + TAU * ((ce.min() - t) / TAU).ceil();
        (t <= ce.max()).then_some(t)
    }

    /// The hit at the curve's `t`, where the wall's window holds it.
    fn place(
        &self,
        t: f64,
        contact: Contact,
        u: f64,
        v_of: &dyn Fn(Point3) -> Option<f64>,
        hits: &mut Vec<CurveSurfaceHit>,
    ) {
        let point = self.curve.point(t);
        if let Some(v) = v_of(point) {
            hits.push(CurveSurfaceHit::Point {
                t,
                uv: Point2::new(u, v),
                point,
                contact,
            });
        }
    }
}

#[cfg(test)]
mod tests;
