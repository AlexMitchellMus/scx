// Written for solidcorex. Apache-2.0.
//! A screw's path of a point against a wall the same screw sweeps from a line square to or
//! along its axis, in closed form (BB2: brep-bench `fine-thread-with-sharp-crests`, the
//! corner paths of one prism against the walls of the next, which the Boolean met as an
//! edge on a face trimmed from a wall it shares a rim with).
//!
//! **The pair.** The screw about the axis through `A` along the unit `k`, lift `lambda =
//! pitch / 2 pi` per radian, no radial law, moves every point rigidly: `M(theta) x = A + k
//! (h + lambda theta) + R(theta) x_flat` for `x - A = k h + x_flat`. The curve is the net's
//! row of a point `P` ([`Screw::path`]: its parameter the net's `u`, its angle `theta =
//! turn_at(u)`), the wall `S(phi, v) = M(phi) G(v)` for the generator `G(v) = O + D v`. Both are
//! unions of the screw's orbits, and the screw is an isometry, so `M(theta) P = M(phi) G(v)`
//! exactly where `M(psi) P = G(v)` for `psi = theta - phi`: the helix meets the wall only
//! where the helix of `P` meets the generator, at a relative angle `psi`, and there it lies on
//! the wall over every `theta` whose `phi = theta - psi` the wall's window holds. So the
//! answer is overlaps (or nothing), never a crossing. For the same reason the distance between
//! the helix and the whole wall is the least over `psi` of `|M(psi) P - G(v)|`.
//!
//! - **A generator square to the axis** (level, at the height `hG`): only `psi0 = (hG - hP) /
//!   lambda` brings `P` to its height. Where `R(psi0) P` is within the tolerance of the
//!   generator's line in that plane, the helix lies on the wall; where it is farther than the
//!   tolerance plus how far the plan moves (`|P_flat| tol / |lambda|`) over the turns that keep
//!   the height within the tolerance, it misses. Between, it is undecided.
//! - **A generator along the axis** (the wall on the cylinder of radius `r`): every point of
//!   the wall is at `r`, so a helix at another radius by more than the tolerance misses. At
//!   `r`, `psi` turns `P` onto the generator's angle a whole number of turns on, `psi_n =
//!   psi_0 + 2 pi n`, each at one `v` (its height), kept where the `v` falls in the window.
//!
//! **The curve's kind.** The curve is the screw's row of `P` when its knots are the screw's
//! (degree 2, each station doubled), forward or run back (`t = -u`), and its control points and
//! weights are those [`Screw::path`] gives the point its first control point screws back to,
//! each within the rounding. Decided up front; any other pair takes the other routes. Closed
//! forms: nothing is sampled.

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
use scx_nurbs::NurbsCurve;

use super::{Contact, CurveSurfaceHit};
use crate::error::SurfaceError;
use crate::procedural::{Definition, Generator, Motion, Procedural, Screw};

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

/// How the generator lies against the axis.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Lay {
    /// Square to it.
    Level,
    /// Along it.
    Upright,
}

/// The pair, decided up front.
pub(super) struct HelixWall<'a> {
    screw: &'a Screw,
    /// The axis point and direction, and the lift per radian.
    a: Point3,
    k: Vec3,
    lambda: f64,
    /// The point whose path the curve is, and whether the curve runs back (`t = -u`).
    p: Point3,
    back: bool,
    /// The generator's point and direction, and its range in `v`.
    origin: Point3,
    direction: Vec3,
    range: Extent1d,
    lay: Lay,
    eps: f64,
}

/// The point `P` whose screw row `n` is, and whether `n` runs back, where it is one.
// perf: added work (BB2): every NURBS curve met with a screw wall in stage 2 (and
// `reads_exactly_along`) is compared knot by knot with the screw's stations, and on a match
// point by point with `Screw::path`, before the net is read: O(stations) per pair.
fn row_of(n: &NurbsCurve<3>, m: &Screw, eps: impl Fn(f64) -> f64) -> Option<(Point3, bool)> {
    let st = m.stations();
    let (&first, &last) = (st.first()?, st.last()?);
    let knots = n.knots();
    if n.degree() != 2 || knots.len() != 2 * st.len() + 2 {
        return None;
    }
    // The row's knots: the ends three times, each inner station twice.
    let row = |i: usize| -> f64 {
        let j = match i {
            0..=2 => 0,
            _ if i + 3 >= knots.len() => st.len() - 1,
            _ => (i - 1) / 2,
        };
        st.get(j).copied().unwrap_or(f64::NAN)
    };
    let forward = (0..knots.len()).all(|i| knots.get(i) == Some(&row(i)));
    let back = !forward
        && (0..knots.len()).all(|i| knots.get(knots.len() - 1 - i).map(|&x| -x) == Some(row(i)));
    if !(forward || back) {
        return None;
    }
    let pts = n.points();
    let w = n.weights()?;
    let start = if forward { pts.first()? } else { pts.last()? };
    // The first control point is `P` screwed to the first station: screw it back.
    let (a, k) = (m.origin(), m.axis().as_vec());
    let lambda = m.pitch() / TAU;
    let q = Point3::from_array(*start) - a;
    let h = q.dot(k);
    let p = a + k * (h - lambda * first) + turned(q - k * h, k, -first);
    let path = m.path(p).ok()?;
    let (pp, pw) = (path.points(), path.weights()?);
    if pp.len() != pts.len() || pw.len() != w.len() {
        return None;
    }
    let size = (q.length() + (a - Point3::ORIGIN).length() + (lambda * last).abs()).max(1.0);
    let tol = eps(size);
    let same = (0..pts.len()).all(|i| {
        let j = if forward { i } else { pts.len() - 1 - i };
        match (pts.get(j), pp.get(i), w.get(j), pw.get(i)) {
            (Some(x), Some(y), Some(&wx), Some(&wy)) => {
                (Point3::from_array(*x) - Point3::from_array(*y)).length() <= tol
                    && (wx - wy).abs() <= eps(wy.abs())
            }
            _ => false,
        }
    });
    same.then_some((p, back))
}

impl<'a> HelixWall<'a> {
    /// The pair when `c` and the procedural surface `q` take this route.
    pub(super) fn of(c: &Curve, q: &'a Procedural) -> Option<Self> {
        let (Curve::Nurbs(n), Definition::Sweep(w)) = (c, q.definition()) else {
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
        let range = w.range();
        let dl = direction.length();
        if !(dl > 0.0) {
            return None;
        }
        let (p, back) = row_of(n, m, rounding)?;
        let size = |x: Point3| (x - Point3::ORIGIN).length();
        let reach = range.min().abs().max(range.max().abs()) * dl;
        let turn = m.turn();
        let big = size(p)
            + size(origin)
            + reach
            + size(a)
            + (lambda * turn.min().abs().max(turn.max().abs())).abs();
        let eps = rounding(big);
        if !(lambda.abs() * TAU > eps) {
            return None;
        }
        let lay = if (direction - k * direction.dot(k)).length() / dl * reach <= eps {
            Lay::Upright
        } else if (direction.dot(k) / dl).abs() * reach <= eps {
            Lay::Level
        } else {
            return None;
        };
        Some(Self {
            screw: m,
            a,
            k,
            lambda,
            p,
            back,
            origin,
            direction,
            range,
            lay,
            eps,
        })
    }

    /// The relative angles `psi` (module docs) at which the helix lies on the generator's
    /// line, each with its `v`; [`SurfaceError::Undecided`] (at `at`) where the helix is
    /// within the tolerance of the wall's reach but not decided on or off it.
    fn meetings(&self, tol: f64, at: f64) -> Result<Vec<(f64, f64)>, SurfaceError> {
        let k = self.k;
        let p = self.p - self.a;
        let hp = p.dot(k);
        let pf = p - k * hp;
        let g = self.origin - self.a;
        let hg = g.dot(k);
        let gf = g - k * hg;
        let rp = pf.length();
        let undecided = Err(SurfaceError::Undecided { t: at });
        Ok(match self.lay {
            Lay::Level => {
                let psi = (hg - hp) / self.lambda;
                let q = turned(pf, k, psi);
                let d = self.direction - k * self.direction.dot(k);
                let dd = d.dot(d);
                let v = (q - gf).dot(d) / dd;
                let off = (q - gf - d * v).length();
                // The plan moves at most `rp` per radian, the height `lambda`.
                let drift = rp * tol / self.lambda.abs();
                if off <= tol {
                    vec![(psi, v)]
                } else if off > tol + drift + self.eps {
                    Vec::new()
                } else {
                    return undecided;
                }
            }
            Lay::Upright => {
                let rg = gf.length();
                if (rp - rg).abs() > tol + self.eps {
                    return Ok(Vec::new());
                }
                if !(rp > self.eps && rg > self.eps) {
                    return undecided;
                }
                let rise = self.direction.dot(k);
                // `psi_0`: `P`'s angle onto the generator's.
                let psi0 = fmath::atan2(pf.cross(gf).dot(k), pf.dot(gf));
                // Heights `hp + lambda psi = hg + rise v` with `v` in the range.
                let (v0, v1) = (self.range.min(), self.range.max());
                let (h0, h1) = (hg + rise * v0, hg + rise * v1);
                let (lo, hi) = (h0.min(h1), h0.max(h1));
                let slack = (tol + self.eps) / self.lambda.abs();
                let first = ((lo - hp) / self.lambda - psi0) / TAU;
                let last = ((hi - hp) / self.lambda - psi0) / TAU;
                let (first, last) = (
                    (first.min(last) - slack).ceil(),
                    (first.max(last) + slack).floor(),
                );
                if !(first.is_finite() && last.is_finite() && last - first <= 1e6) {
                    return undecided;
                }
                let mut out = Vec::new();
                let mut n = first;
                while n <= last {
                    let psi = psi0 + TAU * n;
                    n += 1.0;
                    let v = (hp + self.lambda * psi - hg) / rise;
                    out.push((psi, v));
                }
                out
            }
        })
    }

    /// Every place where the curve over `ce` meets the surface inside `se`, within
    /// `res.zone()`: overlaps (module docs), a stretch shorter than the tolerance answered
    /// as the touch at its middle.
    pub(super) fn hits(
        &self,
        c: &Curve,
        ce: &Extent1d,
        se: &Extent2d,
        res: Resolution,
    ) -> Result<Vec<CurveSurfaceHit>, SurfaceError> {
        let tol = res.zone().mm();
        let turn = self.screw.turn();
        let Some(ue) = se.x_interval().intersect(turn) else {
            return Ok(Vec::new());
        };
        let Some(ve) = se.y_interval().intersect(self.range) else {
            return Ok(Vec::new());
        };
        let m = self.screw;
        // The wall's window and the curve's, as angles (`turn_at` is monotone).
        let (f0, f1) = (m.turn_at(ue.min()), m.turn_at(ue.max()));
        let u_of = |t: f64| if self.back { -t } else { t };
        let (c0, c1) = {
            let (x, y) = (m.turn_at(u_of(ce.min())), m.turn_at(u_of(ce.max())));
            (x.min(y), x.max(y))
        };
        let speed = {
            let pf = self.p - self.a;
            let rp = (pf - self.k * pf.dot(self.k)).length();
            fmath::hypot(rp, self.lambda)
        };
        let dl = self.direction.length();
        let mut out = Vec::new();
        for (psi, v) in self.meetings(tol, ce.mid())? {
            // The `v` in the face's window, within the tolerance; past it by more than the
            // tolerance plus the drift of the module docs, none; between, undecided.
            let past = (ve.min() - v).max(v - ve.max()).max(0.0) * dl;
            if past > tol {
                let pf = self.p - self.a;
                let drift = (pf - self.k * pf.dot(self.k)).length() * tol / self.lambda.abs();
                if past > tol + drift + self.eps {
                    continue;
                }
                return Err(SurfaceError::Undecided { t: ce.mid() });
            }
            let v = v.clamp(ve.min(), ve.max());
            let (th0, th1) = (c0.max(f0 + psi), c1.min(f1 + psi));
            if !(th0 <= th1 + tol / speed) {
                continue;
            }
            let t_of = |theta: f64| {
                let u = m.param_at(theta.clamp(turn.min(), turn.max()));
                if self.back { -u } else { u }
            };
            if (th1 - th0) * speed <= tol {
                let theta = 0.5 * (th0 + th1);
                let t = t_of(theta).clamp(ce.min(), ce.max());
                let phi = (theta - psi).clamp(f0, f1);
                out.push(CurveSurfaceHit::Point {
                    t,
                    uv: Point2::new(m.param_at(phi).clamp(ue.min(), ue.max()), v),
                    point: c.point(t),
                    contact: Contact::Tangent,
                });
                continue;
            }
            let (a, b) = (t_of(th0), t_of(th1));
            let (a, b) = (a.min(b).max(ce.min()), a.max(b).min(ce.max()));
            if let Some(t) = Extent1d::new(a, b) {
                out.push(CurveSurfaceHit::Overlap { t });
            }
        }
        out.sort_by(|x, y| x.order_t().total_cmp(&y.order_t()));
        Ok(out)
    }
}
