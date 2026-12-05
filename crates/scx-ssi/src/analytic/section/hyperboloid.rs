// Written for solidcorex. Apache-2.0.
//! A line revolved about an axis it neither meets nor runs along: a patch of a hyperboloid
//! of one sheet, a quadric, and its plane sections in closed form.
//!
//! In axes about the waist (the generator's nearest approach to the axis, `x` towards it,
//! `z` along the axis, `y = z x x`) the generator is `(r0, k z, z)` and the surface is
//! `x^2 + y^2 = r0^2 + k^2 z^2`. A point's place in the procedural's turn is the angle that
//! carries the generator's point at its height to it.
//!
//! The section by a plane works as the cone's does ([`super::cone`]): in the plane's
//! coordinates `delta n + alpha e1 + beta e_t` about the waist's centre, the section is
//! `e alpha^2 - g alpha + beta^2 + c0 = 0` with the cone's `e = nz^2 - k^2 s^2` and
//! `g = 2 delta s nz (1 + k^2)`, and `c0 = delta^2 (s^2 - k^2 nz^2) - r0^2`. Completing the
//! square, `e (alpha - alpha_c)^2 + beta^2 = R`, `alpha_c = g / (2 e)`, `R = g^2/(4e) - c0`:
//! an ellipse for `e > 0`, both branches of a hyperbola for `e < 0`, the two rulings in the
//! plane where `R` is zero (a plane through a ruling: tangent where they cross), a parabola
//! where `e` is zero.

use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Generator, Revolution};

use super::super::Contact::Transversal;
use super::super::clip::{Axes, Side, angle_within, within};
use super::{Found, PRECISION, add, lean, scale};
use scx_curve::arcs::Arcs;

/// The turn of a procedural revolution's `u`: four quarter arcs over `[0, 1]` (the
/// surface's own, `scx_surface`'s `TURN`).
const TURN: Arcs = Arcs::turn(1.0);

/// A hyperboloid patch: the waist's axes, its radius and slope, and the extent's turn
/// angles and heights.
#[derive(Clone, Copy, Debug)]
pub(in crate::analytic) struct Hyperboloid {
    axes: Axes,
    r0: f64,
    k: f64,
    /// The sign of `S_u x S_v` against the gradient of `x^2 + y^2 - r0^2 - k^2 z^2`.
    sense: f64,
    /// The turn angles of the extent's `u` ends.
    angles: [f64; 2],
    /// The heights of the extent's `v` ends, lowest first.
    heights: [f64; 2],
}

impl Hyperboloid {
    /// `rev` over `e` when its generator is a line skew to the axis; `None` otherwise (a
    /// line meeting the axis or parallel to it, square to it, or a curve).
    pub(in crate::analytic) fn of(rev: &Revolution, e: &Extent2d) -> Option<Self> {
        let Generator::Line { origin, direction } = rev.generator() else {
            return None;
        };
        let z = rev.axis().as_vec();
        let p = origin - rev.origin();
        let dz = direction.dot(z);
        let pr = p - z * p.dot(z);
        let dr = direction - z * dz;
        let mm = dr.dot(dr);
        if dz == 0.0 || mm == 0.0 {
            return None;
        }
        let vw = -pr.dot(dr) / mm;
        let waist = pr + dr * vw;
        let r0 = waist.length();
        // A line through the axis to rounding is a cone's generator, not this kind.
        if r0 <= f64::EPSILON * p.length() {
            return None;
        }
        let x = waist * (1.0 / r0);
        let y = z.cross(x);
        let k = dr.dot(y) / dz;
        if !k.is_finite() {
            return None;
        }
        let centre = rev.origin() + z * (p.dot(z) + vw * dz);
        let axes = Axes { o: centre, x, y, z };
        let h = |v: f64| (v - vw) * dz;
        let (h0, h1) = (h(e.y_min()), h(e.y_max()));
        Some(Self {
            axes,
            r0,
            k,
            sense: dz.signum(),
            angles: [TURN.angle(e.x_min()), TURN.angle(e.x_max())],
            heights: [h0.min(h1), h0.max(h1)],
        })
    }

    /// The turn that carries the generator's point at `p`'s height to `p`.
    fn turn(&self, l: [f64; 3]) -> f64 {
        let [x, y, z] = l;
        let kz = self.k * z;
        fmath::atan2(self.r0 * y - kz * x, self.r0 * x + kz * y)
    }

    /// The turn angle and height of `p`.
    pub(in crate::analytic) fn step_of(&self, p: Point3) -> Point2 {
        let l = self.axes.local(p);
        Point2::new(self.turn(l), l[2])
    }

    pub(in crate::analytic) fn contains(&self, p: Point3, tol: f64) -> bool {
        let l = self.axes.local(p);
        let rho = fmath::hypot(l[0], l[1]).max(self.r0);
        within(l[2], self.heights, tol) && angle_within(self.turn(l), self.angles, tol / rho)
    }

    /// The extent's sides: the heights' planes, and for a turn short of a whole one the
    /// end rulings' planes along the axis (each the waist's tangent plane there, which holds
    /// that ruling).
    pub(in crate::analytic) fn sides(&self, out: &mut Vec<Side>) {
        let a = &self.axes;
        let [a0, a1] = self.angles;
        if a1 - a0 < super::super::clip::FULL_TURN {
            for t in [a0, a1] {
                let (s, c) = fmath::sin_cos(t);
                let w = a.x * c + a.y * s;
                out.push(Side::through(w, a.o + w * self.r0));
            }
        }
        for h in self.heights {
            out.push(Side::through(a.z, a.o + a.z * h));
        }
    }

    /// The procedural's normal direction (`S_u x S_v`, not unit) at its point `p`.
    pub(in crate::analytic) fn normal(&self, p: Point3) -> Vec3 {
        let [x, y, z] = self.axes.local(p);
        self.axes.vec([x, y, -self.k * self.k * z]) * self.sense
    }

    /// The section by the plane through `p0` square to `n` (module docs). `None` where the
    /// closed form is beyond its precision or the plane is parallel to an asymptote with no
    /// parabola to give.
    pub(in crate::analytic) fn section(
        &self,
        n: Vec3,
        p0: Point3,
        tol: f64,
        found: &mut Found,
    ) -> Option<()> {
        let axes = &self.axes;
        let (r0, k) = (self.r0, self.k);
        let kk = k * k;
        let (nl, s, e_r, e_t) = lean(axes, n);
        let nz = nl[2];
        let delta = n.dot(p0 - axes.o);
        let [z0, z1] = self.heights;
        let rho_at = |z: f64| fmath::hypot(r0, k * z);
        if nz != 0.0 {
            let hc = delta / nz;
            if s * rho_at(hc) <= tol * nz.abs() {
                // Square to the axis within the tolerance: the circle at that height.
                let rc = rho_at(hc);
                found.conic(
                    axes.point([0.0, 0.0, hc]),
                    axes.x * rc,
                    axes.y * rc,
                    true,
                    Transversal,
                );
                return Some(());
            }
        }
        if s == 0.0 {
            return None;
        }
        let e = nz * nz - kk * s * s;
        let g = 2.0 * delta * s * nz * (1.0 + kk);
        let c0 = delta * delta * (s * s - kk * nz * nz) - r0 * r0;
        let e1 = add(scale(e_r, -nz), scale([0.0, 0.0, 1.0], s));
        let at = |alpha: f64| axes.o + axes.vec(add(scale(nl, delta), scale(e1, alpha)));
        let alpha = |z: f64| (z - delta * nz) / s;
        let reach = alpha(z0).abs().max(alpha(z1).abs());
        if 2.0 * e.abs() * reach * reach <= tol * g.abs() {
            // Parallel to an asymptote within the tolerance over the heights: the parabola
            // beta^2 = g alpha - c0, as the cone's.
            let lines = -c0;
            if lines > 0.0
                && (g.abs() * reach + e.abs() * reach * reach) <= 2.0 * tol * lines.sqrt()
            {
                // Through the waist's centre along an asymptote too: the two parallel
                // rulings beta = +-sqrt(-c0) the plane holds.
                let b = lines.sqrt();
                for side in [1.0, -1.0] {
                    found.line(
                        at(0.0) + axes.vec(e_t) * (side * b),
                        axes.vec(e1),
                        Transversal,
                    )?;
                }
                return Some(());
            }
            if g.abs() * reach <= tol {
                return None;
            }
            let av = c0 / g;
            let f = 0.25 * g.abs();
            if f.max(av.abs()) * PRECISION > tol {
                return None;
            }
            let x = axes.vec(e1) * (f * g.signum());
            found.parabola(at(av), x, axes.vec(e_t) * (2.0 * f));
            return Some(());
        }
        let ac = g / (2.0 * e);
        let big_r = g * g / (4.0 * e) - c0;
        let (w1, wt) = (axes.vec(e1), axes.vec(e_t));
        let c = at(ac);
        if e > 0.0 {
            if big_r <= 0.0 {
                if (-big_r / e).sqrt() <= tol {
                    found.touches.push(c);
                }
                return Some(());
            }
            let (sa, sb) = ((big_r / e).sqrt(), big_r.sqrt());
            if sa.max(sb) <= tol {
                found.touches.push(c);
                return Some(());
            }
            if sa.max(sb).max(ac.abs()) * PRECISION > tol {
                return None;
            }
            found.conic(c, w1 * sa, wt * sb, false, Transversal);
            return Some(());
        }
        let ee = -e;
        // The hyperbola leaves its asymptotes by at most sqrt(|R| / (1 + |e|)), at its
        // vertices: within the tolerance it is the two rulings, crossing at its centre where
        // the plane is tangent.
        if (big_r.abs() / (1.0 + ee)).sqrt() <= tol {
            let q = ee.sqrt();
            found.line(c, w1 + wt * q, Transversal)?;
            found.line(c, w1 - wt * q, Transversal)?;
            found.branches.push(c);
            return Some(());
        }
        let (sa, sb) = if big_r > 0.0 {
            (big_r.sqrt(), (big_r / ee).sqrt())
        } else {
            ((-big_r / ee).sqrt(), (-big_r).sqrt())
        };
        if sa.max(sb).max(ac.abs()) * PRECISION > tol {
            return None;
        }
        for side in [1.0, -1.0] {
            if big_r > 0.0 {
                found.hyperbola(c, wt * (side * sa), w1 * sb);
            } else {
                found.hyperbola(c, w1 * (side * sa), wt * sb);
            }
        }
        Some(())
    }
}

#[cfg(test)]
#[path = "hyperboloid_tests.rs"]
mod tests;
