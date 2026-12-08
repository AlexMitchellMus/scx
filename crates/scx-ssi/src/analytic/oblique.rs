// Written for solidcorex. Apache-2.0.
//! A cylinder against the extrusion of one of its own circles along a direction off the
//! circle's plane and off the axis (row PF2021: the rim of a cylinder's wall slid aslant,
//! against the cylinder it came from and against its slid copy, which holds the rim's other
//! end).
//!
//! The extrusion `C(v) + v E` holds the circle `C + s E` at each `v = s`; the pair is taken
//! where one of them (the `s` that carries the centre nearest the axis) is on the cylinder.
//! In the cylinder's axes, `z` the axis and `o` that circle's centre on it, the extrusion is
//! `C(theta) + t E`, `C(theta) = o + R c(theta)` with `c` the unit radial direction. Let `w`
//! be `E`'s part square to the axis. A point of the extrusion is on the cylinder where
//! `|R c + t w|^2 = R^2`, that is `t (2 R c . w + t |w|^2) = 0`: at `t = 0` (the circle
//! itself) or at `t = -2 R (c . w) / |w|^2`. There the radial part `R c + t w` is `R c`
//! reflected in the line square to `w`, and the height `t (E . z)` is linear in it: the
//! second branch is the plane section of the cylinder through `o` whose radial part `R c'`
//! stands at the height `2 k R (c' . w^)`, `k = (E . z) / |w|`: the ellipse
//! `o + cos phi R (w^ + 2 k z) + sin phi R (z x w^)`. The two conics cross at the points
//! where `c . w = 0` (the silhouette of the cylinder along `E`, `o +- R (z x w^)`), where
//! the surfaces touch (`E` lies in the cylinder's tangent plane there): both conics are cut
//! there ([`super::clip::Raw::branch_at`]), and the point is kept as a touch, as the plane
//! sections keep their branch points. Elsewhere both conics are transversal.
//!
//! The pair is taken when the extrusion's generator is a circle (square semi-diameters of
//! one length within the rounding) lying on the cylinder within the tolerance: its centre's
//! distance from the axis, its radius's difference from the cylinder's and its plane's tilt
//! off square to the axis over its radius, summed. A direction whose part across the axis
//! moves no point of the extrusion's extent by more than the tolerance (the extrusion lies on
//! the cylinder) falls through, as does every other pair. Decided up front from the shapes,
//! before any solve. The pin meets the pair with its general intersector (`srf_srf_intersection`),
//! which marches out of the touch.

use core::f64::consts::TAU;

use scx_curve::arcs::Arcs;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Closed, Cylinder, Definition, Extrusion, Generator, Surface};

use super::Contact::Transversal;
use super::Intersection;
use super::clip::{Clip, FULL_TURN, Part, Side, angle_within, within};
use super::section::{Found, clipped};

/// The turn of a conic extrusion's `u`: four quarter arcs over `[0, 1]` (the surface's own,
/// `scx_surface`'s `TURN`).
const TURN: Arcs = Arcs::turn(1.0);

/// The rounding allowed a circle's semi-diameters (as `scx_surface`'s oblique target).
const ROUND: f64 = 1e3 * f64::EPSILON;

/// A circle's extrusion over an extent: the circle's centre `o`, its unit semi-diameters
/// `x`, `y` and normal `z = x x y`, its radius, the direction `E`, the extent's turn angles
/// of `u` and its `v` range.
#[derive(Clone, Copy, Debug)]
pub(in crate::analytic) struct Oblique {
    o: Point3,
    x: Vec3,
    y: Vec3,
    z: Vec3,
    r: f64,
    along: Vec3,
    angles: [f64; 2],
    v: [f64; 2],
}

impl Oblique {
    /// `e` over `ex` when its generator is a circle within the rounding; `None` otherwise.
    fn of(e: &Extrusion, ex: &Extent2d) -> Option<Self> {
        let Generator::Conic { origin, a, b } = e.generator() else {
            return None;
        };
        let r = a.length();
        if r.is_nan()
            || r <= 0.0
            || (b.length() - r).abs() > ROUND * r
            || a.dot(b).abs() > ROUND * r * r
        {
            return None;
        }
        let x = a * (1.0 / r);
        let y = b * (1.0 / b.length());
        let z = x.cross(y).normalized()?.as_vec();
        let along = e.along();
        if along.dot(z) == 0.0 {
            return None;
        }
        let (a0, a1) = (TURN.angle(ex.x_min()), TURN.angle(ex.x_max()));
        Some(Self {
            o: origin,
            x,
            y,
            z,
            r,
            along,
            angles: [a0, a1],
            v: [ex.y_min(), ex.y_max()],
        })
    }

    /// The point's `v` (its height over `E . z`) and its radial part from the circle's centre
    /// on the circle's plane.
    fn foot(&self, p: Point3) -> (f64, Vec3) {
        let t = (p - self.o).dot(self.z) / self.along.dot(self.z);
        (t, p - self.o - self.along * t)
    }

    fn angle(&self, q: Vec3) -> f64 {
        fmath::atan2(q.dot(self.y), q.dot(self.x))
    }

    pub(in crate::analytic) fn step_of(&self, p: Point3) -> Point2 {
        let (t, q) = self.foot(p);
        Point2::new(self.angle(q).rem_euclid(TAU), t)
    }

    pub(in crate::analytic) fn contains(&self, p: Point3, tol: f64) -> bool {
        let (t, q) = self.foot(p);
        let len = self.along.length();
        (q.length() - self.r).abs() <= tol
            && within(t, self.v, tol / len)
            && angle_within(self.angle(q), self.angles, tol / self.r)
    }

    /// The extent's sides: the planes of the circle carried to the `v` ends, and for a turn
    /// short of a whole one the planes through `o` holding `E` and the end rulings.
    pub(in crate::analytic) fn sides(&self, out: &mut Vec<Side>) {
        let [a0, a1] = self.angles;
        if a1 - a0 < FULL_TURN {
            for t in [a0, a1] {
                let (s, c) = fmath::sin_cos(t);
                let radial = self.x * c + self.y * s;
                out.push(Side::through(radial.cross(self.along), self.o));
            }
        }
        for v in self.v {
            out.push(Side::through(self.z, self.o + self.along * v));
        }
    }

    /// The procedural's normal direction (`S_u x S_v`, not unit) at its point `p`: the
    /// circle's tangent (its `u` runs with its angle) across `E`.
    pub(in crate::analytic) fn normal(&self, p: Point3) -> Vec3 {
        let (_, q) = self.foot(p);
        self.z.cross(q).cross(self.along)
    }
}

/// `a` over `ae` against `b` over `be` when one is a cylinder and the other the procedural
/// extrusion of one of the cylinder's circles (module docs); `None` for any other pair.
pub(super) fn own_circle(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    tol: f64,
) -> Option<Closed<Intersection>> {
    let (extrusion_first, q, qe, c, cs, ce) = match (a, b) {
        (Surface::Procedural(q), Surface::Cylinder(c)) => (true, q, ae, c, b, be),
        (Surface::Cylinder(c), Surface::Procedural(q)) => (false, q, be, c, a, ae),
        _ => return None,
    };
    let Definition::Extrusion(e) = q.definition() else {
        return None;
    };
    let k = Oblique::of(e, qe)?;
    let (axis, base, radius) = cylinder_axis(c);
    let ez = k.along.dot(axis);
    let w = k.along - axis * ez;
    let wl = w.length();
    if wl.is_nan() || wl <= 0.0 || ez == 0.0 {
        return None;
    }
    // The circle carried along `E` to the axis, `o' = o + s E` (the extrusion's own circle at
    // `v = s`: an end of a wall slid onto the slid copy of its cylinder), on the cylinder:
    // centre on the axis, one radius, square to the axis.
    let d = k.o - base;
    let s = -d.dot(w) / (wl * wl);
    let o = k.o + k.along * s;
    let h = (o - base).dot(axis);
    let off = (o - base - axis * h).length();
    let tilt = k.z.cross(axis).length() * k.r;
    let misfit = off + (k.r - radius).abs() + tilt;
    if misfit.is_nan() || misfit > tol {
        return None;
    }
    // The extent's farthest reach along `E` from that circle: past the tolerance across the
    // axis, else the extrusion lies on the cylinder.
    let reach = (k.v[0] - s).abs().max((k.v[1] - s).abs());
    let moved = wl * reach;
    if moved.is_nan() || moved <= tol {
        return None;
    }
    let wh = w * (1.0 / wl);
    let side = axis.cross(wh);
    let lean = ez / wl;
    let mut found = Found::default();
    found.conic(o, k.x * k.r, k.y * k.r, true, Transversal);
    found.conic(
        o,
        (wh + axis * (2.0 * lean)) * k.r,
        side * k.r,
        false,
        Transversal,
    );
    found.branches.extend([o + side * k.r, o - side * k.r]);
    let cylinder = Part::of(cs, ce)?;
    let oblique = Part::oblique(k);
    let clip = if extrusion_first {
        Clip::new(oblique, cylinder, tol)
    } else {
        Clip::new(cylinder, oblique, tol)
    };
    Some(clipped(&clip, found, tol))
}

/// The cylinder's unit axis, the axis's origin and its radius.
fn cylinder_axis(c: &Cylinder) -> (Vec3, Point3, f64) {
    (c.frame().z().as_vec(), c.frame().origin(), c.radius().mm())
}

#[cfg(test)]
mod tests;
