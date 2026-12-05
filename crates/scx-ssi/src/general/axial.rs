// Written for solidcorex. Apache-2.0.
//! Axial quadrics as the offset's local reach reads them: their values, gradients and own
//! nappes enclosed, and how two of them stand when they are parallel surfaces (the pin's
//! `offset_executive::reach::quadric` and its `quadric_pair`; offset-loops reach slices R2
//! and R6, research 88).
//!
//! An [`Axial`] is a cone (a cylinder at slope zero) or a sphere held by its axis, as the
//! offset's local reach reads them: the cone `|v|^2 - z^2 - (r + t z)^2` with `v = x - o` and
//! `z = a.v`, its axis `a` as stored ([`Implicit::axial`] takes it from the form's frame).
//! The equation does not assume `a.a = 1`: its small defect is carried exactly
//! ([`norm_defect`]). Every value, gradient and rate is enclosed in rounded intervals, in
//! [`Jet2`] where a point moves along an edge (the value and its rate over the edge's
//! parameter; the second derivative is carried and not read).
//!
//! - [`quadric_pair`]: two spheres about one centre, or two cones on one axis direction at
//!   one slope, are one surface within the tolerance or apart beyond it, decided once.
//!
//! Where quadrics meet a kept NURBS face is `scx_local`'s reach (its `net`, on
//! [`value_and_gradient`] and [`on_nappe`]). The pin's meetings of two quadrics and a plane
//! (`quadric::meet`, `Radical`, `Section`) serve only its arms for a kept plane or quadric,
//! which scx never continues, and are not ported (research 88, offset-loops slice 7).
//!
//! How far from a point two near-parallel cones, or a plane and a cone, share no point (the
//! pin's `quadric::apart_near` and `plane_apart_near`) is `scx_local::draft`'s `Round::clear`.

use scx_num::expansion::Expansion;
use scx_num::interval::{Ivl, round_up};
use scx_num::jet::Jet2;
use scx_num::ring::Ring;
use scx_num::vector3d::Vec3;

type I3 = [Ivl; 3];

/// A cone (a cylinder at `slope` zero) or a sphere, held by its axis (module docs).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Axial {
    /// `|v|^2 - z^2 - (radius + slope z)^2`, `v = x - origin`, `z = axis.v`.
    Cone {
        /// A point of the axis line, where the radius is `radius`.
        origin: Vec3,
        /// The axis as stored: unit to rounding.
        axis: Vec3,
        /// The radius at `origin`; below zero, the other nappe's.
        radius: f64,
        /// The radius's rate along `axis`.
        slope: f64,
    },
    /// `|x - centre|^2 - radius^2`.
    Sphere {
        /// The centre.
        centre: Vec3,
        /// The radius.
        radius: f64,
    },
}

/// A constant jet.
fn c(x: f64) -> Jet2 {
    Jet2::lift(x)
}

/// A constant point or vector as jets.
#[must_use]
pub fn fixed(v: Vec3) -> Vec3<Jet2> {
    Vec3::new(c(v.x), c(v.y), c(v.z))
}

fn values(x: Vec3<Jet2>) -> I3 {
    [x.x.f, x.y.f, x.z.f]
}

fn enclosed(x: I3) -> Vec3<Jet2> {
    let [x, y, z] = x.map(Jet2::lift_ivl);
    Vec3::new(x, y, z)
}

/// `1 - axis.axis`, enclosed without losing its small value to the rounding of a unit
/// norm: the exact sum as an [`Expansion`], read once. Exactly zero where it is zero (a
/// cardinal axis). `None` for an axis not finite.
#[must_use]
pub fn norm_defect(axis: Vec3) -> Option<Ivl> {
    let mut sum = Expansion::of(1.0);
    for a in [axis.x, axis.y, axis.z] {
        if !a.is_finite() {
            return None;
        }
        let e = Expansion::of(a);
        sum = sum.sub(&e.mul(&e));
    }
    if sum.sign() == 0 {
        return Some(Ivl::from(0.0));
    }
    // the quotient is within a few units in its last place
    let q = sum.quotient(&Expansion::of(1.0));
    let pad = round_up(q.abs() * f64::EPSILON * 8.0);
    let d = Ivl::from(q) + Ivl::new(-pad, pad);
    d.is_finite().then_some(d)
}

/// The value, gradient and radius (`r + t z` for a cone, one for a sphere) of `q` over
/// `x`, enclosed; `None` for an axis not finite.
fn evaluate(q: &Axial, x: Vec3<Jet2>) -> Option<(Jet2, Vec3<Jet2>, Jet2)> {
    let two = c(2.0);
    match *q {
        Axial::Cone {
            origin,
            axis,
            radius,
            slope,
        } => {
            let v = x - fixed(origin);
            let a = fixed(axis);
            let z = v.dot(a);
            let t = c(slope);
            let r = c(radius) + t * z;
            let pv = v - a * z;
            // |pv|^2 = v.v - (2 - a.a) z^2: the defect brings it to v.v - z^2, and the
            // gradient of the two defect terms cancels
            let defect = norm_defect(axis)?;
            let base = pv.dot(pv) - r * r;
            let f = if defect.lo == 0.0 && defect.hi == 0.0 {
                base
            } else {
                base + Jet2::lift_ivl(defect) * z * z
            };
            Some((f, pv * two - a * (two * r * t), r))
        }
        Axial::Sphere { centre, radius } => {
            let v = x - fixed(centre);
            let r = c(radius);
            Some((v.dot(v) - r * r, v * two, c(1.0)))
        }
    }
}

/// The gradient of `q` over `x`, with its rate (not unit).
#[must_use]
pub fn gradient(q: &Axial, x: Vec3<Jet2>) -> Option<Vec3<Jet2>> {
    evaluate(q, x).map(|(_, g, _)| g)
}

/// The value and gradient of `q` over the box `x`, enclosed (the pin's
/// `quadric::value_and_gradient`); `None` for an axis not finite.
#[must_use]
pub fn value_and_gradient(q: &Axial, x: I3) -> Option<(Ivl, I3)> {
    evaluate(q, enclosed(x)).map(|(f, g, _)| (f.f, values(g)))
}

/// Whether every point of `x` is on `q`'s own nappe where it is on its equation: a cone's
/// radius proved non-negative there (the equation holds the other nappe too); a sphere's
/// always.
#[must_use]
pub fn on_nappe(q: &Axial, x: I3) -> bool {
    evaluate(q, enclosed(x)).is_some_and(|(_, _, r)| r.f.lo >= 0.0)
}

/// The mean-value enclosure of `g` over a piece: `g(t) in g(tm) + g'(xi) (t - tm)`, `g'`
/// enclosed over the piece by `over.d1` and `t - tm` by `dt`, met with the plain enclosure
/// `over.f`.
#[must_use]
pub fn mean_value(over: Jet2, mid: Jet2, dt: Ivl) -> Ivl {
    let centred = mid.f + over.d1 * dt;
    let lo = over.f.lo.max(centred.lo);
    let hi = over.f.hi.min(centred.hi);
    if lo <= hi { Ivl::new(lo, hi) } else { over.f }
}

fn i3(v: Vec3) -> I3 {
    [Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z)]
}

fn dot3(v: I3, w: I3) -> Ivl {
    v[0] * w[0] + v[1] * w[1] + v[2] * w[2]
}

fn less3(v: I3, w: I3) -> I3 {
    [v[0] - w[0], v[1] - w[1], v[2] - w[2]]
}

/// How two surfaces beside an edge stand, decided once for the whole edge.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Pair {
    /// They meet on a line.
    Line,
    /// One surface, within the tolerance.
    One,
    /// Parallel and apart: they meet nowhere.
    Apart,
}

/// How two quadrics that are parallel surfaces stand: two spheres about one centre, or two
/// cones on one axis direction (the same, or its exact negation) at one slope along it,
/// exactly. Their radii differ by one radial gap `g` at every height and the second's
/// centre or axis lies `e` off the first's, so the surfaces lie between `|g| / sqrt(1 +
/// t^2) - e` and `|g| + e` apart along their normals: [`Pair::One`] where `|g| + e <= tol`,
/// [`Pair::Apart`] where `|g| / sqrt(1 + t^2) > tol + e`, on outward enclosures. `None` for
/// any other pair, a gap between those bounds, or `e` past the tolerance (the caller then
/// looks for a meeting). Coaxial cones a small angle apart (a half drafted 0.3 degrees) meet and are not
/// decided here.
#[must_use]
pub fn quadric_pair(a: &Axial, b: &Axial, tol: f64) -> Option<Pair> {
    let i = Ivl::from;
    let (gap, scale, off) = match (*a, *b) {
        (
            Axial::Sphere {
                centre: ca,
                radius: ra,
            },
            Axial::Sphere {
                centre: cb,
                radius: rb,
            },
        ) => {
            let v = less3(i3(cb), i3(ca));
            (i(rb) - i(ra), i(1.0), dot3(v, v).sqrt())
        }
        (
            Axial::Cone {
                origin: oa,
                axis: aa,
                radius: ra,
                slope: ta,
            },
            Axial::Cone {
                origin: ob,
                axis: ab,
                radius: rb,
                slope: tb,
            },
        ) => {
            let sense = if ab == aa {
                1.0
            } else if ab == -aa {
                -1.0
            } else {
                return None;
            };
            if tb * sense != ta {
                return None;
            }
            let axis = i3(aa);
            let v = less3(i3(ob), i3(oa));
            let z = dot3(v, axis);
            let perp = less3(v, axis.map(|x| x * z));
            // at height h on the first's axis the radii are ra + ta h and rb + ta (h - z)
            let slope = i(ta) * i(ta) * dot3(axis, axis);
            (
                i(rb) - i(ta) * z - i(ra),
                (i(1.0) + slope).sqrt(),
                dot3(perp, perp).sqrt(),
            )
        }
        _ => return None,
    };
    let e = off.hi;
    if !(e.is_finite() && gap.is_finite()) || e > tol {
        return None;
    }
    if round_up(gap.mag() + e) <= tol {
        Some(Pair::One)
    } else if (i(gap.mig()) / scale).lo > round_up(tol + e) {
        Some(Pair::Apart)
    } else {
        None
    }
}

#[cfg(test)]
mod tests;
