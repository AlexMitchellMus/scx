// Written for solidcorex. Apache-2.0.
//! Whether the crossing of two walls runs along a rim of one of them (PF12366).
//!
//! That a rim lies within the resolution of the other wall says nothing of where the two walls cross: at a
//! shallow crossing the crossing runs far from a rim both walls all but hold. With the cap `z = 0`, its
//! straight rim `y = 0` and the wall `z = 0.1 (y - g(x))`, `g` up to `1.1e-5`, the rim is within `1.1e-6` of
//! the wall and the crossing `1.1e-5` from the rim. And where a wall comes back it crosses twice beside
//! one rim. So the angle the walls stand at is enclosed over a tube about the rim, not read at a point of it.
//!
//! The proof. `own` is the wall the rim bounds, `other` the one it crosses, `h` the signed distance to
//! `other`: its gradient is a unit vector wherever it is defined, and `other` is `h = 0`. Take one direction
//! `w` for the whole stretch and the lines of `own` that run along `w` laid into `own`. Over the tube
//!
//! - `h` grows along each such line by at least `s > 0` a unit of length, so each meets `other` once at
//!   most: there is no second branch in the tube;
//! - the rim crosses the lines at more than 30 degrees, always the same way, so each meets it once at most.
//!
//! A point of the rim stands at most `d` off `other`, so on its line the crossing is within `d / s`. These
//! places make one curve, which goes with the rim from end to end. That is the crossing, all of it that is in
//! the tube, and it stands within `d / s` of the rim. The tube is wide enough to hold every step made here,
//! from a point of the traced piece too.

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_surface::Surface;

use crate::error::BooleanError;
use crate::faceface::stays_within;

/// The stretch is enclosed in this many boxes: a box is as wide as its arc is long, and what the angle
/// between two walls loses to that falls with its square.
const BOXES: u32 = 16;

/// What the frames' rows and the lengths of unit vectors are off by to rounding, many times over.
const ROUNDING: f64 = 1.0e-13;

/// Whether every place of the crossing of `own` and `other` beside `rim` over `over` is proved within
/// `reach` of the rim, and the crossing proved one curve in the tube that holds a piece traced within `reach + off`
/// of the rim and `off` of both walls. `slack`: how far the rim may stand off `own`. `false` where that is not proved;
/// it never says the crossing leaves the rim.
///
/// Proved for a plane, a cylinder, a cone and a sphere against each other: their distance has a closed form.
///
/// # Errors
///
/// The budget's, a stop, and a fault of the gap search.
// perf: a unit a box, and one curve-surface reading where the angle is proved.
pub(crate) fn follows_rim(
    (rim, over): (&Curve, Extent1d),
    [own, other]: [&Surface; 2],
    (reach, off, slack): (f64, f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let ([Some(own), Some(leans)], true) = (
        [own, other].map(Wall::of),
        [reach, off, slack]
            .iter()
            .all(|x| x.is_finite() && *x >= 0.0),
    ) else {
        return Ok(false);
    };
    // Along a line: from the piece to `own` (`off`), to the crossing (`2 off / s`) and to the rim
    // (`2 (reach + off)`); from the rim to the crossing, `reach`. `s` is at least a half.
    let tube = 4.0 * reach + 16.0 * off + 4.0 * slack;
    let about = |lo: f64, hi: f64| {
        let p = rim.enclose_tight_over(lo, hi);
        let grown = |c: Ivl| c + Ivl::new(-tube, tube);
        Vec3::new(grown(p.x), grown(p.y), grown(p.z))
    };
    let mid = fixed(rim.point(over.mid()).to_vec());
    let (Some(n), Some(m)) = (own.normal(mid), leans.normal(mid)) else {
        return Ok(false);
    };
    let [n, m] = [n, m].map(|v| v.map(Ivl::mid));
    let Some(w) = (m - n * m.dot(n))
        .normalized()
        .map(scx_num::math::UnitVec3::as_vec)
    else {
        return Ok(false);
    };
    let along = n.cross(w);
    let ways = {
        let d = rim.tangent_dir(over.mid(), Approach::Above);
        if d.is_some_and(|d| d.as_vec().dot(along) < 0.0) {
            -1.0
        } else {
            1.0
        }
    };
    let step = over.length() / f64::from(BOXES);
    let mut least = 1.0_f64;
    for i in 0..BOXES {
        stop.check()?;
        budget.charge(1)?;
        let lo = over.min() + f64::from(i) * step;
        let hi = if i + 1 == BOXES {
            over.max()
        } else {
            over.min() + f64::from(i + 1) * step
        };
        if hi <= lo {
            return Ok(false);
        }
        let b = about(lo, hi);
        let (Some(n), Some(m)) = (own.normal(b), leans.normal(b)) else {
            return Ok(false);
        };
        let w = fixed(w);
        // `w` laid into `own` is `w - (w.n) n`, no longer than `w`
        let s = (units_dot(w, m) - (w.dot(n) * n.dot(m))).lo;
        let [d] = rim.enclose_jet_over(lo, hi).d;
        let Some(t) = d.unit() else {
            return Ok(false);
        };
        // the rim's part across the lines, `n x w` being no longer than 1
        let across = (n.cross(w).dot(t) * Ivl::from(ways)).lo;
        if !(s >= 0.5 && across >= 0.5) {
            return Ok(false);
        }
        least = least.min(s);
    }
    let least = least - ROUNDING;
    let within = (Ivl::from(reach) - Ivl::from(slack)) * Ivl::from(least) - Ivl::from(slack);
    if within.lo.is_nan() || within.lo <= 0.0 {
        return Ok(false);
    }
    match stays_within(rim, &over, other, within.lo, budget, stop) {
        Ok(stays) => Ok(stays),
        Err(e) => crate::returning::unproved(&e).map(|()| false),
    }
}

/// The product of two unit vectors, enclosed. Near 1 the product of the boxes loses as much as the boxes
/// are wide; `1 - |a - b|^2 / 2` loses the square of that.
fn units_dot(a: Vec3<Ivl>, b: Vec3<Ivl>) -> Ivl {
    let apart = (a - b).norm_squared() * Ivl::from(0.5);
    let near = Ivl::from(1.0) - apart + Ivl::new(-ROUNDING, ROUNDING);
    a.dot(b).narrowed(near)
}

fn fixed(v: Vec3) -> Vec3<Ivl> {
    v.map(Ivl::from)
}

/// A wall whose signed distance has a closed form near it.
enum Wall {
    Plane(Vec3),
    /// About the axis `axis` through `at`; the wall's normal leans from square to the axis by `slope`, its
    /// radius's rate (0: a cylinder).
    Round {
        at: Vec3,
        axis: Vec3,
        slope: f64,
    },
    Ball(Vec3),
}

impl Wall {
    fn of(s: &Surface) -> Option<Self> {
        let round = |f: &Frame, slope: f64| Self::Round {
            at: f.origin().to_vec(),
            axis: f.z().as_vec(),
            slope,
        };
        match s {
            Surface::Plane(p) => Some(Self::Plane(p.frame().z().as_vec())),
            Surface::Cylinder(c) => Some(round(c.frame(), 0.0)),
            Surface::Cone(c) => Some(round(c.frame(), c.slope_along_z())),
            Surface::Sphere(c) => Some(Self::Ball(c.frame().origin().to_vec())),
            _ => None,
        }
    }

    /// The gradient of the signed distance over the box `x`: a unit vector, and the wall's normal on it.
    /// `None` where the box holds a point of the axis or the centre, where there is none.
    fn normal(&self, x: Vec3<Ivl>) -> Option<Vec3<Ivl>> {
        match *self {
            Self::Plane(n) => Some(fixed(n)),
            Self::Ball(at) => (x - fixed(at)).unit(),
            Self::Round { at, axis, slope } => {
                let (v, a) = (x - fixed(at), fixed(axis));
                let out = (v - a * v.dot(a)).unit()?;
                (out - a * Ivl::from(slope)).unit()
            }
        }
    }
}

#[cfg(test)]
#[path = "rim_section_tests.rs"]
mod tests;
