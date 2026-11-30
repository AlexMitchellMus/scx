// Written for solidcorex. Apache-2.0.
//! A distance-and-angle chamfer whose other face is curved (row `BL30`): the chamfer ends on
//! that face, not on its tangent plane.
//!
//! In the plane square to the edge at its point `p`, the chamfer's line starts on the face it
//! is measured along at the foot `a = p + d b` (`b` the unit direction from the edge into
//! that face), makes the angle `θ` with that face's section there, and runs across the wedge
//! until it meets the other face's section. Where both sections are lines (two planes, a
//! plane and a cone's or cylinder's meridian) that is the triangle of [`crate::size`]'s
//! wedge formula. Where the other section is curved it is a circle in every class the
//! definition holds for (a sphere centred on the axis, a torus coaxial with it, a cylinder
//! square to a straight edge): its centre `q = p + κ/|κ|²` and radius `1/|κ|` follow from
//! the face's normal curvature vector `κ` in the direction into it (the section is a normal
//! section, so its curvature is the normal curvature). The far foot is the first crossing
//! of the ray `a + t u`, `u = -cos θ b + sin θ w` (`w` square to `b`, towards the other face),
//! with that circle: the smaller positive root of `t² + 2 t u·(a - q) + |a - q|² - R² = 0`.
//!
//! The station solves for a point at two offsets off the supports whose feet are the rails.
//! The point `c = a + r1 m_a = f + r2 m_f` (each `m` the unit normal towards the ball at its
//! foot) has the true feet `a` and `f`, so those offsets give the true chamfer. They hold
//! along the whole edge only where the supports' class keeps the section a rigid copy of
//! itself (the definition's `exact()`); the trace refuses the chamfer elsewhere
//! ([`SizeError::AngleNotHeld`]).
//!
//! A face measured along whose section is curved (a ball's, a torus's) is refused by name
//! ([`SizeError::AlongCurved`]): its distance could be read along the arc, as a chord or on
//! the tangent plane, and no reading is settled.

use scx_brep::{Brep, EdgeId, FaceId};
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{Side, Size as DefSize};

use crate::TraceError;
use crate::chain::{Reading, curvature_vector};
use crate::size::{AtWedge, SizeError};

/// A section whose curvature times the distance is below this is a line.
const STRAIGHT: f64 = 1e-10;

/// The true chamfer at the edge's point: its size and both feet, in the trace's support order.
#[derive(Debug, Clone, Copy)]
pub(crate) struct TrueFeet {
    pub(crate) at: AtWedge,
    pub(crate) feet: [Point3; 2],
}

fn unit(v: Vec3) -> Option<Vec3> {
    let l = v.length();
    (l > 0.0 && l.is_finite()).then(|| v / l)
}

/// The distance-and-angle chamfer's true feet at the reading `r` of edge `e` (module docs),
/// or `None` where both sections are lines (the wedge formula holds).
///
/// # Errors
///
/// [`SizeError::NotPositive`], [`SizeError::AngleOutOfRange`], [`SizeError::NotAlong`],
/// [`SizeError::AlongCurved`], [`SizeError::AngleMissesFace`] and [`SizeError::Folds`] as
/// [`TraceError::Size`]; [`TraceError::NoFoot`] where a face's curvature cannot be read.
pub(crate) fn true_feet(
    body: &Brep,
    e: EdgeId,
    r: &Reading,
    sides: [Side; 2],
    distance: Length,
    angle: f64,
    along: FaceId,
) -> Result<Option<TrueFeet>, TraceError> {
    let size = |cause| TraceError::Size { edge: e, cause };
    let d = distance.mm();
    if !(d.is_finite() && d > 0.0) {
        return Err(size(SizeError::NotPositive { size: distance }));
    }
    if !(angle.is_finite() && angle > 0.0) {
        return Err(size(SizeError::AngleOutOfRange { angle }));
    }
    let k = match r.faces {
        [f, _] if f == along => 0,
        [_, f] if f == along => 1,
        _ => {
            return Err(size(SizeError::NotAlong {
                edge: e,
                face: along,
            }));
        }
    };
    let o = 1 - k;
    let get = |xs: [Vec3; 2], i: usize| xs.get(i).copied().unwrap_or(Vec3::new(0.0, 0.0, 0.0));
    let mut kn = [Vec3::new(0.0, 0.0, 0.0); 2];
    for (i, face) in r.faces.iter().enumerate() {
        let s = body
            .face(*face)
            .ok_or(TraceError::NotTwoFaces { edge: e })?
            .surface();
        let uv = r.uv.get(i).copied().unwrap_or_default();
        let v = curvature_vector(s, uv, get(r.into, i)).ok_or(TraceError::NoFoot {
            edge: e,
            face: *face,
        })?;
        if let Some(slot) = kn.get_mut(i) {
            *slot = v;
        }
    }
    let curved = |i: usize| get(kn, i).length() * d > STRAIGHT;
    if !curved(o) && !curved(k) {
        return Ok(None);
    }
    if curved(k) {
        return Err(size(SizeError::AlongCurved {
            edge: e,
            face: along,
        }));
    }
    let p = r.p;
    let bk = get(r.into, k);
    let bo = get(r.into, o);
    let w = unit(bo - bk * bk.dot(bo)).ok_or(TraceError::KnifeEdge { edge: e })?;
    let a = p + bk * d;
    let u = bk * -fmath::cos(angle) + w * fmath::sin(angle);
    // the other face's section: its circle of curvature
    let ko = get(kn, o);
    let kk = ko.dot(ko);
    let q = p + ko / kk;
    let radius = 1.0 / kk.sqrt();
    let misses = || size(SizeError::AngleMissesFace { edge: e, angle });
    let aq = a - q;
    let half_b = u.dot(aq);
    let c = aq.dot(aq) - radius * radius;
    let disc = half_b * half_b - c;
    if !disc.is_finite() || disc < 0.0 {
        return Err(misses());
    }
    let root = disc.sqrt();
    // the two roots, the smaller first, each by the form that does not cancel
    let far = -half_b - root.copysign(half_b);
    let near = if far == 0.0 { 0.0 } else { c / far };
    let (lo, hi) = if near <= far {
        (near, far)
    } else {
        (far, near)
    };
    let t = if lo > 0.0 { lo } else { hi };
    if !(t > 0.0 && t.is_finite()) {
        return Err(misses());
    }
    let f = a + u * t;
    let across = (f - p).dot(bo);
    if across.is_nan() || across <= 0.0 {
        return Err(misses());
    }
    // the normals towards the ball at the feet: support k's is its own (a line), the other's
    // turns with its circle, on the side the ball has at the edge
    let mk = get(r.n, k) * side_sign(sides, k);
    let mo_edge = get(r.n, o) * side_sign(sides, o);
    let sigma = if mo_edge.dot(p - q) >= 0.0 { 1.0 } else { -1.0 };
    let mo = (f - q) * (sigma / radius);
    // c = a + r_k m_k = f + r_o m_o, in the plane's axes (bk, w)
    let g = f - a;
    let (ax, ay) = (mk.dot(bk), mk.dot(w));
    let (bx, by) = (-mo.dot(bk), -mo.dot(w));
    let det = ax * by - bx * ay;
    let rk = (g.dot(bk) * by - bx * g.dot(w)) / det;
    let ro = (ax * g.dot(w) - g.dot(bk) * ay) / det;
    let mut offsets = [0.0; 2];
    let mut setbacks = [0.0; 2];
    let mut feet = [p; 2];
    for (i, (rr, dd, ff)) in [(k, (rk, d, a)), (o, (ro, (f - p).length(), f))] {
        if let (Some(x), Some(y), Some(z)) =
            (offsets.get_mut(i), setbacks.get_mut(i), feet.get_mut(i))
        {
            *x = rr;
            *y = dd;
            *z = ff;
        }
    }
    if !offsets.iter().all(|x| x.is_finite() && *x > 0.0) {
        return Err(size(SizeError::Folds { edge: e, offsets }));
    }
    let [r0, r1] = offsets;
    Ok(Some(TrueFeet {
        at: AtWedge {
            size: DefSize::Offsets([Length::from_mm(r0), Length::from_mm(r1)]),
            offsets,
            setbacks,
        },
        feet,
    }))
}

fn side_sign(sides: [Side; 2], i: usize) -> f64 {
    sides.get(i).map_or(1.0, |s| s.sign())
}
