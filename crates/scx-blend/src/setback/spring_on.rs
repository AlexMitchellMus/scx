// Written for solidcorex. Apache-2.0.
//! The spring curve on a curved face at a setback corner (the pin's `blend_setback/spring.rs`
//! `spring_curve` and `face_plane.rs` `FacePlane`, #2343): from one round's rail end to the
//! next one's, exactly on the face and tangent to both rails, built in the face's rational
//! parameter plane.
//!
//! The parameter plane: a cylinder's or cone's `(t, h)`, `t = tan(theta / 2)` about the axis
//! from the radial direction `e1` halfway between P's and Q's, `h` along the axis; a sphere's
//! stereographic plane `(a, b)` from the point opposite the middle of P's and Q's directions.
//! A tangent `T` at a point maps by the parametrization's differential:
//! `dtheta = T . e_theta / rho`, `dt = (1 + t^2) dtheta / 2`, `dh = T . axis`; on the sphere
//! `(a, b) = (u1, u2) / (R + u3)`, `u` the point's coordinates from the centre along
//! `(e1, e2, m)`. The parabola `(P^, X^, Q^)`, `X^` where `P^ + a dP^` meets `Q^ - b dQ^`
//! (`a, b > 0`), is mapped up (Hoschek 1992: a quadric's quadratic rational parametrization
//! maps a parameter-plane curve of degree n to a rational curve of degree 2n on it):
//! - cylinder: `W = 1 + t^2`, `(X, Y) = R (1 - t^2, 2 t)`, the axial `h W` of degree 6
//!   replaced by the quartic with its end values and derivatives (its middle coefficient its
//!   neighbours' mean): the curve stays on the cylinder (`X^2 + Y^2 = R^2 W^2` whatever the
//!   axial coordinate) and keeps its end tangents, degree 4;
//! - cone: `W = 1 + t^2`, `(X, Y) = rho(h) (1 - t^2, 2 t)`, the axial `h W`, all of degree 6;
//! - sphere: `W = 1 + a^2 + b^2`, `R (2 a, 2 b, 1 - a^2 - b^2)` about the centre, degree 4.
//!
//! A plane's spring is [`super::spring`]'s parabola, exact in closed form; it is not taken here.
//!
//! The pin's `SpringHalf::partials` (the face's parametric partials along each half, the
//! Hahn connecting functions of its graph fill) have no use here: the fill builds the
//! derivative across the spring exactly tangent to the face itself
//! ([`scx_make::Neighbour::Cone`], [`scx_make::Neighbour::Sphere`]).

// `!(x > bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::bezier::{elevate, product_matrix};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

/// A curved face's surface, in the terms its spring is built in.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum CurvedFace {
    /// The cylinder (`slope` zero) or cone of the unit `axis` through `origin`, of radius
    /// `radius + slope h` at `h` along the axis.
    Round {
        /// A point of the axis.
        origin: Point3,
        /// The unit axis.
        axis: Vec3,
        /// The radius at `origin`.
        radius: f64,
        /// The change of radius per unit along the axis.
        slope: f64,
    },
    /// The sphere of `radius` about `centre`.
    Sphere {
        /// The centre.
        centre: Point3,
        /// The radius.
        radius: f64,
    },
}

/// Why no spring curve is made on a curved face (the pin's refusals of `spring_curve` and
/// `FacePlane`, each a `CornerStep` or an invalid input there).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SpringWhy {
    /// A direction of the parameter plane's frame is zero (the ends on the axis' line, or
    /// opposite about a sphere's centre).
    Frame,
    /// An end lies on a cylinder's or cone's axis (`SetbackSpringPointOnAxis`).
    OnAxis,
    /// An end lies at the sphere's pole opposite the ends' middle
    /// (`SetbackSpringPointAtPole`).
    AtPole,
    /// The ends are a half turn or more apart about the axis
    /// (`SetbackSpringEndsHalfTurnApart`).
    HalfTurn,
    /// The rails' images run parallel in the parameter plane: no corner region between them.
    Parallel,
    /// The rails' images cross behind an end: no corner region between them.
    Behind,
    /// A weight would not stay positive.
    Weight,
}

impl core::fmt::Display for SpringWhy {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(match self {
            Self::Frame => "the ends give the face's parameter plane no frame",
            Self::OnAxis => "an end lies on the face's axis",
            Self::AtPole => "an end lies at the sphere's pole opposite the ends' middle",
            Self::HalfTurn => "the ends are a half turn or more apart about the axis",
            Self::Parallel => "the rails run parallel in the face's parameter plane",
            Self::Behind => "the rails cross behind an end in the face's parameter plane",
            Self::Weight => "a weight of the spring would not stay positive",
        })
    }
}

impl core::error::Error for SpringWhy {}

/// The parameter plane of a curved face for a spring from `p` to `q` (the pin's
/// `FacePlane`): the frame `(o, e1, e2, e3)`.
#[derive(Debug, Clone, Copy)]
struct FacePlane {
    face: CurvedFace,
    o: Vec3,
    e1: Vec3,
    e2: Vec3,
    e3: Vec3,
}

/// `v` scaled to unit length, `None` where it is zero or not finite.
fn unit(v: Vec3) -> Option<Vec3> {
    v.normalized().map(scx_num::math::UnitVec3::as_vec)
}

impl FacePlane {
    /// The pin's `FacePlane::new`: `e3` the axis (a sphere's middle of P's and Q's
    /// directions), `e1` radial halfway between P and Q (a sphere's along Q's direction
    /// less P's), `e2 = e3 x e1`.
    fn new(face: CurvedFace, p: Point3, q: Point3) -> Result<Self, SpringWhy> {
        let (o, mut e3, mut e1) = match face {
            CurvedFace::Round { origin, axis, .. } => {
                let o = Vec3::new(origin.x, origin.y, origin.z);
                let e3 = unit(axis).ok_or(SpringWhy::Frame)?;
                let mut rp = p - origin;
                let mut rq = q - origin;
                rp = rp - e3 * rp.dot(e3);
                rq = rq - e3 * rq.dot(e3);
                let e1 = unit(rp).ok_or(SpringWhy::Frame)? + unit(rq).ok_or(SpringWhy::Frame)?;
                (o, e3, e1)
            }
            CurvedFace::Sphere { centre, .. } => {
                let up = unit(p - centre).ok_or(SpringWhy::Frame)?;
                let uq = unit(q - centre).ok_or(SpringWhy::Frame)?;
                let e3 = unit(up + uq).ok_or(SpringWhy::Frame)?;
                (Vec3::new(centre.x, centre.y, centre.z), e3, uq - up)
            }
        };
        e3 = unit(e3).ok_or(SpringWhy::Frame)?;
        e1 = unit(e1 - e3 * e1.dot(e3)).ok_or(SpringWhy::Frame)?;
        let e2 = e3.cross(e1);
        Ok(Self {
            face,
            o,
            e1,
            e2,
            e3,
        })
    }

    /// The parameter-plane point and tangent of the point `x` with the tangent `t` on the
    /// face (the pin's `toPlane`).
    fn to_plane(self, x: Point3, t: Vec3) -> Result<([f64; 2], [f64; 2]), SpringWhy> {
        let u = Vec3::new(x.x, x.y, x.z) - self.o;
        let (u1, u2, u3) = (u.dot(self.e1), u.dot(self.e2), u.dot(self.e3));
        let (d1, d2, d3) = (t.dot(self.e1), t.dot(self.e2), t.dot(self.e3));
        match self.face {
            CurvedFace::Sphere { radius, .. } => {
                let den = radius + u3;
                // the pin's `EFF_ZERO * r`
                if !(den > 1e-12 * radius) {
                    return Err(SpringWhy::AtPole);
                }
                Ok((
                    [u1 / den, u2 / den],
                    [
                        (d1 * den - u1 * d3) / (den * den),
                        (d2 * den - u2 * d3) / (den * den),
                    ],
                ))
            }
            CurvedFace::Round { .. } => {
                let rho = fmath::hypot(u1, u2);
                // the pin's `EFF_ZERO`
                if !(rho > 1e-12) {
                    return Err(SpringWhy::OnAxis);
                }
                let theta = fmath::atan2(u2, u1);
                if !(theta.abs() < 0.5 * core::f64::consts::PI) {
                    return Err(SpringWhy::HalfTurn);
                }
                let tt = fmath::tan(0.5 * theta);
                let dtheta = (-fmath::sin(theta) * d1 + fmath::cos(theta) * d2) / rho;
                Ok(([tt, u3], [0.5 * (1.0 + tt * tt) * dtheta, d3]))
            }
        }
    }
}

/// The Bernstein product of two polynomials.
fn mul(a: &[f64], b: &[f64]) -> Result<Vec<f64>, SpringWhy> {
    let (Some(p), Some(q)) = (a.len().checked_sub(1), b.len().checked_sub(1)) else {
        return Err(SpringWhy::Weight);
    };
    let m = product_matrix(p, q).map_err(|_| SpringWhy::Weight)?;
    Ok(m.iter()
        .enumerate()
        .map(|(k, row)| {
            row.iter()
                .zip(a)
                .enumerate()
                .filter_map(|(i, (&c, &x))| Some(c * x * b.get(k.checked_sub(i)?)?))
                .sum()
        })
        .collect())
}

/// `a` raised to degree `d`.
fn raise(a: &[f64], d: usize) -> Result<Vec<f64>, SpringWhy> {
    let pts: Vec<[f64; 1]> = a.iter().map(|&x| [x]).collect();
    let up = elevate(&pts, d + 1 - a.len()).map_err(|_| SpringWhy::Weight)?;
    Ok(up.into_iter().map(|[x]| x).collect())
}

/// A spring on a curved face: the rational Bezier over `[0, 1]` and its middle (the base
/// point, at `1/2`).
#[derive(Debug, Clone)]
pub(crate) struct CurvedSpring {
    /// The curve, from `p` to `q`.
    pub curve: Curve,
    /// The base point, its middle.
    pub base: Point3,
}

/// The spring on `face` from `p` to `q`, leaving `p` along the unit `tp` and reaching `q`
/// along the unit `tq` (the pin's `spring_curve`; module docs), as one rational Bezier
/// over `[0, 1]`: degree 4 on a cylinder or a sphere, 6 on a cone.
pub(crate) fn spring_on(
    face: CurvedFace,
    p: Point3,
    tp: Vec3,
    q: Point3,
    tq: Vec3,
) -> Result<CurvedSpring, SpringWhy> {
    let plane = FacePlane::new(face, p, q)?;
    let (pp, dp) = plane.to_plane(p, tp)?;
    let (qq, dq) = plane.to_plane(q, tq)?;
    // X^: P^ + a dP^ = Q^ - b dQ^
    let det = dp[0] * dq[1] - dp[1] * dq[0];
    // the pin's `EFF_ZERO`
    if !(det.abs() > 1e-12) {
        return Err(SpringWhy::Parallel);
    }
    let r0 = qq[0] - pp[0];
    let r1 = qq[1] - pp[1];
    let a = (r0 * dq[1] - r1 * dq[0]) / det;
    let b = (dp[0] * r1 - dp[1] * r0) / det;
    if !(a > 0.0) || !(b > 0.0) {
        return Err(SpringWhy::Behind);
    }
    let su = [pp[0], pp[0] + a * dp[0], qq[0]];
    let sv = [pp[1], pp[1] + a * dp[1], qq[1]];
    // the homogeneous curve's components along e1, e2, e3, then w
    let (c1, c2, c3, w) = match face {
        CurvedFace::Sphere { radius: r, .. } => {
            let uu = mul(&su, &su)?;
            let vv = mul(&sv, &sv)?;
            let (u4, v4) = (raise(&su, 4)?, raise(&sv, 4)?);
            let w: Vec<f64> = uu.iter().zip(&vv).map(|(x, y)| 1.0 + x + y).collect();
            let c1 = u4.iter().map(|x| r * 2.0 * x).collect();
            let c2 = v4.iter().map(|x| r * 2.0 * x).collect();
            let c3 = uu.iter().zip(&vv).map(|(x, y)| r * (1.0 - x - y)).collect();
            (c1, c2, c3, w)
        }
        CurvedFace::Round {
            radius: r, slope, ..
        } => {
            let tt = mul(&su, &su)?;
            let sw: Vec<f64> = tt.iter().map(|x| 1.0 + x).collect();
            let one_minus: Vec<f64> = tt.iter().map(|x| 1.0 - x).collect();
            let two_t = raise(&[2.0 * su[0], 2.0 * su[1], 2.0 * su[2]], 4)?;
            let hw = mul(&sv, &sw)?;
            if slope == 0.0 {
                // the axial coordinate: the quartic with h W's end values and derivatives
                // (h W is of degree 6), its middle coefficient its neighbours' mean
                let &[h0, h1, .., h5, h6] = hw.as_slice() else {
                    return Err(SpringWhy::Weight);
                };
                let c31 = h0 + (h1 - h0) * 6.0 / 4.0;
                let c33 = h6 - (h6 - h5) * 6.0 / 4.0;
                let c3 = vec![h0, c31, 0.5 * (c31 + c33), c33, h6];
                (
                    one_minus.iter().map(|x| x * r).collect(),
                    two_t.iter().map(|x| x * r).collect(),
                    c3,
                    sw,
                )
            } else {
                let rho = [r + slope * sv[0], r + slope * sv[1], r + slope * sv[2]];
                (
                    mul(&rho, &one_minus)?,
                    mul(&rho, &two_t)?,
                    hw,
                    raise(&sw, 6)?,
                )
            }
        }
    };
    let (c1, c2, c3): (Vec<f64>, Vec<f64>, Vec<f64>) = (c1, c2, c3);
    if [c1.len(), c2.len(), c3.len()] != [w.len(); 3] {
        return Err(SpringWhy::Weight);
    }
    let mut points = Vec::with_capacity(w.len());
    for (((&wi, &x1), &x2), &x3) in w.iter().zip(&c1).zip(&c2).zip(&c3) {
        if !(wi > 0.0) {
            return Err(SpringWhy::Weight);
        }
        let x = plane.o * wi + plane.e1 * x1 + plane.e2 * x2 + plane.e3 * x3;
        points.push([x.x / wi, x.y / wi, x.z / wi]);
    }
    let degree = w.len().saturating_sub(1);
    let mut knots = vec![0.0; degree + 1];
    knots.resize(2 * (degree + 1), 1.0);
    let knots = KnotVector::new(degree, knots).map_err(|_| SpringWhy::Weight)?;
    let curve = NurbsCurve::new(knots, points, Some(w)).map_err(|_| SpringWhy::Weight)?;
    let base = curve
        .point(0.5, Approach::Above)
        .map_err(|_| SpringWhy::Weight)?;
    Ok(CurvedSpring {
        curve: Curve::Nurbs(Arc::new(curve)),
        base: Point3::from_array(base),
    })
}

#[cfg(test)]
mod tests;
