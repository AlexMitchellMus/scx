// Written for solidcorex. Apache-2.0.
//! `CO24` (research 74): the checks [`sweep_solid`](crate::sweep_solid) makes on a screw
//! motion before it refuses the helicoidal walls, and the one screw it builds: a screw whose
//! whole advance is within the resolution, which is the turn of the same angle.
//!
//! A screw about the unit axis `a` through `o` with an advance `c = pitch / 2 pi` per radian
//! moves a point `p` with the velocity (per radian) `t(p) = a x (p - o) + c a`. A face whose
//! outward normal `n` has `t . n > 0` leads, as under a slide (the module docs of
//! `sweep_solid`): the last place a helix of the motion leaves the moved body is on a
//! leading face, so the swept solid is the body united with the screw prisms of its leading
//! faces, the same covering as the slide's. On a plane `t . n` is affine in `p`, so the sign
//! over a polygon face is the sign at its corners, exactly: no sampling decides a lean.
//!
//! A screw prism's side walls are helicoids of the face's edges (procedural surfaces of
//! `scx_surface::Sweep` driven by `scx_surface::Screw`, as `screw` builds), and the Boolean
//! refuses procedural faces today, so after the checks the build is refused by name
//! ([`SweepSolidUnsupported::Screw`]). What reaches that refusal is a body of polygon faces each
//! leading or trailing as a whole, the input a direct assembly (no Boolean) or the united
//! prisms would take; what does not is refused by the finer names below.
//!
//! With no overlaps (each helix meets the body in one interval, and the coils stay apart),
//! the swept solid's volume is `V(B) + angle * sum over leading faces of A_f t(c_f) . n_f`,
//! `c_f` the face's centroid (the flux of `t` through the leading faces, `t . n` being
//! affine). The tests check that against the bbench truth of `tetrahedron-screwed`.

use core::f64::consts::TAU;

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeShape, FaceId, FaceSide};
use scx_curve::Curve;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::sweep_solid::{SweepSolidError, SweepSolidRefusal, SweepSolidUnsupported, Swept};
use crate::sweep_turn::sweep_turn;

/// Which way a polygon face of the body leans under the screw.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum ScrewLean {
    /// `t . n > 0` on the face (touching zero within the resolution at most).
    Leading,
    /// `t . n < 0` on the face.
    Trailing,
    /// `t . n` is within the resolution of zero at every corner: the motion runs along the face.
    Along,
}

/// A polygon face of the body: its outward unit normal, its corners in order and its lean.
#[derive(Debug, Clone)]
#[cfg_attr(
    not(test),
    allow(
        dead_code,
        reason = "read by the flux test now and by the screw assembly next"
    )
)]
pub(crate) struct Leaning {
    pub(crate) normal: Vec3,
    pub(crate) corners: Vec<Point3>,
    pub(crate) lean: ScrewLean,
}

/// The screw normalized: a positive angle about the unit axis, and the advance per radian.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Helical {
    pub(crate) origin: Point3,
    pub(crate) axis: Vec3,
    pub(crate) angle: f64,
    pub(crate) per_radian: f64,
}

impl Helical {
    /// The velocity per radian at `p`.
    pub(crate) fn velocity(&self, p: Point3) -> Vec3 {
        self.axis.cross(p - self.origin) + self.axis * self.per_radian
    }
}

/// [`sweep_solid`](crate::sweep_solid) for [`Motion::Screw`](crate::Motion::Screw).
pub(crate) fn sweep_screw(
    body: &Brep,
    origin: Point3,
    axis: Vec3,
    angle: f64,
    pitch: f64,
    cx: &mut Cx<'_>,
) -> Result<Swept, SweepSolidError> {
    let zone = cx.doc.resolution().zone().mm();
    let helical = helical(origin, axis, angle, pitch)?;
    // A screw that advances no more than the resolution over its whole angle sweeps, within the
    // resolution, what the turn does: each of its positions is the turn's moved along the axis
    // by at most that advance.
    if helical.per_radian.abs() * helical.angle <= zone {
        return sweep_turn(body, origin, helical.axis, helical.angle, cx);
    }
    leans(body, &helical, zone)?;
    Err(SweepSolidError::Unsupported(SweepSolidUnsupported::Screw))
}

/// The screw checked and normalized: a negative angle is the positive one about the reversed
/// axis with the same pitch (both the turn and the advance change sense with the axis).
pub(crate) fn helical(
    origin: Point3,
    axis: Vec3,
    angle: f64,
    pitch: f64,
) -> Result<Helical, SweepSolidError> {
    let refused = || {
        SweepSolidError::Refused(SweepSolidRefusal::Screw {
            origin: [origin.x, origin.y, origin.z],
            axis: [axis.x, axis.y, axis.z],
            angle,
            pitch,
        })
    };
    if !(origin.is_finite() && axis.is_finite() && angle.is_finite() && pitch.is_finite())
        || angle == 0.0
    {
        return Err(refused());
    }
    let (axis, angle) = if angle < 0.0 {
        (-axis, -angle)
    } else {
        (axis, angle)
    };
    let axis = axis.normalized().ok_or_else(refused)?.as_vec();
    Ok(Helical {
        origin,
        axis,
        angle,
        per_radian: pitch / TAU,
    })
}

/// Every face of `body` as a polygon with its lean, or the finer refusal.
pub(crate) fn leans(
    body: &Brep,
    helical: &Helical,
    zone: f64,
) -> Result<Vec<Leaning>, SweepSolidError> {
    let mut out = Vec::new();
    for face in body.faces() {
        let id = face.id();
        let front = face.shell(FaceSide::Front).region().is_solid();
        let back = face.shell(FaceSide::Back).region().is_solid();
        if front == back {
            return Err(SweepSolidError::Refused(SweepSolidRefusal::NotSolid {
                face: id,
            }));
        }
        let Surface::Plane(plane) = face.surface() else {
            return Err(unsupported_face(id));
        };
        // The plane's normal points to its front; outward is away from the material.
        let normal = plane.frame().z().as_vec() * if front { -1.0 } else { 1.0 };
        if face.loops().len() != 1 {
            return Err(unsupported_face(id));
        }
        let mut corners = Vec::new();
        for u in face.uses() {
            if !matches!(
                u.edge().shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            ) {
                return Err(unsupported_face(id));
            }
            corners.push(u.start().point());
        }
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for &p in &corners {
            let s = helical.velocity(p).dot(normal);
            lo = lo.min(s);
            hi = hi.max(s);
        }
        let lean = if lo >= -zone && hi <= zone {
            ScrewLean::Along
        } else if lo >= -zone {
            ScrewLean::Leading
        } else if hi <= zone {
            ScrewLean::Trailing
        } else {
            return Err(SweepSolidError::Unsupported(
                SweepSolidUnsupported::ScrewSplit { face: id },
            ));
        };
        out.push(Leaning {
            normal,
            corners,
            lean,
        });
    }
    Ok(out)
}

fn unsupported_face(face: FaceId) -> SweepSolidError {
    SweepSolidError::Unsupported(SweepSolidUnsupported::ScrewFace { face })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::polyhedron;
    use scx_brep::Document;
    use scx_brep::op::PlainCx;

    /// The area vector (area times unit normal) and the centroid of a planar polygon.
    fn area_centroid(c: &[Point3]) -> (Vec3, Point3) {
        let o = c[0];
        let mut area = Vec3::ZERO;
        let mut moment = Vec3::ZERO;
        for w in 1..c.len() - 1 {
            let (a, b) = (c[w] - o, c[w + 1] - o);
            let t = a.cross(b) * 0.5;
            area += t;
            let tri = (a + b) * (1.0 / 3.0);
            moment += tri * t.length();
        }
        (area, o + moment * (1.0 / area.length()))
    }

    /// The closed form of the module docs over `leans`: the body's volume by the divergence
    /// theorem plus the flux of the screw's velocity through the leading faces.
    fn flux_volume(leans: &[Leaning], helical: &Helical) -> f64 {
        let mut body = 0.0;
        let mut flux = 0.0;
        for f in leans {
            let (area, centroid) = area_centroid(&f.corners);
            let a = area.length();
            body += a * (centroid - Point3::ORIGIN).dot(f.normal) / 3.0;
            if f.lean == ScrewLean::Leading {
                flux += a * helical.velocity(centroid).dot(f.normal);
            }
        }
        body + helical.angle * flux
    }

    fn tetrahedron(doc: Document) -> Brep {
        let corners = [
            Point3::new(5.0, 1.0, 1.0),
            Point3::new(5.0, -1.0, -1.0),
            Point3::new(3.0, 1.0, -1.0),
            Point3::new(3.0, -1.0, 1.0),
        ];
        // Each ring counter-clockwise seen from outside (opposite the fourth corner).
        let rings = [[0, 1, 2], [0, 3, 1], [0, 2, 3], [1, 3, 2]];
        polyhedron(&corners, &rings, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    #[test]
    fn the_tetrahedron_screwed_has_the_bbench_volume_by_its_leading_faces() {
        // bbench `tetrahedron-screwed`: pitch 5 about z, 0 to 540 degrees; truth 153.4631140397
        // (the mean of three kernels agreeing to 2e-10).
        let doc = Document::default();
        let body = tetrahedron(doc);
        let h = helical(Point3::ORIGIN, Vec3::Z, 3.0 * core::f64::consts::PI, 5.0).unwrap();
        let leans = leans(&body, &h, doc.resolution().zone().mm()).unwrap();
        assert_eq!(leans.len(), 4);
        assert!(leans.iter().all(|f| f.lean != ScrewLean::Along));
        let v = flux_volume(&leans, &h);
        assert!((v - 153.463_114_039_7).abs() <= 1e-9 * 153.5, "{v}");
    }

    #[test]
    fn a_negative_angle_is_the_positive_one_about_the_reversed_axis() {
        let h = helical(Point3::ORIGIN, Vec3::Z * 2.0, -1.0, 3.0).unwrap();
        assert_eq!(h.axis, -Vec3::Z);
        assert_eq!(h.angle, 1.0);
        // The same positions: the rotation by -1 about z with an advance of -3/2pi along z.
        let p = Point3::new(1.0, 0.0, 0.0);
        let v = h.velocity(p);
        assert!((v - Vec3::new(0.0, -1.0, -3.0 / TAU)).length() < 1e-15);
    }
}
