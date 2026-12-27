// Written for solidcorex. Apache-2.0.
//! Flux along a surface's own axis (#825). In that frame the field for a volume
//! moment is x^a y^b z^(c+1) / (c+1) along z. A wall parallel to z and a floor
//! at z = 0 contribute exactly zero. In world coordinates a tilted floor and a
//! narrow band can each contribute more than the entire volume by many orders
//! of magnitude. Turn the moments only after integrating the local field.

use scx_brep::{Brep, Face, FaceId, FaceSide, UseGeom};
use scx_curve::Curve2;
use scx_num::frame::{AXIS_TOLERANCE, Frame};
use scx_num::vector3d::Vec3;
use scx_surface::{Cone, Sphere, Surface};

use crate::body::volume_sign;
use crate::face::FaceIntegral;
use crate::integrand::{MONOMIALS, Set};
use crate::kronrod::MAX_COMPONENTS;
use crate::moved::{off_rigid, times, turned};
use crate::rounding::gamma;
use crate::spec::Sym3;

/// The one face carrying the flux, in its own chart. All other faces still
/// contribute to the surface integrals.
pub(crate) struct Axial {
    pub(crate) id: FaceId,
    pub(crate) frame: Frame,
    surface: Surface,
    size: f64,
}

impl Axial {
    pub(crate) fn of(body: &Brep) -> Option<Self> {
        let f = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cone(_) | Surface::Sphere(_)))?;
        let (frame, surface, size) = match f.surface() {
            Surface::Cone(c) => {
                let local = Cone::new(Frame::WORLD, c.radius(), c.half_angle(), c.sense()).ok()?;
                (*c.frame(), Surface::Cone(local), 2.0 * c.radius().mm())
            }
            Surface::Sphere(c) => {
                let local = Sphere::new(Frame::WORLD, c.radius(), c.sense()).ok()?;
                (*c.frame(), Surface::Sphere(local), 2.0 * c.radius().mm())
            }
            _ => return None,
        };
        let axis = *frame.z();
        let sphere = matches!(surface, Surface::Sphere(_));
        let shells = |g: Face<'_>| {
            let a = g.shell(FaceSide::Front).id();
            let b = g.shell(FaceSide::Back).id();
            (a.min(b), a.max(b))
        };
        let pair = shells(f);
        let mut wall = false;
        for g in body.faces() {
            if g.id() == f.id() {
                continue;
            }
            if shells(g) != pair {
                return None;
            }
            match g.surface() {
                Surface::Plane(p) => {
                    let n = *p.frame().z();
                    if sphere && n.dot(axis).abs() <= AXIS_TOLERANCE {
                        wall = true;
                    } else if p.frame().origin() != frame.origin() || (n != axis && n != -axis) {
                        return None;
                    }
                }
                Surface::Cylinder(c) if !sphere => {
                    let n = *c.frame().z();
                    if n != axis && n != -axis {
                        return None;
                    }
                    wall = true;
                }
                _ => return None,
            }
        }
        let charted = f.uses().any(|u| {
            matches!(
                u.geom(),
                UseGeom::Pcurve {
                    curve: Curve2::OnChart(_),
                    ..
                }
            )
        });
        if !wall || size <= 0.0 || !size.is_finite() {
            return None;
        }
        if sphere && !charted {
            return None;
        }
        // Preserve the usual strip and corner closure wherever any use
        // or edge records a gap. Inspect each use once, including its edge.
        for g in body.faces() {
            if volume_sign(g) == 0.0 {
                return None;
            }
            for u in g.uses() {
                if u.bound().is_some() || u.edge().accuracy().is_some() {
                    return None;
                }
            }
        }
        Some(Self {
            id: f.id(),
            frame,
            surface,
            size,
        })
    }

    pub(crate) fn native(&self, face: Face<'_>) -> Option<(&Surface, f64)> {
        (face.id() == self.id).then_some((&self.surface, self.size))
    }

    /// Keep a passive wall's area terms. On the active face restore the
    /// integrals in world axes about the chart origin, before the usual shift.
    pub(crate) fn restore(&self, face: Face<'_>, set: Set, r: &mut FaceIntegral) {
        let active = face.id() == self.id;
        let start = set.volume_start();
        for (i, (v, e)) in r.value.iter_mut().zip(&mut r.error).enumerate().skip(start) {
            // The terms with z exponent zero sum to zero over the closed
            // boundary. Shifting a single open patch would reintroduce them.
            let constant = match set {
                Set::Full => MONOMIALS.get(i - start).is_some_and(|p| p[2] == 0),
                _ => i == start,
            };
            if !active || constant {
                *v = 0.0;
                *e = 0.0;
            }
        }
        if !active {
            // A plane nominally parallel to the field can be off square
            // by the rounding of its axes. Bound its residual flux by its
            // projected area times the reach, with one more reach per
            // degree. A level floor uses the chart origin itself.
            if let Surface::Plane(p) = face.surface() {
                let n = *p.frame().z();
                let z = *self.frame.z();
                if n != z && n != -z {
                    let d = self.size;
                    let area = if set == Set::Full {
                        r.value[0].abs() + r.error[0]
                    } else {
                        d * d
                    };
                    let projected = (n.dot(z).abs() + gamma(16)) * area;
                    let powers = set.powers();
                    for (e, k) in r.error.iter_mut().zip(powers).skip(start) {
                        if k > 0 {
                            *e += (0..k).fold(projected, |x, _| x * d);
                        }
                    }
                }
            }
            return;
        }
        r.reference = self.frame.origin();
        let axes = [*self.frame.x(), *self.frame.y(), *self.frame.z()];
        let extra = 2.0 * off_rigid(axes) + gamma(24);
        if set == Set::Volume {
            r.error[1] += extra * r.value[1].abs();
            return;
        }
        let [x, y, z] = axes;
        let rows = [
            Vec3::new(x.x, y.x, z.x),
            Vec3::new(x.y, y.y, z.y),
            Vec3::new(x.z, y.z, z.z),
        ];
        for (e, v) in r.error.iter_mut().zip(r.value) {
            *e += extra * (v.abs() + *e);
        }
        turn(rows, &mut r.value);
        turn(rows.map(|v| v.map(f64::abs)), &mut r.error);
    }
}

/// Area moment, volume moment and second moment in the order of
/// `integrand::MONOMIALS`. Divide out the field's power of z before
/// the turn, and put it back for the binomial shift.
fn turn(rows: [Vec3; 3], v: &mut [f64; MAX_COMPONENTS]) {
    let a = times(rows, Vec3::new(v[1], v[2], v[3]));
    (v[1], v[2], v[3]) = (a.x, a.y, a.z);
    let f = times(rows, Vec3::new(v[10], v[12], v[13] / 2.0));
    (v[10], v[12], v[13]) = (f.x, f.y, 2.0 * f.z);
    let s = Sym3 {
        xx: v[16],
        xy: v[18],
        zx: v[19] / 2.0,
        yy: v[21],
        yz: v[22] / 2.0,
        zz: v[23] / 3.0,
    };
    let t = turned(rows, s);
    (v[16], v[18], v[19]) = (t.xx, t.xy, 2.0 * t.zx);
    (v[21], v[22], v[23]) = (t.yy, 2.0 * t.yz, 3.0 * t.zz);
}
