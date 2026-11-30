// Written for solidcorex. Apache-2.0.
//! The analytic kinds read as surfaces of revolution in angle coordinates, with the closed
//! forms of the divergence-theorem integrals a closed shell's enclosed volume is made of.
//!
//! Cylinder, cone, sphere and torus are each
//!
//! ```text
//! S(theta, phi) = O + rho(phi) e(theta) + zeta(phi) Z,   e(theta) = cos theta X + sin theta Y,
//! ```
//!
//! `theta` the angle of `u` about `Z` and `phi` the profile's own coordinate: the height `v`
//! for a line (cylinder, cone: `rho = r + k v`, `zeta = v`), the angle of `v` round the tube
//! for a circle (sphere, torus: `rho = R + m cos phi`, `zeta = m sin phi`, the sphere with
//! `R = 0`). `theta(u)` and `phi(v)` increase with `u` and `v`, so the natural normal
//! `S_u x S_v` is `theta' phi'` times `S_theta x S_phi`, which is
//! `sigma rho (zeta' e - rho' Z)`, `sigma = (X x Y) . Z` (`-1` for a reversed sense).
//!
//! The volume term of a face, `integral of (S - c) . (S_u x S_v) du dv`, is by Green's
//! theorem the closed integral over its loops of `P(theta, phi) dphi`, with
//!
//! ```text
//! P = integral from theta0 to theta of (S - c) . (S_theta x S_phi) dtheta'
//!   = sigma (rho zeta' a + (rho^2 zeta' - rho rho' (b + zeta)) T),
//! a = (O - c) . (E(theta) - E(theta0)),  E = sin theta X - cos theta Y,
//! b = (O - c) . Z,  T = theta - theta0,
//! ```
//!
//! ([`Turned::potential`]) and along a meridian (`theta` fixed) the integral of `P` in
//! `phi` is closed too ([`Turned::meridian`]): a quadratic in `v` for a line profile,
//! a trigonometric polynomial in `phi` for a circle.

use scx_curve::arcs::Arcs;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

use crate::surface::Surface;
use crate::{cone, sphere, torus};

/// The profile a [`Turned`] turns about its axis.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Profile {
    /// `rho = radius + slope v`, `zeta = v`, `phi = v` (cylinder: slope 0; cone).
    Line {
        /// `rho` at `v = 0`.
        radius: f64,
        /// `d rho / dv`.
        slope: f64,
    },
    /// `rho = major + minor cos phi`, `zeta = minor sin phi`, `phi` the angle of `v` on
    /// `arcs` (torus; sphere: major 0, `phi` the latitude).
    Circle {
        /// The distance of the tube's centre from the axis.
        major: f64,
        /// The tube's radius.
        minor: f64,
        /// How `v` maps to `phi`.
        arcs: Arcs,
    },
}

/// A cylinder, cone, sphere or torus as a surface of revolution in angle coordinates
/// (the module docs): its frame, how `u` maps to `theta`, and its profile.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Turned {
    origin: Point3,
    x: Vec3,
    y: Vec3,
    /// The frame's z times the sense: `S = O + rho e + zeta z`.
    z: Vec3,
    /// `(X x Y) . Z`: 1, or -1 for a reversed sense.
    sigma: f64,
    u: Arcs,
    profile: Profile,
}

impl Surface {
    /// The surface as a [`Turned`]; `None` for a plane, a net or a procedural surface.
    #[must_use]
    pub fn turned(&self) -> Option<Turned> {
        let (axes, sense, u, profile) = match self {
            Self::Cylinder(s) => (
                s.axes(),
                s.sense(),
                s.arcs(),
                Profile::Line {
                    radius: s.radius().mm(),
                    slope: 0.0,
                },
            ),
            Self::Cone(s) => (
                s.axes(),
                s.sense(),
                cone::U,
                Profile::Line {
                    radius: s.radius().mm(),
                    slope: s.slope(),
                },
            ),
            Self::Sphere(s) => (
                s.axes(),
                s.sense(),
                sphere::U,
                Profile::Circle {
                    major: 0.0,
                    minor: s.radius().mm(),
                    arcs: sphere::V,
                },
            ),
            Self::Torus(s) => (
                s.axes(),
                s.sense(),
                torus::TURN,
                Profile::Circle {
                    major: s.major().mm(),
                    minor: s.minor().mm(),
                    arcs: torus::TURN,
                },
            ),
            Self::Plane(_) | Self::Nurbs(_) | Self::Procedural(_) => return None,
        };
        Some(Turned {
            origin: axes.o,
            x: axes.x,
            y: axes.y,
            z: axes.z,
            sigma: sense.sign(),
            u,
            profile,
        })
    }
}

impl Turned {
    /// The profile.
    #[must_use]
    pub const fn profile(&self) -> Profile {
        self.profile
    }

    /// The angle about the axis at `u`, continuous across arc breaks and turns.
    #[must_use]
    pub fn theta(&self, u: f64) -> f64 {
        self.u.angle(u)
    }

    /// The profile coordinate at `v` and its derivative in `v`.
    #[must_use]
    pub fn phi(&self, v: f64) -> (f64, f64) {
        match self.profile {
            Profile::Line { .. } => (v, 1.0),
            Profile::Circle { arcs, .. } => {
                let j = arcs.trig::<1>(v, Approach::Above);
                let ((c, s), (dc, ds)) = (j.nth(0), j.nth(1));
                (arcs.angle(v), c * ds - s * dc)
            }
        }
    }

    /// `(a, b, T)` of the module docs for `c`, `theta0` and `theta`.
    fn about(&self, c: Point3, theta0: f64, theta: f64) -> (f64, f64, f64) {
        let oc = self.origin - c;
        let (s1, c1) = fmath::sin_cos(theta);
        let (s0, c0) = fmath::sin_cos(theta0);
        let de = self.x * (s1 - s0) - self.y * (c1 - c0);
        (oc.dot(de), oc.dot(self.z), theta - theta0)
    }

    /// `P(theta, phi)` of the module docs: the integral from `theta0` to `theta` of
    /// `(S - c) . (S_theta x S_phi)` at `phi`.
    #[must_use]
    pub fn potential(&self, c: Point3, theta0: f64, theta: f64, phi: f64) -> f64 {
        let (a, b, t) = self.about(c, theta0, theta);
        let (rho, drho, zeta, dzeta) = match self.profile {
            Profile::Line { radius, slope } => (radius + slope * phi, slope, phi, 1.0),
            Profile::Circle { major, minor, .. } => {
                let (s, co) = fmath::sin_cos(phi);
                (major + minor * co, -minor * s, minor * s, minor * co)
            }
        };
        self.sigma * (rho * dzeta * a + (rho * rho * dzeta - rho * drho * (b + zeta)) * t)
    }

    /// The integral of [`Self::potential`] in `phi` from `phi_a` to `phi_b` at `theta`:
    /// the closed integral's share of a meridian of the face's loops.
    #[must_use]
    pub fn meridian(&self, c: Point3, theta0: f64, theta: f64, phi_a: f64, phi_b: f64) -> f64 {
        let (a, b, t) = self.about(c, theta0, theta);
        // The antiderivatives in phi of `rho zeta'` and `rho^2 zeta' - rho rho' (b + zeta)`.
        let (i1, i2) = match self.profile {
            Profile::Line { radius, slope } => {
                // rho zeta' = r + k v; rho^2 - rho k (b + v), each a polynomial in v.
                let (r, k) = (radius, slope);
                let first = |v: f64| r * v + 0.5 * k * v * v;
                // (r + k v)^2 - k (r + k v)(b + v)
                //   = r^2 - k r b + (2 r k - k r - k^2 b) v + (k^2 - k^2) v^2.
                let second = |v: f64| (r * r - k * r * b) * v + 0.5 * (r * k - k * k * b) * v * v;
                (first(phi_b) - first(phi_a), second(phi_b) - second(phi_a))
            }
            Profile::Circle { major, minor, .. } => {
                let (big, m) = (major, minor);
                let parts = |phi: f64| {
                    let (s, co) = fmath::sin_cos(phi);
                    // phi / 2 + sin 2phi / 4.
                    let sq = 0.5 * (phi + s * co);
                    let first = big * m * s + m * m * sq;
                    let second = m
                        * ((big * big + m * m) * s + big * m * phi - big * b * co
                            + m * big * sq
                            + 0.5 * m * b * s * s);
                    (first, second)
                };
                let (fa, sa) = parts(phi_a);
                let (fb, sb) = parts(phi_b);
                (fb - fa, sb - sa)
            }
        };
        self.sigma * (a * i1 + t * i2)
    }
}

#[cfg(test)]
mod tests {
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::Approach;

    use crate::{Cone, Cylinder, Sphere, Surface, Torus};

    /// Simpson's rule on `n` (even) panels.
    fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: u32) -> f64 {
        let h = (b - a) / f64::from(n);
        let mut sum = f(a) + f(b);
        for i in 1..n {
            sum += f(a + h * f64::from(i)) * if i % 2 == 1 { 4.0 } else { 2.0 };
        }
        sum * h / 3.0
    }

    fn surfaces() -> Vec<Surface> {
        let mm = Length::from_mm;
        let tilted = Frame::new(
            Point3::new(1.0, -2.0, 0.5),
            Vec3::new(0.3, -0.4, 1.0),
            Vec3::new(1.0, 0.2, 0.0),
        )
        .unwrap();
        let mut out = Vec::new();
        for sense in [Sense::Forward, Sense::Reversed] {
            out.push(Surface::Cylinder(
                Cylinder::new(tilted, mm(3.0), sense).unwrap(),
            ));
            out.push(Surface::Cone(
                Cone::new(tilted, mm(2.0), 0.4, sense).unwrap(),
            ));
            out.push(Surface::Sphere(
                Sphere::new(tilted, mm(2.5), sense).unwrap(),
            ));
            out.push(Surface::Torus(
                Torus::new(tilted, mm(4.0), mm(1.5), sense).unwrap(),
            ));
        }
        out
    }

    /// The integrand `(S - c) . (S_u x S_v)` at `(u, v)`.
    fn flux(s: &Surface, c: Point3, u: f64, v: f64) -> f64 {
        let jet = s.jet::<1>(Point2::new(u, v), [Approach::Above; 2]);
        let (p, su, sv) = (
            jet.get(0, 0).unwrap(),
            jet.get(1, 0).unwrap(),
            jet.get(0, 1).unwrap(),
        );
        (p - c.to_vec()).dot(su.cross(sv))
    }

    #[test]
    fn the_closed_forms_match_quadrature_of_the_volume_integrand() {
        let c = Point3::new(0.7, 0.9, -1.1);
        for s in surfaces() {
            let rev = s.turned().unwrap();
            let (u0, u1, va, vb) = (0.2, 1.7, -0.4, 0.6);
            let theta0 = rev.theta(u0);
            // P(theta(u1), phi(v)) is the u-integral of the integrand over phi'(v).
            let potential = |v: f64| {
                let (phi, _) = rev.phi(v);
                rev.potential(c, theta0, rev.theta(u1), phi)
            };
            for v in [va, 0.1, vb] {
                let (_, dphi) = rev.phi(v);
                let want = simpson(|u| flux(&s, c, u, v), u0, u1, 2000) / dphi;
                let got = potential(v);
                assert!(
                    (got - want).abs() < 1e-8 * (1.0 + want.abs()),
                    "{s:?} {got} {want}"
                );
            }
            // The meridian is the phi-integral of P.
            let want = simpson(|v| potential(v) * rev.phi(v).1, va, vb, 2000);
            let (pa, pb) = (rev.phi(va).0, rev.phi(vb).0);
            let got = rev.meridian(c, theta0, rev.theta(u1), pa, pb);
            assert!(
                (got - want).abs() < 1e-8 * (1.0 + want.abs()),
                "{s:?} {got} {want}"
            );
        }
    }
}
