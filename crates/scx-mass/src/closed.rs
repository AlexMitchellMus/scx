// Written for solidcorex. Apache-2.0.
//! The flux integrand of a sphere, cylinder, cone or torus over a rectangle of its `(u, v)`
//! in closed form, so the enclosure's cell over an iso-`v` trim needs no Taylor series.
//!
//! The enclosure's integrand is `I(u, v) = -(S_z - z0) (S_u x S_v)_z` (`enclose`; `z` the
//! field's axis in its turned frame, [`Flux`]), and a cell
//! between two constant `v` over a trim along `u` is `integral of I` over a rectangle of the
//! surface's own `(u, v)`. Each kind is `S = O + rho(v) (cos u X + sin u Y) + eta(v) Z`, `X`,
//! `Y` and `Z` the stored axes (the last times the sense). With `a`, `b` and `c` their
//! world-`z` components, `na`, `nb` and `nc` those of `Y x Z`, `Z x X` and `X x Y`, and
//! `A(u) = a cos u + b sin u`, `N(u) = na cos u + nb sin u`,
//!
//! `I = nc (g0(v) + g1(v) A) + n1(v) N + g2(v) A N`
//!
//! with `g0 = (h + c eta) rho rho'`, `g1 = rho^2 rho'`, `n1 = -(h + c eta) rho eta'` and `g2 =
//! -rho^2 eta'`: trigonometric (a cylinder's and a cone's: polynomial) functions of `v`. So
//!
//! `P(u, v) = nc (u G0(v) + A1(u) G1(v)) + N1(u) H1(v) + A2(u) G2(v)`,
//!
//! with `A1 = a sin u - b cos u`, `N1 = na sin u - nb cos u` and `A2 = (a na + b nb) u / 2 +
//! (a na - b nb) sin(2u) / 4 + (a nb + b na) sin^2(u) / 2` the integrals of `A`, `N` and `A N`
//! and the capitals those of `g0`, `g1`, `n1` and `g2`, has `P_uv = I`. The rectangle's
//! integral is the four corners' sum, in [`Ivl`], with no remainder.
//!
//! The cross products are taken from the stored axes, not read off them (`na = a` for an
//! exact rotation): a frame's axes are unit and square within roundings only, and reading
//! them off left out `h` times the area times those roundings, more than the enclosure's
//! width where the field's zero is far from the surface.
//!
//! Each antiderivative below is tabulated by hand from the surface's parametrisation
//! (`scx-surface`); the tests check them against a Gauss-Legendre quadrature of the same
//! integrand from the surface's own jet, at rotated frames and both senses.

use core::f64::consts::PI;

use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::trig::Trig;
use scx_surface::Surface;

use crate::flux::Flux;

/// The integral of `-(S_z - z0)(S_u x S_v)_z` over `[u0, u1] x [v0, v1]` (oriented: negative
/// when a range runs backwards), or `None` for a surface of another kind.
pub(crate) fn rect(surface: &Surface, flux: Flux, u: (Ivl, Ivl), v: (Ivl, Ivl)) -> Option<Ivl> {
    let kind = Kind::of(surface, flux)?;
    let phi = (kind.angle(u.0), kind.angle(u.1));
    Some(kind.rect(phi, v))
}

/// As [`rect`] over the angles `phi` about the axis (an angle line's own `start + s t`,
/// where the trim is one) in place of the surface's `u` there.
pub(crate) fn rect_angles(
    surface: &Surface,
    flux: Flux,
    phi: (Ivl, Ivl),
    v: (Ivl, Ivl),
) -> Option<Ivl> {
    Some(Kind::of(surface, flux)?.rect(phi, v))
}

/// As [`rect`] for the surface of the same kind, sizes and sense on `frame` in place of its
/// own, over the angles `phi` about `frame`'s axis and `theta` the kind's own `v` angle (a
/// sphere's latitude, a torus's tube angle, in radians) or height (a cylinder's, a cone's):
/// a re-charted face's band (the `rechart` module).
pub(crate) fn rect_on(
    surface: &Surface,
    frame: &Frame,
    flux: Flux,
    phi: (Ivl, Ivl),
    theta: (Ivl, Ivl),
) -> Option<Ivl> {
    Some(Kind::on(surface, Some(frame), flux)?.rect_in(phi, theta))
}

/// `tan(pi/8)` as `scx-curve`'s arcs hold it.
const TAN_PI_8: f64 = 0.414_213_562_373_095_05;

/// The angle of parameter `t` on the surface's rational quarter arcs of length `span` (a
/// turn from angle 0, or with `half` the latitude from `-pi/2` over two arcs, the end
/// arcs' formulas continuing past): on arc `k` the angle is its middle `(2k + 1) pi / 4`
/// (less `pi/2` for the latitude) plus `2 atan(tau)`, `tau = a (t - (k + 1/2) span)` and
/// `a = 2 tan(pi/8) / span` (`scx-curve`'s `Arcs`).
fn arc_angle(t: Ivl, span: f64, half: bool) -> Ivl {
    let mid_t = t.mid();
    let mut k = (mid_t / span).floor();
    if k * span > mid_t {
        k -= 1.0;
    } else if (k + 1.0) * span <= mid_t {
        k += 1.0;
    }
    if half {
        k = k.clamp(0.0, 1.0);
    }
    let pi = Ivl::new(PI.next_down(), PI.next_up());
    let tau = (t - i((k + 0.5) * span)) * i(2.0 * TAN_PI_8 / span);
    let atan = Ivl::atan2(tau, i(1.0));
    let mid = pi * i((2.0 * k + 1.0) * 0.25) - if half { pi * i(0.5) } else { i(0.0) };
    let phi = mid + atan + atan;
    // The arc's rounded constants and its break: a few ulps either way.
    let pad = 8.0 * f64::EPSILON * (1.0 + phi.mag());
    Ivl::new(phi.lo - pad, phi.hi + pad)
}

/// A surface's constants for `I`.
struct Kind {
    shape: Shape,
    /// The origin's height above `z0`.
    h: Ivl,
    /// The world `z` of the frame's `x`, `y` and (sense-signed) `z` axes.
    a: Ivl,
    b: Ivl,
    c: Ivl,
    /// The world `z` of the cross products `y x z`, `z x x` and `x x y` of those axes.
    na: Ivl,
    nb: Ivl,
    nc: Ivl,
    /// `a na + b nb`, `a na - b nb` and `a nb + b na`: the products `A2` takes.
    products: [Ivl; 3],
    /// The span of one quarter arc of `u` (`period / 4`).
    u_span: f64,
    /// What `v` is.
    v: VAxis,
}

/// The surface's `v`.
#[derive(Clone, Copy)]
enum VAxis {
    /// The height (cylinder, cone), used as it is.
    Height,
    /// A turn over `[0, 1]` (a torus's tube).
    Turn,
    /// The latitude over `[0, 1]` (a sphere).
    Latitude,
}

enum Shape {
    Sphere { r: f64 },
    Cylinder { r: f64 },
    Cone { r0: f64, k: f64 },
    Torus { big: f64, small: f64 },
}

fn i(x: f64) -> Ivl {
    Ivl::from(x)
}

/// The last component of `p x q`.
fn cross_last(p: [f64; 3], q: [f64; 3]) -> Ivl {
    i(p[0]) * i(q[1]) - i(p[1]) * i(q[0])
}

impl Kind {
    fn of(surface: &Surface, flux: Flux) -> Option<Self> {
        Self::on(surface, None, flux)
    }

    /// As [`Kind::of`], on `frame` in place of the surface's own when given.
    fn on(surface: &Surface, on: Option<&Frame>, flux: Flux) -> Option<Self> {
        let (frame, sense, shape) = match surface {
            Surface::Sphere(s) => (s.frame(), s.sense(), Shape::Sphere { r: s.radius().mm() }),
            Surface::Cylinder(s) => (s.frame(), s.sense(), Shape::Cylinder { r: s.radius().mm() }),
            Surface::Cone(s) => (
                s.frame(),
                s.sense(),
                Shape::Cone {
                    r0: s.radius().mm(),
                    k: s.slope(),
                },
            ),
            Surface::Torus(s) => (
                s.frame(),
                s.sense(),
                Shape::Torus {
                    big: s.major().mm(),
                    small: s.minor().mm(),
                },
            ),
            _ => return None,
        };
        let frame = on.unwrap_or(frame);
        let det = sense.sign();
        // The surface's own layouts (`scx-surface`): a sphere's `u` is a turn over `[0, 1]`
        // and `v` the latitude over `[0, 1]`; a cylinder's `u` runs over its period `2 pi r`
        // (as that rounds) and `v` is the height; a cone's `u` is a turn and `v` the height;
        // a torus's `u` and `v` are turns over `[0, 1]`.
        let (u_span, v) = match shape {
            Shape::Sphere { .. } => (0.25, VAxis::Latitude),
            Shape::Cylinder { r } => (2.0 * PI * r / 4.0, VAxis::Height),
            Shape::Cone { .. } => (0.25, VAxis::Height),
            Shape::Torus { .. } => (0.25, VAxis::Turn),
        };
        let x = flux.turn(frame.x().to_array());
        let y = flux.turn(frame.y().to_array());
        let z = flux.turn(frame.z().to_array());
        let h = i(flux.coord(frame.origin())) - i(flux.at);
        let (a, b) = (i(x[2]), i(y[2]));
        let (na, nb) = (cross_last(y, z) * i(det), cross_last(z, x) * i(det));
        let (along_x, along_y) = (a * na, b * nb);
        Some(Self {
            shape,
            h,
            a,
            b,
            c: i(z[2]) * i(det),
            na,
            nb,
            nc: cross_last(x, y),
            products: [along_x + along_y, along_x - along_y, a * nb + b * na],
            u_span,
            v,
        })
    }

    /// The angle about the axis at the surface's `u`.
    fn angle(&self, u: Ivl) -> Ivl {
        arc_angle(u, self.u_span, false)
    }

    /// The integral over the angle range `phi` and the `v` range (surface units).
    fn rect(&self, phi: (Ivl, Ivl), v: (Ivl, Ivl)) -> Ivl {
        // The flux through a patch does not depend on how it is parametrised, so the
        // rectangle is taken in the angles the formulas use, which the corners give exactly.
        let theta = |v: Ivl| match self.v {
            VAxis::Height => v,
            VAxis::Turn => arc_angle(v, 0.25, false),
            VAxis::Latitude => arc_angle(v, 0.5, true),
        };
        self.rect_in(phi, (theta(v.0), theta(v.1)))
    }

    /// The integral over the angle range `phi` and the range `theta` of the formulas' own
    /// `v` (an angle in radians, or a height).
    fn rect_in(&self, phi: (Ivl, Ivl), theta: (Ivl, Ivl)) -> Ivl {
        // Each side of the rectangle is read once, for the two corners on it.
        let (from, to) = (self.along_u(phi.0), self.along_u(phi.1));
        let (start, end) = (self.along_v(theta.0), self.along_v(theta.1));
        let p = |u: &AlongU, v: &AlongV| self.prim(u, v);
        (p(&to, &end) - p(&from, &end)) - (p(&to, &start) - p(&from, &start))
    }

    /// `P` at the corner of the sides `u` and `v`.
    fn prim(&self, u: &AlongU, v: &AlongV) -> Ivl {
        let wall = u.n1 * v.h1 + u.a2 * v.g2;
        match v.rise {
            Some((g0, g1)) => self.nc * (u.phi * g0 + u.a1 * g1) + wall,
            None => wall,
        }
    }

    /// The factors of `P` at the angle `phi`.
    fn along_u(&self, phi: Ivl) -> AlongU {
        let (su, cu) = phi.sin_cos();
        let s2u = i(2.0) * su * cu;
        let [sum, difference, mixed] = self.products;
        AlongU {
            phi,
            a1: self.a * su - self.b * cu,
            n1: self.na * su - self.nb * cu,
            a2: sum * phi * i(0.5) + difference * s2u * i(0.25) + mixed * su * su * i(0.5),
        }
    }

    /// The factors of `P` at `v`.
    fn along_v(&self, v: Ivl) -> AlongV {
        let (h, c) = (self.h, self.c);
        let (rise, h1, g2) = match self.shape {
            Shape::Cylinder { r } => {
                let r = i(r);
                let h1 = -r * (h * v + c * v * v * i(0.5));
                (None, h1, -r * r * v)
            }
            Shape::Cone { r0, k } => {
                let (r0, k) = (i(r0), i(k));
                let (v2, v3) = (v * v * i(0.5), v * v * v * (i(1.0) / i(3.0)));
                // `rho' = k eta'`, so `g0 = -k n1` and `g1 = -k g2`.
                let p = r0 * h * v + (r0 * c + k * h) * v2 + k * c * v3;
                let q = r0 * r0 * v + r0 * k * (v * v) + k * k * v3;
                (Some((k * p, k * q)), -p, -q)
            }
            Shape::Sphere { r } => {
                let r = i(r);
                let t = Trigs::of(v);
                let rr = -(r * r);
                let g0 = rr * (h * t.s1 + r * c * t.m);
                let g1 = rr * (r * t.sc2);
                let h1 = rr * (h * t.c2 + r * c * t.sc2);
                let g2 = rr * (r * t.c3);
                (Some((g0, g1)), h1, g2)
            }
            Shape::Torus { big, small } => {
                let (rb, r) = (i(big), i(small));
                let t = Trigs::of(v);
                let g0 =
                    -r * (-(rb * h) * t.cos + rb * c * r * t.sin2 + r * h * t.s1 + c * r * r * t.m);
                let g1 = -r * (-(rb * rb) * t.cos + i(2.0) * rb * r * t.s1 + r * r * t.sc2);
                let h1 =
                    -r * (rb * h * t.sin + rb * c * r * t.s1 + r * h * t.c2 + c * r * r * t.sc2);
                let g2 = -r * (rb * rb * t.sin + i(2.0) * rb * r * t.c2 + r * r * t.c3);
                (Some((g0, g1)), h1, g2)
            }
        };
        AlongV { rise, h1, g2 }
    }
}

/// What `P` takes of a side of the rectangle at one angle `u`.
struct AlongU {
    /// The angle.
    phi: Ivl,
    a1: Ivl,
    n1: Ivl,
    a2: Ivl,
}

/// What `P` takes of a side of the rectangle at one `v`.
struct AlongV {
    /// `G0` and `G1`; `None` where they are 0, on a cylinder, whose radius is the same at
    /// every height.
    rise: Option<(Ivl, Ivl)>,
    h1: Ivl,
    g2: Ivl,
}

/// The antiderivatives in `v` the sphere and torus use.
struct Trigs {
    sin: Ivl,
    cos: Ivl,
    /// `int sin^2 = v/2 - sin(2v)/4`.
    sin2: Ivl,
    /// `int cos^2 = v/2 + sin(2v)/4`.
    c2: Ivl,
    /// `int sin cos = sin^2 / 2`.
    s1: Ivl,
    /// `int cos^3 = sin - sin^3 / 3`.
    c3: Ivl,
    /// `int sin cos^2 = -cos^3 / 3`.
    sc2: Ivl,
    /// `int cos sin^2 = sin^3 / 3`.
    m: Ivl,
}

impl Trigs {
    fn of(v: Ivl) -> Self {
        let (sin, cos) = v.sin_cos();
        let s2 = i(2.0) * sin * cos;
        let third = i(1.0) / i(3.0);
        let (s3, c3) = (sin * sin * sin, cos * cos * cos);
        Self {
            sin,
            cos,
            sin2: v * i(0.5) - s2 * i(0.25),
            c2: v * i(0.5) + s2 * i(0.25),
            s1: sin * sin * i(0.5),
            c3: sin - s3 * third,
            sc2: -(c3 * third),
            m: s3 * third,
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

    use super::*;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Axis, Point3, Vec3};
    use scx_nurbs::Approach;
    use scx_surface::{Cone, Cylinder, Sphere, Torus};

    /// The integrand at `(u, v)` from the surface's own first partials, the field along
    /// `flux.axis`.
    fn integrand(s: &Surface, flux: Flux, u: f64, v: f64) -> f64 {
        let j = s.jet::<1>(Point2::new(u, v), [Approach::Above; 2]);
        let (su, sv) = (j.get(1, 0).unwrap(), j.get(0, 1).unwrap());
        let n = su.cross(sv);
        -(j.point()[flux.axis] - flux.at) * n[flux.axis]
    }

    /// Simpson's rule over the rectangle, cut at the surface's quarter-arc breaks (`ub`, `vb`
    /// apart in `u` and `v`, `0` for none), where the parametrisation is only `C^0`, so
    /// each piece is smooth: `n` panels a side per piece.
    fn simpson(
        s: &Surface,
        flux: Flux,
        (u0, u1): (f64, f64),
        (v0, v1): (f64, f64),
        (ub, vb): (f64, f64),
    ) -> f64 {
        let cuts = |a: f64, b: f64, step: f64| -> Vec<f64> {
            let (lo, hi) = (a.min(b), a.max(b));
            let mut out = vec![lo];
            if step > 0.0 {
                let mut k = (lo / step).floor() + 1.0;
                while k * step < hi {
                    out.push(k * step);
                    k += 1.0;
                }
            }
            out.push(hi);
            out
        };
        let sign = ((u1 - u0).signum()) * ((v1 - v0).signum());
        // 192 panels a side: at 96, the torus with the field along x misses by 2.6e-8.
        let n = 192;
        let w = |k: usize| match k {
            0 => 1.0,
            k if k == n => 1.0,
            k if k % 2 == 1 => 4.0,
            _ => 2.0,
        };
        let mut total = 0.0;
        let (us, vs) = (cuts(u0, u1, ub), cuts(v0, v1, vb));
        for uw in us.windows(2) {
            for vw in vs.windows(2) {
                let (hu, hv) = ((uw[1] - uw[0]) / n as f64, (vw[1] - vw[0]) / n as f64);
                let mut sum = 0.0;
                for i in 0..=n {
                    for j in 0..=n {
                        sum += w(i)
                            * w(j)
                            * integrand(s, flux, uw[0] + hu * i as f64, vw[0] + hv * j as f64);
                    }
                }
                total += sum * hu * hv / 9.0;
            }
        }
        total * sign
    }

    fn surfaces(sense: Sense) -> Vec<(&'static str, Surface)> {
        let f = Frame::new(
            Point3::new(0.7, -1.3, 2.1),
            Vec3::new(0.3, -0.5, 0.8),
            Vec3::new(1.0, 0.2, 0.1),
        )
        .unwrap();
        let mm = Length::from_mm;
        vec![
            (
                "sphere",
                Surface::Sphere(Sphere::new(f, mm(3.0), sense).unwrap()),
            ),
            (
                "cylinder",
                Surface::Cylinder(Cylinder::new(f, mm(2.5), sense).unwrap()),
            ),
            (
                "cone",
                Surface::Cone(Cone::new(f, mm(2.0), 0.35, sense).unwrap()),
            ),
            (
                "cone, narrowing",
                Surface::Cone(Cone::new(f, mm(4.0), -0.3, sense).unwrap()),
            ),
            (
                "torus",
                Surface::Torus(Torus::new(f, mm(5.0), mm(1.5), sense).unwrap()),
            ),
        ]
    }

    /// A frame's axes are square only within roundings. A cone to its apex on such a frame, the
    /// field across its axis and its zero far off: with `X = e_x`, `Y = e_y` and `Z = (8 eps,
    /// 0, 1)` the wall's flux over a full turn is `-pi/3` exactly, whatever the height `h` of
    /// the origin, where reading the cross products off the axes added `pi h 8 eps`.
    #[test]
    fn a_frame_square_within_roundings_only_keeps_the_flux() {
        let z = Vec3::new(8.0 * f64::EPSILON, 0.0, 1.0);
        let f =
            Frame::from_axes(Point3::new(1000.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0), z).unwrap();
        let mm = Length::from_mm;
        let cone = Cone::new(f, mm(1.0), -PI / 4.0, Sense::Forward).unwrap();
        let k = cone.slope();
        let flux = Flux {
            axis: Axis::X,
            at: 0.0,
        };
        let turn = (i(0.0), Ivl::new(2.0 * PI, (2.0 * PI).next_up()));
        let got = rect_on(&Surface::Cone(cone), &f, flux, turn, (i(0.0), i(1.0))).unwrap();
        // `-pi (1 + k + k^2 / 3)`, `k` within an ulp of `-1`.
        let want = -PI * (1.0 + k + k * k / 3.0);
        let slack = 4.0 * f64::EPSILON;
        assert!(
            got.lo <= want + slack && got.hi >= want - slack,
            "{got:?} vs {want}"
        );
        assert!(got.hi - got.lo <= 1e-11, "{got:?}");
    }

    /// Each kind and sense on axes that are square within roundings only, the field's zero a
    /// thousand off. Of the axes `e_x`, `e_y` and `Z = (8 eps, 0, 1)` every flux below is known
    /// exactly, the frame's part of it being `det(e_x, e_y, Z) = 1`:
    /// - the upper half of a ball and of a torus, and a cone to its apex, the field along `x`:
    ///   the flux through the flat base is 0 (its normal is `z`), so theirs is the volume,
    ///   whatever the height of the origin;
    /// - the half `|u| < pi / 2` of a cylinder over heights 0 to 1, the field along `z`:
    ///   `16 eps (h + 1/2)`, and `16 eps (h - 1/2)` for heights along `-z`, its sign changed.
    ///
    /// A closed form that reads the cross products off the axes is off by `h` times the base's
    /// area times `8 eps`, and gives 0 for the cylinder.
    #[test]
    fn every_kind_keeps_its_flux_on_axes_a_rounding_off_square() {
        const LEAN: f64 = 8.0 * f64::EPSILON;
        const FAR: f64 = 1000.0;
        let mm = Length::from_mm;
        let (pi, half_pi) = (
            Ivl::new(PI.next_down(), PI.next_up()),
            Ivl::new((PI / 2.0).next_down(), (PI / 2.0).next_up()),
        );
        let zero = i(0.0);
        let turn = (zero, pi + pi);
        for sense in [Sense::Forward, Sense::Reversed] {
            let s = sense.sign();
            // A reversed kind's own axis is `-z`, so it is mirrored: its flux changes sign.
            // Each case: the surface, the field and the rectangle, the flux, and the base's area.
            let on = |origin| Frame::from_axes(origin, Vec3::X, Vec3::new(LEAN, 0.0, 1.0)).unwrap();
            let side = on(Point3::new(FAR, 0.0, 0.0));
            let above = on(Point3::new(0.0, 0.0, FAR));
            let cone = Cone::new(side, mm(1.0), -PI / 4.0, sense).unwrap();
            let k = cone.slope();
            let cases = [
                (
                    "sphere",
                    Surface::Sphere(Sphere::new(side, mm(1.0), sense).unwrap()),
                    (Axis::X, turn, (zero, half_pi)),
                    -s * 2.0 * PI / 3.0,
                    PI,
                ),
                (
                    "torus",
                    Surface::Torus(Torus::new(side, mm(3.0), mm(1.0), sense).unwrap()),
                    (Axis::X, turn, (zero, pi)),
                    -s * 3.0 * PI * PI,
                    12.0 * PI,
                ),
                (
                    "cone",
                    Surface::Cone(cone),
                    (Axis::X, turn, (zero, i(1.0))),
                    -s * PI * (1.0 + k + k * k / 3.0),
                    PI,
                ),
                (
                    "cylinder",
                    Surface::Cylinder(Cylinder::new(above, mm(1.0), sense).unwrap()),
                    (Axis::Z, (-half_pi, half_pi), (zero, i(1.0))),
                    2.0 * LEAN * (FAR * s + 0.5),
                    2.0,
                ),
            ];
            for (name, surface, (axis, phi, theta), want, base) in cases {
                let flux = Flux { axis, at: 0.0 };
                let frame = if name == "cylinder" { &above } else { &side };
                let got = rect_on(&surface, frame, flux, phi, theta).unwrap();
                let slack = 8.0 * f64::EPSILON * want.abs();
                assert!(
                    got.lo <= want + slack && got.hi >= want - slack,
                    "{name} {sense:?}: {got:?} against {want}"
                );
                // Narrower than what reading the products off the axes leaves out.
                assert!(
                    got.hi - got.lo < FAR * base * LEAN,
                    "{name} {sense:?}: {got:?}"
                );
            }
        }
    }

    /// The closed-form rectangle integral against Simpson's rule on the same integrand from
    /// the surface's jet, at a rotated, offset frame in both senses and several rectangles
    /// (a ruling's rectangle, a full turn, a backwards range), with the field along each
    /// axis.
    #[test]
    fn rectangle_integrals_match_quadrature() {
        // Rectangles in each kind's own uv units, as fractions of its `u` period and `v`
        // range (a cylinder's `u` runs over `2 pi r`, a cylinder's and cone's `v` is height).
        let rects = [
            ((0.0, 0.2), (0.1, 0.8)),
            ((-0.3, 1.1), (0.15, 0.7)),
            ((0.05, 0.4), (0.9, 0.2)),
            ((0.0, 1.0), (0.0, 1.0)),
        ];
        for (sense, axis) in [Sense::Forward, Sense::Reversed]
            .into_iter()
            .flat_map(|s| Axis::ALL.map(|a| (s, a)))
        {
            for (name, s) in surfaces(sense) {
                for (u, v) in rects {
                    let (u, v) = if name == "cylinder" {
                        let per = std::f64::consts::TAU * 2.5; // the period `2 pi r`
                        ((u.0 * per, u.1 * per), (v.0 * 4.0 - 1.0, v.1 * 4.0 - 1.0))
                    } else if name.starts_with("cone") {
                        (u, (v.0 * 3.0 - 1.0, v.1 * 3.0 - 1.0))
                    } else {
                        (u, v)
                    };
                    let flux = Flux { axis, at: 0.37 };
                    let got = rect(
                        &s,
                        flux,
                        (Ivl::from(u.0), Ivl::from(u.1)),
                        (Ivl::from(v.0), Ivl::from(v.1)),
                    )
                    .unwrap();
                    let breaks = match (name, ()) {
                        ("cylinder", ()) => (std::f64::consts::TAU * 2.5 / 4.0, 0.0),
                        ("sphere", ()) => (0.25, 0.5),
                        ("torus", ()) => (0.25, 0.25),
                        _ => (0.25, 0.0),
                    };
                    let want = simpson(&s, flux, u, v, breaks);
                    let scale = want.abs().max(1.0);
                    assert!(
                        got.lo - 1e-12 * scale <= want + 2e-8 * scale
                            && got.hi + 1e-12 * scale >= want - 2e-8 * scale,
                        "{name} {sense:?} {axis:?} {u:?} {v:?}: {got:?} vs {want}"
                    );
                    assert!(got.hi - got.lo <= 1e-9 * scale, "{name}: {got:?}");
                }
            }
        }
    }
}
