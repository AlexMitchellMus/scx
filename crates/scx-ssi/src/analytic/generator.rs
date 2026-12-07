// Written for solidcorex. Apache-2.0.
//! A cone and a cylinder sharing a generator (row PF1996): the cylinder's axis parallel to
//! one of the cone's generators and its radius that generator's distance from the axis. The
//! pair meets in a quartic that holds the generator, so the rest is a cubic.
//!
//! **The generator.** With the cone's apex `A`, its axis `z` (sense included), slope `k` and
//! the cylinder's axis `z_y`, the generator nearest the cylinder's axis direction runs along
//! `d = (z + k e) / sqrt(1 + k^2)`, `e` the unit radial direction of `sigma z_y` square to `z`
//! (times the sign of `k`), `sigma` the sign of `z_y . z`: it lies on the cone to the rounding.
//! The cylinder tilted about its frame's origin onto `d` moves no point of its extent by more
//! than `|sigma z_y - d|` times its reach, and then moved square to `d` until its axis stands
//! its radius from the generator, by `|dist - r|` more. Where those two together are within
//! the tolerance (less the rounding of evaluating the answer, as Miller-Goldman's move is in
//! [`super::quadric`]), the pair is this class: the generator lies on the cone and within the
//! move of the cylinder.
//!
//! **The rest.** Every plane through the generator `A + s d` cuts the moved cylinder in one
//! more ruling and the cone in one more generator; the two meet at a point of the rest (Levin's
//! pencil of planes through a common line). With `k'` the unit `d x z`, `m' = k' x d`,
//! `c = d . z = 1 / sqrt(1 + k^2)`, `zeta = m' . z` and `m` the unit from the generator towards
//! the moved axis, the plane along `e(t) = m' + t k'` gives the point
//!
//! `P(t) = A + r (mu_0 + mu_1 t) (V_0 + V_1 t + V_2 t^2) / (c zeta (1 + t^2))`,
//!
//! `mu_i` = `m . m'` and `m . k'`, `V_0 = (c^2 - zeta^2) d + 2 c zeta m'`, `V_1 = 2 c zeta k'`,
//! `V_2 = c^2 d`, `r` the cylinder's radius: a rational cubic over all real `t`, through the apex
//! (where `mu = 0`) and off to infinity along the generator (`t` to either infinity).
//!
//! **Answered when the rest misses both extents.** A side `w . x + c_s` of either extent is,
//! times the denominator, a cubic in `t`; its roots on `[-1, 1]` and those of the reversed cubic
//! in `1 / t` there (Bernstein form, [`bernstein_roots`]) cut the parameter, taken as the angle
//! `atan t` over `(-pi / 2, pi / 2)`, into spans each wholly in or out of both extents. Where no
//! span's middle lies in both (to the tolerance), the answer is the generator alone, clipped to
//! both extents, crossing: the surfaces' normals along it are constant along it on each, so they
//! cross there at one angle, or are tangent along it, in which case the rest runs along the
//! generator and is caught by the test above. A rest that reaches the extents, or a crossing not
//! isolated, is [`Closed::General`]: the general path traces it as before. The pin traces the
//! whole pair (its quadric intersector has no closed form for it); its generator was a cubic
//! NURBS, which a blend on that edge could not read as a ruling (`ledger-blend-54`'s probe).

use core::f64::consts::FRAC_PI_2;

use scx_algo::bernstein::{RootLimits, bernstein_roots};
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Closed;

use super::Contact::Transversal;
use super::Intersection;
use super::clip::Clip;
use super::coaxial::{Form, Revolution};
use super::section::{self, Found};

/// A cone and a cylinder sharing a generator (module docs): the generator, clipped. `General`
/// for every other pair, and where the rest of the curve reaches both extents.
pub(super) fn shared(
    [ra, rb]: [&Revolution; 2],
    clip: &Clip<'_>,
    tol: f64,
) -> Closed<Intersection> {
    let (cone, cyl) = match (ra.form, rb.form) {
        (Form::Cone { .. }, Form::Cylinder { .. }) => (ra, rb),
        (Form::Cylinder { .. }, Form::Cone { .. }) => (rb, ra),
        _ => return Closed::General,
    };
    match class(cone, cyl, tol) {
        Some(g) if !g.rest_inside(clip) => {
            let mut found = Found::default();
            if found.line(g.apex, g.d, Transversal).is_none() {
                return Closed::General;
            }
            section::clipped(clip, found, tol)
        }
        _ => Closed::General,
    }
}

/// The pair moved onto the class: the shared generator `apex + s d` and the rest's terms.
struct Generator {
    apex: Point3,
    d: Vec3,
    /// The rest's `P(t) - apex = num(t) / den(t)`: the cubic's coefficients, lowest first.
    num: [Vec3; 4],
    /// `den(t) = den * (1 + t^2)`.
    den: f64,
}

/// The shared generator and the rest, when moving the cylinder onto the class stays within
/// the tolerance less the rounding (module docs).
fn class(cone: &Revolution, cyl: &Revolution, tol: f64) -> Option<Generator> {
    let (Form::Cone { r, k }, Form::Cylinder { r: ry }) = (cone.form, cyl.form) else {
        return None;
    };
    if k == 0.0 {
        return None;
    }
    let (z, zy) = (cone.axes.z, cyl.axes.z);
    let sigma = zy.dot(z);
    if sigma == 0.0 {
        return None;
    }
    let g = zy * sigma.signum();
    let e = *(g - z * g.dot(z)).normalized()? * k.signum();
    let d = *(z + e * k).normalized()?;
    let apex = cone.axes.point([0.0, 0.0, -r / k]);
    let tilt = (g - d).length() * cyl.reach;
    let w = cyl.axes.o - apex;
    let across = w - d * w.dot(d);
    let dist = across.length();
    let rounding = 16.0 * f64::EPSILON * (apex.to_vec().length() + cone.reach + cyl.reach);
    if tilt + (dist - ry).abs() > tol - rounding {
        return None;
    }
    let m = *across.normalized()?;
    let kp = *d.cross(z).normalized()?;
    let mp = kp.cross(d);
    let c = d.dot(z);
    let zeta = mp.dot(z);
    let (mu0, mu1) = (m.dot(mp), m.dot(kp));
    let v0 = d * (c * c - zeta * zeta) + mp * (2.0 * c * zeta);
    let v1 = kp * (2.0 * c * zeta);
    let v2 = d * (c * c);
    let num = [
        v0 * (ry * mu0),
        (v1 * mu0 + v0 * mu1) * ry,
        (v2 * mu0 + v1 * mu1) * ry,
        v2 * (ry * mu1),
    ];
    let den = c * zeta;
    (den != 0.0).then_some(Generator { apex, d, num, den })
}

impl Generator {
    /// The rest's point at `t`.
    fn rest(&self, t: f64) -> Point3 {
        let [n0, n1, n2, n3] = self.num;
        let v = n0 + (n1 + (n2 + n3 * t) * t) * t;
        self.apex + v / (self.den * (1.0 + t * t))
    }

    /// Whether some piece of the rest lies in both extents to the tolerance, or a crossing of
    /// it with a side is not isolated (module docs).
    fn rest_inside(&self, clip: &Clip<'_>) -> bool {
        let mut cuts = Vec::new();
        for (w, c) in clip.sides() {
            let at = (w.dot(self.apex.to_vec()) + c) * self.den;
            let [n0, n1, n2, n3] = self.num.map(|n| w.dot(n));
            let f = [at + n0, n1, at + n2, n3];
            // `t` in `[-1, 1]`, then `u = 1 / t` there (the coefficients reversed).
            for (poly, inverse) in [(f, false), ([f[3], f[2], f[1], f[0]], true)] {
                for (lo, sign) in [(0.0, 1.0), (-1.0, -1.0)] {
                    // On `[-1, 0]` as `t = -s`, `s` over `[0, 1]`.
                    let q = [poly[0], poly[1] * sign, poly[2], poly[3] * sign];
                    let roots = bernstein_roots(&bernstein(q), 0.0, 1.0, RootLimits::DEFAULT);
                    if !roots.isolated {
                        return true;
                    }
                    for s in roots.places {
                        let x = if lo < 0.0 { -s } else { s };
                        let t = if inverse {
                            if x == 0.0 {
                                continue;
                            }
                            1.0 / x
                        } else {
                            x
                        };
                        cuts.push(fmath::atan(t));
                    }
                }
            }
        }
        cuts.push(-FRAC_PI_2);
        cuts.push(FRAC_PI_2);
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        cuts.windows(2).any(|w| match *w {
            [a, b] if b > a => clip.contains(self.rest(fmath::tan(0.5 * (a + b)))),
            _ => false,
        })
    }
}

/// The Bernstein coefficients on `[0, 1]` of the cubic with power coefficients `a`, lowest
/// first: `b_i = sum_(j <= i) C(i, j) / C(3, j) a_j`.
fn bernstein([a0, a1, a2, a3]: [f64; 4]) -> [f64; 4] {
    [
        a0,
        a0 + a1 / 3.0,
        a0 + a1 * (2.0 / 3.0) + a2 / 3.0,
        a0 + a1 + a2 + a3,
    ]
}

#[cfg(test)]
mod tests {
    use scx_num::extent2d::Extent2d;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::{Cone, Cylinder, Surface};

    use super::super::coaxial::Revolution;
    use super::{bernstein, class};

    /// The rest's points lie on both surfaces: the slope-1/2 cone about `z` from the origin
    /// and the rod of radius 20 along its generator through `(5, 0, 10)`, `20` off it along
    /// `y`, on either nappe (the distance from the cone's axis less `|h| k`, and from the
    /// rod's axis less its radius), over `t` from -50 to 50.
    #[test]
    fn the_rest_lies_on_both_surfaces() {
        let k = 0.5;
        let cone = Cone::new(
            Frame::new(
                Point3::new(0.0, 0.0, 10.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
            Length::from_mm(5.0),
            fmath::atan(k),
            Sense::Forward,
        )
        .unwrap();
        let d = *Vec3::new(k, 0.0, 1.0).normalized().unwrap();
        let x = d.cross(Vec3::new(0.0, 1.0, 0.0));
        let rod = Cylinder::new(
            Frame::new(Point3::new(0.0, 20.0, 0.0), d, x).unwrap(),
            Length::from_mm(20.0),
            Sense::Forward,
        )
        .unwrap();
        let e = Extent2d::spanning(Point2::new(0.0, 0.0), Point2::new(1.0, 10.0)).unwrap();
        let (a, b) = (Surface::Cone(cone), Surface::Cylinder(rod));
        let (ra, rb) = (
            Revolution::of(&a, &e).unwrap(),
            Revolution::of(&b, &e).unwrap(),
        );
        let g = class(&ra, &rb, 1e-8).unwrap();
        assert!(g.apex.distance(Point3::ORIGIN) <= 1e-14, "{:?}", g.apex);
        for i in -50..=50 {
            let q = g.rest(f64::from(i));
            let off_cone = (fmath::hypot(q.x, q.y) - k * q.z.abs()).abs();
            let w = q - Point3::new(0.0, 20.0, 0.0);
            let off_rod = ((w - d * w.dot(d)).length() - 20.0).abs();
            assert!(
                off_cone <= 1e-12 * (1.0 + q.to_vec().length()),
                "cone {i}: {q:?}"
            );
            assert!(
                off_rod <= 1e-12 * (1.0 + q.to_vec().length()),
                "rod {i}: {q:?}"
            );
        }
    }

    /// `(t - 1/2)^3` and `t^3 - t`: the Bernstein form agrees with the power form at sample
    /// points (de Casteljau's sum `sum b_i C(3, i) t^i (1 - t)^(3 - i)`).
    #[test]
    fn the_bernstein_form_is_the_power_form() {
        for a in [[-0.125, 0.75, -1.5, 1.0], [0.0, -1.0, 0.0, 1.0]] {
            let b = bernstein(a);
            for i in 0..=8 {
                let t = f64::from(i) / 8.0;
                let s = 1.0 - t;
                let power = a[0] + a[1] * t + a[2] * t * t + a[3] * t * t * t;
                let form = b[0] * s * s * s
                    + 3.0 * b[1] * t * s * s
                    + 3.0 * b[2] * t * t * s
                    + b[3] * t * t * t;
                assert!((power - form).abs() <= 1e-15, "{a:?} at {t}");
            }
        }
    }
}
