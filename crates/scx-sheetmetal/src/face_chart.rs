// Written for solidcorex. Apache-2.0.
//! The chart of a B-rep face's surface in space laid flat at a depth: a plane, a cylinder or a
//! cone of scx-surface, at `depth` along its natural normal (ported from the pin's
//! `develop/chart.rs`, its `Chart::of` over the evaluator's surfaces with `surface`, `depth`,
//! `point`, `param`, `normal` and `lift`).
//!
//! The neutral surface at `depth` is the offset along the unit normal `S_u x S_v`: a plane's
//! own, a cylinder's radius moved by `sense depth`, a cone's radius by `sense cos(half angle)
//! depth` (its half angle kept, its apex moved along the axis). Each lies flat by an isometry
//! (do Carmo §4-2) with the natural normal on the flat's `+z`:
//!
//! - a plane: `(u, v)`, its frame's coordinates;
//! - a cylinder: `(rho_n phi(u), v)`, `phi` the angle of its arcs' parameter `u` and `rho_n`
//!   the neutral radius;
//! - a cone: polar `(rho_n / |sin a|, -sin(a) phi(u))` about the neutral apex, `rho_n` the
//!   neutral radius at height `v` (the turn's sign makes the chart keep the normal's side:
//!   the ruling away from the apex crossed with the way round is `-sign(a)` times the normal).
//!
//! | pin (`develop/chart.rs`) | here |
//! |---|---|
//! | `Chart::of(&eval::Surface, depth)` over `Plane`, `PlaneThrough`, `Cylinder`, `Cone` | [`FaceChart::of`] over `scx_surface::Surface::{Plane, Cylinder, Cone}` (a plane's frame is orthonormal, so its chart is the identity; the pin's skew plane axes have no scx form) |
//! | `fail`, `not_developable`, `finite3`, `finite2` | [`ChartRefusal`], typed |
//! | `Chart::surface`, `depth` | [`FaceChart::surface`], [`FaceChart::depth`] |
//! | `Chart::normal`, `lift` | [`FaceChart::normal`], [`FaceChart::lift`]; at a cone's apex the normal's limit along the ruling |
//! | the pin's angle `u` (radians) of a cylinder or a cone | scx-surface's arcs parameter: [`Arcs::angle`] and [`Arcs::parameter`] convert |
//!
//! References: M. P. do Carmo, *Differential Geometry of Curves and Surfaces* (1976), §4-2
//! (isometries), §3-3 (Gauss's curvature of a sphere and a torus).

use core::f64::consts::TAU;
use core::fmt;

use scx_curve::arcs::Arcs;
use scx_num::certified::gamma;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::trig::Trig;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

/// Why a surface or a point has no chart.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ChartRefusal {
    /// A depth, a parameter or a flat point is not finite.
    NotFinite,
    /// A sphere or a torus: Gauss's curvature (at a torus's outer equator) is not 0.
    NotDevelopable {
        /// The curvature.
        curvature: f64,
    },
    /// Neither a plane, a cylinder nor a cone: no closed-form chart (a B-spline surface's is
    /// the certified [`SplineFlat`](crate::SplineFlat)).
    NotExactClass,
    /// The depth takes a cylinder's neutral surface onto or past its axis.
    NeutralRadius {
        /// The neutral radius.
        radius: f64,
    },
    /// A cone point behind the apex: its radius is below 0.
    BehindApex {
        /// The radius.
        radius: f64,
    },
    /// A cone point whose neutral radius (or lifted point's) is below 0.
    PastApex {
        /// The neutral radius.
        radius: f64,
    },
    /// A cone's flat apex, which has no angle.
    AtApex,
}

impl fmt::Display for ChartRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotFinite => f.write_str("a depth, parameter or flat point is not finite"),
            Self::NotDevelopable { curvature } => {
                write!(f, "the surface does not lie flat (curvature {curvature})")
            }
            Self::NotExactClass => f.write_str("the surface has no closed-form chart"),
            Self::NeutralRadius { radius } => {
                write!(
                    f,
                    "the depth takes the cylinder's neutral radius to {radius}"
                )
            }
            Self::BehindApex { radius } => {
                write!(f, "a cone point lies behind the apex ({radius})")
            }
            Self::PastApex { radius } => {
                write!(
                    f,
                    "a cone point's neutral radius is {radius}, past the apex"
                )
            }
            Self::AtApex => f.write_str("the cone's apex has no angle"),
        }
    }
}

impl core::error::Error for ChartRefusal {}

/// The flat of a closed form.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Form {
    Plane,
    Cylinder {
        arcs: Arcs,
        neutral: f64,
    },
    Cone {
        r0: f64,
        slope: f64,
        sin: f64,
        cos: f64,
        /// The sense's sign.
        sense: f64,
    },
}

/// What a chart's flat is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Kind {
    Plane,
    Cylinder,
    Cone,
}

/// The bound on the rounding of the arcs angle `phi`: `gamma(6)` of `|phi| + pi`.
pub(crate) fn angle_rounding(phi: f64) -> f64 {
    gamma(6) * (phi.abs() + core::f64::consts::PI)
}

/// A flat point and its rate along a curve, each with its proved rounding bound
/// ([`FaceChart::angle_jet`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct AngleJet {
    pub(crate) point: Point2,
    pub(crate) point_bound: f64,
    pub(crate) rate: Vec2,
    pub(crate) rate_bound: f64,
}

/// A plane, a cylinder or a cone of space laid flat at a depth along its natural normal.
#[derive(Clone, Debug, PartialEq)]
pub struct FaceChart {
    surface: Surface,
    depth: f64,
    form: Form,
}

/// `(cos, sin)` of a cone's or cylinder's frame angle at `u`.
fn cos_sin(arcs: Arcs, u: f64) -> (f64, f64) {
    arcs.cos_sin(u, arcs.piece(u, Approach::Above))
}

impl FaceChart {
    /// The chart of `surface` at `depth` along its natural normal.
    ///
    /// # Errors
    /// [`ChartRefusal::NotFinite`] for a depth not finite; [`ChartRefusal::NotDevelopable`]
    /// for a sphere or a torus; [`ChartRefusal::NotExactClass`] for a NURBS or procedural
    /// surface; [`ChartRefusal::NeutralRadius`] for a cylinder whose neutral radius is not
    /// above 0.
    pub fn of(surface: &Surface, depth: f64) -> Result<Self, ChartRefusal> {
        if !depth.is_finite() {
            return Err(ChartRefusal::NotFinite);
        }
        let form = match surface {
            Surface::Plane(_) => Form::Plane,
            Surface::Cylinder(c) => {
                let neutral = c.radius().mm() + c.sense().sign() * depth;
                if neutral.is_nan() || neutral <= 0.0 {
                    return Err(ChartRefusal::NeutralRadius { radius: neutral });
                }
                Form::Cylinder {
                    arcs: c.arcs(),
                    neutral,
                }
            }
            Surface::Cone(c) => {
                let (sin, cos) = fmath::sin_cos(c.half_angle());
                Form::Cone {
                    r0: c.radius().mm(),
                    slope: c.slope(),
                    sin,
                    cos,
                    sense: c.sense().sign(),
                }
            }
            Surface::Sphere(s) => {
                let r = s.radius().mm();
                return Err(ChartRefusal::NotDevelopable {
                    curvature: 1.0 / (r * r),
                });
            }
            Surface::Torus(t) => {
                let (major, minor) = (t.major().mm(), t.minor().mm());
                return Err(ChartRefusal::NotDevelopable {
                    curvature: 1.0 / (minor * (major + minor)),
                });
            }
            // A NURBS or procedural surface (and any kind added later).
            _ => return Err(ChartRefusal::NotExactClass),
        };
        Ok(Self {
            surface: surface.clone(),
            depth,
            form,
        })
    }

    /// The surface this chart lays flat.
    #[must_use]
    pub const fn surface(&self) -> &Surface {
        &self.surface
    }

    /// The depth along the natural normal at which it lies flat.
    #[must_use]
    pub const fn depth(&self) -> f64 {
        self.depth
    }

    /// The flat point at the angle `phi` (radians) and height `v` of a cylinder or a cone,
    /// and its rate for the rates `phi1`, `v1` (a curve's `d phi/dt`, `dv/dt`), each with a
    /// proved bound on its rounding given each of `phi`, `v`, `phi1` and `v1` within its
    /// error (the second of its pair) of the value meant: the chart in the angle itself, which
    /// the arcs chart is through `Arcs::angle` (PF1916). `None` on a plane.
    ///
    /// The rate is `(n phi1, v1)` on a cylinder and `(k v1 + i rho theta1) e^(i theta)` on a
    /// cone (`k = slope / |sin|`, `theta = -sin phi`): an angle error turns it by up to `|sin|`
    /// times it, a height error moves `rho` by `k` times it, and the rates' errors carry
    /// through the chart's Lipschitz constants (`n` and 1; `rho |sin|` and `k`).
    ///
    /// # Errors
    /// [`ChartRefusal::NotFinite`]; on a cone the refusals of its radii.
    pub(crate) fn angle_jet(
        &self,
        (phi, dphi): (f64, f64),
        (v, dv): (f64, f64),
        ((phi1, dphi1), (v1, dv1)): ((f64, f64), (f64, f64)),
    ) -> Result<Option<AngleJet>, ChartRefusal> {
        if ![phi, dphi, v, dv, phi1, dphi1, v1, dv1]
            .iter()
            .all(|x| x.is_finite())
        {
            return Err(ChartRefusal::NotFinite);
        }
        Ok(match self.form {
            Form::Plane => None,
            Form::Cylinder { neutral, .. } => {
                let x = neutral * phi;
                let dx = neutral * phi1;
                Some(AngleJet {
                    point: Point2::new(x, v),
                    point_bound: neutral.abs() * dphi + gamma(2) * x.abs() + dv,
                    rate: Vec2::new(dx, v1),
                    rate_bound: gamma(2) * dx.abs()
                        + (neutral.abs() * dphi1 + dv1) * (1.0 + gamma(4)),
                })
            }
            Form::Cone {
                r0,
                slope,
                sin,
                cos,
                sense,
            } => {
                let (_, neutral) = Self::cone_radii(r0, slope, cos, sense, self.depth, v)?;
                let s = sin.abs();
                let rho = neutral / s;
                let theta = -sin * phi;
                let (sn, cs) = fmath::sin_cos(theta);
                let k = slope / s;
                let rho1 = k * v1;
                let theta1 = -sin * phi1;
                let radial = r0.abs() + (slope * v).abs() + (cos * self.depth).abs();
                let rho_max = radial / s + k.abs() * dv;
                let size = rho1.abs() + rho_max * theta1.abs();
                Some(AngleJet {
                    point: Point2::new(rho * cs, rho * sn),
                    // as `point_bound`, the angle's error now `dphi` and the height's `dv`
                    point_bound: rho_max * (gamma(8) + gamma(2) * (1.0 + theta.abs()))
                        + rho_max * s * dphi
                        + k.abs() * dv,
                    rate: Vec2::new(rho1 * cs - rho * theta1 * sn, rho1 * sn + rho * theta1 * cs),
                    // the evaluation's own (`gamma(8)` of the terms' sizes, the unit vector's
                    // `gamma(2)` per unit of `theta` within it), the turn by the angle's error,
                    // `rho`'s move by the height's carried by `theta1`, and the rates' errors
                    rate_bound: (gamma(8) * (1.0 + theta.abs()) * size
                        + s * dphi * size
                        + k.abs() * dv * theta1.abs()
                        + k.abs() * dv1
                        + rho_max * s * dphi1)
                        * (1.0 + gamma(8)),
                })
            }
        })
    }

    /// A bound on the fourth derivative of [`FaceChart::angle_jet`]'s point along a curve
    /// whose angle's derivatives one to four are at most `phi_most` in size and whose
    /// height's are at most `v_most`, the flat radius at most `rho_most` (a cone's neutral
    /// radius over its slant; unused on a cylinder). On a cylinder `(n phi, v)`:
    /// `n |phi| + |v|`. On a cone `rho e^(i theta)` with `rho` affine in `v` (rate
    /// `k = slope / |sin|`) and `theta = -sin phi`: Leibniz's rule,
    /// `sum C(4, j) |rho^(j)| |E^(4 - j)|`, `E = e^(i theta)`, whose derivatives are bounded
    /// by the complete Bell polynomials of `|theta^(m)| <= |sin| phi_most[m]` (Faa di Bruno's
    /// formula with every derivative of `exp` of size 1). `None` on a plane.
    pub(crate) fn angle_fourth(
        &self,
        phi_most: [f64; 4],
        v_most: [f64; 4],
        rho_most: f64,
    ) -> Option<f64> {
        let pad = 1.0 + gamma(16);
        match self.form {
            Form::Plane => None,
            Form::Cylinder { neutral, .. } => Some((neutral.abs() * phi_most[3] + v_most[3]) * pad),
            Form::Cone { slope, sin, .. } => {
                let s = sin.abs();
                let [w1, w2, w3, w4] = phi_most.map(|p| s * p);
                let k = slope.abs() / s;
                let [v1, v2, v3, v4] = v_most;
                let e1 = w1;
                let e2 = w1 * w1 + w2;
                let e3 = w1 * w1 * w1 + 3.0 * w1 * w2 + w3;
                let e4 =
                    w1 * w1 * w1 * w1 + 6.0 * w1 * w1 * w2 + 4.0 * w1 * w3 + 3.0 * w2 * w2 + w4;
                Some(
                    (rho_most * e4
                        + 4.0 * k * v1 * e3
                        + 6.0 * k * v2 * e2
                        + 4.0 * k * v3 * e1
                        + k * v4)
                        * pad,
                )
            }
        }
    }

    /// A cone's flat radius (its neutral radius over `|sin|`) at `v`; `None` off a cone.
    ///
    /// # Errors
    /// The refusals of the cone's radii.
    pub(crate) fn flat_radius(&self, v: f64) -> Result<Option<f64>, ChartRefusal> {
        Ok(match self.form {
            Form::Cone {
                r0,
                slope,
                sin,
                cos,
                sense,
            } => Some(Self::cone_radii(r0, slope, cos, sense, self.depth, v)?.1 / sin.abs()),
            _ => None,
        })
    }

    /// A cone's radius at `v` and neutral radius, each at least 0.
    fn cone_radii(
        r0: f64,
        slope: f64,
        cos: f64,
        sense: f64,
        depth: f64,
        v: f64,
    ) -> Result<(f64, f64), ChartRefusal> {
        let r = r0 + slope * v;
        if r.is_nan() || r < 0.0 {
            return Err(ChartRefusal::BehindApex { radius: r });
        }
        let neutral = r + sense * cos * depth;
        if neutral.is_nan() || neutral < 0.0 {
            return Err(ChartRefusal::PastApex { radius: neutral });
        }
        Ok((r, neutral))
    }

    /// The flat point of the parameters `uv`.
    ///
    /// # Errors
    /// [`ChartRefusal::NotFinite`]; on a cone [`ChartRefusal::BehindApex`] and
    /// [`ChartRefusal::PastApex`] (a neutral radius of exactly 0 is the apex, the origin).
    pub fn point(&self, uv: Point2) -> Result<Point2, ChartRefusal> {
        if !(uv.x.is_finite() && uv.y.is_finite()) {
            return Err(ChartRefusal::NotFinite);
        }
        match self.form {
            Form::Plane => Ok(uv),
            Form::Cylinder { arcs, neutral } => Ok(Point2::new(neutral * arcs.angle(uv.x), uv.y)),
            Form::Cone {
                r0,
                slope,
                sin,
                cos,
                sense,
            } => {
                let (_, neutral) = Self::cone_radii(r0, slope, cos, sense, self.depth, uv.y)?;
                let rho = neutral / sin.abs();
                let (s, c) = fmath::sin_cos(-sin * Arcs::angle(scx_surface::Cone::arcs(), uv.x));
                Ok(Point2::new(rho * c, rho * s))
            }
        }
    }

    /// The proved bound on the rounding of [`FaceChart::point`] at `uv`: its distance from the
    /// flat point the closed form stands for, derived from the operations it runs. A plane's
    /// is 0 (its flat is its parameters). The arcs angle `phi = mid + 2 atan(tau)` is within
    /// `angle_rounding(phi)` of its value (the middle's `k pi/2 + pi/4`, the parameter's
    /// difference and product, and the correctly rounded `atan`).
    ///
    /// # Errors
    /// The refusals of [`FaceChart::point`].
    pub fn point_bound(&self, uv: Point2) -> Result<f64, ChartRefusal> {
        let p = self.point(uv)?;
        Ok(match self.form {
            Form::Plane => 0.0,
            Form::Cylinder { arcs, neutral } => {
                let phi = arcs.angle(uv.x);
                // x = neutral phi: the angle's rounding carried by the radius, and the
                // neutral radius's sum and the product (`gamma(2)` of |x|).
                neutral.abs() * angle_rounding(phi) + gamma(2) * p.x.abs()
            }
            Form::Cone {
                r0,
                slope,
                sin,
                cos,
                ..
            } => {
                let phi = Arcs::angle(scx_surface::Cone::arcs(), uv.x);
                let theta = sin * phi;
                // r = r0 + slope v, rd = r + sense cos depth, rho = rd / |sin| (four roundings
                // of `radial` and the stored sin's), then rho (cos, sin) of theta = -sin phi:
                // its product and the correctly rounded `sin_cos` (`gamma(2)`), the angle's own
                // rounding times |sin| and the rounding of theta's product (`gamma(2)` of it).
                let radial = r0.abs() + (slope * uv.y).abs() + (cos * self.depth).abs();
                let rho_max = radial / sin.abs();
                rho_max
                    * (gamma(8) + gamma(2) * (1.0 + theta.abs()) + sin.abs() * angle_rounding(phi))
            }
        })
    }

    /// The arcs of the surface's `u`: a cylinder's own, a cone's [`scx_surface::Cone::arcs`];
    /// `None` on a plane.
    pub(crate) fn arcs(&self) -> Option<Arcs> {
        match self.form {
            Form::Plane => None,
            Form::Cylinder { arcs, .. } => Some(arcs),
            Form::Cone { .. } => Some(scx_surface::Cone::arcs()),
        }
    }

    /// Bounds over a straight parameter segment from `a` to `b` (run at the rate `duv` per unit
    /// of its parameter) of the flat image's fourth derivative and of the chart's Lipschitz
    /// constants in `u` and `v`, `[fourth, lu, lv]`; `None` on a plane.
    ///
    /// The arcs angle is `A(u) = mid + 2 atan(tau)` with `tau = (u - mid_u) a` on each arc, and
    /// `|atan^(k)| <= (k - 1)!`, so `|A^(k)| <= 2 (k - 1)! a^k` (`a` from
    /// [`Arcs::rates_most`], rounded up). On a cylinder the image is `(rho A(u(t)), v(t))`, so
    /// its fourth derivative is `rho A^(4) du^4`. On a cone it is `R(t) e^(i theta(t))` with
    /// `R` linear in `t` (`R'' = 0`) and `theta = -sin(a) A(u(t))`, so by Leibniz
    /// `|F^(4)| <= R |E^(4)| + 4 |R'| |E'''|`, `E = e^(i theta)`, whose derivatives are
    /// bounded by the Bell polynomials of the bounds `T_k` of `theta^(k)`.
    pub(crate) fn straight_bounds(&self, a: Point2, b: Point2, duv: [f64; 2]) -> Option<[f64; 3]> {
        let arcs = self.arcs()?;
        let rate = 0.5 * arcs.rates_most()[0];
        let du = duv[0].abs();
        let dv = duv[1].abs();
        let ak = |k: i32, fact: f64| 2.0 * fact * fmath::powi(rate * du, k);
        let pad = 1.0 + gamma(16);
        match self.form {
            Form::Plane => None,
            Form::Cylinder { neutral, .. } => Some([
                neutral.abs() * ak(4, 6.0) * pad,
                neutral.abs() * 2.0 * rate * pad,
                1.0,
            ]),
            Form::Cone {
                r0,
                slope,
                sin,
                cos,
                sense,
            } => {
                let s = sin.abs();
                let radius = |v: f64| (r0 + slope * v + sense * cos * self.depth).abs() / s;
                let r_most = radius(a.y).max(radius(b.y)) * pad;
                let r_rate = slope.abs() * dv / s * pad;
                let [t1, t2, t3, t4] = [
                    s * ak(1, 1.0),
                    s * ak(2, 1.0),
                    s * ak(3, 2.0),
                    s * ak(4, 6.0),
                ];
                let e3 = t1 * t1 * t1 + 3.0 * t1 * t2 + t3;
                let e4 =
                    t1 * t1 * t1 * t1 + 6.0 * t1 * t1 * t2 + 3.0 * t2 * t2 + 4.0 * t1 * t3 + t4;
                Some([
                    (r_most * e4 + 4.0 * r_rate * e3) * pad,
                    r_most * s * 2.0 * rate * pad,
                    slope.abs() / s * pad,
                ])
            }
        }
    }

    /// The flat image's rate at `uv` for the parameter rate `duv`, and a bound on its rounding
    /// (by inspection: the arcs rate's few roundings, the angle's, the correctly rounded
    /// `sin_cos`, and the products and sums); `None` on a plane.
    ///
    /// # Errors
    /// The refusals of [`FaceChart::point`].
    pub(crate) fn rate(
        &self,
        uv: Point2,
        duv: [f64; 2],
    ) -> Result<Option<(Vec2, f64)>, ChartRefusal> {
        self.point(uv)?;
        let Some(arcs) = self.arcs() else {
            return Ok(None);
        };
        let tr = arcs.trig::<1>(uv.x, Approach::Above);
        let (dc, ds) = tr.derivs[0];
        let a1 = fmath::hypot(dc, ds);
        let phi = arcs.angle(uv.x);
        Ok(match self.form {
            Form::Plane => None,
            Form::Cylinder { neutral, .. } => {
                let x = neutral * a1 * duv[0];
                Some((
                    Vec2::new(x, duv[1]),
                    gamma(20) * x.abs() + gamma(1) * duv[1].abs(),
                ))
            }
            Form::Cone {
                r0,
                slope,
                sin,
                cos,
                sense,
            } => {
                let s = sin.abs();
                let r = (r0 + slope * uv.y + sense * cos * self.depth) / s;
                let r_rate = slope * duv[1] / s;
                let theta = -sin * phi;
                let theta_rate = -sin * a1 * duv[0];
                let (sn, cs) = fmath::sin_cos(theta);
                let d = Vec2::new(
                    r_rate * cs - r * theta_rate * sn,
                    r_rate * sn + r * theta_rate * cs,
                );
                // The unit vector's error: the angle's rounding (times |sin|) and the
                // correctly rounded sin_cos; then the products and sums.
                let de = s * angle_rounding(phi) + gamma(2);
                let size = r_rate.abs() + (r * theta_rate).abs();
                Some((d, size * (de + gamma(24))))
            }
        })
    }

    /// What this chart's flat is, for the face's exact segments.
    pub(crate) fn kind(&self) -> Kind {
        match self.form {
            Form::Plane => Kind::Plane,
            Form::Cylinder { .. } => Kind::Cylinder,
            Form::Cone { .. } => Kind::Cone,
        }
    }

    /// The ruling `S_v` at `uv` in space and its flat image's unit direction, both enclosed;
    /// `None` on a plane (it has no ruling).
    pub(crate) fn ruling(&self, uv: Point2) -> Option<([Ivl; 3], [Ivl; 2])> {
        let lift3 = |v: Vec3| [Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z)];
        match (&self.surface, self.form) {
            (Surface::Cylinder(c), Form::Cylinder { .. }) => {
                // S_v is the axes' z, frame z times the sense (exact); it lies flat along +y.
                let z = *c.frame().z() * c.sense().sign();
                Some((lift3(z), [Ivl::from(0.0), Ivl::from(1.0)]))
            }
            (Surface::Cone(c), Form::Cone { sin, slope, .. }) => {
                let f = c.frame();
                let phi = Arcs::angle(scx_surface::Cone::arcs(), uv.x);
                let phi = Ivl::from(phi) + Ivl::new(-1.0, 1.0) * Ivl::from(angle_rounding(phi));
                let (sp, cp) = Trig::sin_cos(phi);
                // S_v = slope (cos X + sin Y) + Z, the radial at phi enclosed.
                let (x, y, z) = (*f.x(), *f.y(), *f.z() * c.sense().sign());
                let k = Ivl::from(slope);
                let at = |a: f64, b: f64, h: f64| {
                    (Ivl::from(a) * cp + Ivl::from(b) * sp) * k + Ivl::from(h)
                };
                let sv = [at(x.x, y.x, z.x), at(x.y, y.y, z.y), at(x.z, y.z, z.z)];
                // The flat point is rho (cos, sin) of theta = -sin phi with rho growing by
                // slope / |sin| per unit v, so S_v lies flat along sign(slope) (cos, sin) theta.
                // The stored sin is within gamma(1) of its own.
                let s = Ivl::from(sin) + Ivl::new(-1.0, 1.0) * Ivl::from(gamma(1) * sin.abs());
                let (st, ct) = Trig::sin_cos(-(s * phi));
                let sign = Ivl::from(slope.signum());
                Some((sv, [ct * sign, st * sign]))
            }
            _ => None,
        }
    }

    /// The parameters of the flat point `p`: [`FaceChart::point`] undone. On a cone the angle
    /// is taken in the turn nearest the parameter `near_u`'s; a plane and a cylinder ignore it.
    ///
    /// # Errors
    /// [`ChartRefusal::NotFinite`]; on a cone [`ChartRefusal::AtApex`] for the flat apex and
    /// [`ChartRefusal::BehindApex`] for a point whose radius is below 0.
    pub fn param(&self, p: Point2, near_u: f64) -> Result<Point2, ChartRefusal> {
        if !(p.x.is_finite() && p.y.is_finite() && near_u.is_finite()) {
            return Err(ChartRefusal::NotFinite);
        }
        match self.form {
            Form::Plane => Ok(p),
            Form::Cylinder { arcs, neutral } => Ok(Point2::new(arcs.parameter(p.x / neutral), p.y)),
            Form::Cone {
                r0,
                slope,
                sin,
                cos,
                sense,
            } => {
                let rho = fmath::hypot(p.x, p.y);
                if rho.is_nan() || rho <= 0.0 {
                    return Err(ChartRefusal::AtApex);
                }
                let arcs = scx_surface::Cone::arcs();
                let theta0 = fmath::atan2(p.y, p.x);
                let theta_near = -sin * arcs.angle(near_u);
                let theta = theta0 + ((theta_near - theta0) / TAU).round() * TAU;
                let r = rho * sin.abs() - sense * cos * self.depth;
                if r.is_nan() || r < 0.0 {
                    return Err(ChartRefusal::BehindApex { radius: r });
                }
                Ok(Point2::new(arcs.parameter(-theta / sin), (r - r0) / slope))
            }
        }
    }

    /// The unit natural normal `S_u x S_v / |S_u x S_v|` at `uv`; at a cone's apex its limit
    /// along the ruling of `uv.x`.
    ///
    /// # Errors
    /// [`ChartRefusal::NotFinite`].
    pub fn normal(&self, uv: Point2) -> Result<Vec3, ChartRefusal> {
        if !(uv.x.is_finite() && uv.y.is_finite()) {
            return Err(ChartRefusal::NotFinite);
        }
        Ok(match &self.surface {
            Surface::Plane(p) => *p.normal(uv),
            Surface::Cylinder(c) => *c.normal(uv),
            Surface::Cone(c) => {
                // `(s D - k Z) cos a` (scx-surface `Cone::normal` with the radius above 0).
                let f = c.frame();
                let (cs, sn) = cos_sin(scx_surface::Cone::arcs(), uv.x);
                let radial = *f.x() * cs + *f.y() * sn;
                let (sense, ca) = (c.sense().sign(), fmath::cos(c.half_angle()));
                (radial * sense - *f.z() * c.slope()) * ca
            }
            _ => return Err(ChartRefusal::NotExactClass),
        })
    }

    /// The point of space at `uv`, `at` along the natural normal from the surface (not from
    /// the neutral surface).
    ///
    /// # Errors
    /// [`ChartRefusal::NotFinite`]; on a cone [`ChartRefusal::BehindApex`] for a radius below
    /// 0 and [`ChartRefusal::PastApex`] for a lifted point past the axis.
    pub fn lift(&self, uv: Point2, at: f64) -> Result<Point3, ChartRefusal> {
        if !at.is_finite() {
            return Err(ChartRefusal::NotFinite);
        }
        let n = self.normal(uv)?;
        let on = match &self.surface {
            Surface::Plane(p) => p.point(uv),
            Surface::Cylinder(c) => c.point(uv),
            Surface::Cone(c) => {
                if let Form::Cone {
                    r0,
                    slope,
                    cos,
                    sense,
                    ..
                } = self.form
                {
                    Self::cone_radii(r0, slope, cos, sense, at, uv.y)?;
                }
                c.point(uv)
            }
            _ => return Err(ChartRefusal::NotExactClass),
        };
        Ok(on + n * at)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;

    fn cylinder(sense: Sense) -> Surface {
        Surface::Cylinder(
            scx_surface::Cylinder::new(Frame::WORLD, Length::from_mm(2.0), sense).unwrap(),
        )
    }

    fn cone(sense: Sense) -> Surface {
        Surface::Cone(
            scx_surface::Cone::new(Frame::WORLD, Length::from_mm(5.0), 0.3, sense).unwrap(),
        )
    }

    /// Every chart is an isometry of the neutral surface: a flat step's length is the lifted
    /// step's, and `param` undoes `point`. Both senses, depth either way.
    #[test]
    fn a_chart_is_an_isometry_of_its_neutral_surface() {
        for sense in [Sense::Forward, Sense::Reversed] {
            for depth in [0.0, 0.4, -0.4] {
                for s in [cylinder(sense), cone(sense)] {
                    let chart = FaceChart::of(&s, depth).unwrap();
                    let (u, v) = match s {
                        Surface::Cylinder(c) => (c.arcs().parameter(0.7), 1.5),
                        _ => (scx_surface::Cone::arcs().parameter(0.7), 1.5),
                    };
                    let a = Point2::new(u, v);
                    let p = chart.point(a).unwrap();
                    let back = chart.param(p, u).unwrap();
                    assert!((back - a).length() <= 1e-12, "{back:?} {a:?}");
                    for d in [Point2::new(1e-6, 0.0), Point2::new(0.0, 1e-6)] {
                        let b = Point2::new(a.x + d.x, a.y + d.y);
                        let flat = (chart.point(b).unwrap() - p).length();
                        let space = (chart.lift(b, depth).unwrap() - chart.lift(a, depth).unwrap())
                            .length();
                        assert!(
                            (flat - space).abs() <= 1e-12,
                            "{sense:?} {depth}: {flat} {space}"
                        );
                    }
                }
            }
        }
    }

    /// The chart keeps the natural normal on the flat's `+z`: the lifted images of the flat's
    /// `x` and `y` steps cross along the normal.
    #[test]
    fn a_chart_keeps_the_normal_on_the_flat_plus_z() {
        for sense in [Sense::Forward, Sense::Reversed] {
            for s in [cylinder(sense), cone(sense)] {
                let chart = FaceChart::of(&s, 0.2).unwrap();
                let (u0, v0) = (0.1, 1.0);
                let p = chart.point(Point2::new(u0, v0)).unwrap();
                let lift = |q: Point2| chart.lift(chart.param(q, u0).unwrap(), 0.2).unwrap();
                let o = lift(p);
                let x = lift(Point2::new(p.x + 1e-5, p.y)) - o;
                let y = lift(Point2::new(p.x, p.y + 1e-5)) - o;
                let n = chart.normal(Point2::new(u0, v0)).unwrap();
                assert!(x.cross(y).dot(n) > 0.0, "{sense:?}");
            }
        }
    }

    /// A sphere and a torus do not lie flat; a cylinder whose neutral radius reaches its axis
    /// has no chart; a cone point past the apex is refused.
    #[test]
    fn surfaces_and_points_with_no_chart_are_refused() {
        let ball = Surface::Sphere(
            scx_surface::Sphere::new(Frame::WORLD, Length::from_mm(2.0), Sense::Forward).unwrap(),
        );
        assert_eq!(
            FaceChart::of(&ball, 0.0),
            Err(ChartRefusal::NotDevelopable { curvature: 0.25 })
        );
        assert_eq!(
            FaceChart::of(&cylinder(Sense::Forward), -2.0),
            Err(ChartRefusal::NeutralRadius { radius: 0.0 })
        );
        let chart = FaceChart::of(&cone(Sense::Forward), 0.0).unwrap();
        let apex_v = -5.0 / fmath::tan(0.3);
        assert!(matches!(
            chart.point(Point2::new(0.0, apex_v - 1.0)),
            Err(ChartRefusal::BehindApex { .. })
        ));
        assert!(matches!(
            chart.lift(Point2::new(0.0, 0.0), -10.0),
            Err(ChartRefusal::PastApex { .. })
        ));
        assert_eq!(chart.param(Point2::ORIGIN, 0.0), Err(ChartRefusal::AtApex));
    }
}
