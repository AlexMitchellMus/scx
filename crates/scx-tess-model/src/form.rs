// Written for solidcorex. Apache-2.0.
//! The forms a display plan draws its faces on (research 94 §5-§6, the pin's `EvalSurface`
//! and `eval_surface`): a face's surface as the GPU evaluates it, in the face's own `uv`.
//!
//! **One rule.** scx's `uv` is the NURBS `uv` (research 63 D13): every analytic and procedural
//! kind is parameterised by quarter arcs and lengths, so its exact NURBS image over a box
//! (`Surface::to_nurbs`) is in the same `uv`. A face is drawn on:
//! - a plane: [`PlanSurface::Plane`], `O + u X + v Y`;
//! - a NURBS surface, a blend: its whole net (a net may run past its knots, which the shader
//!   extrapolates as scx does; restricting it would refuse there);
//! - a cylinder, cone, sphere, torus, a revolution or extrusion: `to_nurbs` over the face's
//!   box, exact to the rounding of its control data;
//! - a sweep, offset, in-volume or draft wall: the procedural net over the box, an approximant
//!   within its bound ([`Form::gap`]), drawn only where that bound is at most the spec's chord.
//!
//! The pin mapped its record surfaces to three forms with `uv` maps (a revolution of a
//! generator, a tan-half-angle map on the meridian), because its record's `uv` was radians;
//! scx needs none of them (94 §6, review B1), so scx-tess never makes a
//! [`PlanSurface::Revolved`]. That form (SolidCraft #6) is for a kernel whose revolved faces
//! are parameterised by the angle in radians: it draws them as a profile turned about an axis.
//!
//! The display limits are the pin's (its shader's): [`MAX_PLAN_DEGREE`], [`MAX_PLAN_KNOTS`],
//! [`MAX_PLAN_POINTS`]. A face past them, or with no form within the chord, has none
//! ([`NoForm`]) and is drawn from the mesh.

use std::sync::Arc;

use scx_num::cert::Owed;
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::UnitVec3;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

/// The highest degree a form may have in either direction (the pin's `MAX_PLAN_DEGREE`: its
/// shader keeps `W = 17` basis functions).
pub const MAX_PLAN_DEGREE: usize = 16;

/// The most knots a form may have in either direction (the pin's `MAX_PLAN_KNOTS`).
pub const MAX_PLAN_KNOTS: usize = 1 << 18;

/// The most control points a form may have (the pin's `MAX_PLAN_POINTS`).
pub const MAX_PLAN_POINTS: usize = 1 << 18;

/// A face's surface as a display plan's evaluator draws it (the pin's `EvalSurface`).
#[derive(Debug, Clone, PartialEq)]
pub enum PlanSurface {
    /// `origin + u du + v dv`.
    Plane {
        /// The point at `(0, 0)`.
        origin: Point3,
        /// The step per unit `u`.
        du: Vec3,
        /// The step per unit `v`.
        dv: Vec3,
    },
    /// A NURBS net, shared where it is a surface's own (a face drawn on a whole net).
    Nurbs {
        /// The net.
        net: Arc<NurbsSurface<3>>,
        /// Whether the net joins itself along `u`, `v` (its direction is periodic): the
        /// shader wraps a parameter into the knots' interval there.
        closed: [bool; 2],
    },
    /// `profile(s)` turned by the angle `a` (radians, right-handed about `axis`) about the
    /// line through `origin` along `axis` (the pin's `EvalSurface::Revolved`, its affine
    /// `transform` folded into the profile and axis: plans move rigidly). scx-tess never makes
    /// one (its revolutions' angle parameter is quarter arcs, drawn on [`PlanSurface::Nurbs`]).
    Revolved {
        /// The profile, in place before the turn.
        profile: Arc<NurbsCurve<3>>,
        /// A point of the axis.
        origin: Point3,
        /// The axis's direction.
        axis: UnitVec3,
        /// Which parameter is the angle; the other is the profile's.
        angle: ParamAxis,
        /// Whether the profile joins itself: the shader wraps its parameter into the
        /// profile's domain (the pin's `wrap` on a closed profile).
        closed: bool,
    },
}

/// `t` moved by whole periods `b - a` into `[a, b]` (unchanged inside it, or for an empty
/// interval): the shader's wrap of a closed direction's parameter.
fn wrap_into(t: f64, a: f64, b: f64) -> f64 {
    if b.partial_cmp(&a) != Some(core::cmp::Ordering::Greater) || (a..=b).contains(&t) {
        t
    } else {
        a + (t - a) - ((t - a) / (b - a)).floor() * (b - a)
    }
}

/// A face's form, and how far it may lie from the face's surface.
#[derive(Debug, Clone, PartialEq)]
pub struct Form {
    /// The form.
    pub surface: PlanSurface,
    /// The bound of its gap from the surface at the same `uv` (mm): 0 for an exact form (its
    /// control data rounded once, like the pin's arcs), a procedural net's bound for an
    /// approximant.
    pub gap: f64,
    /// [`Owed::DisplayNet`] where the bound is the net's certificate as far as it got
    /// (`NetProof::Unproven`), not proved within its aim: the pin draws such a face on its
    /// record net, so the plan does too, and names it.
    pub owed: Option<Owed>,
}

/// Why a face has no form (it is drawn from the mesh: the pin's `validate_plan` sends its
/// body to the CPU).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum NoForm {
    /// A direction's degree is over [`MAX_PLAN_DEGREE`].
    Degree {
        /// The higher degree.
        degree: usize,
    },
    /// The net has more knots than [`MAX_PLAN_KNOTS`] in a direction, or more points than
    /// [`MAX_PLAN_POINTS`].
    TooLarge {
        /// The more knots of its two directions.
        knots: usize,
        /// Its control points.
        points: usize,
    },
    /// The surface has no NURBS image over the face's box (`to_nurbs` refused, or a procedural
    /// net does not cover the box).
    NoNet,
    /// The procedural net's bound is over the spec's chord, or not finite.
    OverChord {
        /// The bound (mm).
        bound: f64,
    },
}

impl Form {
    /// `net` as a form within the display limits, `gap` (mm) from the surface it draws, with
    /// `owed` where that bound is not proved (the pin's `validate_plan` limits).
    ///
    /// # Errors
    ///
    /// [`NoForm::Degree`] or [`NoForm::TooLarge`] for a net past [`MAX_PLAN_DEGREE`],
    /// [`MAX_PLAN_KNOTS`] or [`MAX_PLAN_POINTS`].
    pub fn nurbs(net: Arc<NurbsSurface<3>>, gap: f64, owed: Option<Owed>) -> Result<Self, NoForm> {
        let degree = net.degree(ParamAxis::U).max(net.degree(ParamAxis::V));
        if degree > MAX_PLAN_DEGREE {
            return Err(NoForm::Degree { degree });
        }
        let knots = net
            .knots(ParamAxis::U)
            .len()
            .max(net.knots(ParamAxis::V).len());
        let points = net.points().points().len();
        if knots > MAX_PLAN_KNOTS || points > MAX_PLAN_POINTS {
            return Err(NoForm::TooLarge { knots, points });
        }
        let closed = [ParamAxis::U, ParamAxis::V].map(|a| net.period(a).is_some());
        Ok(Self {
            surface: PlanSurface::Nurbs { net, closed },
            gap,
            owed,
        })
    }
}

/// A scale-free direction of `a × b` and the sine between them (the shader's
/// `stable_normal`), `None` where either has no length or they are parallel.
fn stable_normal(a: Vec3, b: Vec3) -> Option<(Vec3, f64)> {
    let max = |v: Vec3| v.x.abs().max(v.y.abs()).max(v.z.abs());
    let (sa, sb) = (max(a), max(b));
    if !(sa > 0.0 && sb > 0.0) {
        return None;
    }
    let (ua, ub) = (a / sa, b / sb);
    let n = ua.cross(ub);
    let sn = max(n);
    if sn.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
        return None;
    }
    let scaled = n / sn;
    let size = scaled.length();
    if size.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
        return None;
    }
    Some((scaled / size, sn * size / (ua.length() * ub.length())))
}

/// The span of `t` in a knot vector of degree `p` over `n` control points: the last `s` in
/// `p..n` with `knots[s] <= t`, the shader's clamp of `t` to the domain.
fn span_of(knots: &[f64], p: usize, n: usize, t: f64) -> Option<usize> {
    if n <= p {
        return None;
    }
    let mut s = p;
    while s + 1 < n && knots.get(s + 1).is_some_and(|k| *k <= t) {
        s += 1;
    }
    Some(s)
}

impl PlanSurface {
    /// The point and its partials `S_u`, `S_v` at `uv` (the CPU twin of the shader's
    /// evaluation, in f64), `None` where the net does not evaluate. A closed direction's
    /// parameter is wrapped into its knots' interval as the shader does.
    #[must_use]
    pub fn derivs(&self, uv: Point2) -> Option<(Point3, Vec3, Vec3)> {
        match self {
            Self::Plane { origin, du, dv } => Some((*origin + *du * uv.x + *dv * uv.y, *du, *dv)),
            Self::Nurbs { net, closed } => {
                let box_ = net.domain();
                let at = |axis: ParamAxis, t: f64, wrap: bool| {
                    let (a, b) = match axis {
                        ParamAxis::U => (box_.min().x, box_.max().x),
                        ParamAxis::V => (box_.min().y, box_.max().y),
                    };
                    if wrap { wrap_into(t, a, b) } else { t }
                };
                let u = at(ParamAxis::U, uv.x, closed[0]);
                let v = at(ParamAxis::V, uv.y, closed[1]);
                let jet = net.jet::<1>([u, v], [Approach::Above; 2]).ok()?;
                let p = |q: [f64; 3]| Vec3::new(q[0], q[1], q[2]);
                let at = jet.point();
                Some((
                    Point3::new(at[0], at[1], at[2]),
                    p(jet.get(1, 0)?),
                    p(jet.get(0, 1)?),
                ))
            }
            Self::Revolved {
                profile,
                origin,
                axis,
                angle,
                closed,
            } => {
                let (s, a) = match angle {
                    ParamAxis::V => (uv.x, uv.y),
                    ParamAxis::U => (uv.y, uv.x),
                };
                if !a.is_finite() {
                    return None;
                }
                let d = profile.domain();
                let s = if *closed {
                    wrap_into(s, d.min(), d.max())
                } else {
                    s
                };
                let (c, [dc]) = profile.jet::<1>(s, Approach::Above).ok()?;
                let (sin, cos) = scx_num::fmath::sin_cos(a);
                let k = axis.as_vec();
                let turn = |x: Vec3| x * cos + k.cross(x) * sin + k * (k.dot(x) * (1.0 - cos));
                let r = turn(Point3::new(c[0], c[1], c[2]) - *origin);
                let ds = turn(Vec3::new(dc[0], dc[1], dc[2]));
                // The turned point's rate in the angle: `axis × (turned radius)`.
                let da = k.cross(r);
                let p = *origin + r;
                Some(match angle {
                    ParamAxis::V => (p, ds, da),
                    ParamAxis::U => (p, da, ds),
                })
            }
        }
    }

    /// The point and the unit normal `S_u × S_v` at `uv`, `None` where the net does not
    /// evaluate or the partials are parallel there (a pole: the shader steps inside).
    #[must_use]
    pub fn point_normal(&self, uv: Point2) -> Option<(Point3, Vec3)> {
        let (p, du, dv) = self.derivs(uv)?;
        let n = du.cross(dv).normalized()?;
        Some((p, n.as_vec()))
    }

    /// The normal the shader gives a node at `uv` before its `flip` and `mirror` bits (the CPU
    /// twin of its `main`, in f64; review M4): the scale-free `S_u × S_v`, except on a clamped
    /// collapsed side or where that has no direction, where it is taken a step inside. `None`
    /// where the shader finds none (it then draws `+z`).
    #[must_use]
    pub fn shader_normal(&self, uv: Point2) -> Option<Vec3> {
        let here = self
            .derivs(uv)
            .and_then(|(_, du, dv)| stable_normal(du, dv))
            .filter(|_| !self.collapsed_boundary(uv));
        if let Some((n, _)) = here {
            return Some(n);
        }
        // Not a retry: the shader's own rule for a node with no normal of its own, emulated
        // as written (coordinator ruling "TESS PLAN POLE TWIN BOUND"). From `uv` it steps
        // diagonally into each quadrant in turn (+u+v, -u+v, +u-v, -u-v), first by
        // `h = 1e-4 (1 + max(|u|, |v|))` or a 64th of the room to the knots' ends if less,
        // doubling six times, and takes the first normal whose tangents' sine is over 1e-2 or
        // that agrees with the step before it to 1e-3.
        let h = 1e-4 * (1.0 + uv.x.abs().max(uv.y.abs()));
        for k in 0..4u32 {
            let positive = [k & 1 == 0, k & 2 == 0];
            let room = self.available_step(uv, positive, h);
            if room.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
                continue;
            }
            let mut step = h.min(room / 64.0);
            let mut previous: Option<Vec3> = None;
            for _ in 0..6 {
                let d = |pos: bool| if pos { step } else { -step };
                let at = Point2::new(uv.x + d(positive[0]), uv.y + d(positive[1]));
                if let Some((m, sine)) = self
                    .derivs(at)
                    .and_then(|(_, du, dv)| stable_normal(du, dv))
                {
                    if sine > 1e-2 || previous.is_some_and(|q| (q - m).length() < 1e-3) {
                        return Some(m);
                    }
                    previous = Some(m);
                }
                step *= 2.0;
            }
        }
        None
    }

    /// How far the shader may step from `uv` toward `positive` (its `available_step`): the
    /// room to the knots' ends on a net, 64 nominal steps on a plane.
    fn available_step(&self, uv: Point2, positive: [bool; 2], nominal: f64) -> f64 {
        let (Some([ku, kv]), Some([pu, pv]), Some([nu, nv])) =
            (self.knots(), self.degree(), self.count())
        else {
            return nominal * 64.0;
        };
        let end = |k: &[f64], i: usize| k.get(i).copied().unwrap_or(f64::NAN);
        let room = |t: f64, k: &[f64], p: usize, n: usize, pos: bool| {
            if pos { end(k, n) - t } else { t - end(k, p) }
        };
        room(uv.x, ku, pu, nu, positive[0]).min(room(uv.y, kv, pv, nv, positive[1]))
    }

    /// Whether `uv` is on a clamped side of the net whose control points there coincide to
    /// the shader's four f32 epsilons (its `collapsed_boundary`): its normal there is taken a
    /// step inside, never from the quotient's rounding.
    fn collapsed_boundary(&self, uv: Point2) -> bool {
        let Self::Nurbs { net, .. } = self else {
            return false;
        };
        let pts = net.points();
        for d in 0..2 {
            let (axis, other) = if d == 0 {
                (ParamAxis::U, ParamAxis::V)
            } else {
                (ParamAxis::V, ParamAxis::U)
            };
            let (k, p) = (net.knots(axis), net.degree(axis));
            let n = if d == 0 { pts.nrows() } else { pts.ncols() };
            let (t, to) = if d == 0 { (uv.x, uv.y) } else { (uv.y, uv.x) };
            let row = if k.get(p) == Some(&t) {
                if !k.iter().take(p + 1).all(|x| *x == t) {
                    continue;
                }
                0
            } else if k.get(n) == Some(&t) {
                if !k.iter().skip(n).take(p + 1).all(|x| *x == t) {
                    continue;
                }
                n - 1
            } else {
                continue;
            };
            let (ko, po) = (net.knots(other), net.degree(other));
            let no = if d == 0 { pts.ncols() } else { pts.nrows() };
            let Some(span) = span_of(ko, po, no, to) else {
                continue;
            };
            let mut anchor: Option<[f64; 3]> = None;
            let (mut scale, mut deviation, mut valid) = (0.0f64, 0.0f64, true);
            for j in 0..=po {
                let i = span + j - po;
                let (r, c) = if d == 0 { (row, i) } else { (i, row) };
                let (Some(q), w) = (
                    pts.get(r, c),
                    net.weights().map_or(Some(1.0), |w| w.get(r, c).copied()),
                ) else {
                    valid = false;
                    break;
                };
                if w.is_none_or(|w| w == 0.0) {
                    valid = false;
                    break;
                }
                let a = *anchor.get_or_insert(*q);
                for (x, y) in q.iter().zip(a) {
                    deviation = deviation.max((x - y).abs());
                    scale = scale.max(x.abs());
                }
            }
            if valid && deviation <= 4.768_371_582_031_25e-7 * scale {
                return true;
            }
        }
        false
    }

    /// The degrees `[u, v]`, as the shader reads them (a plane: none).
    #[must_use]
    pub fn degree(&self) -> Option<[usize; 2]> {
        match self {
            Self::Plane { .. } | Self::Revolved { .. } => None,
            Self::Nurbs { net, .. } => Some([ParamAxis::U, ParamAxis::V].map(|a| net.degree(a))),
        }
    }

    /// The knot vectors `[u, v]` as the shader reads them (the pin's `EvalSurface::Nurbs::knots`):
    /// each whole, `count + degree + 1` knots, the domain `knots[degree]..knots[count]`.
    #[must_use]
    pub fn knots(&self) -> Option<[&[f64]; 2]> {
        match self {
            Self::Plane { .. } | Self::Revolved { .. } => None,
            Self::Nurbs { net, .. } => Some([net.knots(ParamAxis::U), net.knots(ParamAxis::V)]),
        }
    }

    /// The control point counts `[u, v]` (the pin's `EvalSurface::Nurbs::count`).
    #[must_use]
    pub fn count(&self) -> Option<[usize; 2]> {
        match self {
            Self::Plane { .. } | Self::Revolved { .. } => None,
            Self::Nurbs { net, .. } => Some([net.points().nrows(), net.points().ncols()]),
        }
    }

    /// The control points as the shader reads them (the pin's `EvalSurface::Nurbs::ctrl`):
    /// homogeneous `[x w, y w, z w, w]`, `u` fastest (`ctrl[j count_u + i]`).
    #[must_use]
    pub fn homogeneous(&self) -> Option<Vec<[f64; 4]>> {
        let Self::Nurbs { net, .. } = self else {
            return None;
        };
        let pts = net.points();
        let (nu, nv) = (pts.nrows(), pts.ncols());
        let mut out = Vec::with_capacity(nu * nv);
        for j in 0..nv {
            for i in 0..nu {
                let p = pts.get(i, j)?;
                let w = net.weights().map_or(Some(1.0), |w| w.get(i, j).copied())?;
                out.push([p[0] * w, p[1] * w, p[2] * w, w]);
            }
        }
        Some(out)
    }

    /// This form moved by `motion` (a rigid map; the caller checks it): each control point,
    /// or the plane's origin and axes. A reflection's turn of the normal is the caller's
    /// (the plan's `flip`).
    #[must_use]
    pub fn transformed(&self, motion: &Affine) -> Option<Self> {
        Some(match self {
            Self::Plane { origin, du, dv } => Self::Plane {
                origin: motion.apply(*origin),
                du: motion.apply_vec(*du),
                dv: motion.apply_vec(*dv),
            },
            Self::Nurbs { net, closed } => {
                let moved: Net<[f64; 3]> = net.points().map(|q| {
                    let m = motion.apply(Point3::new(q[0], q[1], q[2]));
                    [m.x, m.y, m.z]
                });
                Self::Nurbs {
                    net: Arc::new(net.with_points(moved).ok()?),
                    closed: *closed,
                }
            }
            Self::Revolved {
                profile,
                origin,
                axis,
                angle,
                closed,
            } => {
                let moved = profile
                    .points()
                    .iter()
                    .map(|q| {
                        let m = motion.apply(Point3::new(q[0], q[1], q[2]));
                        [m.x, m.y, m.z]
                    })
                    .collect();
                let knots = KnotVector::new(profile.degree(), profile.knots().to_vec()).ok()?;
                let weights = profile.weights().map(<[f64]>::to_vec);
                // A reflection `M` turns the other way: `M R(a, t) = R(-M a, t) M`.
                let (x, y, z) = (motion.x_axis(), motion.y_axis(), motion.z_axis());
                let k = motion.apply_vec(axis.as_vec());
                let k = if x.cross(y).dot(z) < 0.0 { -k } else { k };
                Self::Revolved {
                    profile: Arc::new(NurbsCurve::new(knots, moved, weights).ok()?),
                    origin: motion.apply(*origin),
                    axis: k.normalized()?,
                    angle: *angle,
                    closed: *closed,
                }
            }
        })
    }
}

#[cfg(test)]
mod revolved_tests {
    use std::sync::Arc;

    use scx_num::math::Affine;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, UnitVec3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::ParamAxis;

    use super::PlanSurface;

    /// The line `x = 2, y = 0`, `z = 5 s` for `s` in `[0, 1]`, turned about `z`: the cylinder
    /// of radius 2 (the pin's `revolved_line_profile_is_a_cylinder`).
    fn cylinder(angle: ParamAxis, closed: bool) -> PlanSurface {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let line = NurbsCurve::new(knots, vec![[2.0, 0.0, 0.0], [2.0, 0.0, 5.0]], None).unwrap();
        PlanSurface::Revolved {
            profile: Arc::new(line),
            origin: Point3::new(0.0, 0.0, 0.0),
            axis: UnitVec3::Z,
            angle,
            closed,
        }
    }

    fn near(a: Vec3, b: Vec3) -> bool {
        (a - b).length() < 1e-12
    }

    #[test]
    fn a_revolved_line_is_a_cylinder() {
        let s = cylinder(ParamAxis::V, false);
        for (u, v) in [(0.0, 0.0), (0.3, 0.8), (1.0, 2.5), (0.5, -1.0)] {
            let (p, du, dv) = s.derivs(Point2::new(u, v)).unwrap();
            let (sin, cos) = scx_num::fmath::sin_cos(v);
            assert!(near(
                p - Point3::new(2.0 * cos, 2.0 * sin, 5.0 * u),
                Vec3::ZERO
            ));
            assert!(near(du, Vec3::new(0.0, 0.0, 5.0)));
            assert!(near(dv, Vec3::new(-2.0 * sin, 2.0 * cos, 0.0)));
            // `S_u x S_v` points at the axis, as the pin's.
            let (_, n) = s.point_normal(Point2::new(u, v)).unwrap();
            assert!(near(n, Vec3::new(-cos, -sin, 0.0)), "{n:?}");
        }
        assert_eq!(s.degree(), None);
        assert_eq!(s.knots(), None);
        assert_eq!(s.count(), None);
        assert_eq!(s.homogeneous(), None);
    }

    #[test]
    fn exchanged_parameters_reverse_the_normal() {
        let (a, b) = (cylinder(ParamAxis::V, false), cylinder(ParamAxis::U, false));
        let (p, n) = a.point_normal(Point2::new(0.4, 0.7)).unwrap();
        let (q, m) = b.point_normal(Point2::new(0.7, 0.4)).unwrap();
        assert!(near(p - q, Vec3::ZERO));
        assert!(near(n, -m));
    }

    #[test]
    fn a_closed_profile_wraps_and_an_open_one_extends() {
        let closed = cylinder(ParamAxis::V, true);
        let (p, ..) = closed.derivs(Point2::new(1.25, 0.3)).unwrap();
        let (q, ..) = closed.derivs(Point2::new(0.25, 0.3)).unwrap();
        assert!(near(p - q, Vec3::ZERO));
        let open = cylinder(ParamAxis::V, false);
        let (r, ..) = open.derivs(Point2::new(1.25, 0.0)).unwrap();
        assert!(near(r - Point3::new(2.0, 0.0, 6.25), Vec3::ZERO));
        assert!(open.derivs(Point2::new(0.5, f64::NAN)).is_none());
    }

    /// A moved form is the moved surface at the same `uv`; a reflection turns its natural
    /// normal against the moved one (the plan turns `flip`, as for a net).
    #[test]
    fn a_moved_revolution_is_the_moved_surface() {
        let s = cylinder(ParamAxis::V, false);
        let turn =
            Affine::rotation(Point3::new(1.0, -2.0, 0.5), Vec3::new(1.0, 1.0, 0.0), 0.9).unwrap();
        let mirror = Affine::reflection(Point3::new(0.5, 0.0, 0.0), Vec3::X).unwrap();
        for (motion, sign) in [(turn, 1.0), (mirror, -1.0)] {
            let moved = s.transformed(&motion).unwrap();
            for (u, v) in [(0.1, 0.2), (0.6, 2.0), (0.9, -2.8)] {
                let uv = Point2::new(u, v);
                let (p, n) = s.point_normal(uv).unwrap();
                let (q, m) = moved.point_normal(uv).unwrap();
                assert!((q - motion.apply(p)).length() < 1e-12, "{q:?}");
                assert!((m - motion.apply_vec(n) * sign).length() < 1e-12, "{m:?}");
            }
        }
    }
}
