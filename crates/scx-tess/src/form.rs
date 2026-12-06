// Written for solidcorex. Apache-2.0.
//! The forms a display plan draws its faces on (research 94 §5-§6, the pin's `EvalSurface`
//! and `eval_surface`): a face's surface as the GPU evaluates it, in the face's own `uv`.
//!
//! **One rule.** scx's `uv` is the NURBS `uv` (research 63 D13): every analytic and procedural
//! kind is parameterised by quarter arcs and lengths, so its exact NURBS image over a box
//! ([`Surface::to_nurbs`]) is in the same `uv`. A face is drawn on:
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
//! scx needs none of them, and has no revolved form (94 §6, review B1).
//!
//! The display limits are the pin's (its shader's): [`MAX_PLAN_DEGREE`], [`MAX_PLAN_KNOTS`],
//! [`MAX_PLAN_POINTS`]. A face past them, or with no form within the chord, has none
//! ([`NoForm`]) and is drawn from the mesh.

use std::sync::Arc;

use scx_num::cert::Owed;
use scx_num::extent2d::Extent2d;
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{NetProof, Surface};

/// The highest degree a form may have in either direction (the pin's `MAX_PLAN_DEGREE`: its
/// shader keeps `W = 17` basis functions).
pub const MAX_PLAN_DEGREE: usize = 16;

/// The most knots a form may have in either direction (the pin's `MAX_PLAN_KNOTS`).
pub const MAX_PLAN_KNOTS: usize = 1 << 18;

/// The most control points a form may have (the pin's `MAX_PLAN_POINTS`).
pub const MAX_PLAN_POINTS: usize = 1 << 18;

/// A face's surface as a display plan's evaluator draws it (the pin's `EvalSurface`, without
/// its `Revolved` arm: no scx surface is drawn as a revolution).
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
    /// ([`NetProof::Unproven`]), not proved within its aim: the pin draws such a face on its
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

/// The form of a face on `surface` whose nodes' `uv` lie in `over` (the exact box of them,
/// unpadded, so a collapsed side's `uv` is the net's end knot), for a plan whose spec's
/// chord is `chord` (mm).
///
/// # Errors
///
/// [`NoForm`], as its variants say.
pub fn form_of(surface: &Surface, over: &Extent2d, chord: f64) -> Result<Form, NoForm> {
    let exact = |net: NurbsSurface<3>| nurbs(Arc::new(net), 0.0, None);
    match surface {
        Surface::Plane(p) => {
            let f = p.frame();
            Ok(Form {
                surface: PlanSurface::Plane {
                    origin: f.origin(),
                    du: *f.x(),
                    dv: *f.y(),
                },
                gap: 0.0,
                owed: None,
            })
        }
        Surface::Nurbs(n) => nurbs(Arc::clone(n), 0.0, None),
        Surface::Procedural(p) => {
            if let Some(net) = p.exact_net() {
                return nurbs(Arc::new(net.clone()), 0.0, None);
            }
            match p.to_nurbs(over) {
                Ok(net) => exact(net),
                Err(scx_surface::SurfaceError::Procedural(
                    scx_surface::ProceduralError::Inexact { .. },
                )) => {
                    let (net, bound) = p.net_over(over).ok_or(NoForm::NoNet)?;
                    if bound
                        .partial_cmp(&chord)
                        .is_none_or(core::cmp::Ordering::is_gt)
                    {
                        return Err(NoForm::OverChord { bound });
                    }
                    let owed = match p.proof() {
                        NetProof::Certified { .. } => None,
                        NetProof::Unproven { .. } => Some(Owed::DisplayNet),
                    };
                    nurbs(Arc::new(net.clone()), bound, owed)
                }
                Err(_) => Err(NoForm::NoNet),
            }
        }
        other => other
            .to_nurbs(over)
            .map_err(|_| NoForm::NoNet)
            .and_then(exact),
    }
}

/// `net` as a form within the display limits.
fn nurbs(net: Arc<NurbsSurface<3>>, gap: f64, owed: Option<Owed>) -> Result<Form, NoForm> {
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
    Ok(Form {
        surface: PlanSurface::Nurbs { net, closed },
        gap,
        owed,
    })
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
                    if !wrap
                        || b.partial_cmp(&a) != Some(core::cmp::Ordering::Greater)
                        || (a..=b).contains(&t)
                    {
                        t
                    } else {
                        a + (t - a) - ((t - a) / (b - a)).floor() * (b - a)
                    }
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
            Self::Plane { .. } => None,
            Self::Nurbs { net, .. } => Some([ParamAxis::U, ParamAxis::V].map(|a| net.degree(a))),
        }
    }

    /// The knot vectors `[u, v]` as the shader reads them (the pin's `EvalSurface::Nurbs::knots`):
    /// each whole, `count + degree + 1` knots, the domain `knots[degree]..knots[count]`.
    #[must_use]
    pub fn knots(&self) -> Option<[&[f64]; 2]> {
        match self {
            Self::Plane { .. } => None,
            Self::Nurbs { net, .. } => Some([net.knots(ParamAxis::U), net.knots(ParamAxis::V)]),
        }
    }

    /// The control point counts `[u, v]` (the pin's `EvalSurface::Nurbs::count`).
    #[must_use]
    pub fn count(&self) -> Option<[usize; 2]> {
        match self {
            Self::Plane { .. } => None,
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
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_surface::{Cone, Cylinder, Plane, Sphere, Torus};

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    fn uv_box(u0: f64, v0: f64, u1: f64, v1: f64) -> Extent2d {
        Extent2d::from_bounds(u0, v0, u1, v1).unwrap()
    }

    /// The form's point and normal at a grid of `uv` over `over` equal the surface's, the
    /// point within `tol` and the normals within a millionth of a radian, up to one sign
    /// for the whole face (the plan's `flip`).
    fn agrees(surface: &Surface, over: &Extent2d, tol: f64) {
        let form = form_of(surface, over, 0.01).unwrap();
        assert_eq!(form.gap, 0.0);
        assert_eq!(form.owed, None);
        let (lo, hi) = (over.min(), over.max());
        let mut sign = None;
        for i in 0..=8 {
            for j in 0..=8 {
                let uv = Point2::new(
                    lo.x + (hi.x - lo.x) * f64::from(i) / 8.0,
                    lo.y + (hi.y - lo.y) * f64::from(j) / 8.0,
                );
                let want = surface.point(uv);
                let Some((at, n)) = form.surface.point_normal(uv) else {
                    // A pole: no normal from the partials, as the shader finds.
                    let (p, ..) = form.surface.derivs(uv).unwrap();
                    assert!((p - want).length() < tol, "{uv:?}");
                    continue;
                };
                assert!((at - want).length() < tol, "{uv:?}: {at:?} {want:?}");
                let m = surface.normal(uv, [Approach::Above; 2]).unwrap().as_vec();
                let s = *sign.get_or_insert_with(|| n.dot(m).signum());
                assert!((n * s - m).length() < 1e-6, "{uv:?}: {n:?} {m:?}");
            }
        }
    }

    /// The pin's `plane_point_and_normal`: a plane's form is its frame.
    #[test]
    fn plane_point_and_normal() {
        let f = Frame::from_axes(Point3::new(1.0, 2.0, 3.0), Vec3::Z, Vec3::X).unwrap();
        let s = Surface::Plane(Plane::new(f));
        let form = form_of(&s, &uv_box(-5.0, -5.0, 5.0, 5.0), 0.01).unwrap();
        let (p, n) = form.surface.point_normal(Point2::new(2.0, 3.0)).unwrap();
        assert_eq!(p, s.point(Point2::new(2.0, 3.0)));
        assert!(
            (n - s
                .normal(Point2::new(2.0, 3.0), [Approach::Above; 2])
                .unwrap()
                .as_vec())
            .length()
                < 1e-15
        );
    }

    /// The pin's `primitives_evaluate_like_the_record`, in scx's one rule: every analytic
    /// kind's form over a box is the surface in the same `uv` (quarter arcs, not radians).
    #[test]
    fn analytic_kinds_draw_as_their_exact_nets_in_their_own_uv() {
        let f = Frame::from_axes(
            Point3::new(0.5, -1.0, 2.0),
            Vec3::new(0.0, 0.6, 0.8),
            Vec3::X,
        )
        .unwrap();
        let cyl = Surface::Cylinder(Cylinder::new(f, mm(3.0), Sense::Forward).unwrap());
        // A cylinder's u is arc length: a box over three quarters of its turn.
        let turn = 2.0 * core::f64::consts::PI * 3.0;
        agrees(&cyl, &uv_box(0.1 * turn, -2.0, 0.85 * turn, 4.0), 1e-12);
        let rev = Surface::Cylinder(Cylinder::new(f, mm(3.0), Sense::Reversed).unwrap());
        agrees(&rev, &uv_box(0.0, 0.0, turn, 1.0), 1e-12);
        let cone = Surface::Cone(Cone::new(f, mm(2.0), 0.4, Sense::Forward).unwrap());
        agrees(&cone, &uv_box(0.05, -1.0, 0.7, 3.0), 1e-12);
        let sphere = Surface::Sphere(Sphere::new(f, mm(5.0), Sense::Forward).unwrap());
        // Up to both poles: the partials vanish there, the point does not.
        agrees(&sphere, &uv_box(0.2, 0.0, 0.9, 1.0), 1e-12);
        let torus = Surface::Torus(Torus::new(f, mm(6.0), mm(1.5), Sense::Forward).unwrap());
        agrees(&torus, &uv_box(0.0, 0.1, 1.0, 0.6), 1e-12);
    }

    /// The pin's `bilinear_nurbs_patch_and_derivatives`: a degree-1 patch is drawn on its own
    /// net, shared, with the bilinear partials.
    #[test]
    fn bilinear_nurbs_patch_and_derivatives() {
        let net = NurbsSurface::new(
            scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 2.0, 2.0]).unwrap(),
            Net::new(
                2,
                2,
                vec![
                    [0.0, 0.0, 0.0],
                    [0.0, 2.0, 1.0],
                    [1.0, 0.0, 0.0],
                    [1.0, 2.0, 3.0],
                ],
            )
            .unwrap(),
            None,
        )
        .unwrap();
        let net = Arc::new(net);
        let s = Surface::Nurbs(Arc::clone(&net));
        let form = form_of(&s, &uv_box(0.0, 0.0, 1.0, 2.0), 0.01).unwrap();
        let PlanSurface::Nurbs { net: drawn, closed } = &form.surface else {
            panic!("{form:?}");
        };
        assert!(Arc::ptr_eq(drawn, &net));
        assert_eq!(*closed, [false, false]);
        let (p, du, dv) = form.surface.derivs(Point2::new(0.5, 1.0)).unwrap();
        assert!((p - Point3::new(0.5, 1.0, 1.0)).length() < 1e-15, "{p:?}");
        // S = (u, v, u v (3 - 1) / 2 + v / 2): S_u = (1, 0, v), S_v = (0, 1, (1 + 2u) / 2).
        assert!((du - Vec3::new(1.0, 0.0, 1.0)).length() < 1e-15, "{du:?}");
        assert!((dv - Vec3::new(0.0, 1.0, 1.0)).length() < 1e-15, "{dv:?}");
        let h = form.surface.homogeneous().unwrap();
        // u fastest: P[0][0], P[1][0], P[0][1], P[1][1].
        assert_eq!(
            h,
            vec![
                [0.0, 0.0, 0.0, 1.0],
                [1.0, 0.0, 0.0, 1.0],
                [0.0, 2.0, 1.0, 1.0],
                [1.0, 2.0, 3.0, 1.0]
            ]
        );
        assert_eq!(form.surface.degree(), Some([1, 1]));
    }

    /// The pin's `hostile_surfaces_do_not_panic`, and its limits: a degree over the shader's
    /// is no form, named, never a panic.
    #[test]
    fn a_degree_past_the_shaders_is_no_form() {
        let p = MAX_PLAN_DEGREE + 1;
        let mut knots = vec![0.0; p + 1];
        knots.extend(vec![1.0; p + 1]);
        let pts = (0..=p)
            .flat_map(|i| [[i as f64, 0.0, 0.0], [i as f64, 1.0, 0.0]])
            .collect();
        let net = NurbsSurface::new(
            scx_nurbs::KnotVector::new(p, knots).unwrap(),
            scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(p + 1, 2, pts).unwrap(),
            None,
        )
        .unwrap();
        let s = Surface::Nurbs(Arc::new(net));
        assert_eq!(
            form_of(&s, &uv_box(0.0, 0.0, 1.0, 1.0), 0.01),
            Err(NoForm::Degree { degree: p })
        );
    }

    /// A moved form is the form of the moved surface: its points move with the map.
    #[test]
    fn a_transformed_form_evaluates_to_the_moved_points() {
        let f = Frame::WORLD;
        let s = Surface::Sphere(Sphere::new(f, mm(2.0), Sense::Forward).unwrap());
        let form = form_of(&s, &uv_box(0.0, 0.1, 1.0, 0.9), 0.01).unwrap();
        let motion = Affine::from_axes(Vec3::Y, -Vec3::X, Vec3::Z, Point3::new(3.0, 4.0, 5.0));
        let moved = form.surface.transformed(&motion).unwrap();
        for uv in [Point2::new(0.3, 0.4), Point2::new(0.8, 0.2)] {
            let (p, _) = form.surface.point_normal(uv).unwrap();
            let (q, _) = moved.point_normal(uv).unwrap();
            assert!((motion.apply(p) - q).length() < 1e-12, "{uv:?}");
        }
    }

    /// The shader's `nurbs` (viewport-gpu `tess.wgsl`), in f64, on the arrays a packer reads:
    /// the point and partials from `degree`, `knots`, `count` and `homogeneous` alone.
    #[expect(
        clippy::needless_range_loop,
        reason = "the shader's index loops, as written"
    )]
    fn shader_nurbs(f: &PlanSurface, uv: [f64; 2]) -> (Point3, Vec3, Vec3) {
        let ([pu, pv], [ku, kv], [nu, nv]) =
            (f.degree().unwrap(), f.knots().unwrap(), f.count().unwrap());
        let ctrl = f.homogeneous().unwrap();
        let span = |k: &[f64], p: usize, n: usize, t: f64| {
            let mut s = p;
            while s + 1 < n && k[s + 1] <= t {
                s += 1;
            }
            s
        };
        // Cox-de Boor, A2.2.
        let basis = |k: &[f64], s: usize, p: usize, t: f64| {
            let mut n = vec![0.0; p + 1];
            n[0] = 1.0;
            let (mut left, mut right) = (vec![0.0; p + 1], vec![0.0; p + 1]);
            for j in 1..=p {
                left[j] = t - k[s + 1 - j];
                right[j] = k[s + j] - t;
                let mut saved = 0.0;
                for r in 0..j {
                    let tmp = n[r] / (right[r + 1] + left[j - r]);
                    n[r] = saved + right[r + 1] * tmp;
                    saved = left[j - r] * tmp;
                }
                n[j] = saved;
            }
            n
        };
        let (su, sv) = (span(ku, pu, nu, uv[0]), span(kv, pv, nv, uv[1]));
        let (bu0, bv0) = (basis(ku, su, pu, uv[0]), basis(kv, sv, pv, uv[1]));
        let (bu1, bv1) = (basis(ku, su, pu - 1, uv[0]), basis(kv, sv, pv - 1, uv[1]));
        let c = |i: usize, j: usize| ctrl[j * nu + i];
        let add = |a: &mut [f64; 4], w: f64, q: [f64; 4]| (0..4).for_each(|k| a[k] += w * q[k]);
        let (mut a, mut au, mut av) = ([0.0; 4], [0.0; 4], [0.0; 4]);
        for j in 0..=pv {
            for i in 0..=pu {
                add(&mut a, bu0[i] * bv0[j], c(su + i - pu, sv + j - pv));
            }
        }
        for j in 0..=pv {
            for i in 0..pu {
                let ix = su + i - pu;
                let den = ku[ix + pu + 1] - ku[ix + 1];
                let (q0, q1) = (c(ix, sv + j - pv), c(ix + 1, sv + j - pv));
                let d = [0, 1, 2, 3].map(|k| q1[k] - q0[k]);
                add(&mut au, bu1[i] * bv0[j] * pu as f64 / den, d);
            }
        }
        for j in 0..pv {
            for i in 0..=pu {
                let iy = sv + j - pv;
                let den = kv[iy + pv + 1] - kv[iy + 1];
                let (q0, q1) = (c(su + i - pu, iy), c(su + i - pu, iy + 1));
                let d = [0, 1, 2, 3].map(|k| q1[k] - q0[k]);
                add(&mut av, bu0[i] * bv1[j] * pv as f64 / den, d);
            }
        }
        let p = Vec3::new(a[0], a[1], a[2]) / a[3];
        let der = |d: [f64; 4]| (Vec3::new(d[0], d[1], d[2]) - p * d[3]) / a[3];
        (Point3::ORIGIN + p, der(au), der(av))
    }

    /// The accessors give a packer exactly the shader's layout: the shader's evaluation on
    /// them is the form's own, on a rational periodic-free net (a sphere's) and a NURBS one.
    #[test]
    fn the_packers_arrays_evaluate_as_the_form_does() {
        let f = Frame::from_axes(
            Point3::new(1.0, 2.0, -3.0),
            Vec3::new(0.0, 0.6, 0.8),
            Vec3::X,
        )
        .unwrap();
        let sphere = Surface::Sphere(Sphere::new(f, mm(4.0), Sense::Forward).unwrap());
        let torus = Surface::Torus(Torus::new(f, mm(6.0), mm(1.5), Sense::Reversed).unwrap());
        for (s, over) in [
            (sphere, uv_box(0.1, 0.1, 0.9, 0.8)),
            (torus, uv_box(0.0, 0.2, 0.7, 1.0)),
        ] {
            let form = form_of(&s, &over, 0.01).unwrap();
            let [nu, nv] = form.surface.count().unwrap();
            let [ku, kv] = form.surface.knots().unwrap();
            let [pu, pv] = form.surface.degree().unwrap();
            assert_eq!((ku.len(), kv.len()), (nu + pu + 1, nv + pv + 1));
            for (i, j) in [(1, 1), (3, 5), (7, 2), (4, 7)] {
                let (lo, hi) = (over.min(), over.max());
                let uv = Point2::new(
                    lo.x + (hi.x - lo.x) * f64::from(i) / 8.0,
                    lo.y + (hi.y - lo.y) * f64::from(j) / 8.0,
                );
                let (p, du, dv) = form.surface.derivs(uv).unwrap();
                let (q, eu, ev) = shader_nurbs(&form.surface, [uv.x, uv.y]);
                let scale = 1.0 + du.length() + dv.length();
                assert!((p - q).length() < 1e-12, "{uv:?}: {p:?} {q:?}");
                assert!((du - eu).length() < 1e-11 * scale, "{uv:?}: {du:?} {eu:?}");
                assert!((dv - ev).length() < 1e-11 * scale, "{uv:?}: {dv:?} {ev:?}");
            }
        }
    }
}
