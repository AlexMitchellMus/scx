// Written for solidcorex. Apache-2.0.
//! The setbacks at a corner beside curved faces (#2343; the pin's `blend_corner/setback.rs`
//! `corner_quadrics`, `curved_least`, `along_edge` and the curved branch of `set_backs`):
//! three or more circular rounds of one convexity, each of one radius, along every edge of
//! a vertex whose faces are planes, cylinders, cones and spheres, at least one of them
//! curved.
//!
//! **The faces.** Each face is its surface about the vertex with its normal out of the
//! material (its shell's solid side), and the signed distance from it along that normal: a
//! plane's `(x - o) . n`; a cylinder's or a cone's `sign (rho - (r + k h)) / sqrt(1 + k^2)`
//! (`rho` the distance from the axis, `h` the height along it); a sphere's
//! `sign (|x - o| - r)`. The distance's gradient is the unit normal of the surface of its
//! level through the point, so the ball of radius `r` rolling on two faces has its centre
//! where both distances are `-s r` (`s` 1 at a convex corner, -1 at a concave one: the ball
//! in the material, or out of it), and touches each face at `X + s r n(X)`.
//!
//! **The least.** On each face `i`, the rounds `a` and `b` beside it cross where their rails
//! meet: the point `P` of the face whose ball centres `P - s r_a n_i(P)` and
//! `P - s r_b n_i(P)` lie at their radii inside the rounds' other faces (Newton from the
//! vertex on the closed-form distances, the Jacobian by central differences, at most 60
//! steps, to `1e-13` of the corner's size). Each ball centre lies as far along its round's
//! edge as the plane square to the edge through it ([`along_edge`], an arc length), and an
//! edge's least is the farther of its two faces'.
//!
//! **The setback.** The default is the pin's `max(1.5 r, least + r / 4)`, shrunk to the
//! edge's room less a quarter radius where longer (the pin's unasked fit); an asked one is
//! held at or above the least and within the room. The room is the edge's certified length
//! (the lower side of its bracket) less the far end's claim (the setback asked there, else
//! the far corner's least along the edge) and [`ROOM_MARGIN`] of the edge's tolerances, as
//! between planes ([`super::room`]).
//!
//! **The section.** At the setback `d` the plane square to the edge through its point there
//! holds the ball: its centre where both distances are `-s r` in that plane (Newton, the
//! Jacobian the normals'), its feet `X + s r n_k(X)`. The ball's circle of contact with the
//! round lies in that plane only where the ball's path runs square to it there, along the
//! edge: `n_0(X) x n_1(X)` along the edge's tangent, as along a line between a plane and a
//! cylinder's ruling, or a circle about a cylinder's, cone's or sphere's axis. Elsewhere
//! the round's end is no arc of this ball, and the corner is left to the planar setbacks. The rails' tangents at
//! the feet follow from the path: `(I + s r H_k) g`, `g` the path's direction and `H_k` the
//! Hessian of face `k`'s distance at the centre.
//!
//! **What is refused.** Anything outside these terms keeps the answer it had before, the
//! planar setbacks' (a face that is not a plane, [`SetbackError::NotPlanar`], or an edge that
//! is not a line), as where a crossing or a centre is not found.

// `!(x > bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

#[cfg(test)]
mod tests;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide, VertexId};
use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs::arc_length::AtLength;
use scx_surface::Surface;
use scx_surface::blend::Section;

use super::quadric_ball::Quadric;

pub(crate) mod certify;
use super::{
    BlendOptions, EdgeSetback, ROOM_MARGIN, SetbackError, ask_of, clearing, default_within,
};
use crate::{Bend, BlendAsk, Corner, CornerKind, Plan, Size};

/// The pin's `EFF_ZERO`: the least determinant a Newton step is taken through.
const EFF_ZERO: f64 = 1e-12;

/// The most Newton steps (the pin's 60).
const STEPS: usize = 60;

/// A curved corner's face's surface in world coordinates, its normal out of the material.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum FaceShape {
    /// A plane.
    Plane,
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

/// One round's end at a curved corner, at its setback.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct CurvedEnd {
    /// The setback, its rail ends the ball's feet.
    pub set: EdgeSetback,
    /// The round's radius.
    pub radius: f64,
    /// The ball's centre at the setback.
    pub centre: Point3,
    /// The edge's unit tangent at the setback, away from the vertex: the section plane's
    /// normal.
    pub along: Vec3,
    /// The unit tangents of the rails at the feet, away from the vertex, in the order of
    /// `set.faces`.
    pub rails: [Vec3; 2],
    /// The edge's room (module docs): its certified length less the far end's claim and the
    /// fit margin.
    pub room: f64,
    /// How far along the edge from its far end the far corner's rounds' rails cut the round,
    /// part of the far end's claim on `room` (zero where the claim is an asked setback, or
    /// none): `room` is then the round's rail reach (the pin's `gather_ends`, #13647).
    pub cut: f64,
    /// The edge curve's parameters at the vertex and at the setback.
    pub run: [f64; 2],
    /// The edge's point at the setback.
    pub point: Point3,
}

/// A corner beside curved faces at its setbacks ([`curved_setbacks`]).
#[derive(Debug, Clone)]
pub(crate) struct CurvedCorner {
    /// Each round's end, in the corner's order of its rounds.
    pub ends: Vec<CurvedEnd>,
    /// Each face at the corner and its shape.
    pub faces: Vec<(FaceId, FaceShape)>,
    /// The vertex.
    at: Point3,
    /// Each face's surface about the vertex, its normal out of the material.
    forms: Vec<(FaceId, Quadric)>,
}

impl CurvedCorner {
    /// The surface of `face` in world coordinates, its normal out of the material, and that
    /// normal at the vertex; `None` where it is not one of the corner's faces.
    pub(crate) fn world_form(&self, face: FaceId) -> Option<(Quadric, Vec3)> {
        let q = self
            .forms
            .iter()
            .find_map(|&(f, q)| (f == face).then_some(q))?;
        let normal = q.normal(Vec3::new(0.0, 0.0, 0.0))?;
        let at = self.at - Point3::ORIGIN;
        Some((q.moved(at), normal))
    }

    /// The shape of `face`, where it is one of the corner's.
    pub(crate) fn shape(&self, face: FaceId) -> Option<FaceShape> {
        self.faces
            .iter()
            .find_map(|&(f, s)| (f == face).then_some(s))
    }
}

/// A face at the corner, about its vertex.
#[derive(Debug, Clone, Copy)]
struct Side {
    id: FaceId,
    form: Quadric,
}

/// The signed distance of `x` (about the vertex) from `q` along its normal (module docs).
pub(crate) fn distance(q: &Quadric, x: Vec3) -> f64 {
    match *q {
        Quadric::Plane { o, n } => (x - o).dot(n),
        Quadric::Round { o, z, r, k, sign } => {
            let w = x - o;
            let h = w.dot(z);
            let rho = (w - z * h).length();
            sign * (rho - (r + k * h)) / fmath::hypot(1.0, k)
        }
        Quadric::Sphere { o, r, sign } => sign * ((x - o).length() - r),
    }
}

/// The gradient of `q`'s distance at `x` (module docs), a unit vector: a plane's normal; on
/// a cylinder or a cone `sign (u - k z) / sqrt(1 + k^2)`, `u` the unit radial direction; on a
/// sphere `sign u`, `u` the unit direction from its centre. Off the surface this is not the
/// normal of the implicit form's level there (on a cone they part: the pin's `Face::distance`
/// normal field, which runs along the normal lines). `None` on an axis or a centre.
pub(crate) fn gradient(q: &Quadric, x: Vec3) -> Option<Vec3> {
    match *q {
        Quadric::Plane { n, .. } => Some(n),
        Quadric::Round { o, z, k, sign, .. } => {
            let w = x - o;
            let radial = w - z * w.dot(z);
            let rho = radial.length();
            if !(rho > 0.0) {
                return None;
            }
            let u = radial * (1.0 / rho);
            Some((u - z * k) * (sign / fmath::hypot(1.0, k)))
        }
        Quadric::Sphere { o, sign, .. } => {
            let w = x - o;
            let l = w.length();
            if !(l > 0.0) {
                return None;
            }
            Some(w * (sign / l))
        }
    }
}

/// `H v`, `H` the Hessian of `q`'s distance at `x` (module docs): zero on a plane; on a
/// cylinder or a cone `sign cos (v - (v . z) z - (v . u) u) / rho`, `u` the unit radial
/// direction and `cos` the cone's half angle's; on a sphere `sign (v - (v . u) u) / |x - o|`.
/// `None` on an axis or a centre.
pub(crate) fn hessian_times(q: &Quadric, x: Vec3, v: Vec3) -> Option<Vec3> {
    match *q {
        Quadric::Plane { .. } => Some(Vec3::new(0.0, 0.0, 0.0)),
        Quadric::Round { o, z, k, sign, .. } => {
            let w = x - o;
            let radial = w - z * w.dot(z);
            let rho = radial.length();
            if !(rho > 0.0) {
                return None;
            }
            let u = radial * (1.0 / rho);
            let c = 1.0 / fmath::hypot(1.0, k);
            Some((v - z * v.dot(z) - u * v.dot(u)) * (sign * c / rho))
        }
        Quadric::Sphere { o, sign, .. } => {
            let w = x - o;
            let l = w.length();
            if !(l > 0.0) {
                return None;
            }
            let u = w * (1.0 / l);
            Some((v - u * v.dot(u)) * (sign / l))
        }
    }
}

/// The derivative along `b` of `H a` ([`hessian_times`]) at `x`, the third derivative of
/// `q`'s distance applied to `a` and `b`: zero on a plane; with `P` the projection off `u`
/// (and off the axis `z` on a cylinder or a cone) and `rho` the distance from the axis or
/// centre, `H a = c P a / rho` (`c` the sign times the cone's half angle's cosine, the sign
/// on a sphere), `u` turns by `P b / rho` and `rho` grows by `u . b`, so its derivative is
/// `-c ((du) (u . a) + u (du . a)) / rho - c P a (u . b) / rho^2`. `None` on an axis or a
/// centre.
pub(crate) fn hessian_turn(q: &Quadric, x: Vec3, a: Vec3, b: Vec3) -> Option<Vec3> {
    let (w, axis, c) = match *q {
        Quadric::Plane { .. } => return Some(Vec3::new(0.0, 0.0, 0.0)),
        Quadric::Round { o, z, k, sign, .. } => (x - o, Some(z), sign / fmath::hypot(1.0, k)),
        Quadric::Sphere { o, sign, .. } => (x - o, None, sign),
    };
    let off = |v: Vec3| match axis {
        Some(z) => v - z * v.dot(z),
        None => v,
    };
    let radial = off(w);
    let rho = radial.length();
    if !(rho > 0.0) {
        return None;
    }
    let u = radial * (1.0 / rho);
    let project = |v: Vec3| {
        let v = off(v);
        v - u * v.dot(u)
    };
    let du = project(b) * (1.0 / rho);
    let turn = (du * u.dot(a) + u * du.dot(a)) * (-c / rho);
    Some(turn - project(a) * (c * u.dot(b) / (rho * rho)))
}

/// The face's surface in world coordinates, the vertex at `at`.
fn shape_of(q: &Quadric, at: Point3) -> FaceShape {
    match *q {
        Quadric::Plane { .. } => FaceShape::Plane,
        Quadric::Round { o, z, r, k, .. } => FaceShape::Round {
            origin: at + o,
            axis: z,
            radius: r,
            slope: k,
        },
        Quadric::Sphere { o, r, .. } => FaceShape::Sphere {
            centre: at + o,
            radius: r,
        },
    }
}

/// A unit vector square to the unit `a`: `a` crossed with the axis it is least along.
fn square_to(a: Vec3) -> Option<Vec3> {
    let (x, y, z) = (a.x.abs(), a.y.abs(), a.z.abs());
    let axis = if x <= y && x <= z {
        Vec3::new(1.0, 0.0, 0.0)
    } else if y <= z {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    Some(a.cross(axis).normalized()?.as_vec())
}

/// The determinant of a 3 by 3 matrix, by its first row.
fn det3(m: &[[f64; 3]; 3]) -> f64 {
    let [[a, b, c], [d, e, f], [g, h, i]] = *m;
    a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
}

/// `m x = f` by Cramer's rule, `None` where `|det m|` is within [`EFF_ZERO`].
fn cramer(m: &[[f64; 3]; 3], f: [f64; 3]) -> Option<Vec3> {
    let det = det3(m);
    if !(det.abs() > EFF_ZERO) {
        return None;
    }
    let col = |k: usize| {
        let mut mk = *m;
        for (row, &fr) in mk.iter_mut().zip(&f) {
            if let Some(slot) = row.get_mut(k) {
                *slot = fr;
            }
        }
        det3(&mk) / det
    };
    Some(Vec3::new(col(0), col(1), col(2)))
}

/// One round at the corner: its edge, its faces (fin order) as indices into the sides, its
/// radius, and its curve from the vertex.
struct Round {
    edge: EdgeId,
    faces: [usize; 2],
    radius: f64,
    curve: Curve,
    interval: Extent1d,
    /// Whether the curve runs away from the vertex as its parameter grows.
    forward: bool,
}

impl Round {
    /// The parameter at the vertex.
    const fn start(&self) -> f64 {
        if self.forward {
            self.interval.min()
        } else {
            self.interval.max()
        }
    }
}

/// The corner's faces and rounds, about the vertex at `at`.
struct Ring {
    at: Point3,
    sides: Vec<Side>,
    rounds: Vec<Round>,
    /// `1` at a convex corner, `-1` at a concave one.
    s: f64,
}

/// The corner beside curved faces, about its vertex: `None` where every face at it is a
/// plane, or the corner is not in this module's terms (module docs).
fn ring(body: &Brep, plan: &Plan, asks: &[BlendAsk], corner: &Corner) -> Option<Ring> {
    let CornerKind::Meet { bend: Some(bend) } = corner.kind() else {
        return None;
    };
    if !corner.others().is_empty() {
        return None;
    }
    ring_of(body, plan, asks, corner, bend)
}

/// A far corner beside curved faces whose rounds' rails cut a round ending there ([`claim`];
/// the pin's rail reach, `gather_ends`, #13647): its blended edges as rounds and its other
/// edges as rounds of radius zero, whose rails are the edges themselves, as [`clearing`]
/// takes a sharp edge between planes. `None` as [`ring`], or where the rounds there are not
/// of one convexity.
fn far_ring(body: &Brep, plan: &Plan, asks: &[BlendAsk], corner: &Corner) -> Option<Ring> {
    let bend = match corner.kind() {
        CornerKind::Meet { bend: Some(bend) } => bend,
        CornerKind::Turn => {
            let mut bends = corner.blended().iter().map(|&e| super::bend_of(plan, e));
            let first = bends.next()??;
            if !bends.all(|b| b == Some(first)) {
                return None;
            }
            first
        }
        _ => return None,
    };
    ring_of(body, plan, asks, corner, bend)
}

/// [`ring`] and [`far_ring`]: the corner's blended edges as rounds of their asks' radii, its
/// other edges (none at a [`ring`]) as rounds of radius zero.
fn ring_of(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    bend: Bend,
) -> Option<Ring> {
    let v = corner.vertex();
    let at = body.vertex(v).map(scx_brep::Vertex::point)?;
    let mut ids: Vec<FaceId> = Vec::new();
    let mut fins: Vec<(EdgeId, [FaceId; 2])> = Vec::new();
    for &e in corner.blended().iter().chain(corner.others()) {
        let edge = body.edge(e)?;
        let f: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
        let &[f0, f1] = f.as_slice() else {
            return None;
        };
        for x in [f0, f1] {
            if !ids.contains(&x) {
                ids.push(x);
            }
        }
        fins.push((e, [f0, f1]));
    }
    let surface = |f: FaceId| body.face(f).map(|x| plan.surface_of(f, x.surface()));
    ids.iter()
        .find(|&&f| !surface(f).is_some_and(|s| matches!(s, Surface::Plane(_))))?;
    let n = fins.len();
    if n < 3 || ids.len() != n {
        return None;
    }
    let mut sides = Vec::with_capacity(n);
    for &id in &ids {
        // each face beside two of the rounds
        if fins.iter().filter(|(_, f)| f.contains(&id)).count() != 2 {
            return None;
        }
        let face = body.face(id)?;
        let q = Quadric::of(plan.surface_of(id, face.surface()), at)?;
        let solid = |side: FaceSide| face.shell(side).region().is_solid();
        let form = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
            (false, true) => q,
            (true, false) => q.turned(),
            _ => return None,
        };
        sides.push(Side { id, form });
    }
    let mut rounds = Vec::with_capacity(n);
    for (e, [f0, f1]) in fins {
        let radius = if corner.others().contains(&e) {
            0.0
        } else {
            let ask = ask_of(plan, asks, e)?;
            let (Section::Circle, Size::Radius(r)) = (ask.section, &ask.size) else {
                return None;
            };
            r.mm()
        };
        let edge = body.edge(e)?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        let [a, b] = edge.ends();
        if a == b {
            return None;
        }
        let index = |f: FaceId| ids.iter().position(|&x| x == f);
        rounds.push(Round {
            edge: e,
            faces: [index(f0)?, index(f1)?],
            radius,
            curve: curve.clone(),
            interval: *interval,
            forward: a == v,
        });
    }
    let s = match bend {
        Bend::Convex => 1.0,
        Bend::Concave => -1.0,
    };
    Some(Ring {
        at,
        sides,
        rounds,
        s,
    })
}

impl Ring {
    /// Side `i`'s form.
    fn form(&self, i: usize) -> Option<&Quadric> {
        self.sides.get(i).map(|s| &s.form)
    }

    /// The corner's size for Newton's tolerance: its radii, and its faces' distances from
    /// the vertex, which the distances' rounding grows with.
    fn size(forms: &[&Quadric], radii: &[f64]) -> (f64, f64) {
        let scale = radii.iter().fold(1.0_f64, |m, &r| m.max(r));
        let size = forms.iter().fold(scale, |m, q| {
            let o = match **q {
                Quadric::Plane { o, .. } | Quadric::Round { o, .. } | Quadric::Sphere { o, .. } => {
                    o
                }
            };
            m.max(o.length())
        });
        (scale, size)
    }

    /// How far along round `k`'s edge from the vertex the plane square to it holds `c`
    /// (about the vertex): the pin's `along_edge`, Newton on the edge's parameter from the
    /// vertex, clamped to its interval, at most [`STEPS`] steps, to `1e-3` of `tol`, then the
    /// arc length to there (its bracket's middle, as wide as that). `None` where a step has
    /// no slope.
    fn along_edge(&self, k: usize, c: Vec3, tol: f64) -> Option<f64> {
        let round = self.rounds.get(k)?;
        let target = self.at + c;
        let (lo, hi) = (round.interval.min(), round.interval.max());
        let t0 = round.start();
        let mut t = t0;
        for _ in 0..STEPS {
            let j = round.curve.jet::<2>(t, Approach::Above);
            let [d1, d2] = j.d;
            let w = target - j.point;
            let f = w.dot(d1);
            let df = -d1.dot(d1) + w.dot(d2);
            if !(df.abs() > 0.0) {
                return None;
            }
            let step = f / df;
            t = (t - step).clamp(lo, hi);
            if !(step.abs() * d1.length() > 1e-3 * tol) {
                break;
            }
        }
        if t == t0 {
            return Some(0.0);
        }
        let range = Extent1d::new(t.min(t0), t.max(t0))?;
        let b = round.curve.length_bracket(range, 1e-3 * tol).ok()?;
        Some(0.5 * (b.lower + b.upper))
    }

    /// The least setbacks (module docs, the pin's `curved_least`), in the order of the
    /// rounds; `None` where a crossing is not found.
    fn least(&self, tol: f64) -> Option<Vec<f64>> {
        let n = self.rounds.len();
        let mut least = vec![0.0_f64; n];
        let s = self.s;
        for (i, side) in self.sides.iter().enumerate() {
            // the two rounds beside face i, and each one's other face
            let mut beside = self
                .rounds
                .iter()
                .enumerate()
                .filter(|(_, r)| r.faces.contains(&i));
            let (ka, ra) = beside.next()?;
            let (kb, rb) = beside.next()?;
            let other = |r: &Round| {
                let [f0, f1] = r.faces;
                self.form(if f0 == i { f1 } else { f0 })
            };
            let (fi, fa, fb) = (&side.form, other(ra)?, other(rb)?);
            let (sa, sb) = (s * ra.radius, s * rb.radius);
            let residual = |p: Vec3| -> Option<([f64; 3], Vec3, Vec3)> {
                let normal = fi.normal(p)?;
                let ca = p - normal * sa;
                let cb = p - normal * sb;
                Some((
                    [
                        distance(fi, p),
                        distance(fa, ca) + sa,
                        distance(fb, cb) + sb,
                    ],
                    ca,
                    cb,
                ))
            };
            let (scale, size) = Self::size(&[fi, fa, fb], &[ra.radius, rb.radius]);
            let h = 1e-6 * scale;
            let mut p = Vec3::new(0.0, 0.0, 0.0);
            let mut done = None;
            for _ in 0..STEPS {
                let (f, ca, cb) = residual(p)?;
                if f.iter().map(|x| x.abs()).sum::<f64>() <= 1e-13 * size {
                    done = Some((ca, cb));
                    break;
                }
                let mut jac = [[0.0; 3]; 3];
                for (col, dv) in [
                    Vec3::new(h, 0.0, 0.0),
                    Vec3::new(0.0, h, 0.0),
                    Vec3::new(0.0, 0.0, h),
                ]
                .into_iter()
                .enumerate()
                {
                    let (fp, _, _) = residual(p + dv)?;
                    let (fm, _, _) = residual(p - dv)?;
                    for (row, (&a, &b)) in jac.iter_mut().zip(fp.iter().zip(&fm)) {
                        if let Some(slot) = row.get_mut(col) {
                            *slot = (a - b) / (2.0 * h);
                        }
                    }
                }
                p -= cramer(&jac, f)?;
            }
            let (ca, cb) = done?;
            let (da, db) = (self.along_edge(ka, ca, tol)?, self.along_edge(kb, cb, tol)?);
            let la = least.get_mut(ka)?;
            *la = la.max(da);
            let lb = least.get_mut(kb)?;
            *lb = lb.max(db);
        }
        Some(least)
    }

    /// Round `k`'s end at the setback `d` (module docs): the ball's centre in the plane square
    /// to the edge there, the edge's unit tangent, the ball's feet and the rails' tangents,
    /// and the edge's parameter and point there.
    /// `None` where the point, the centre or the rails are not found, or the ball's path does
    /// not run along the edge there to within `tol` over the radius.
    #[allow(clippy::type_complexity)]
    fn end_at(
        &self,
        k: usize,
        d: f64,
        tol: f64,
    ) -> Option<(Vec3, Vec3, [Vec3; 2], [Vec3; 2], (f64, Point3))> {
        let round = self.rounds.get(k)?;
        let length = if round.forward { d } else { -d };
        let t = match round
            .curve
            .parameter_at_length(round.interval, round.start(), length, 1e-3 * tol)
            .ok()?
        {
            AtLength::Reached { param, .. } => param,
            AtLength::PastEnd { .. } => return None,
        };
        let j = round.curve.jet::<1>(t, Approach::Above);
        let [d1] = j.d;
        let along = (if round.forward { d1 } else { -d1 })
            .normalized()?
            .as_vec();
        let foot = j.point - self.at;
        let [f0, f1] = round.faces;
        let (q0, q1) = (self.form(f0)?, self.form(f1)?);
        let sr = self.s * round.radius;
        // a basis of the section plane
        let u = square_to(along)?;
        let w = along.cross(u);
        // the start: the centre were both faces their tangent planes at the foot
        let (n0, n1) = (q0.normal(foot)?, q1.normal(foot)?);
        let bis = n0 + n1;
        let mut x = foot - bis * (sr / (1.0 + n0.dot(n1)));
        let (_, size) = Self::size(&[q0, q1], &[round.radius]);
        let size = size.max(foot.length());
        let mut found = false;
        for _ in 0..STEPS {
            let f = [distance(q0, x) + sr, distance(q1, x) + sr];
            if f[0].abs() + f[1].abs() <= 1e-13 * size {
                found = true;
                break;
            }
            let (g0, g1) = (gradient(q0, x)?, gradient(q1, x)?);
            let (a, b, c, e) = (g0.dot(u), g0.dot(w), g1.dot(u), g1.dot(w));
            let det = a * e - b * c;
            if !(det.abs() > EFF_ZERO) {
                return None;
            }
            let su = (f[0] * e - b * f[1]) / det;
            let sw = (a * f[1] - c * f[0]) / det;
            x = x - u * su - w * sw;
        }
        if !found {
            return None;
        }
        // the distances' gradients, the normals at the feet (not the implicit forms' there)
        let (g0, g1) = (gradient(q0, x)?, gradient(q1, x)?);
        let path = g0.cross(g1).normalized()?.as_vec();
        let path = if path.dot(along) < 0.0 { -path } else { path };
        // the round's end is this ball's arc only where its path runs along the edge
        if !(round.radius * path.cross(along).length() <= tol) {
            return None;
        }
        let feet = [x + g0 * sr, x + g1 * sr];
        let rail = |q: &Quadric| -> Option<Vec3> {
            let turn = hessian_times(q, x, path)?;
            Some((path + turn * sr).normalized()?.as_vec())
        };
        Some((x, along, feet, [rail(q0)?, rail(q1)?], (t, j.point)))
    }
}

/// The far end's claim on round `e`'s edge from the vertex `v` (module docs): the setback
/// asked at the far vertex, else the far corner's least along the edge, where its rounds'
/// rails cut `e`'s round (zero where it has none).
fn claim(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    e: EdgeId,
    far: VertexId,
) -> Claim {
    if let Some(d) = opts.asked(e, far) {
        return Claim::Asked(d.mm());
    }
    let Some(c) = plan.corners().iter().find(|c| c.vertex() == far) else {
        return Claim::Cut(0.0);
    };
    let tol = body.resolution().approx().mm();
    let least_of = |r: Ring| {
        r.least(tol).and_then(|l| {
            let k = r.rounds.iter().position(|x| x.edge == e)?;
            l.get(k).copied()
        })
    };
    let cut = match ring(body, plan, asks, c) {
        Some(r) => least_of(r).unwrap_or(0.0),
        None => match clearing(body, plan, asks, c.blended(), e, far) {
            Ok(c) => c.least,
            // a far corner beside a curved face with an edge left sharp (a mitre's): where
            // its rounds' rails cut this round, as the pin's rail reach (#13647)
            Err(_) => far_ring(body, plan, asks, c)
                .and_then(least_of)
                .unwrap_or(0.0),
        },
    };
    Claim::Cut(cut)
}

/// The far end's claim on a round's edge ([`claim`]).
#[derive(Debug, Clone, Copy, PartialEq)]
enum Claim {
    /// The setback asked at the far vertex.
    Asked(f64),
    /// How far along the edge from the far vertex the far corner's rounds' rails cut the
    /// round (zero where they do not).
    Cut(f64),
}

impl Claim {
    const fn mm(self) -> f64 {
        match self {
            Self::Asked(d) | Self::Cut(d) => d,
        }
    }

    /// The far cut, zero for an asked setback.
    const fn cut(self) -> f64 {
        match self {
            Self::Asked(_) => 0.0,
            Self::Cut(d) => d,
        }
    }
}

/// The least setbacks of the rounds at `corner` beside curved faces ([`Ring::least`], the
/// pin's `curved_least`), in the order of the corner's rounds: `None` where [`curved_setbacks`]
/// answers `Ok(None)` before its leasts (every face a plane, the corner not in this module's
/// terms, or a crossing not found), the planar closed form answering then.
pub(crate) fn curved_least(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
) -> Option<Vec<f64>> {
    ring(body, plan, asks, corner)?.least(body.resolution().approx().mm())
}

/// The setbacks of the rounds at `corner` beside curved faces (module docs), each with its
/// ball and rails at the setback: `Ok(None)` where every face at the corner is a plane, or
/// the corner is not in this module's terms, or its crossings or centres are not found (the
/// caller's planar setbacks answer then, as before: a face that is not a plane).
///
/// # Errors
///
/// [`SetbackError::TooShort`] for an asked setback under the least;
/// [`SetbackError::TooLong`] for an asked one past its room, or where the default shrunk to
/// the room is under the least (the pin's unasked `fits` false).
pub(crate) fn curved_setbacks(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
) -> Result<Option<CurvedCorner>, SetbackError> {
    let Some(ring) = ring(body, plan, asks, corner) else {
        return Ok(None);
    };
    let tol = body.resolution().approx().mm();
    let Some(least) = ring.least(tol) else {
        return Ok(None);
    };
    let v = corner.vertex();
    let mut ends = Vec::with_capacity(ring.rounds.len());
    for (round, &least) in ring.rounds.iter().zip(&least) {
        let e = round.edge;
        let r = round.radius;
        let Some(edge) = body.edge(e) else {
            return Ok(None);
        };
        let [a, b] = edge.ends();
        let far = if a == v { b } else { a };
        let Ok(length) = round.curve.length_bracket(round.interval, tol) else {
            return Ok(None);
        };
        let length = length.lower;
        let claim = claim(body, plan, asks, opts, e, far);
        let room = length - claim.mm() - ROOM_MARGIN * crate::chain::accuracy(body, edge);
        let default = (1.5 * r).max(least + 0.25 * r);
        let chosen = match opts.asked(e, v) {
            Some(d) if !(d.mm() >= least * (1.0 - 1e-12)) => {
                return Err(SetbackError::TooShort {
                    edge: e,
                    least: Length::from_mm(least),
                });
            }
            Some(d) if !(d.mm() <= room) => {
                return Err(SetbackError::TooLong {
                    edge: e,
                    largest: Length::from_mm(room),
                });
            }
            Some(d) => d.mm(),
            None => default_within(e, default, room, r, least)?,
        };
        let k = ends.len();
        let Some((centre, along, feet, rails, (t, point))) = ring.end_at(k, chosen, tol) else {
            return Ok(None);
        };
        let [f0, f1] = round.faces;
        let (Some(s0), Some(s1)) = (ring.sides.get(f0), ring.sides.get(f1)) else {
            return Ok(None);
        };
        ends.push(CurvedEnd {
            set: EdgeSetback {
                edge: e,
                least: Length::from_mm(least),
                default: Length::from_mm(default),
                chosen: Length::from_mm(chosen),
                faces: [s0.id, s1.id],
                section: feet.map(|p| ring.at + p),
            },
            radius: r,
            centre: ring.at + centre,
            along,
            rails,
            room,
            cut: claim.cut(),
            run: [round.start(), t],
            point,
        });
    }
    let faces = ring
        .sides
        .iter()
        .map(|s| (s.id, shape_of(&s.form, ring.at)))
        .collect();
    let forms = ring.sides.iter().map(|s| (s.id, s.form)).collect();
    Ok(Some(CurvedCorner {
        ends,
        faces,
        at: ring.at,
        forms,
    }))
}
