// Written for solidcorex. Apache-2.0.
//! The rounded Mixed corner's edges and faces (row `BL65b`; research 80 "`BL65b` as
//! built"): the pin's round path of `calc_mixed_edge_geom` (`blend::blend_corner::mixed`,
//! `chamfer == false`), ported Sampled ([`Owed::MixedCorner`](scx_num::cert::Owed)).
//!
//! **What the pin does.** Each round `B_i` is cut by the other round's rail on `T` swept
//! along `T`'s normal (the trimline, a traced intersection: a parameter curve `pc` on the
//! round's B-spline). `pc` is cut where it crosses the round's knots, the round is composed
//! with it (`c = S(pc)`) and with its cross partial (`ct = S_v(pc)`, the ribbon's field), and
//! the three are made C1 in R^4 together. The wall rail pieces `A–P` and `B–Q`, the seam's
//! lines `V–P` and `V–Q`, and the conic `X–V` in `T` (leaving `X` along the corner's
//! asymptotic direction) close the two faces `L` (`X–A–P–V`) and `U` (`X–V–Q–B`). Each face
//! is the bicubically blended Coons patch in R^4 of its sides' ribbons, the ribbons made
//! first-order and twist compatible across the corners, the field along `X–V` shared by both
//! faces up to its rate `k`.
//!
//! **What scx does.** The same construction on the same algebra (`algebra`, the pin's
//! `mixed/algebra.rs`), with one change of source: the rounds are analytic (a cylinder along
//! a line, a torus about `T`'s normal), so each is written as one exact rational Bezier patch
//! (`u` along the rail, `v` the quarter arc from the rail on `T` to the rail on the wall,
//! end weights 1), and the trimline is traced on it by a one-dimensional root in `u` at
//! each `v` (the swept rail is a plane or a cylinder along `T`'s normal), interpolated by
//! C1 cubic Hermite pieces until their middle points are within `1e-9` of the corner's size
//! of the traced ones. Every later step is the pin's.

use std::sync::Arc;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_make::PatchSide;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::Surface;
use scx_surface::blend::Section;

use super::algebra::{self, Crv, MixedStep, Side, Srf, TwistTerm, V4};
use super::{MixedEdges, MixedError, MixedVertices, chain_into, mixed_vertices, piece, segment};
use crate::Plan;
use crate::plan::Bend;

/// The rounded Mixed corner: its edges (the trimlines as rational B-splines, `A` and `B`
/// moved to their ends), its faces `L` and `U`, and the largest gap of a traced trimline
/// from the true section.
pub(crate) struct Rounded {
    pub(crate) edges: MixedEdges,
    pub(crate) lower: Surface,
    pub(crate) upper: Surface,
    pub(crate) gap: f64,
}

/// Whether both blends at the corner are circular rounds (`Some(true)`), both chamfers
/// (`Some(false)`), or neither (`None`).
pub(crate) fn rounds(plan: &Plan, blends: [EdgeId; 2]) -> Result<Option<bool>, MixedError> {
    let mut kinds = [Section::Chord; 2];
    for (k, &e) in kinds.iter_mut().zip(&blends) {
        let (run, _) =
            crate::runout::run_of(plan, e).ok_or(MixedError::NotClosedForm { edge: e })?;
        *k = run.blend().section();
    }
    Ok(match kinds {
        [Section::Chord, Section::Chord] => Some(false),
        [Section::Circle, Section::Circle] => Some(true),
        _ => None,
    })
}

const fn step(s: MixedStep) -> MixedError {
    MixedError::Round { step: s }
}

/// The round of `e` as one rational Bezier patch: `u` along its rail over `around` the
/// rail parameters of `from` and `to` (both on it), `v` its arc from the rail through `from`
/// (`v = 0`) to the rail through `to` (`v = 1`).
fn round_patch(plan: &Plan, e: EdgeId, from: Point3, to: Point3) -> Result<Srf, MixedError> {
    let refuse = MixedError::NotClosedForm { edge: e };
    let (run, _) = crate::runout::run_of(plan, e).ok_or(refuse)?;
    let surface = run.exact().ok_or(refuse)?.surface();
    // the arc's middle control point and weight in its own plane: centre c, unit ends
    let arc = |c: Point3, ea: Vec3, eb: Vec3, r: f64| -> Result<[V4; 3], MixedError> {
        let cos = ea.dot(eb);
        if cos.is_nan() || cos <= -0.5 {
            return Err(refuse);
        }
        let w = fmath::cos(0.5 * fmath::acos(cos.clamp(-1.0, 1.0)));
        let mid = c + (ea + eb) * (r / (1.0 + cos));
        Ok([
            algebra::point(c + ea * r, 1.0),
            algebra::point(mid, w),
            algebra::point(c + eb * r, 1.0),
        ])
    };
    match surface {
        Surface::Cylinder(cyl) => {
            let f = cyl.frame();
            let (o, z, r) = (f.origin(), f.z().as_vec(), cyl.radius().mm());
            let h = |p: Point3| (p - o).dot(z);
            let radial = |p: Point3| {
                let d = p - o;
                (d - z * d.dot(z)).normalized().map(UnitVec3::as_vec)
            };
            let (ea, eb) = (radial(from).ok_or(refuse)?, radial(to).ok_or(refuse)?);
            let (h0, h1) = (h(from).min(h(to)), h(from).max(h(to)));
            let pad = 0.5 * (h1 - h0) + r;
            let (h0, h1) = (h0 - pad, h1 + pad);
            let mut p = Vec::with_capacity(6);
            for hh in [h0, h1] {
                p.extend(arc(o + z * hh, ea, eb, r)?);
            }
            Ok(Srf {
                du: 1,
                dv: 2,
                ub: vec![h0, h1],
                vb: vec![0.0, 1.0],
                p: vec![p],
            })
        }
        Surface::Torus(t) => {
            let f = t.frame();
            let (o, z) = (f.origin(), f.z().as_vec());
            let (x, y) = (f.x().as_vec(), f.y().as_vec());
            let (big, r) = (t.major().mm(), t.minor().mm());
            // a point's angle about the axis, its distance from it and its height
            let polar = |p: Point3| {
                let d = p - o;
                let (a, b) = (d.dot(x), d.dot(y));
                (fmath::atan2(b, a), (a * a + b * b).sqrt(), d.dot(z))
            };
            let (pa, ra, za) = polar(from);
            let (mut pb, rb, zb) = polar(to);
            let turn = 2.0 * core::f64::consts::PI;
            pb += turn * ((pa - pb) / turn).round();
            // the profile's arc in (distance, height): tube centre (R, 0)
            let ea = Vec3::new((ra - big) / r, (za) / r, 0.0);
            let eb = Vec3::new((rb - big) / r, (zb) / r, 0.0);
            let prof = arc(Point3::new(big, 0.0, 0.0), ea, eb, r)?;
            let (p0, p1) = (pa.min(pb), pa.max(pb));
            let pad = 0.5 * (p1 - p0) + 0.05;
            let (p0, p1) = (p0 - pad, p1 + pad);
            let half = 0.5 * (p1 - p0);
            if !(half > 0.0 && half < 0.25 * turn) {
                return Err(refuse);
            }
            let ch = fmath::cos(half);
            let dir = |ang: f64| x * fmath::cos(ang) + y * fmath::sin(ang);
            let mut p = Vec::with_capacity(9);
            for (ang, scale) in [(p0, 1.0), (p0 + half, ch), (p1, 1.0)] {
                for q in prof {
                    let w = q[3];
                    let (rho, zeta) = (q[0] / w, q[1] / w);
                    let pt = o + dir(ang) * (rho / scale) + z * zeta;
                    p.push(algebra::point(pt, w * scale));
                }
            }
            Ok(Srf {
                du: 2,
                dv: 2,
                ub: vec![p0, p1],
                vb: vec![0.0, 1.0],
                p: vec![p],
            })
        }
        _ => Err(refuse),
    }
}

/// The patch's point at `(u, v)` (one patch).
fn at(s: &Srf, u: f64, v: f64) -> Result<Point3, MixedError> {
    let pts = s.p.first().ok_or(step(MixedStep::Table))?;
    let mut col = Vec::with_capacity(s.du + 1);
    for a in 0..=s.du {
        let row = pts
            .get(a * (s.dv + 1)..(a + 1) * (s.dv + 1))
            .ok_or(step(MixedStep::Table))?;
        let c = Crv {
            brk: s.vb.clone(),
            seg: vec![row.to_vec()],
        };
        col.push(algebra::eval(&c, v).map_err(step)?);
    }
    let c = Crv {
        brk: s.ub.clone(),
        seg: vec![col],
    };
    Ok(algebra::project(algebra::eval(&c, u).map_err(step)?))
}

/// The other blend's rail on `T` swept along `n`, as a signed distance: a line's plane or a
/// circle's cylinder.
fn swept(rail: &Curve, n: Vec3, edge: EdgeId) -> Result<impl Fn(Point3) -> f64, MixedError> {
    let refuse = MixedError::RailNotFlat { edge };
    match rail {
        Curve::Line(l) => {
            let m = l.direction().cross(n).normalized().ok_or(refuse)?.as_vec();
            let o = l.origin();
            Ok(Box::new(move |p: Point3| (p - o).dot(m)) as Box<dyn Fn(Point3) -> f64>)
        }
        Curve::Circle(k) => {
            let (c, r) = (k.frame().origin(), k.radius().mm());
            if k.frame().z().as_vec().cross(n).length() > 1e-9 {
                return Err(refuse);
            }
            Ok(Box::new(move |p: Point3| {
                let d = p - c;
                (d - n * d.dot(n)).length() - r
            }) as Box<dyn Fn(Point3) -> f64>)
        }
        _ => Err(refuse),
    }
}

/// The root in `u` of `g(S(u, v))` on the patch's `u` span: the one sign change among 64
/// samples, refined by the Illinois rule.
fn root_u(s: &Srf, g: &dyn Fn(Point3) -> f64, v: f64) -> Result<f64, MixedError> {
    const N: usize = 64;
    let miss = step(MixedStep::Trimline);
    let (lo, hi) = (*s.ub.first().ok_or(miss)?, *s.ub.last().ok_or(miss)?);
    let f = |u: f64| at(s, u, v).map(g);
    let mut found = None;
    let mut prev = (lo, f(lo)?);
    for i in 1..=N {
        let u = lo + (hi - lo) * (i as f64) / (N as f64);
        let cur = (u, f(u)?);
        if prev.1 == 0.0 {
            if found.is_some() {
                return Err(miss);
            }
            found = Some((prev.0, prev.0, 0.0, 0.0));
        } else if prev.1 * cur.1 < 0.0 {
            if found.is_some() {
                return Err(miss);
            }
            found = Some((prev.0, cur.0, prev.1, cur.1));
        }
        prev = cur;
    }
    let (mut a, mut b, mut fa, mut fb) = found.ok_or(miss)?;
    if fa == 0.0 {
        return Ok(a);
    }
    let mut side = 0;
    for _ in 0..200 {
        let c = (a * fb - b * fa) / (fb - fa);
        let fc = f(c)?;
        if fc == 0.0 || (b - a).abs() <= 1e-15 * (1.0 + a.abs().max(b.abs())) {
            return Ok(c);
        }
        if fc * fb < 0.0 {
            a = b;
            fa = fb;
            side = 0;
        } else {
            if side == 1 {
                fa *= 0.5;
            }
            side = 1;
        }
        b = c;
        fb = fc;
    }
    Ok(b)
}

/// The trimline on `s` (`v` from 0 to 1, `u` the root at each `v`) as C1 cubic Hermite
/// pieces in `(u, v)` by its chord length, normalized to `[0, 1]` (the pin's tracer's
/// parameter is near it; by `v` instead the masses moved further from the pin's), refined
/// until each piece's middle is within `zone` of the wall; and the largest such gap.
fn trace(s: &Srf, g: &dyn Fn(Point3) -> f64, zone: f64) -> Result<(Crv, f64), MixedError> {
    let miss = step(MixedStep::Trimline);
    let span = s.ub.last().ok_or(miss)? - s.ub.first().ok_or(miss)?;
    let (hu, hv) = (1e-6 * span, 1e-6);
    let slope = |u: f64, v: f64| -> Result<f64, MixedError> {
        let gu = g(at(s, u + hu, v)?) - g(at(s, u - hu, v)?);
        let gv = g(at(s, u, v + hv)?) - g(at(s, u, v - hv)?);
        let du = -(gv / hv) / (gu / hu);
        if du.is_finite() { Ok(du) } else { Err(miss) }
    };
    let mut n = 8;
    while n <= 1024 {
        // (parameter, u, v, du/dparam, dv/dparam)
        let mut knots = Vec::with_capacity(n + 1);
        let mut len = 0.0_f64;
        let mut last: Option<Point3> = None;
        for i in 0..=n {
            let v = i as f64 / n as f64;
            let u = root_u(s, g, v)?;
            let du = slope(u, v)?;
            let p = at(s, u, v)?;
            if let Some(q) = last {
                len += p.distance(q);
            }
            last = Some(p);
            // the curve's speed in v
            let sp = at(s, u + du * hv, v + hv)?.distance(at(s, u - du * hv, v - hv)?) / (2.0 * hv);
            knots.push((len, u, v, du, sp));
        }
        let total = len;
        if total.is_nan() || total <= 0.0 {
            return Err(miss);
        }
        let knots: Vec<(f64, f64, f64, f64, f64)> = knots
            .into_iter()
            .map(|(l, u, v, du, sp)| {
                // dv/ds with s the normalized length
                let dv = total / sp;
                (l / total, u, v, du * dv, dv)
            })
            .collect();
        let mut c = Crv::default();
        let mut gap = 0.0_f64;
        for w in knots.windows(2) {
            let &[(t0, u0, v0, a0, b0), (t1, u1, v1, a1, b1)] = w else {
                return Err(miss);
            };
            let h = t1 - t0;
            if h.is_nan() || h <= 0.0 {
                return Err(miss);
            }
            let seg = vec![
                [u0, v0, 0.0, 1.0],
                [u0 + a0 * h / 3.0, v0 + b0 * h / 3.0, 0.0, 1.0],
                [u1 - a1 * h / 3.0, v1 - b1 * h / 3.0, 0.0, 1.0],
                [u1, v1, 0.0, 1.0],
            ];
            let piece = Crv {
                brk: vec![t0, t1],
                seg: vec![seg.clone()],
            };
            let q = algebra::eval(&piece, 0.5 * (t0 + t1)).map_err(step)?;
            gap = gap.max(g(at(s, q[0], q[1])?).abs());
            if c.brk.is_empty() {
                c.brk.push(t0);
            }
            c.brk.push(t1);
            c.seg.push(seg);
        }
        if gap <= zone {
            return Ok((c, gap));
        }
        n *= 2;
    }
    Err(miss)
}

/// A line or a circle's arc of less than half a turn, over `[t0, t1]` from `t0`, as a
/// piecewise Bezier on `[0, 1]`.
fn crv_of(curve: &Curve, t0: f64, t1: f64, edge: EdgeId) -> Result<Crv, MixedError> {
    let refuse = MixedError::NotClosedForm { edge };
    let (p0, p2) = (curve.point(t0), curve.point(t1));
    let seg = match curve {
        Curve::Line(_) => vec![algebra::point(p0, 1.0), algebra::point(p2, 1.0)],
        Curve::Circle(k) => {
            let (c, r) = (k.frame().origin(), k.radius().mm());
            let (ea, eb) = ((p0 - c) * (1.0 / r), (p2 - c) * (1.0 / r));
            let cos = ea.dot(eb);
            if cos.is_nan() || cos <= -0.5 {
                return Err(refuse);
            }
            let w = fmath::cos(0.5 * fmath::acos(cos.clamp(-1.0, 1.0)));
            let mid = c + (ea + eb) * (r / (1.0 + cos));
            // the short arc must be the piece's
            let m = curve.point(0.5 * (t0 + t1));
            let arc_mid = c + (ea + eb).normalized().ok_or(refuse)?.as_vec() * r;
            if m.distance(arc_mid) > 1e-6 * r {
                return Err(refuse);
            }
            vec![
                algebra::point(p0, 1.0),
                algebra::point(mid, w),
                algebra::point(p2, 1.0),
            ]
        }
        _ => return Err(refuse),
    };
    Ok(Crv {
        brk: vec![0.0, 1.0],
        seg: vec![seg],
    })
}

/// A piecewise Bezier as a rational B-spline curve on its breaks.
fn to_curve(c: &Crv) -> Result<NurbsCurve<3>, MixedError> {
    let bad = step(MixedStep::Table);
    let p = c.deg().ok_or(bad)?;
    let mut pts = Vec::new();
    let mut w = Vec::new();
    for (s, seg) in c.seg.iter().enumerate() {
        for q in seg.iter().skip(usize::from(s != 0)) {
            if q[3].is_nan() || q[3] <= 0.0 {
                return Err(step(MixedStep::FaceWeightNotPositive));
            }
            pts.push([q[0] / q[3], q[1] / q[3], q[2] / q[3]]);
            w.push(q[3]);
        }
    }
    let mut k = Vec::new();
    for (i, &b) in c.brk.iter().enumerate() {
        let m = if i == 0 || i + 1 == c.brk.len() {
            p + 1
        } else {
            p
        };
        k.extend(std::iter::repeat_n(b, m));
    }
    let kv = KnotVector::new(p, k).map_err(|_| bad)?;
    let rational = w.iter().any(|&x| x != 1.0);
    NurbsCurve::new(kv, pts, rational.then_some(w)).map_err(|_| bad)
}

fn v3(q: V4) -> Vec3 {
    Vec3::new(q[0], q[1], q[2])
}

/// The unit direction a curve leaves its start in.
fn start_dir(c: &Crv) -> Result<Vec3, MixedError> {
    let p = algebra::eval(c, 0.0).map_err(step)?;
    let d = algebra::crv_deriv_at(c, 0.0, 1).map_err(step)?;
    let x = algebra::project(p);
    let t = Vec3::new(
        (d[0] - x.x * d[3]) / p[3],
        (d[1] - x.y * d[3]) / p[3],
        (d[2] - x.z * d[3]) / p[3],
    );
    t.normalized()
        .map(UnitVec3::as_vec)
        .ok_or(step(MixedStep::TrimlineStalls))
}

/// The unit normal of face `f` (the wall of `edge`'s blend) at its point nearest `p`.
fn normal_at(body: &Brep, f: FaceId, p: Point3, edge: EdgeId) -> Result<Vec3, MixedError> {
    let refuse = MixedError::NotClosedForm { edge };
    let s = body.face(f).ok_or(refuse)?.surface();
    let foot = s
        .invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
        .map_err(|_| refuse)?;
    let at = foot.foot().at;
    s.normal(at, [scx_nurbs::Approach::Above; 2])
        .map(UnitVec3::as_vec)
        .ok_or(refuse)
}

/// The concave blend's edge, a circle about `T`'s normal: its centre.
fn concave_centre(body: &Brep, plan: &Plan, m: &MixedVertices) -> Result<Point3, MixedError> {
    let bend = |e: EdgeId| {
        plan.chains()
            .iter()
            .find(|c| c.chain().links().iter().any(|l| l.edge() == e))
            .map(crate::plan::Planned::bend)
    };
    let concave = m
        .blends
        .into_iter()
        .find(|&e| bend(e) == Some(Bend::Concave))
        .ok_or(MixedError::NotMixed { vertex: m.vertex })?;
    let e = body
        .edge(concave)
        .ok_or(MixedError::NotMixed { vertex: m.vertex })?;
    match e.shape() {
        EdgeShape::Curve {
            curve: Curve::Circle(k),
            ..
        } => Ok(k.frame().origin()),
        _ => Err(step(MixedStep::ConcaveEdgeStraight)),
    }
}

/// The rounded Mixed corner at `vertex` (module docs), within `tolerance`.
#[allow(clippy::too_many_lines)]
pub(crate) fn rounded(
    body: &Brep,
    plan: &Plan,
    vertex: scx_brep::VertexId,
    tolerance: Length,
) -> Result<Rounded, MixedError> {
    let mut m = mixed_vertices(body, plan, vertex, tolerance)?;
    let tol = tolerance.mm();
    let Some(Surface::Plane(plane)) = super::surface(body, m.top) else {
        return Err(MixedError::NoPlaneTop);
    };
    let normal = plane.frame().z().as_vec();
    let [e1, e2] = m.blends;
    let rails = [
        super::rails(plan, e1, m.top, tol)?,
        super::rails(plan, e2, m.top, tol)?,
    ];
    let (sx, sv) = (m.x, m.v);
    let size = 1.0 + sx.x.abs().max(sx.y.abs()).max(sx.z.abs()) + sv.distance(sx);
    let chain = chain_into(body, plan, &m)?;
    let seam_dir = super::seam_direction(body, m.seam, m.vertex, normal, tol)?;
    let convex_dir = chain;
    let omega = normal;
    let o = concave_centre(body, plan, &m)?;

    // the trimlines
    let one =
        |edge: EdgeId, other: &super::Rails, to: Point3| -> Result<(Crv, Crv, f64), MixedError> {
            let srf = round_patch(plan, edge, sx, to)?;
            let g = swept(&other.top.0, normal, other.edge)?;
            let (mut pc, gap) = trace(&srf, &g, 1e-9 * size)?;
            let cut = algebra::compose(&srf, &pc).map_err(step)?;
            pc = algebra::refine(&pc, &cut.brk).map_err(step)?;
            let mut c = algebra::compose(&srf, &pc).map_err(step)?;
            let mut ct =
                algebra::compose(&algebra::srf_deriv_v(&srf).map_err(step)?, &pc).map_err(step)?;
            ct = algebra::elevate(&ct, c.deg().ok_or(step(MixedStep::Table))?).map_err(step)?;
            algebra::c1(&mut c, &mut [&mut pc, &mut ct]).map_err(step)?;
            Ok((algebra::unit_weights(&c).map_err(step)?, ct, gap))
        };
    let (trim0, trim_t0, gap0) = one(m.blends[0], &rails[1], m.a)?;
    let (trim1, trim_t1, gap1) = one(m.blends[1], &rails[0], m.b)?;
    let gap = gap0.max(gap1);
    let mid = algebra::eval(&trim0, 0.5).map_err(step)?;
    let out_sign = if (algebra::project(mid) - sx).dot(normal) < 0.0 {
        1.0
    } else {
        -1.0
    };
    let trim = [trim0, trim1];
    let trim_t = [trim_t0, trim_t1];
    let s_out = normal * out_sign;
    m.a = algebra::project(algebra::eval(&trim[0], 1.0).map_err(step)?);
    m.b = algebra::project(algebra::eval(&trim[1], 1.0).map_err(step)?);
    let (sa, sb, sp, sq) = (m.a, m.b, m.p, m.q);

    // the wall rail pieces A–P and B–Q, closed form
    let walls = [
        piece(&rails[0].on_wall, e1, [sa, sp], tol)?,
        piece(&rails[1].on_wall, e2, [sb, sq], tol)?,
    ];
    let [w0, w1] = &walls;
    let wall_crv = |w: &PatchSide, edge: EdgeId, from: Point3| -> Result<Crv, MixedError> {
        let (lo, hi) = (w.interval.min(), w.interval.max());
        let (t0, t1) = if w.curve.point(lo).distance(from) <= w.curve.point(hi).distance(from) {
            (lo, hi)
        } else {
            (hi, lo)
        };
        let mut c = crv_of(&w.curve, t0, t1, edge)?;
        algebra::c1(&mut c, &mut []).map_err(step)?;
        let mut c = algebra::unit_weights(&c).map_err(step)?;
        if let Some(q) = c.seg.first_mut().and_then(|s| s.first_mut()) {
            *q = algebra::point(from, 1.0);
        }
        Ok(c)
    };
    let ap = wall_crv(w0, m.blends[0], sa)?;
    let bq = wall_crv(w1, m.blends[1], sb)?;
    let line = |from: Point3, to: Point3| Crv {
        brk: vec![0.0, 1.0],
        seg: vec![vec![algebra::point(from, 1.0), algebra::point(to, 1.0)]],
    };
    let vp = line(sv, sp);
    let vq = line(sv, sq);

    // X–V: leaves X along an asymptotic direction of the corner's shape at X
    let (xv, xvq) = {
        let at_x = |t: &Crv| -> Result<(f64, Vec3), MixedError> {
            let c = algebra::eval(t, 0.0).map_err(step)?;
            let c1 = algebra::crv_deriv_at(t, 0.0, 1).map_err(step)?;
            let c2 = algebra::crv_deriv_at(t, 0.0, 2).map_err(step)?;
            let pp = Vec3::new(c[0] / c[3], c[1] / c[3], c[2] / c[3]);
            let p1 = Vec3::new(
                (c1[0] - pp.x * c1[3]) / c[3],
                (c1[1] - pp.y * c1[3]) / c[3],
                (c1[2] - pp.z * c1[3]) / c[3],
            );
            let p2 = Vec3::new(
                (c2[0] - 2.0 * p1.x * c1[3] - pp.x * c2[3]) / c[3],
                (c2[1] - 2.0 * p1.y * c1[3] - pp.y * c2[3]) / c[3],
                (c2[2] - 2.0 * p1.z * c1[3] - pp.z * c2[3]) / c[3],
            );
            let speed2 = p1.dot(p1);
            if speed2.is_nan() || speed2 <= f64::EPSILON {
                return Err(step(MixedStep::TrimlineStalls));
            }
            let e = (p1 - s_out * p1.dot(s_out))
                .normalized()
                .ok_or(step(MixedStep::TrimlineStalls))?
                .as_vec();
            Ok((p2.dot(s_out) / speed2, e))
        };
        let [(k0, e0), (k1, e1)] = [at_x(&trim[0])?, at_x(&trim[1])?];
        let (ks, es) = ([k0, k1], [e0, e1]);
        let d = (convex_dir - s_out * convex_dir.dot(s_out))
            .normalized()
            .ok_or(step(MixedStep::TrimlineAlongConvexEdge))?
            .as_vec();
        let d12 = es[0].dot(d);
        let r1 = es[1].dot(es[0]);
        let r2 = es[1].dot(d);
        let det = 1.0 - d12 * d12;
        if det.is_nan() || det.abs() <= f64::EPSILON {
            return Err(step(MixedStep::TrimlineAlongConvexEdge));
        }
        let lambda = (r1 - r2 * d12) / det;
        let (ii11, ii22, ii12) = (ks[0], ks[1], lambda * ks[0]);
        let disc = ii12 * ii12 - ii11 * ii22;
        let mut k_best = -1.0;
        if disc >= 0.0 && ii22.abs() > f64::EPSILON {
            for sgn in [-1.0, 1.0] {
                let kk = (-ii12 + sgn * disc.sqrt()) / ii22;
                if kk > 0.0 && (k_best < 0.0 || kk < k_best) {
                    k_best = kk;
                }
            }
        }
        if k_best <= 0.0 {
            return Err(step(MixedStep::NoAsymptoticDirection));
        }
        let miss = MixedError::InflectionTangentsMiss;
        let dir_x = (es[0] + es[1] * k_best).normalized().ok_or(miss)?.as_vec();
        let dir_v = (chain - s_out * chain.dot(s_out))
            .normalized()
            .ok_or(miss)?
            .as_vec();
        let dd = sv - sx;
        let a12 = dir_x.dot(dir_v);
        let det = 1.0 - a12 * a12;
        if det.is_nan() || det.abs() <= f64::EPSILON {
            return Err(step(MixedStep::InflectionTangentsParallel));
        }
        let (b1, b2) = (dir_x.dot(dd), dir_v.dot(dd));
        let s = (b1 - b2 * a12) / det;
        let t = (b2 - a12 * b1) / det;
        if s.is_nan() || s <= 0.0 || t.is_nan() || t <= 0.0 {
            return Err(miss);
        }
        let si = sx + dir_x * s;
        let w = fmath::cos(0.5 * fmath::acos(a12.clamp(-1.0, 1.0)));
        let xvq = Crv {
            brk: vec![0.0, 1.0],
            seg: vec![vec![
                algebra::point(sx, 1.0),
                algebra::point(si, w),
                algebra::point(sv, 1.0),
            ]],
        };
        (algebra::unit_weights(&xvq).map_err(step)?, xvq)
    };

    // the transversal fields
    let circumferential = move |c: V4| {
        let r = Vec3::new(c[0] - c[3] * o.x, c[1] - c[3] * o.y, c[2] - c[3] * o.z);
        algebra::dir(omega.cross(r))
    };
    let (ma, mb, rho) = {
        let rad = (sq - o) - omega * (sq - o).dot(omega);
        let rho = rad.length();
        let rad = rad
            .normalized()
            .ok_or(step(MixedStep::ConcaveEdgeStraight))?
            .as_vec();
        let n = normal_at(body, m.walls[1], sq, m.blends[1])?;
        let meridian = n
            .cross(omega.cross(rad))
            .normalized()
            .ok_or(step(MixedStep::SideLeavesTangentPlane))?
            .as_vec();
        (meridian.dot(omega), meridian.dot(rad), rho)
    };
    let meridian = move |c: V4| {
        let mut r = Vec3::new(c[0] - c[3] * o.x, c[1] - c[3] * o.y, c[2] - c[3] * o.z);
        r = r - omega * r.dot(omega);
        algebra::dir(omega * (ma * c[3]) + r * (mb / rho))
    };
    let f1n = normal_at(body, m.walls[0], sa, m.blends[0])?;

    let mut sides: [Side; 8] = Default::default();
    let set = |sides: &mut [Side; 8], i: usize, c: Crv, dir: Option<Crv>| {
        if let Some(s) = sides.get_mut(i) {
            s.c = c;
            if let Some(d) = dir {
                s.dir = d;
            } else {
                s.shared = true;
            }
        }
    };
    set(
        &mut sides,
        0,
        trim[0].clone(),
        Some(algebra::constant(algebra::dir(convex_dir))),
    );
    set(
        &mut sides,
        1,
        vp,
        Some(algebra::constant(algebra::dir(chain))),
    );
    set(&mut sides, 2, xv.clone(), None);
    set(&mut sides, 3, ap.clone(), Some(Crv::default()));
    set(&mut sides, 4, xv, None);
    set(&mut sides, 5, bq.clone(), Some(algebra::map(&bq, meridian)));
    set(
        &mut sides,
        6,
        trim[1].clone(),
        Some(algebra::map(&trim[1], circumferential)),
    );
    set(
        &mut sides,
        7,
        vq,
        Some(algebra::constant(algebra::dir(chain))),
    );
    for (i, t) in [
        (0, trim_t[0].clone()),
        (6, trim_t[1].clone()),
        (5, algebra::map(&bq, circumferential)),
    ] {
        if let Some(s) = sides.get_mut(i) {
            s.t = t;
            s.has_t = true;
        }
    }
    {
        let d = start_dir(&ap)?;
        sides[3].dir = algebra::constant(algebra::dir(f1n.cross(d)));
    }
    let (m_a, m_b) = {
        let mut nw = normal.cross(chain);
        if nw.dot(sx - sv) < 0.0 {
            nw = -nw;
        }
        let nw = nw
            .normalized()
            .ok_or(step(MixedStep::TrimlineAlongConvexEdge))?
            .as_vec();
        let qc = &xvq;
        let dist = algebra::map(qc, |q| {
            [
                nw.x * (q[0] - q[3] * sv.x)
                    + nw.y * (q[1] - q[3] * sv.y)
                    + nw.z * (q[2] - q[3] * sv.z),
                0.0,
                0.0,
                0.0,
            ]
        });
        let w = algebra::map(qc, |q| [q[3], 0.0, 0.0, 0.0]);
        let dq = algebra::deriv(qc).map_err(step)?;
        let dw = algebra::map(&dq, |q| [q[3], 0.0, 0.0, 0.0]);
        let tt = algebra::sum(
            &algebra::times(&w, &dq).map_err(step)?,
            &algebra::times(&dw, qc).map_err(step)?,
            1.0,
            -1.0,
        )
        .map_err(step)?;
        let nt = algebra::map(&tt, |q| {
            let v = normal.cross(Vec3::new(q[0], q[1], q[2]));
            [v.x, v.y, v.z, 0.0]
        });
        let mut m_a = algebra::times(&dist, &nt).map_err(step)?;
        let lin = Crv {
            brk: vec![0.0, 1.0],
            seg: vec![vec![[0.0, 0.0, 0.0, 0.0], [1.0, 0.0, 0.0, 0.0]]],
        };
        let sc = algebra::times(&lin, &algebra::times(&w, &w).map_err(step)?).map_err(step)?;
        let up = seam_dir * if seam_dir.dot(s_out) < 0.0 { -1.0 } else { 1.0 };
        let m_b = algebra::map(&sc, |q| [q[0] * up.x, q[0] * up.y, q[0] * up.z, 0.0]);
        let e2 = start_dir(&trim[1])?;
        let a0 = algebra::eval(&m_a, 0.0).map_err(step)?;
        if v3(a0).dot(e2) < 0.0 {
            m_a = algebra::map(&m_a, |q| algebra::mul(q, -1.0));
        }
        for i in [2, 4] {
            let s = sides.get_mut(i).ok_or(step(MixedStep::Table))?;
            s.dir_val[0] = algebra::eval(&m_a, 0.0).map_err(step)?;
            s.dir_der[0] = algebra::crv_deriv_at(&m_a, 0.0, 1).map_err(step)?;
            s.dir_k[0] = algebra::crv_deriv_at(&m_b, 0.0, 1).map_err(step)?;
            s.dir_val[1] = algebra::eval(&m_b, 1.0).map_err(step)?;
            s.dir_der[1] = algebra::crv_deriv_at(&m_b, 1.0, 1).map_err(step)?;
            s.dir_k[1] = V4::default();
        }
        (m_a, m_b)
    };
    for s in &mut sides {
        if !s.shared {
            algebra::side_ends(s).map_err(step)?;
        }
    }
    // first order: each ribbon's end = the adjacent side's tangent there
    for f in 0..2 {
        let o = 4 * f;
        for (s, e, from, at) in [
            (0, 0, 2, 0.0),
            (0, 1, 3, 0.0),
            (1, 0, 2, 1.0),
            (1, 1, 3, 1.0),
            (2, 0, 0, 0.0),
            (2, 1, 1, 0.0),
            (3, 0, 0, 1.0),
            (3, 1, 1, 1.0),
        ] {
            let table = step(MixedStep::Table);
            let target =
                algebra::crv_deriv_at(&sides.get(o + from).ok_or(table)?.c, at, 1).map_err(step)?;
            algebra::first_order(sides.get_mut(o + s).ok_or(table)?, e, target, size)
                .map_err(step)?;
        }
    }
    let term = |side: usize, e: usize, sign: f64| TwistTerm { side, e, sign };
    let k_rate = algebra::twists(
        &mut sides,
        &[
            [term(0, 0, 1.0), term(2, 0, -1.0)],
            [term(4, 0, 1.0), term(6, 0, -1.0)],
            [term(1, 0, 1.0), term(2, 1, -1.0)],
            [term(4, 1, 1.0), term(7, 0, -1.0)],
        ],
        size,
        true,
    )
    .map_err(step)?;
    for eq in [
        [term(0, 1, 1.0), term(3, 0, -1.0)],
        [term(1, 1, 1.0), term(3, 1, -1.0)],
        [term(5, 0, 1.0), term(6, 1, -1.0)],
        [term(5, 1, 1.0), term(7, 1, -1.0)],
    ] {
        algebra::twists(&mut sides, &[eq], size, false).map_err(step)?;
    }
    if k_rate.is_nan() || k_rate <= 0.0 {
        return Err(step(MixedStep::TangentPlaneTurns));
    }
    for i in [2, 4] {
        let s = sides.get_mut(i).ok_or(step(MixedStep::Table))?;
        s.val[1][2] /= k_rate;
        s.der[1][2] /= k_rate;
    }
    let shared_dir = algebra::sum(&m_a, &m_b, 1.0, k_rate).map_err(step)?;
    for i in [2, 4] {
        sides.get_mut(i).ok_or(step(MixedStep::Table))?.dir = shared_dir.clone();
    }

    // the faces, each turned so its normal leaves the material (out of T at X)
    let mut faces = Vec::with_capacity(2);
    for f in 0..2 {
        let o = 4 * f;
        let Some([s0, s1, s2, s3]) = sides.get(o..o + 4) else {
            return Err(step(MixedStep::Table));
        };
        let mut srf = algebra::coons(s0, s1, s2, s3).map_err(step)?;
        let p0 = algebra::project(algebra::eval(&s0.c, 0.0).map_err(step)?);
        let dir_of = |c: &Crv| -> Result<Vec3, MixedError> {
            let t = algebra::crv_deriv_at(c, 0.0, 1).map_err(step)?;
            let pp = algebra::eval(c, 0.0).map_err(step)?;
            Ok(Vec3::new(
                (t[0] - p0.x * t[3]) / pp[3],
                (t[1] - p0.y * t[3]) / pp[3],
                (t[2] - p0.z * t[3]) / pp[3],
            ))
        };
        if dir_of(&s0.c)?.cross(dir_of(&s2.c)?).dot(s_out) < 0.0 {
            srf = algebra::srf_transpose(&srf).map_err(step)?;
        }
        let patch = algebra::srf_to_bspline(&srf).map_err(step)?;
        faces.push(Surface::Nurbs(Arc::new(patch)));
    }
    let [lower, upper]: [Surface; 2] = faces.try_into().map_err(|_| step(MixedStep::Table))?;

    let unit = Extent1d::new(0.0, 1.0).ok_or(step(MixedStep::Table))?;
    let side = |c: &Crv| -> Result<PatchSide, MixedError> {
        Ok(PatchSide::new(Curve::Nurbs(Arc::new(to_curve(c)?)), unit))
    };
    let edges = MixedEdges {
        corner: m,
        trims: [side(&trim[0])?, side(&trim[1])?],
        walls,
        seam: [segment(sp, sv, m.seam)?, segment(sv, sq, m.seam)?],
        inflection: side(&xvq)?,
    };
    Ok(Rounded {
        edges,
        lower,
        upper,
        gap,
    })
}
