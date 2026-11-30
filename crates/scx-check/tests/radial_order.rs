// Written for solidcorex. Apache-2.0.
//! Radial order along the whole edge (research 74 §3.3, `CF2c`).
//!
//! Valid bodies keep their order everywhere: the fins of a box, the seams of a cylinder,
//! cone and sphere (the last two ending where the surface is degenerate), a torus, the
//! three- and four-fin edges of the stack, checkerboard and touching blocks, a T-shaped
//! extrusion with its concave edges, and NURBS twins of a few.
//!
//! **The swap.** Two planar faces meeting along a straight edge are rewritten as NURBS
//! surfaces that are the plane plus a bump `w = c g(s) h(t)` along the plane's normal, in the
//! face's own uv (so the boundary, and every pcurve, is unchanged): `s` runs along the
//! edge, `t` across it from the edge, `g(s) = s^2 (1 - s)^2 (s - A)` and `h(t) = t (1 - t)^2`.
//! Only the edge is tilted (`w` and its first partials vanish on the other three sides);
//! the face leaves it at `atan(K |g(s)|)` from the plane, toward the other face where
//! `g < 0`. Two faces that met at a right angle then part by `90° - 2 atan(K |g|)`, which is
//! zero exactly where `K |g(s)| = 1`: two roots on `(0, A)`, the truth the bracket must hold.
//! At the middle `K |g| < 1`, so `Draft::finish`, reading the order there, accepts it.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::expect_used
)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, UseGeom};
use scx_check::{
    Breach, Contacts, ContractError, Finding, Findings, Scope, Undecided, check, contract,
};
use scx_num::budget::Stop;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;
use scx_testkit::bodies::made::{Region, Segment, Span, extrude};
use scx_testkit::bodies::{Kind, generate};

/// `g`'s root inside the edge.
const A: f64 = 0.6;
/// The tilt's scale: `K max |g| > 1` on `(0, A)` and `K |g(1/2)| < 1`.
const K: f64 = 110.0;

fn finish(d: scx_brep::Draft) -> Brep {
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

fn found(b: &Brep, scope: Scope) -> Findings {
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new();
    let stop = Stop::new();
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    check(b, &mut cx, scope).unwrap()
}

fn radial_contract(b: &Brep) -> Result<(), ContractError> {
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new();
    let stop = Stop::new();
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    contract(b, &mut cx, Contacts::Radial).map(|_| ())
}

fn order_findings(f: &Findings) -> Vec<Finding> {
    f.list
        .iter()
        .filter(|x| matches!(x, Finding::RadialOrder { .. }))
        .copied()
        .collect()
}

fn order_undecided(f: &Findings) -> Vec<Undecided> {
    f.undecided
        .iter()
        .filter(|x| matches!(x, Undecided::RadialOrder { .. }))
        .copied()
        .collect()
}

fn kind(k: Kind, seed: u64, size: usize) -> Brep {
    finish(generate(k, seed, size).unwrap().draft)
}

/// `x`, or `to` when it is a rounding off it.
fn snap(x: f64, to: f64) -> f64 {
    if (x - to).abs() < 1e-12 { to } else { x }
}

/// `body` with every face rewritten as the NURBS image of its surface over the face's uv
/// box, in the same uv (CF4's twin).
fn twin(body: &Brep) -> Brep {
    let swaps: Vec<(FaceId, Surface)> = body
        .faces()
        .map(|f| {
            let b = f.uv_box().expect("a uv box");
            let over = Extent2d::from_bounds(
                snap(b.x_interval().min(), 0.0),
                snap(b.y_interval().min(), 0.0),
                snap(b.x_interval().max(), 1.0),
                snap(b.y_interval().max(), 1.0),
            )
            .expect("a box");
            let image = f.surface().to_nurbs(&over).unwrap();
            (f.id(), Surface::Nurbs(Arc::new(image)))
        })
        .collect();
    let mut draft = body.clone().into_draft();
    for (id, s) in swaps {
        draft.face_mut(id).expect("the face").surface = s;
    }
    finish(draft)
}

/// A T-shaped profile extruded: two of its edges are concave.
fn tee() -> Brep {
    let doc = Document::default();
    let p = |x: f64, y: f64| Point2::new(x, y);
    let pts = [
        p(0.0, 3.0),
        p(0.0, 4.0),
        p(5.0, 4.0),
        p(5.0, 3.0),
        p(3.0, 3.0),
        p(3.0, 0.0),
        p(2.0, 0.0),
        p(2.0, 3.0),
    ];
    let segs: Vec<Segment> = (0..pts.len())
        .map(|i| Segment::line(pts[i], pts[(i + 1) % pts.len()]))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    extrude(
        &region,
        &Frame::WORLD,
        Span::new(Length::from_mm(0.0), Length::from_mm(1.5)),
        &doc,
    )
    .unwrap()
    .body
}

#[test]
fn valid_bodies_keep_their_order_along_every_edge() {
    let mut bodies: Vec<(String, Brep)> = Vec::new();
    for k in [
        Kind::Block,
        Kind::Prism,
        Kind::Cylinder,
        Kind::Cone,
        Kind::Sphere,
        Kind::Torus,
        Kind::Holed,
        Kind::Cavity,
        Kind::Stack,
        Kind::Checker,
        Kind::Touching,
    ] {
        for (seed, size) in [(0, 1), (1, 2), (2, 3)] {
            bodies.push((format!("{k:?} {seed} {size}"), kind(k, seed, size)));
        }
    }
    bodies.push(("tee".into(), tee()));
    for k in [Kind::Block, Kind::Cylinder, Kind::Torus] {
        bodies.push((format!("{k:?} twin"), twin(&kind(k, 0, 2))));
    }
    for (name, b) in &bodies {
        let f = found(b, Scope::Import);
        assert!(order_findings(&f).is_empty(), "{name}: {:?}", f.list);
        assert!(order_undecided(&f).is_empty(), "{name}: {:?}", f.undecided);
    }
}

/// Power coefficients to Bernstein coefficients of degree `n` on `[0, 1]`.
fn bernstein(power: &[f64], n: usize) -> Vec<f64> {
    let choose = |n: usize, k: usize| -> f64 {
        (0..k).fold(1.0, |acc, i| acc * (n - i) as f64 / (i + 1) as f64)
    };
    (0..=n)
        .map(|i| {
            (0..=i)
                .map(|j| choose(i, j) / choose(n, j) * power.get(j).copied().unwrap_or(0.0))
                .sum::<f64>()
        })
        .map(|b: f64| if b.abs() < 1e-12 { 0.0 } else { b })
        .collect()
}

fn g(s: f64) -> f64 {
    s * s * (1.0 - s) * (1.0 - s) * (s - A)
}

/// The two roots of `K |g(s)| = 1` on `(0, A)`, by bisection about `g`'s extreme there.
fn roots() -> [f64; 2] {
    let f = |s: f64| K * g(s).abs() - 1.0;
    // `g' = 0` on (0, A) at the extreme; found by a fine scan (the truth needs no more).
    let peak = (1..1000)
        .map(|i| i as f64 * A / 1000.0)
        .fold(0.0, |b: f64, s| if f(s) > f(b) { s } else { b });
    assert!(f(peak) > 0.0 && f(0.5) < 0.0);
    let solve = |mut lo: f64, mut hi: f64| {
        let up = f(hi) > f(lo);
        for _ in 0..200 {
            let m = 0.5 * (lo + hi);
            if (f(m) > 0.0) == up { hi = m } else { lo = m }
        }
        0.5 * (lo + hi)
    };
    [solve(1e-9, peak), solve(A - 1e-9, peak)]
}

/// The bumped NURBS for planar `face`, tilting it at `edge` toward the point `toward`.
fn bumped(body: &Brep, face: FaceId, edge: EdgeId, toward: Point3) -> Surface {
    let f = body.face(face).unwrap();
    let s = f.surface().clone();
    let bx = f.uv_box().unwrap();
    let (u0, u1) = (bx.x_interval().min(), bx.x_interval().max());
    let (v0, v1) = (bx.y_interval().min(), bx.y_interval().max());
    let e = body.edge(edge).unwrap();
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        panic!("a curve edge");
    };
    let use_ = e.uses().find(|u| u.face().id() == face).unwrap();
    let UseGeom::Pcurve { curve: pc, .. } = use_.geom() else {
        panic!("a pcurve");
    };
    let (q0, q1) = (pc.point(interval.min()), pc.point(interval.max()));
    let close = |a: f64, b: f64| (a - b).abs() < 1e-9;
    // The edge runs along u (v fixed) or along v (u fixed), over the whole side.
    let along_u = close(q0.y, q1.y);
    let (side_lo, side_hi) = if along_u { (u0, u1) } else { (v0, v1) };
    let (a0, a1) = if along_u { (q0.x, q1.x) } else { (q0.y, q1.y) };
    assert!(
        close(a0.min(a1), side_lo) && close(a0.max(a1), side_hi),
        "the edge is the whole side"
    );
    let at_low_side = if along_u {
        close(q0.y, v0)
    } else {
        close(q0.x, u0)
    };
    // `s` increases with the edge's parameter: reversed when the side runs the other way.
    let s_reversed = a0 > a1;
    let mut gb = bernstein(&[0.0, 0.0, -A, 1.0 + 2.0 * A, -2.0 - A, 1.0], 5);
    let mut hb = bernstein(&[0.0, 1.0, -2.0, 1.0], 3);
    if s_reversed {
        gb.reverse();
    }
    if !at_low_side {
        hb.reverse();
    }
    let p = |u: f64, v: f64| s.point(Point2::new(u, v));
    let normal = s
        .normal(Point2::new(u0, v0), [Approach::Above; 2])
        .unwrap()
        .as_vec();
    let across = if along_u {
        (p(u0, v1) - p(u0, v0)).length()
    } else {
        (p(u1, v0) - p(u0, v0)).length()
    };
    let mid = curve.point(0.5 * (interval.min() + interval.max()));
    let into = toward - mid;
    let c = -into.dot(normal).signum() * K * across;
    let (nu, nv) = (6usize, 4usize);
    let (du, dv) = if along_u { (5, 3) } else { (3, 5) };
    let (nu, nv) = if along_u { (nu, nv) } else { (nv, nu) };
    let mut pts = Vec::with_capacity(nu * nv);
    for i in 0..nu {
        for j in 0..nv {
            let u = u0 + (u1 - u0) * i as f64 / (nu - 1) as f64;
            let v = v0 + (v1 - v0) * j as f64 / (nv - 1) as f64;
            let w = if along_u {
                gb[i] * hb[j]
            } else {
                hb[i] * gb[j]
            };
            let q = p(u, v) + normal * (c * w);
            pts.push([q.x, q.y, q.z]);
        }
    }
    let knots = |d: usize, lo: f64, hi: f64| {
        let mut k = vec![lo; d + 1];
        k.extend(vec![hi; d + 1]);
        KnotVector::new(d, k).unwrap()
    };
    let n = NurbsSurface::new(
        knots(du, u0, u1),
        knots(dv, v0, v1),
        Net::new(nu, nv, pts).unwrap(),
        None,
    )
    .unwrap();
    Surface::Nurbs(Arc::new(n))
}

/// The middle of `face`'s uv box, on its surface.
fn centre(body: &Brep, face: FaceId) -> Point3 {
    let f = body.face(face).unwrap();
    let b = f.uv_box().unwrap();
    f.surface().point(Point2::new(
        0.5 * (b.x_interval().min() + b.x_interval().max()),
        0.5 * (b.y_interval().min() + b.y_interval().max()),
    ))
}

/// `body` with the faces of `edge`'s first two fins bumped toward each other.
fn swapped(body: &Brep, edge: EdgeId) -> Brep {
    let e = body.edge(edge).unwrap();
    let faces: Vec<FaceId> = e.fins().map(|f| f.face).take(2).collect();
    let (fa, fb) = (faces[0], faces[1]);
    assert_ne!(fa, fb);
    let sa = bumped(body, fa, edge, centre(body, fb));
    let sb = bumped(body, fb, edge, centre(body, fa));
    let mut d = body.clone().into_draft();
    d.face_mut(fa).unwrap().surface = sa;
    d.face_mut(fb).unwrap().surface = sb;
    finish(d)
}

/// The edge's parameter `t` as `s`, the fraction of the way along the (straight) edge.
fn fraction(body: &Brep, edge: EdgeId, t: f64) -> f64 {
    let EdgeShape::Curve { curve, interval } = body.edge(edge).unwrap().shape() else {
        panic!("a curve edge");
    };
    let (p0, p1) = (curve.point(interval.min()), curve.point(interval.max()));
    let d: Vec3 = p1 - p0;
    (curve.point(t) - p0).dot(d) / d.length_squared()
}

/// The finding's bracket holds a root of `K |g| = 1`, and is narrow.
fn assert_bracketed(body: &Brep, edge: EdgeId, f: &Finding) {
    let Finding::RadialOrder { edge: e, fins, at } = f else {
        panic!("{f:?}");
    };
    assert_eq!(*e, edge);
    assert!(fins.is_some(), "a pair is named");
    let (lo, hi) = (fraction(body, edge, at.lo), fraction(body, edge, at.hi));
    let (lo, hi) = (lo.min(hi), lo.max(hi));
    assert!(hi - lo < 1e-2, "narrow: [{lo}, {hi}]");
    let r = roots();
    assert!(
        r.iter().any(|&x| lo - 1e-9 <= x && x <= hi + 1e-9),
        "[{lo}, {hi}] holds neither root {r:?}"
    );
}

#[test]
fn a_block_whose_faces_cross_mid_edge_is_found() {
    let b = kind(Kind::Block, 0, 1);
    let edge = b
        .edges()
        .find(|e| matches!(e.shape(), EdgeShape::Curve { .. }) && e.fins().len() == 2)
        .unwrap()
        .id();
    let s = swapped(&b, edge);
    let f = found(&s, Scope::Import);
    let list = order_findings(&f);
    assert_eq!(list.len(), 1, "{:?} / {:?}", f.list, f.undecided);
    assert_bracketed(&s, edge, &list[0]);
    // The rest of the body keeps its order.
    assert!(order_undecided(&f).is_empty(), "{:?}", f.undecided);
    // The untouched block is clean of it.
    assert!(order_findings(&found(&b, Scope::Import)).is_empty());
}

/// CK3 with the certificate (74 §3.3): touching blocks whose two consecutive faces at the
/// four-fin edge pass through each other along it are in order at the middle (finish
/// accepts them, as the contract did before `CF2c`) and are refused now, while every valid
/// touching body is still proved; `check` brackets the place.
#[test]
fn contract_refuses_a_radial_edge_that_swaps_along_it() {
    let b = kind(Kind::Touching, 0, 1);
    let edge = b.edges().find(|e| e.fins().len() == 4).unwrap().id();
    assert!(radial_contract(&b).is_ok());
    let s = swapped(&b, edge);
    assert_eq!(
        radial_contract(&s),
        Err(ContractError::Broken(Breach::EdgeNotRadial { edge }))
    );
    let f = found(&s, Scope::Import);
    let list = order_findings(&f);
    assert_eq!(list.len(), 1, "{:?} / {:?}", f.list, f.undecided);
    assert_bracketed(&s, edge, &list[0]);
}
