// Written for solidcorex. Apache-2.0.
//! Silhouettes against their closed forms (research 74 §24, HL1): every curve is checked
//! on its surface with `n · d = 0`, and every piece against the face's own parameter box,
//! never against the pin's output.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::similar_names,
    clippy::many_single_char_names
)]

use std::f64::consts::{FRAC_1_SQRT_2, TAU};
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, Face, FaceRecord, LoopRecord,
    RegionId, ShellId, ShellRecord, UseGeom, VertexId, VertexRecord,
};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_hlr::{
    BadView, Branch, EdgeMeet, Exactness, HlrError, OnFace, Refusal, Silhouette, SilhouetteCurve,
    Silhouettes, Undecided, View, Why, prepare, silhouettes,
};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::invert::Inversion;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;
use scx_testkit::bodies::made::{cone, cut_torus, cylinder, sphere, torus};
use scx_testkit::bodies::{Kind, generate};

// ---- helpers -------------------------------------------------------------------------------

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn frame(o: Point3, z: Vec3, x: Vec3) -> Frame {
    Frame::new(o, z, x).unwrap()
}

/// A tilted frame at `o`.
fn tilted(o: Point3) -> Frame {
    frame(o, v(0.3, -0.5, 0.8), v(1.0, 0.2, 0.1))
}

/// The view along `d`, up the world's z (or x, when `d` is near z).
fn view(d: Vec3) -> View {
    let up = if d.cross(v(0.0, 0.0, 1.0)).length() > 0.1 * d.length() {
        v(0.0, 0.0, 1.0)
    } else {
        v(1.0, 0.0, 0.0)
    };
    View::new(d, up).unwrap()
}

/// Directions in general position, and the axes.
fn directions() -> Vec<Vec3> {
    vec![
        v(1.0, 0.0, 0.0),
        v(0.0, 1.0, 0.0),
        v(0.0, 0.0, 1.0),
        v(1.0, 1.0, 1.0),
        v(1.0, -2.0, 0.5),
        v(-0.3, 0.7, -2.0),
        v(0.05, -0.02, 1.0),
        v(-1.0, 0.4, 0.1),
    ]
}

fn run_on(
    body: &Brep,
    view: &View,
    settings: &Settings,
    stop: &Stop,
) -> Result<Silhouettes, HlrError> {
    let doc = Document::default();
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, settings, &mut scratch, stop, &NoTrace);
    silhouettes(body, view, &mut cx)
}

fn run(body: &Brep, view: &View) -> Silhouettes {
    run_on(body, view, &Settings::new(), &Stop::new()).unwrap()
}

fn finish(d: Draft) -> Brep {
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

fn generated(kind: Kind, seed: u64, size: usize) -> Brep {
    finish(generate(kind, seed, size).unwrap().draft)
}

fn proved(s: &Silhouette) -> &[Extent1d] {
    match &s.on_face {
        OnFace::Proved(p) => p,
        other @ OnFace::Undecided { .. } => panic!("face {:?}: not proved: {other:?}", s.face),
    }
}

fn length(pieces: &[Extent1d]) -> f64 {
    pieces.iter().map(Extent1d::length).sum()
}

fn whole_turn(s: &Silhouette) {
    let p = proved(s);
    assert_eq!(p.len(), 1, "{p:?}");
    assert_eq!((p[0].min(), p[0].max()), (0.0, TAU));
}

fn face_of<'a>(body: &'a Brep, s: &Silhouette) -> Face<'a> {
    body.face(s.face).unwrap()
}

/// The surface normal at `q` on `face`'s surface (closed-form inversion), and how far `q`
/// is from the surface.
fn normal_at(face: Face<'_>, q: Point3) -> (Vec3, f64) {
    let inv = face
        .surface()
        .invert(q, None, None, &mut Budget::unlimited(), &Stop::new())
        .unwrap();
    let f = inv.foot();
    (*face.surface().normal(f.at, ABOVE).unwrap(), f.distance)
}

/// Every piece's points lie on the face's surface with `n · d = 0`, at a few parameters
/// inside it (an end may be a cone's apex, where there is no normal).
fn on_surface_and_normal_to_sight(body: &Brep, s: &Silhouette, view: &View, tol: f64) {
    let face = face_of(body, s);
    for piece in proved(s) {
        for i in 0..8 {
            let t = piece.min() + piece.length() * (f64::from(i) + 0.5) / 8.0;
            let q = s.curve.point(t);
            let (n, dist) = normal_at(face, q);
            assert!(dist <= tol, "off the surface by {dist}");
            assert!(n.dot(*view.d()).abs() <= tol, "n.d = {}", n.dot(*view.d()));
        }
    }
}

/// The midpoint of every piece lies in the face's parameter box (wrapped by a period).
fn midpoints_in_box(body: &Brep, s: &Silhouette) {
    let face = face_of(body, s);
    let uv = face.uv_box().unwrap();
    for piece in proved(s) {
        let q = s.curve.point(piece.mid());
        let inv = face
            .surface()
            .invert(q, None, Some(&uv), &mut Budget::unlimited(), &Stop::new())
            .unwrap();
        assert!(
            matches!(inv, Inversion::Inside(_)),
            "{piece:?} of face {:?}",
            s.face
        );
    }
}

fn axis_distance(q: Point3, f: &Frame) -> (f64, f64) {
    let r = q - f.origin();
    let h = r.dot(*f.z());
    ((r - *f.z() * h).length(), h)
}

// ---- views ---------------------------------------------------------------------------------

#[test]
fn a_view_is_refused_without_directions() {
    let e = |d: Vec3, up: Vec3| View::new(d, up).unwrap_err();
    assert_eq!(
        e(v(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0)),
        HlrError::BadView(BadView::Direction)
    );
    assert_eq!(
        e(v(f64::NAN, 0.0, 1.0), v(0.0, 0.0, 1.0)),
        HlrError::BadView(BadView::Direction)
    );
    assert_eq!(
        e(v(1.0, 0.0, 0.0), v(0.0, 0.0, 0.0)),
        HlrError::BadView(BadView::Up)
    );
    assert_eq!(
        e(v(1.0, 0.0, 0.0), v(-2.0, 0.0, 0.0)),
        HlrError::BadView(BadView::Parallel)
    );
    assert_eq!(
        e(v(1.0, 0.0, 0.0), v(f64::INFINITY, 0.0, 0.0)).kind(),
        ErrorKind::Refused
    );
}

#[test]
fn a_view_is_a_right_handed_frame_into_the_screen() {
    let w = View::new(v(0.0, 0.0, -2.0), v(0.0, 3.0, 0.0)).unwrap();
    // x = d × up = -z × y = x; y = x × d = x × -z = y.
    assert!((*w.x() - v(1.0, 0.0, 0.0)).length() < 1e-15);
    assert!((*w.y() - v(0.0, 1.0, 0.0)).length() < 1e-15);
    assert!((*w.d() - v(0.0, 0.0, -1.0)).length() < 1e-15);
    let s = w.screen(p(3.0, 4.0, 5.0), p(1.0, 1.0, 1.0));
    assert_eq!((s.x, s.y), (2.0, 3.0));
}

// ---- spheres -------------------------------------------------------------------------------

#[test]
fn a_sphere_outline_is_its_great_circle_normal_to_the_view() {
    let doc = Document::default();
    let c = p(1.0, -2.0, 3.0);
    let body = sphere(&tilted(c), mm(2.5), &doc).unwrap().body;
    for d in directions() {
        let w = view(d);
        let got = run(&body, &w);
        assert!(got.unsupported.is_empty());
        assert_eq!(got.curves.len(), 1);
        let s = &got.curves[0];
        assert_eq!(s.accuracy, Exactness::Exact);
        let SilhouetteCurve::Circle(circle) = &s.curve else {
            panic!("{:?}", s.curve)
        };
        assert!((circle.radius().mm() - 2.5).abs() < 1e-15);
        assert!(circle.frame().origin().distance(c) < 1e-15);
        assert!(circle.frame().z().cross(*w.d()).length() < 1e-15);
        whole_turn(s);
        on_surface_and_normal_to_sight(&body, s, &w, 1e-14);
    }
}

#[test]
fn sphere_lunes_share_the_outline_once() {
    for seed in 1..5 {
        let body = generated(Kind::Sphere, seed, 4);
        for d in directions() {
            let w = view(d);
            let got = run(&body, &w);
            assert!(got.unsupported.is_empty());
            let mut total = 0.0;
            for s in &got.curves {
                total += length(proved(s));
                midpoints_in_box(&body, s);
                on_surface_and_normal_to_sight(&body, s, &w, 1e-12);
            }
            assert!((total - TAU).abs() < 1e-12, "seed {seed} {d:?}: {total}");
        }
    }
}

// ---- cylinders and cones -------------------------------------------------------------------

#[test]
fn a_cylinder_has_two_generators_at_its_radius_across_the_view() {
    let doc = Document::default();
    let f = tilted(p(0.5, 0.25, -1.0));
    let (r, h) = (1.5, 4.0);
    let made = cylinder(&f, mm(r), mm(h), &doc).unwrap();
    for d in directions() {
        let w = view(d);
        let got = run(&made.body, &w);
        let across = f.z().cross(*w.d());
        if across.length() < 1e-9 {
            assert!(got.curves.is_empty());
            continue;
        }
        assert_eq!(got.curves.len(), 2, "{d:?}");
        let side = across.normalized().unwrap();
        let mut signs = Vec::new();
        for s in &got.curves {
            assert_eq!(s.face, made.faces.wall);
            let SilhouetteCurve::Line(line) = &s.curve else {
                panic!("{:?}", s.curve)
            };
            let pieces = proved(s);
            assert_eq!(pieces.len(), 1);
            assert!(pieces[0].min().abs() < 1e-12 && (pieces[0].max() - h).abs() < 1e-12);
            for t in [0.0, 1.0, h] {
                let (rho, z) = axis_distance(line.point(t), &f);
                assert!((rho - r).abs() < 1e-12 && (z - t).abs() < 1e-12);
            }
            let off = (line.origin() - f.origin()).dot(*side) / r;
            assert!((off.abs() - 1.0).abs() < 1e-12);
            signs.push(off.signum());
            on_surface_and_normal_to_sight(&made.body, s, &w, 1e-12);
        }
        assert_ne!(signs[0], signs[1]);
    }
}

#[test]
fn a_cone_has_generators_only_outside_its_half_angle() {
    let doc = Document::default();
    let f = tilted(p(-1.0, 2.0, 0.5));
    let h = 3.0;
    for radii in [[2.0, 1.0], [2.0, 0.0], [0.5, 1.5]] {
        let made = cone(&f, [mm(radii[0]), mm(radii[1])], mm(h), &doc).unwrap();
        let k = ((radii[1] - radii[0]) / h).abs();
        for d in directions() {
            let w = view(d);
            let got = run(&made.body, &w);
            let da = w.d().dot(*f.z());
            let across = (*w.d() - *f.z() * da).length();
            let expect = if (k * da).abs() < across - 1e-9 {
                2
            } else if (k * da).abs() > across + 1e-9 {
                0
            } else {
                continue;
            };
            assert_eq!(got.curves.len(), expect, "{radii:?} {d:?}");
            for s in &got.curves {
                assert_eq!(s.face, made.faces.wall);
                let SilhouetteCurve::Line(line) = &s.curve else {
                    panic!("{:?}", s.curve)
                };
                let pieces = proved(s);
                assert_eq!(pieces.len(), 1, "{pieces:?}");
                // The ends are the rims (or the apex), at axial 0 and h.
                let ends = [line.point(pieces[0].min()), line.point(pieces[0].max())];
                let (r0, z0) = axis_distance(ends[0], &f);
                let (r1, z1) = axis_distance(ends[1], &f);
                let mut got_ends = [(z0, r0), (z1, r1)];
                got_ends.sort_by(|a, b| a.0.total_cmp(&b.0));
                assert!(got_ends[0].0.abs() < 1e-12 && (got_ends[0].1 - radii[0]).abs() < 1e-12);
                assert!(
                    (got_ends[1].0 - h).abs() < 1e-12 && (got_ends[1].1 - radii[1]).abs() < 1e-12,
                    "{radii:?} {d:?} {got_ends:?} {pieces:?}"
                );
                on_surface_and_normal_to_sight(&made.body, s, &w, 1e-12);
            }
        }
    }
}

#[test]
fn cylinder_and_cone_walls_hold_each_generator_once() {
    for kind in [Kind::Cylinder, Kind::Cone] {
        for seed in 1..5 {
            let body = generated(kind, seed, 4);
            for d in directions() {
                let w = view(d);
                let got = run(&body, &w);
                assert!(got.unsupported.is_empty());
                // Generators are told apart by their origins: the faces share one surface.
                let mut by_line: Vec<(Point3, Vec<Extent1d>)> = Vec::new();
                for s in &got.curves {
                    let SilhouetteCurve::Line(line) = &s.curve else {
                        panic!("{:?}", s.curve)
                    };
                    let at = line.origin();
                    midpoints_in_box(&body, s);
                    on_surface_and_normal_to_sight(&body, s, &w, 1e-12);
                    let pieces = proved(s).to_vec();
                    match by_line.iter_mut().find(|(e, _)| e.distance(at) < 1e-9) {
                        Some((_, all)) => all.extend(pieces),
                        None => by_line.push((at, pieces)),
                    }
                }
                for (_, pieces) in &by_line {
                    assert_eq!(pieces.len(), 1, "{kind:?} seed {seed} {d:?}: {pieces:?}");
                }
            }
        }
    }
}

#[test]
fn a_generator_on_a_shared_edge_is_held_by_both_faces() {
    // Seed 0: radius 1, height 2 about the world's z, rulings at 0, 90, 180 and 270
    // degrees; seen along x the generators at +-y are the rulings at 90 and 270 degrees, on
    // the boundary of the faces either side. Each face holds it (the region test says
    // `Near`); telling the copies apart is the visibility stage's work.
    let body = generated(Kind::Cylinder, 0, 4);
    let got = run(&body, &view(v(1.0, 0.0, 0.0)));
    assert_eq!(got.curves.len(), 4);
    for s in &got.curves {
        let SilhouetteCurve::Line(line) = &s.curve else {
            panic!("{:?}", s.curve)
        };
        assert!(line.origin().x.abs() < 1e-15 && (line.origin().y.abs() - 1.0).abs() < 1e-15);
        let p = proved(s);
        assert_eq!(p.len(), 1);
        assert!(
            p[0].min().abs() < 1e-15 && (p[0].max() - 2.0).abs() < 1e-15,
            "{p:?}"
        );
    }
}

// ---- tori ----------------------------------------------------------------------------------

#[test]
fn a_torus_seen_along_its_axis_shows_its_equators() {
    let doc = Document::default();
    // Along the world's z the view's components across the axis are exact zeros; along a
    // tilted axis they are rounding noise, below `PARALLEL`, and the view is taken as along
    // the axis there too (PF1506; the general contour would be drawn as thousands of chords
    // rounding off the equators). Both come as the equators' circles.
    let level = frame(p(1.0, 1.0, 1.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    for (f, circles) in [(level, true), (tilted(p(1.0, 1.0, 1.0)), true)] {
        let body = torus(&f, mm(3.0), mm(1.0), &doc).unwrap().body;
        for d in [*f.z(), -*f.z()] {
            let w = view(d);
            let got = run(&body, &w);
            let mut radii = Vec::new();
            for s in &got.curves {
                whole_turn(s);
                on_surface_and_normal_to_sight(&body, s, &w, 1e-14);
                assert_eq!(matches!(s.curve, SilhouetteCurve::Circle(_)), circles);
                let rho: Vec<(f64, f64)> = (0..16)
                    .map(|i| axis_distance(s.curve.point(TAU * f64::from(i) / 16.0), &f))
                    .collect();
                for &(r, h) in &rho {
                    assert!((r - rho[0].0).abs() < 1e-14 && h.abs() < 1e-14, "{rho:?}");
                }
                radii.push(rho[0].0);
            }
            radii.sort_by(f64::total_cmp);
            assert_eq!(radii.len(), 2);
            assert!((radii[0] - 2.0).abs() < 1e-14 && (radii[1] - 4.0).abs() < 1e-14);
        }
    }
}

#[test]
fn a_torus_seen_across_its_axis_shows_four_circles() {
    let doc = Document::default();
    let f = frame(p(1.0, 1.0, 1.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    let body = torus(&f, mm(3.0), mm(1.0), &doc).unwrap().body;
    let w = view(v(1.0, 2.0, 0.0));
    let got = run(&body, &w);
    assert_eq!(got.curves.len(), 4);
    let star = f.z().cross(*w.d()).normalized().unwrap();
    let mut found = Vec::new();
    for s in &got.curves {
        whole_turn(s);
        on_surface_and_normal_to_sight(&body, s, &w, 1e-14);
        let SilhouetteCurve::Circle(c) = &s.curve else {
            panic!("{:?}", s.curve)
        };
        let rel = c.frame().origin() - f.origin();
        found.push((c.radius().mm(), rel.dot(*f.z()), rel.dot(*star)));
    }
    found.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let want = [
        (1.0, 0.0, -3.0),
        (1.0, 0.0, 3.0),
        (3.0, -1.0, 0.0),
        (3.0, 1.0, 0.0),
    ];
    for (g, e) in found.iter().zip(want) {
        assert!(
            (g.0 - e.0).abs() < 1e-15 && (g.1 - e.1).abs() < 1e-15 && (g.2 - e.2).abs() < 1e-14,
            "{g:?} {e:?}"
        );
    }
}

#[test]
fn a_torus_contour_is_the_spine_ellipse_offset_by_the_minor_radius() {
    let doc = Document::default();
    let f = tilted(p(-2.0, 0.5, 3.0));
    let (big, small) = (3.0, 1.25);
    let body = torus(&f, mm(big), mm(small), &doc).unwrap().body;
    for d in directions() {
        let w = view(d);
        let got = run(&body, &w);
        if got
            .curves
            .iter()
            .any(|s| !matches!(s.curve, SilhouetteCurve::Torus(_)))
        {
            continue;
        }
        assert_eq!(got.curves.len(), 2, "{d:?}");
        let branches: Vec<Branch> = got
            .curves
            .iter()
            .map(|s| match &s.curve {
                SilhouetteCurve::Torus(c) => c.branch(),
                _ => unreachable!(),
            })
            .collect();
        assert!(branches.contains(&Branch::Plus) && branches.contains(&Branch::Minus));
        for s in &got.curves {
            whole_turn(s);
            on_surface_and_normal_to_sight(&body, s, &w, 1e-13);
            let SilhouetteCurve::Torus(c) = &s.curve else {
                unreachable!()
            };
            for i in 0..16 {
                let t = TAU * f64::from(i) / 16.0;
                let (st, ct) = fmath::sin_cos(t);
                let spine = f.origin() + (*f.x() * ct + *f.y() * st) * big;
                let tangent = *f.x() * -st + *f.y() * ct;
                let q = w.screen(c.point(t), f.origin());
                let o = w.screen(spine, f.origin());
                let tan = Vec2::new(tangent.dot(*w.x()), tangent.dot(*w.y()));
                let off = Vec2::new(q.x - o.x, q.y - o.y);
                assert!((fmath::hypot(off.x, off.y) - small).abs() < 1e-13);
                assert!((off.x * tan.x + off.y * tan.y).abs() < 1e-13);
                // The torus's own normal, independently, is the contour's.
                assert!(
                    (c.normal(t) - normal_at(face_of(&body, s), c.point(t)).0).length() < 1e-12
                );
            }
        }
    }
}

#[test]
fn torus_patches_share_each_branch_once() {
    for seed in 1..5 {
        let body = generated(Kind::Torus, seed, 3);
        for d in directions() {
            let w = view(d);
            let got = run(&body, &w);
            assert!(got.unsupported.is_empty());
            let (mut plus, mut minus, mut circles) = (0.0, 0.0, 0usize);
            for s in &got.curves {
                midpoints_in_box(&body, s);
                on_surface_and_normal_to_sight(&body, s, &w, 1e-12);
                match &s.curve {
                    SilhouetteCurve::Torus(c) if c.branch() == Branch::Plus => {
                        plus += length(proved(s));
                    }
                    SilhouetteCurve::Torus(_) => minus += length(proved(s)),
                    _ => circles += 1,
                }
            }
            assert_eq!(circles, 0);
            assert!((plus - TAU).abs() < 1e-12, "seed {seed} {d:?}: {plus}");
            assert!((minus - TAU).abs() < 1e-12, "seed {seed} {d:?}: {minus}");
        }
    }
}

// ---- far from the origin, scenes, determinism ----------------------------------------------

#[test]
fn far_from_the_origin_the_closed_forms_hold() {
    let doc = Document::default();
    let far = p(1e6, -2e6, 3e5);
    let f = tilted(far);
    let s = sphere(&f, mm(2.0), &doc).unwrap().body;
    let c = cylinder(&f, mm(1.0), mm(5.0), &doc).unwrap().body;
    let w = view(v(1.0, -2.0, 0.5));
    let got = run(&s, &w);
    assert_eq!(got.curves.len(), 1);
    whole_turn(&got.curves[0]);
    let got = run(&c, &w);
    assert_eq!(got.curves.len(), 2);
    for s in &got.curves {
        let pieces = proved(s);
        assert_eq!(pieces.len(), 1);
        assert!(pieces[0].min().abs() < 1e-9 && (pieces[0].max() - 5.0).abs() < 1e-9);
        on_surface_and_normal_to_sight(&c, s, &w, 1e-9);
    }
}

#[test]
fn a_placed_body_has_the_silhouettes_of_the_body_made_there() {
    let doc = Document::default();
    let place = tilted(p(10.0, -4.0, 2.0));
    let home = frame(Point3::ORIGIN, v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    let local = cylinder(&home, mm(1.0), mm(3.0), &doc).unwrap().body;
    let there = cylinder(&place, mm(1.0), mm(3.0), &doc).unwrap().body;
    let ball = sphere(&home, mm(2.0), &doc).unwrap().body;
    let settings = Settings::new();
    let stop = Stop::new();
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let scene = prepare(&[(&local, place), (&ball, home)], &mut cx).unwrap();
    // The sphere's box is its own, not its poles'.
    let b = scene.bounds().unwrap();
    assert!(b.min().x <= -2.0 + 1e-6 && b.min().y <= -2.0 + 1e-6);
    for d in directions() {
        let w = view(d);
        let got = scene.silhouettes(&w, &mut cx).unwrap();
        assert_eq!(got.len(), 2);
        let want = run(&there, &w);
        assert_eq!(got[0].curves.len(), want.curves.len(), "{d:?}");
        for g in &got[0].curves {
            let (SilhouetteCurve::Line(gl), pieces) = (&g.curve, proved(g)) else {
                panic!()
            };
            let m = want.curves.iter().find(|e| {
                let SilhouetteCurve::Line(el) = &e.curve else {
                    return false;
                };
                el.origin().distance(gl.origin()) < 1e-12
            });
            let m = m.expect("a matching generator");
            let SilhouetteCurve::Line(el) = &m.curve else {
                unreachable!()
            };
            assert!((el.direction() - gl.direction()).length() < 1e-12);
            let mp = proved(m);
            assert!((mp[0].min() - pieces[0].min()).abs() < 1e-12);
            assert!((mp[0].max() - pieces[0].max()).abs() < 1e-12);
        }
        assert_eq!(got[1].curves.len(), 1);
    }
}

#[test]
fn twice_gives_the_same_bits() {
    let body = generated(Kind::Torus, 1, 3);
    let w = view(v(1.0, -2.0, 0.5));
    let a = format!("{:?}", run(&body, &w));
    let b = format!("{:?}", run(&body, &w));
    assert_eq!(a, b);
}

// ---- stop, budget, trace -------------------------------------------------------------------

#[test]
fn stop_and_budget_end_the_work_by_name() {
    let body = generated(Kind::Sphere, 0, 3);
    let w = view(v(1.0, 1.0, 1.0));
    let stop = Stop::new();
    stop.set();
    let e = run_on(&body, &w, &Settings::new(), &stop).unwrap_err();
    assert_eq!((e.kind(), e.name()), (ErrorKind::Cancelled, "stopped"));
    for limit in [0, 1, 2] {
        let e = run_on(&body, &w, &Settings::new().with_budget(limit), &Stop::new()).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit}");
    }
}

// ---- NURBS faces ---------------------------------------------------------------------------

/// A sheet being written: the outside shell on both sides of every face.
struct B {
    d: Draft,
    outside: ShellId,
}

impl B {
    fn new() -> Self {
        let mut d = Draft::new();
        let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        Self { d, outside }
    }

    fn vertex(&mut self, q: [f64; 3]) -> VertexId {
        self.d
            .add_vertex(VertexRecord::new(p(q[0], q[1], q[2])))
            .unwrap()
    }

    fn edge(&mut self, curve: Curve, lo: f64, hi: f64, ends: [VertexId; 2]) -> EdgeId {
        let interval = Extent1d::new(lo, hi).unwrap();
        self.d
            .add_edge(EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends))
            .unwrap()
    }

    fn line(&mut self, a: VertexId, b: VertexId) -> EdgeId {
        let q0 = self.d.vertex(a).unwrap().point();
        let q1 = self.d.vertex(b).unwrap().point();
        self.edge(
            Curve::Line(Line::new(q0, q1 - q0).unwrap()),
            0.0,
            1.0,
            [a, b],
        )
    }

    fn face(&mut self, surface: Surface, uses: Vec<(EdgeId, Sense, Curve2)>) {
        let uses = uses
            .into_iter()
            .map(|(e, s, c)| {
                EdgeUse::new(
                    e,
                    s,
                    UseGeom::Pcurve {
                        curve: c,
                        interval: Extent1d::new(0.0, 1.0).unwrap(),
                    },
                )
            })
            .collect();
        self.d
            .add_face(FaceRecord::new(
                surface,
                [self.outside, self.outside],
                vec![LoopRecord::new(uses)],
            ))
            .unwrap();
    }
}

fn line2(origin: [f64; 2], dir: [f64; 2]) -> Curve2 {
    Curve2::Line(Line2::new(Point2::new(origin[0], origin[1]), Vec2::new(dir[0], dir[1])).unwrap())
}

/// Three quarter spans of a rational quadratic, double knots at 1/3 and 2/3.
fn arc_knots() -> Vec<f64> {
    let (a, b) = (1.0 / 3.0, 2.0 / 3.0);
    vec![0.0, 0.0, 0.0, a, a, b, b, 1.0, 1.0, 1.0]
}

/// The arc's control points `(x, y)` and weights, angle 0 to 270 degrees.
fn arc_net() -> [(f64, f64, f64); 7] {
    let s = FRAC_1_SQRT_2;
    [
        (1.0, 0.0, 1.0),
        (1.0, 1.0, s),
        (0.0, 1.0, 1.0),
        (-1.0, 1.0, s),
        (-1.0, 0.0, 1.0),
        (-1.0, -1.0, s),
        (0.0, -1.0, 1.0),
    ]
}

fn arc_at(z: f64, rational: bool) -> Curve {
    let pts: Vec<[f64; 3]> = arc_net().iter().map(|&(x, y, _)| [x, y, z]).collect();
    let w = rational.then(|| arc_net().iter().map(|&(_, _, w)| w).collect());
    Curve::Nurbs(Arc::new(
        NurbsCurve::<3>::new(KnotVector::new(2, arc_knots()).unwrap(), pts, w).unwrap(),
    ))
}

/// The 270 degree cylinder of radius 1 about z over `z` in `[0, 1]` (rational), or the
/// polynomial surface on the same net (not a cylinder).
fn net_surface(rational: bool) -> Surface {
    let pts: Vec<[f64; 3]> = arc_net()
        .iter()
        .flat_map(|&(x, y, _)| [[x, y, 0.0], [x, y, 1.0]])
        .collect();
    let w: Vec<f64> = arc_net().iter().flat_map(|&(_, _, w)| [w, w]).collect();
    Surface::Nurbs(Arc::new(
        NurbsSurface::<3>::new(
            KnotVector::new(2, arc_knots()).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(7, 2, pts).unwrap(),
            rational.then(|| Net::new(7, 2, w).unwrap()),
        )
        .unwrap(),
    ))
}

/// The net surface trimmed to `0 <= z <= top`: one face of four iso-parametric edges.
fn trimmed(top: f64, rational: bool) -> (Brep, EdgeId) {
    let mut b = B::new();
    let v00 = b.vertex([1.0, 0.0, 0.0]);
    let v10 = b.vertex([0.0, -1.0, 0.0]);
    let v11 = b.vertex([0.0, -1.0, top]);
    let v01 = b.vertex([1.0, 0.0, top]);
    let bottom = b.edge(arc_at(0.0, rational), 0.0, 1.0, [v00, v10]);
    let right = b.line(v10, v11);
    let upper = b.edge(arc_at(top, rational), 0.0, 1.0, [v01, v11]);
    let left = b.line(v00, v01);
    b.face(
        net_surface(rational),
        vec![
            (bottom, Sense::Forward, line2([0.0, 0.0], [1.0, 0.0])),
            (right, Sense::Forward, line2([1.0, 0.0], [0.0, top])),
            (upper, Sense::Reversed, line2([0.0, top], [1.0, 0.0])),
            (left, Sense::Reversed, line2([0.0, 0.0], [0.0, top])),
        ],
    );
    (finish(b.d), bottom)
}

/// The rational 270 degree cylinder over `z` in `[0, 0.5]` is recognised, and its NURBS
/// rims now split the generators: of the two generators across the view (at about 106.7
/// and 286.7 degrees), the first runs on the face over the whole height and the second
/// lies in the 90 degree gap and is no silhouette of the face.
#[test]
fn a_rational_cylinder_is_recognised_and_trimmed_by_its_nurbs_rims() {
    let (body, _) = trimmed(0.5, true);
    let w = view(v(1.0, 0.3, 0.2));
    let got = run(&body, &w);
    assert!(got.unsupported.is_empty());
    assert_eq!(got.curves.len(), 1, "{:?}", got.curves);
    let axis = frame(Point3::ORIGIN, v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    let s = &got.curves[0];
    let Exactness::Recognized { deviation } = s.accuracy else {
        panic!("{:?}", s.accuracy)
    };
    assert!(deviation.mm() <= 1e-9, "{deviation:?}");
    let SilhouetteCurve::Line(line) = &s.curve else {
        panic!("{:?}", s.curve)
    };
    let (rho, _) = axis_distance(line.point(0.25), &axis);
    assert!((rho - 1.0).abs() < 1e-9);
    // The generator is across the view from the axis, inside the arc's 270 degrees.
    let rel = line.origin() - Point3::ORIGIN;
    let radial = rel - v(0.0, 0.0, rel.z);
    assert!(radial.dot(*w.d()).abs() < 1e-9);
    assert!(radial.x < 0.0 || radial.y > 0.0, "{radial:?}");
    // The piece runs from the bottom rim to the top one.
    let p = proved(s);
    assert_eq!(p.len(), 1, "{p:?}");
    let (z0, z1) = (line.point(p[0].min()).z, line.point(p[0].max()).z);
    assert!(z0.abs() < 1e-9 && (z1 - 0.5).abs() < 1e-9, "{z0} {z1}");
}

/// The polynomial surface on the cylinder's net is no quadric: its silhouette is traced
/// (HL4). It is an extrusion along z, so the silhouette is the vertical generators where the
/// net curve's tangent is along the sight's horizontal part, each from the bottom rim to the
/// top one. (Before HL4 this face was `Unsupported { why: Freeform }`; the test changed with
/// the answer on purpose.)
#[test]
fn a_freeform_face_has_its_silhouette_traced() {
    let (body, _) = trimmed(0.5, false);
    let got = run(&body, &view(v(1.0, 0.3, 0.2)));
    assert!(got.unsupported.is_empty(), "{:?}", got.unsupported);
    assert!(!got.curves.is_empty());
    for s in &got.curves {
        let Exactness::Traced { deviation } = s.accuracy else {
            panic!("{:?}", s.accuracy)
        };
        let SilhouetteCurve::Traced(t) = &s.curve else {
            panic!("{:?}", s.curve)
        };
        assert!(deviation.mm() <= 1e-3, "{deviation:?}");
        let p = proved(s);
        assert_eq!(p.len(), 1, "{p:?}");
        let (a, b) = (t.point(p[0].min()), t.point(p[0].max()));
        assert!(a.z.abs() < 1e-9 && (b.z - 0.5).abs() < 1e-9, "{a:?} {b:?}");
        for i in 0..=8 {
            let q = t.point(p[0].min() + p[0].length() * f64::from(i) / 8.0);
            assert!(
                fmath::hypot(q.x - a.x, q.y - a.y) <= deviation.mm() + 1e-12,
                "{q:?} {a:?}"
            );
        }
    }
}

/// Each traced generator of the freeform extrusion meets the bottom and top rims, and each
/// meet is the root of `n · d` along the rim itself (research 74 §55d), not the traced
/// curve's end: the normal there is square to the sight to rounding, while the traced end
/// is only within the curve's deviation of it.
#[test]
fn a_traced_silhouette_meets_its_rims_where_the_normal_is_square_to_the_sight() {
    let (body, bottom) = trimmed(0.5, false);
    let w = view(v(1.0, 0.3, 0.2));
    let d = w.d().as_vec();
    let got = run(&body, &w);
    let face = body.faces().next().unwrap();
    assert!(!got.curves.is_empty());
    for s in &got.curves {
        let (Exactness::Traced { deviation }, SilhouetteCurve::Traced(t)) = (s.accuracy, &s.curve)
        else {
            panic!("{:?}", s.curve)
        };
        let p = proved(s);
        let ends = [t.point(p[0].min()), t.point(p[0].max())];
        assert_eq!(s.meets.len(), 2, "{:?}", s.meets);
        assert_eq!(s.meets.iter().filter(|m| m.edge == bottom).count(), 1);
        for m in &s.meets {
            let EdgeShape::Curve { curve, interval } = body.edge(m.edge).unwrap().shape() else {
                panic!()
            };
            assert!(interval.contains_value(m.t, 0.0), "{m:?}");
            let q = curve.point(m.t);
            // On this net the parameter along each rim is the surface's u, and v is z.
            let nd = face
                .surface()
                .normal(Point2::new(m.t, q.z), ABOVE)
                .unwrap()
                .dot(d);
            assert!(nd.abs() <= 1e-12, "{m:?} {nd:e}");
            let near = ends
                .iter()
                .map(|e| e.distance(q))
                .fold(f64::INFINITY, f64::min);
            assert!(near <= deviation.mm() + 1e-12, "{m:?} {near:e}");
        }
    }
}

/// A sample of `n` directions spread over the sphere (a golden-angle spiral).
fn spread(n: usize) -> Vec<Vec3> {
    (0..n)
        .map(|k| {
            let z = 1.0 - 2.0 * (k as f64 + 0.5) / n as f64;
            let r = (1.0 - z * z).sqrt();
            let a = k as f64 * std::f64::consts::PI * (3.0 - 5.0_f64.sqrt());
            v(r * fmath::cos(a), r * fmath::sin(a), z)
        })
        .collect()
}

/// A torus cut by the plane `z = h` ([`cut_torus`]): its contour meets each cut parallel
/// (radius `rho`) where the normal is square to the sight `d`. There `n · d` is a multiple
/// of `(rho - R) m cos(th - phi) + h d_z`, `m` the sight's length across the axis and `phi`
/// its angle, so the meets are at `th = phi +- acos q`, `q = -d_z h / (m (rho - R))`, and
/// there are none where `|q| > 1` (or `m = 0`, along the axis). Each meet is recorded on
/// its parallel at that angle (the edge's own parameter), over 60 views spread over the
/// sphere and the two special ones, along and across the axis (research 74 §55d).
#[test]
fn a_cut_torus_contour_meets_its_parallels_in_closed_form() {
    let doc = Document::default();
    let (big, small, h) = (4.0, 1.0, 0.5);
    let body = cut_torus(&Frame::WORLD, mm(big), mm(small), mm(h), &doc)
        .unwrap()
        .body;
    let c = (small * small - h * h).sqrt();
    let rims: Vec<(EdgeId, f64)> = body
        .edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Circle(k),
                ..
            } if (k.radius().mm() - small).abs() > 1e-9 => Some((e.id(), k.radius().mm())),
            _ => None,
        })
        .collect();
    assert_eq!(rims.len(), 2);
    let mut dirs = spread(60);
    dirs.extend([v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)]);
    let (mut worst, mut met) = (0.0_f64, 0);
    for dir in dirs {
        let w = view(dir);
        let s = w.d().as_vec();
        let got = run(&body, &w);
        let meets: Vec<EdgeMeet> = got
            .curves
            .iter()
            .flat_map(|c| c.meets.iter().copied())
            .collect();
        for &(edge, rho) in &rims {
            assert!((rho - big).abs() - c < 1e-9);
            let m = fmath::hypot(s.x, s.y);
            let mut want = Vec::new();
            if m > 0.0 {
                let q = -s.z * h / (m * (rho - big));
                assert!((q.abs() - 1.0).abs() > 1e-9, "{dir:?}: a grazing view");
                if q.abs() < 1.0 {
                    let (phi, g) = (fmath::atan2(s.y, s.x), fmath::acos(q));
                    want = vec![(phi - g).rem_euclid(TAU), (phi + g).rem_euclid(TAU)];
                }
            }
            let mut on: Vec<f64> = meets
                .iter()
                .filter(|m| m.edge == edge)
                .map(|m| m.t)
                .collect();
            on.sort_by(f64::total_cmp);
            want.sort_by(f64::total_cmp);
            assert_eq!(on.len(), want.len(), "{dir:?} rho {rho}: {on:?} {want:?}");
            for (a, b) in on.iter().zip(&want) {
                let e = (a - b).rem_euclid(TAU);
                worst = worst.max(e.min(TAU - e));
                met += 1;
            }
        }
    }
    assert!(met > 60, "{met}");
    assert!(worst < 1e-12, "{worst:e}");
}

// ---- curved trims (HL7c) -------------------------------------------------------------------

/// The paraboloid `(u, v, u^2 + v^2)` over `[-1, 1]^2` as a biquadratic Bézier patch whose
/// parameters are `u` and `v` themselves. No quadric of the recognised kinds: its silhouette is
/// traced. Its normal is along `(-2u, -2v, 1)`, so under the sight `d` the silhouette is the
/// line `2 (u d_x + v d_y) = d_z` in uv.
fn paraboloid() -> Surface {
    let x = [-1.0, 0.0, 1.0];
    let a = [1.0, -1.0, 1.0];
    let pts: Vec<[f64; 3]> = (0..3)
        .flat_map(|i| (0..3).map(move |j| [x[i], x[j], a[i] + a[j]]))
        .collect();
    let kv = || KnotVector::new(2, vec![-1.0, -1.0, -1.0, 1.0, 1.0, 1.0]).unwrap();
    Surface::Nurbs(Arc::new(
        NurbsSurface::<3>::new(kv(), kv(), Net::new(3, 3, pts).unwrap(), None).unwrap(),
    ))
}

impl B {
    fn face_over(&mut self, surface: Surface, uses: Vec<(EdgeId, Sense, Curve2, Extent1d)>) {
        let uses = uses
            .into_iter()
            .map(|(e, s, curve, interval)| EdgeUse::new(e, s, UseGeom::Pcurve { curve, interval }))
            .collect();
        self.d
            .add_face(FaceRecord::new(
                surface,
                [self.outside, self.outside],
                vec![LoopRecord::new(uses)],
            ))
            .unwrap();
    }
}

/// The full circle of radius `rho` about the origin as a rational quadratic NURBS curve of
/// four quarter spans, its control points `(x, y)` and weights.
fn circle_net(rho: f64) -> Vec<(f64, f64, f64)> {
    let s = FRAC_1_SQRT_2;
    [
        (1.0, 0.0, 1.0),
        (1.0, 1.0, s),
        (0.0, 1.0, 1.0),
        (-1.0, 1.0, s),
        (-1.0, 0.0, 1.0),
        (-1.0, -1.0, s),
        (0.0, -1.0, 1.0),
        (1.0, -1.0, s),
        (1.0, 0.0, 1.0),
    ]
    .iter()
    .map(|&(x, y, w)| (rho * x, rho * y, w))
    .collect()
}

fn circle_knots() -> KnotVector {
    let k = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    KnotVector::new(2, k).unwrap()
}

/// The paraboloid trimmed to the disk `u^2 + v^2 <= rho^2`: one face bounded by one closed
/// edge, the horizontal circle of radius `rho` at height `rho^2`. Its pcurve is a
/// [`Curve2::Circle`] at the angle, or (`nurbs`) the rational quadratic circle.
fn disk(rho: f64, nurbs: bool) -> (Brep, EdgeId) {
    let mut b = B::new();
    let v0 = b.vertex([rho, 0.0, rho * rho]);
    let (curve, pcurve, interval) = if nurbs {
        let net = circle_net(rho);
        let w: Vec<f64> = net.iter().map(|q| q.2).collect();
        let c3 = NurbsCurve::<3>::new(
            circle_knots(),
            net.iter().map(|q| [q.0, q.1, rho * rho]).collect(),
            Some(w.clone()),
        )
        .unwrap();
        let c2 = NurbsCurve::<2>::new(
            circle_knots(),
            net.iter().map(|q| [q.0, q.1]).collect(),
            Some(w),
        )
        .unwrap();
        (
            Curve::Nurbs(Arc::new(c3)),
            Curve2::Nurbs(Arc::new(c2)),
            Extent1d::new(0.0, 1.0).unwrap(),
        )
    } else {
        let c3 = scx_curve::Circle::new(
            frame(p(0.0, 0.0, rho * rho), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
            mm(rho),
            Sense::Forward,
        )
        .unwrap();
        let c2 = scx_curve::Circle2::new(
            scx_num::frame::Frame2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap(),
            mm(rho),
            Sense::Forward,
        )
        .unwrap();
        (
            Curve::Circle(c3),
            Curve2::Circle(c2),
            Extent1d::new(0.0, TAU).unwrap(),
        )
    };
    let lo = interval.min();
    let hi = interval.max();
    let e = b.edge(curve, lo, hi, [v0, v0]);
    b.face_over(paraboloid(), vec![(e, Sense::Forward, pcurve, interval)]);
    (finish(b.d), e)
}

/// The difference of two angles, into `(-pi, pi]`.
fn angle_gap(a: f64, b: f64) -> f64 {
    let g = (a - b).rem_euclid(TAU);
    if g > std::f64::consts::PI { g - TAU } else { g }
}

/// The paraboloid trimmed to a disk by a curved pcurve (before research 74 §55f every such silhouette was
/// `Undecided { TrimCurve }`). The silhouette is the line `u m cos(phi) + v m sin(phi) = d_z / 2`
/// in uv (`m` the sight's horizontal length, `phi` its angle): on the circle of radius `rho` it
/// is at `th = phi +- acos q`, `q = d_z / (2 rho m)`, where also `n . d = 0` along the rim, and
/// it misses the disk where `|q| > 1`. Over 60 spread views, for both the circle pcurve and the
/// rational NURBS one: the trimmed silhouette is the one chord between those two angles, each
/// end within the trace's deviation of the rim there, and both meets are recorded at those
/// angles to 1e-12 (research 74 §55f).
#[test]
fn a_traced_silhouette_is_trimmed_by_a_curved_pcurve_in_closed_form() {
    let rho = 0.6;
    for nurbs in [false, true] {
        let (body, rim) = disk(rho, nurbs);
        let EdgeShape::Curve { curve, .. } = body.edge(rim).unwrap().shape() else {
            panic!()
        };
        let curve = curve.clone();
        let mut chords = 0;
        let mut worst = 0.0_f64;
        for d in spread(60) {
            let w = view(d);
            let d = w.d().as_vec();
            let m = fmath::hypot(d.x, d.y);
            let q = d.z / (2.0 * rho * m);
            let got = run(&body, &w);
            assert!(
                got.unsupported.is_empty(),
                "{nurbs} {d:?} {:?}",
                got.unsupported
            );
            for s in &got.curves {
                assert!(
                    matches!(s.on_face, OnFace::Proved(_)),
                    "{nurbs} {d:?} {:?}",
                    s.on_face
                );
            }
            let live: Vec<&Silhouette> = got
                .curves
                .iter()
                .filter(|s| !proved(s).is_empty())
                .collect();
            if q.abs() > 1.0 + 1e-6 {
                assert!(live.is_empty(), "{nurbs} {d:?} {live:?}");
                continue;
            }
            if q.abs() > 1.0 - 1e-3 {
                continue;
            }
            assert_eq!(live.len(), 1, "{nurbs} {d:?} {live:?}");
            let s = live[0];
            let (Exactness::Traced { deviation }, SilhouetteCurve::Traced(t)) =
                (s.accuracy, &s.curve)
            else {
                panic!("{:?}", s.curve)
            };
            let p = proved(s);
            assert_eq!(p.len(), 1, "{nurbs} {d:?} {p:?}");
            let phi = fmath::atan2(d.y, d.x);
            let want = [phi + fmath::acos(q), phi - fmath::acos(q)];
            assert_eq!(s.meets.len(), 2, "{nurbs} {d:?} {:?}", s.meets);
            for mt in &s.meets {
                assert_eq!(mt.edge, rim);
                let at = curve.point(mt.t);
                let th = fmath::atan2(at.y, at.x);
                let err = want
                    .iter()
                    .map(|w| angle_gap(th, *w).abs())
                    .fold(f64::INFINITY, f64::min);
                worst = worst.max(err);
            }
            let gap = angle_gap(
                fmath::atan2(curve.point(s.meets[0].t).y, curve.point(s.meets[0].t).x),
                fmath::atan2(curve.point(s.meets[1].t).y, curve.point(s.meets[1].t).x),
            );
            assert!(gap.abs() > 1e-6, "{nurbs} {d:?} {:?}", s.meets);
            for end in [t.point(p[0].min()), t.point(p[0].max())] {
                let r = fmath::hypot(end.x, end.y);
                assert!(
                    (r - rho).abs() <= 4.0 * deviation.mm() + 1e-12,
                    "{nurbs} {d:?} {end:?}"
                );
            }
            chords += 1;
        }
        assert!(worst < 1e-12, "{nurbs} {worst:e}");
        assert!(chords >= 30, "{nurbs} {chords}");
    }
}

/// The Bernstein coefficients of the product of two Bernstein polynomials.
fn bern_product(f: &[f64], g: &[f64]) -> Vec<f64> {
    let (m, n) = (f.len() - 1, g.len() - 1);
    let c = |n: usize, k: usize| -> f64 {
        (0..k).fold(1.0, |acc, i| acc * (n - i) as f64 / (i + 1) as f64)
    };
    (0..=m + n)
        .map(|k| {
            (0..=m)
                .filter(|&i| k >= i && k - i <= n)
                .map(|i| c(m, i) * c(n, k - i) / c(m + n, k) * f[i] * g[k - i])
                .sum()
        })
        .collect()
}

/// The Bézier pcurve `(u, v)` (polynomial, one span over `[0, 1]`) and its exact lift onto the
/// paraboloid, of twice the degree: `(u, v, u^2 + v^2)`.
fn lifted(u: &[f64], v: &[f64]) -> (Curve, Curve2) {
    let n = u.len() - 1;
    let ones = vec![1.0; n + 1];
    let (x, y) = (bern_product(u, &ones), bern_product(v, &ones));
    let z: Vec<f64> = bern_product(u, u)
        .iter()
        .zip(bern_product(v, v))
        .map(|(a, b)| a + b)
        .collect();
    let knots = |deg: usize| {
        let mut k = vec![0.0; deg + 1];
        k.extend(vec![1.0; deg + 1]);
        KnotVector::new(deg, k).unwrap()
    };
    let c3 = NurbsCurve::<3>::new(
        knots(2 * n),
        (0..=2 * n).map(|i| [x[i], y[i], z[i]]).collect(),
        None,
    )
    .unwrap();
    let c2 = NurbsCurve::<2>::new(knots(n), (0..=n).map(|i| [u[i], v[i]]).collect(), None).unwrap();
    (Curve::Nurbs(Arc::new(c3)), Curve2::Nurbs(Arc::new(c2)))
}

/// The paraboloid trimmed to the region under a cubic Bézier pcurve and over a straight
/// one, both lifted exactly: the cubic from `(-0.7, -0.2)` up through its controls
/// `(-0.2, 0.9)` and `(0.4, 0.6)` to `(0.7, -0.2)`, and the line `v = -0.2` back under it
/// (an edge whose 3-D curve is a parabola). Returns the cubic's controls and both edges.
fn under_cubic() -> (Brep, [[f64; 2]; 4], EdgeId, EdgeId) {
    let c = [[-0.7, -0.2], [-0.2, 0.9], [0.4, 0.6], [0.7, -0.2]];
    let mut b = B::new();
    let lift = |q: [f64; 2]| [q[0], q[1], q[0] * q[0] + q[1] * q[1]];
    let v0 = b.vertex(lift(c[0]));
    let v3 = b.vertex(lift(c[3]));
    let (top3, top2) = lifted(&c.map(|q| q[0]), &c.map(|q| q[1]));
    let (bot3, bot2) = lifted(&[c[0][0], c[3][0]], &[c[0][1], c[3][1]]);
    let top = b.edge(top3, 0.0, 1.0, [v0, v3]);
    let bottom = b.edge(bot3, 0.0, 1.0, [v0, v3]);
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    b.face_over(
        paraboloid(),
        vec![
            (bottom, Sense::Forward, bot2, unit),
            (top, Sense::Reversed, top2, unit),
        ],
    );
    (finish(b.d), c, top, bottom)
}

/// The roots of `g` on `[0, 1]`, by sign changes on a fine grid then halving, each with its
/// slope there.
fn grid_roots(g: impl Fn(f64) -> f64) -> Vec<(f64, f64)> {
    let n: u32 = 4096;
    let mut out = Vec::new();
    for k in 0..n {
        let (mut a, mut b) = (f64::from(k) / f64::from(n), f64::from(k + 1) / f64::from(n));
        let (ga, gb) = (g(a), g(b));
        if ga == 0.0 {
            out.push((a, (gb - ga) * f64::from(n)));
            continue;
        }
        if (ga < 0.0) == (gb < 0.0) {
            continue;
        }
        let slope = (gb - ga) * f64::from(n);
        for _ in 0..200 {
            let m = 0.5 * (a + b);
            if m <= a || m >= b {
                break;
            }
            if (g(m) < 0.0) == (ga < 0.0) {
                a = m;
            } else {
                b = m;
            }
        }
        out.push((0.5 * (a + b), slope));
    }
    out
}

/// The silhouette crosses the cubic trim where the line `2 (u d_x + v d_y) = d_z` meets the
/// cubic, the roots of the cubic polynomial `g(t) = 2 (u(t) d_x + v(t) d_y) - d_z`, which is
/// also `n . d` along the edge up to a positive factor. Over 60 spread views the cubic edge's
/// meets are exactly those roots (each to 1e-12, found here by halving on `g` itself) and the
/// straight edge's are its one closed-form root; a view with a root within 1e-3 of an end or
/// a near tangency is skipped (research 74 §55f).
#[test]
fn a_traced_silhouette_meets_a_cubic_trim_on_its_implicit_equation() {
    let (body, c, top, bottom) = under_cubic();
    let bez = |k: usize, t: f64| {
        let s = 1.0 - t;
        s * s * s * c[0][k]
            + 3.0 * s * s * t * c[1][k]
            + 3.0 * s * t * t * c[2][k]
            + t * t * t * c[3][k]
    };
    let mut seen = 0;
    let mut worst = 0.0_f64;
    for d in spread(60) {
        let w = view(d);
        let d = w.d().as_vec();
        let g_top = |t: f64| 2.0 * (bez(0, t) * d.x + bez(1, t) * d.y) - d.z;
        let line = |k: usize, t: f64| c[0][k] + t * (c[3][k] - c[0][k]);
        let g_bot = |t: f64| 2.0 * (line(0, t) * d.x + line(1, t) * d.y) - d.z;
        let roots_top = grid_roots(g_top);
        let roots_bot = grid_roots(g_bot);
        let awkward = roots_top
            .iter()
            .chain(&roots_bot)
            .any(|&(t, slope)| !(1e-3..=1.0 - 1e-3).contains(&t) || slope.abs() < 1e-2);
        let got = run(&body, &w);
        assert!(got.unsupported.is_empty(), "{d:?} {:?}", got.unsupported);
        for s in &got.curves {
            assert!(
                matches!(s.on_face, OnFace::Proved(_)),
                "{d:?} {:?}",
                s.on_face
            );
        }
        if awkward {
            continue;
        }
        let meets: Vec<EdgeMeet> = got.curves.iter().flat_map(|s| s.meets.clone()).collect();
        for (edge, roots) in [(top, &roots_top), (bottom, &roots_bot)] {
            let mut on: Vec<f64> = meets
                .iter()
                .filter(|m| m.edge == edge)
                .map(|m| m.t)
                .collect();
            on.sort_by(f64::total_cmp);
            on.dedup();
            assert_eq!(on.len(), roots.len(), "{d:?} {on:?} {roots:?}");
            for (got, want) in on.iter().zip(roots.iter()) {
                worst = worst.max((got - want.0).abs());
            }
        }
        if !roots_top.is_empty() {
            seen += 1;
        }
    }
    assert!(worst < 1e-12, "{worst:e}");
    assert!(seen >= 10, "{seen}");
}

/// The paraboloid's lift `(u, v, u^2 + v^2)` of a quadratic Bézier `(u, v)`: the quartic
/// Bézier's control points.
fn lift_points(u: [f64; 3], v: [f64; 3]) -> Vec<[f64; 3]> {
    let ones = [1.0; 3];
    let (x, y) = (bern_product(&u, &ones), bern_product(&v, &ones));
    let z: Vec<f64> = bern_product(&u, &u)
        .iter()
        .zip(bern_product(&v, &v))
        .map(|(a, b)| a + b)
        .collect();
    (0..5).map(|i| [x[i], y[i], z[i]]).collect()
}

/// The paraboloid trimmed by three lines and a quadratic B-spline side of three spans, each
/// lifted exactly. The side runs from `(0, 0.5)` to `(0, -0.5)`; its controls are
/// `(0, 0.5), (0, 0.25), (0, 0), (-0.3, -0.5), (0, -0.5)`, so its first span lies on `u = 0`
/// from `v = 0.5` to `v = 0.125` and the rest bulges out to `u < 0`. Returns the body and the
/// side's edge.
fn straight_then_bulging() -> (Brep, EdgeId) {
    let mut b = B::new();
    let c = [[0.0, -0.5], [0.5, -0.5], [0.5, 0.5], [0.0, 0.5]];
    let lift = |q: [f64; 2]| [q[0], q[1], q[0] * q[0] + q[1] * q[1]];
    let vs = c.map(|q| b.vertex(lift(q)));
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    let mut uses = Vec::new();
    for k in 0..3 {
        let (a, z) = (c[k], c[k + 1]);
        let (c3, c2) = lifted(&[a[0], z[0]], &[a[1], z[1]]);
        let e = b.edge(c3, 0.0, 1.0, [vs[k], vs[k + 1]]);
        uses.push((e, Sense::Forward, c2, unit));
    }
    let ctl = [
        [0.0, 0.5],
        [0.0, 0.25],
        [0.0, 0.0],
        [-0.3, -0.5],
        [0.0, -0.5],
    ];
    let mid = |a: [f64; 2], z: [f64; 2]| [0.5 * (a[0] + z[0]), 0.5 * (a[1] + z[1])];
    let spans = [
        [ctl[0], ctl[1], mid(ctl[1], ctl[2])],
        [mid(ctl[1], ctl[2]), ctl[2], mid(ctl[2], ctl[3])],
        [mid(ctl[2], ctl[3]), ctl[3], ctl[4]],
    ];
    let mut pts: Vec<[f64; 3]> = Vec::new();
    for (k, sp) in spans.iter().enumerate() {
        let q = lift_points(sp.map(|p| p[0]), sp.map(|p| p[1]));
        pts.extend(q.into_iter().skip(usize::from(k > 0)));
    }
    let third = 1.0 / 3.0;
    let mut k4 = vec![0.0; 5];
    k4.extend([third; 4]);
    k4.extend([2.0 * third; 4]);
    k4.extend([1.0; 5]);
    let c3 = NurbsCurve::<3>::new(KnotVector::new(4, k4).unwrap(), pts, None).unwrap();
    let k2 = vec![0.0, 0.0, 0.0, third, 2.0 * third, 1.0, 1.0, 1.0];
    let c2 = NurbsCurve::<2>::new(KnotVector::new(2, k2).unwrap(), ctl.to_vec(), None).unwrap();
    let side = b.edge(Curve::Nurbs(Arc::new(c3)), 0.0, 1.0, [vs[3], vs[0]]);
    uses.push((side, Sense::Forward, Curve2::Nurbs(Arc::new(c2)), unit));
    b.face_over(paraboloid(), uses);
    (finish(b.d), side)
}

/// Seen along x, the paraboloid's silhouette is the line `u = 0` (`n . d = -2 u`), which
/// runs inside the face below `v = 0.125` and along the side's first span above it. Along
/// that span the traced chords lie on the pcurve and no crossing is isolated, so the halving
/// gives up after its part limit and the silhouette is left `Undecided { TrimCurve }` on the
/// side, not halved down to rounding until the budget ends the run (research 74 §55f).
#[test]
fn a_traced_silhouette_along_a_curved_pcurve_is_left_undecided() {
    let (body, side) = straight_then_bulging();
    let got = run(&body, &view(v(1.0, 0.0, 0.0)));
    assert!(got.unsupported.is_empty(), "{:?}", got.unsupported);
    let on: Vec<&OnFace> = got.curves.iter().map(|s| &s.on_face).collect();
    assert!(
        on.iter().any(|o| matches!(
            o,
            OnFace::Undecided {
                why: Undecided::TrimCurve { edge },
                ..
            } if *edge == side
        )),
        "{on:?}"
    );
}

// ---- a silhouette along the face's rim (research 73 §34 in HLR) ------------------------------

/// The paraboloid trimmed to the polygons `polys` in uv, one face each, every side a lifted
/// straight pcurve (its edge a parabola), sides shared between polygons (the same two ends)
/// made one edge used by both faces.
fn paraboloid_polygons(polys: &[&[[f64; 2]]]) -> Brep {
    let mut b = B::new();
    let lift = |q: [f64; 2]| [q[0], q[1], q[0] * q[0] + q[1] * q[1]];
    let mut verts: Vec<([f64; 2], VertexId)> = Vec::new();
    let mut edges: Vec<([f64; 2], [f64; 2], EdgeId)> = Vec::new();
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    for poly in polys {
        let mut uses = Vec::new();
        for k in 0..poly.len() {
            let (a, z) = (poly[k], poly[(k + 1) % poly.len()]);
            let mut vertex = |q: [f64; 2]| {
                if let Some((_, id)) = verts.iter().find(|(p, _)| *p == q) {
                    *id
                } else {
                    let id = b.vertex(lift(q));
                    verts.push((q, id));
                    id
                }
            };
            let (va, vz) = (vertex(a), vertex(z));
            let (c3, c2) = lifted(&[a[0], z[0]], &[a[1], z[1]]);
            if let Some((_, _, e)) = edges.iter().find(|(p, q, _)| *p == z && *q == a) {
                let (_, back) = lifted(&[z[0], a[0]], &[z[1], a[1]]);
                uses.push((*e, Sense::Reversed, back, unit));
            } else {
                let e = b.edge(c3, 0.0, 1.0, [va, vz]);
                edges.push((a, z, e));
                uses.push((e, Sense::Forward, c2, unit));
            }
        }
        b.face_over(paraboloid(), uses);
    }
    finish(b.d)
}

/// Seen along x, the paraboloid's silhouette is the line `u = 0` (`n . d = -2 u`). On the
/// square `[0, 0.5] x [-0.5, 0.5]` that line is the face's own drawn edge, the rim of its box:
/// the trace answers the run along the rim as that edge (within an eighth of the accuracy),
/// which the drawing draws anyway, so the face has no silhouette of its own and no refusal.
/// Before, the face was refused `AlongEdge`.
#[test]
fn a_silhouette_along_a_drawn_rim_edge_is_that_edge() {
    let body = paraboloid_polygons(&[&[[0.0, -0.5], [0.5, -0.5], [0.5, 0.5], [0.0, 0.5]]]);
    let got = run(&body, &view(v(1.0, 0.0, 0.0)));
    assert!(got.unsupported.is_empty(), "{:?}", got.unsupported);
    assert!(got.curves.is_empty(), "{:?}", got.curves);
    // Tilted a little off x the silhouette `u = (d_z / d_x) / 2` crosses the face inside
    // (traced as before), and tilted the other way it misses the face.
    for (dz, inside) in [(0.2, true), (-0.2, false)] {
        let got = run(&body, &view(v(1.0, 0.0, dz)));
        assert!(got.unsupported.is_empty(), "{dz}: {:?}", got.unsupported);
        assert_eq!(got.curves.len(), usize::from(inside), "{dz}");
        for c in &got.curves {
            let SilhouetteCurve::Traced(t) = &c.curve else {
                panic!("{dz}: {:?}", c.curve);
            };
            for k in 0..=8 {
                let uv = t.uv_at(t.length() * f64::from(k) / 8.0);
                assert!((uv.x - 0.5 * dz).abs() <= 1e-6, "{dz}: {uv:?}");
            }
        }
    }
}

/// The triangle `(0.5, -0.5), (0.5, 0.5), (0, 0)` has the same box, but its region meets the
/// box's rim `u = 0` only at a vertex: the run along the rim is no edge of the face, and the
/// face stays refused by name.
#[test]
fn a_silhouette_along_a_box_rim_the_face_leaves_is_refused() {
    let body = paraboloid_polygons(&[&[[0.5, -0.5], [0.5, 0.5], [0.0, 0.0]]]);
    let got = run(&body, &view(v(1.0, 0.0, 0.0)));
    assert!(got.curves.is_empty(), "{:?}", got.curves);
    assert_eq!(got.unsupported.len(), 1, "{:?}", got.unsupported);
    assert_eq!(got.unsupported[0].why, Why::Refused(Refusal::AlongEdge));
}

/// Two squares either side of `u = 0` share that edge, and both lie on one surface: the
/// drawing does not draw an edge between faces of one surface, so the run along it would be
/// lost; both faces stay refused by name.
#[test]
fn a_silhouette_along_an_edge_between_faces_of_one_surface_is_refused() {
    let body = paraboloid_polygons(&[
        &[[0.0, -0.5], [0.5, -0.5], [0.5, 0.5], [0.0, 0.5]],
        &[[-0.5, -0.5], [0.0, -0.5], [0.0, 0.5], [-0.5, 0.5]],
    ]);
    let got = run(&body, &view(v(1.0, 0.0, 0.0)));
    assert!(got.curves.is_empty(), "{:?}", got.curves);
    assert_eq!(got.unsupported.len(), 2, "{:?}", got.unsupported);
    for u in &got.unsupported {
        assert_eq!(u.why, Why::Refused(Refusal::AlongEdge));
    }
}
