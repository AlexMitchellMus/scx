// Written for solidcorex. Apache-2.0.
//! A solid of revolution offset whole, read in its meridian plane (research 74 §97, `CO18`,
//! `CO19`): a cone grown with the round join balls its apex (its Steiner volume and area,
//! and the lineage of each face: the base's and the side's offsets, the rim's tube, the
//! apex's ball); a puck shrunk past its rounds runs its faces on, by either join, to the
//! closed-form cylinder; a cone asked alone keeps the round join's refusal at its apex.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Entity, FaceId, Origin};
use scx_check::{Class, Scope};
use scx_make::Turn;
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, Offset, OffsetError, OffsetUnsupported, offset_faces};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

fn doc() -> Document {
    Document::default()
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn acc() -> RelAccuracy {
    RelAccuracy::new(1e-12).unwrap()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        acc(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn surface_area(b: &Brep) -> f64 {
    area(
        b,
        acc(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// A full turn of `profile` about the frame's y axis.
fn revolved(profile: Vec<Segment>) -> Brep {
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let region = Region::new(profile, vec![], doc().resolution()).unwrap();
    scx_make::revolve(&region, &frame, Turn::Full, &doc())
        .unwrap()
        .body
}

fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(p(a[0], a[1]), p(b[0], b[1]))
        })
        .collect()
}

fn every(b: &Brep, d: f64) -> Vec<(FaceId, Length)> {
    b.faces().map(|f| (f.id(), Length::from_mm(d))).collect()
}

fn offset(b: &Brep, asks: &[(FaceId, Length)], join: Join) -> Result<Done<Offset>, OffsetError> {
    with_cx(|cx| offset_faces(b, asks, join, cx))
}

#[test]
fn a_cone_grown_round_balls_its_apex() {
    // Radius 3, height 4, slant 5; grown by 1 with the round join, the points within 1 of
    // the cone: Steiner's V + S d + M d^2 + 4 pi d^3 / 3 and S + 2 M d + 4 pi d^2, where the
    // integral of mean curvature M = pi (H + R (pi - beta)) gathers the rim's dihedral turn
    // pi - beta (beta = atan(4/3) the base angle) and the apex's.
    let (r, h, l, d) = (3.0, 4.0, 5.0, 1.0);
    let b = revolved(polygon(&[[0.0, 0.0], [r, 0.0], [0.0, h]]));
    let beta = fmath::atan2(h, r);
    let s = PI * (r * r + r * l);
    let m = PI * (h + r * (PI - beta));
    let want_v = PI * r * r * h / 3.0 + s * d + m * d * d + 4.0 * PI * d * d * d / 3.0;
    let want_a = s + 2.0 * m * d + 4.0 * PI * d * d;
    let run = || offset(&b, &every(&b, d), Join::Round).unwrap();
    let done = run();
    close(vol(&done.body), want_v);
    close(surface_area(&done.body), want_a);
    assert_eq!(class(&done.body), Class::Solid);
    assert_eq!(
        scx_record::encode(&done.body).unwrap(),
        scx_record::encode(&run().body).unwrap()
    );
    // Lineage: a ball about the apex, a tube about the rim, the base's and the side's own
    // offsets, each face from one of them.
    let (mut faces, mut edges, mut vertices) = (0, 0, 0);
    for (f, from) in &done.changes.faces.created {
        let surface = done.body.face(*f).unwrap().surface().clone();
        for o in from.as_slice() {
            match (o, &surface) {
                (Origin::Offset(Entity::Face(_)), Surface::Plane(_) | Surface::Cone(_)) => {
                    faces += 1;
                }
                (Origin::Offset(Entity::Edge(_)), Surface::Torus(_)) => edges += 1,
                (Origin::Offset(Entity::Vertex(_)), Surface::Sphere(_)) => vertices += 1,
                other => panic!("{other:?}"),
            }
        }
    }
    assert_eq!(
        [faces, edges, vertices],
        [2, 1, 1],
        "{:?}",
        done.changes.faces.created
    );
}

#[test]
fn a_cone_asked_alone_keeps_the_refusal_at_its_apex() {
    let b = revolved(polygon(&[[0.0, 0.0], [3.0, 0.0], [0.0, 4.0]]));
    let cone = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cone(_)))
        .unwrap()
        .id();
    match offset(&b, &[(cone, Length::from_mm(1.0))], Join::Round) {
        Err(OffsetError::Unsupported(OffsetUnsupported::Apex { face })) => assert_eq!(face, cone),
        other => panic!("{other:?}"),
    }
}

#[test]
fn a_puck_shrunk_past_its_rounds_runs_its_faces_on() {
    // Radius 5, height 4, both rims rounded by 1; shrunk by 1.5 the rounds turn inside out
    // and drop: the cylinder of radius 3.5 and height 1, by either join (eroding a convex
    // body is the intersection of its moved sides).
    let (r, h, k, d) = (5.0, 4.0, 1.0, -1.5);
    let ccw = Sense::Forward;
    let b = revolved(vec![
        Segment::line(p(0.0, 0.0), p(r - k, 0.0)),
        Segment::arc(p(r - k, k), p(r - k, 0.0), p(r, k), ccw),
        Segment::line(p(r, k), p(r, h - k)),
        Segment::arc(p(r - k, h - k), p(r, h - k), p(r - k, h), ccw),
        Segment::line(p(r - k, h), p(0.0, h)),
        Segment::line(p(0.0, h), p(0.0, 0.0)),
    ]);
    let want = PI * (r + d) * (r + d) * (h + 2.0 * d);
    for join in [Join::Extend, Join::Round] {
        let done = offset(&b, &every(&b, d), join).unwrap();
        close(vol(&done.body), want);
        assert_eq!(class(&done.body), Class::Solid);
        assert_eq!(done.body.faces().len(), 3, "{join:?}");
    }
}
