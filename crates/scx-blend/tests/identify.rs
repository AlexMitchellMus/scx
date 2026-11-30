// Written for solidcorex. Apache-2.0.
//! Round trips (research 78 LO6): rounds made by `blend`, found by
//! `scx_local::blend::identify` from each of their faces, and taken off by
//! `scx_local::blend::remove` back to the body before blending.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Blended, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_local::LocalError;
use scx_local::blend::{FilletChain, Recognised, RoundKind, identify, remove};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn block() -> Brep {
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(&f, [mm(10.0); 3], &Document::default())
        .unwrap()
        .body
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

fn rounded(body: &Brep, edges: Vec<EdgeId>, r: f64) -> Blended {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(body, &[ask], cx)).unwrap()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

fn solid(b: &Brep) {
    let class = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
}

/// The chain through every face of `faces`: one chain, the same from each, exactly `faces`.
fn one_chain(body: &Brep, faces: &[FaceId]) -> FilletChain {
    let mut want = faces.to_vec();
    want.sort_unstable();
    let mut chain = None;
    for &f in faces {
        let got = match with_cx(|cx| identify(body, f, cx)).unwrap() {
            Recognised::Found(c) => c,
            Recognised::NotRecognised { why } => panic!("{f:?}: {why:?}"),
        };
        assert_eq!(got.faces(), &want[..]);
        if let Some(c) = &chain {
            assert_eq!(&got, c);
        }
        chain = Some(got);
    }
    chain.unwrap()
}

/// The faces `blend` made: its rounds, and its balls (the only spheres on these bodies).
fn faces_of(got: &Blended) -> Vec<FaceId> {
    let body = &got.done.body;
    let mut all: Vec<FaceId> = got.made.iter().map(scx_blend::MadeFace::face).collect();
    all.extend(
        body.faces()
            .filter(|f| matches!(f.surface(), scx_surface::Surface::Sphere(_)))
            .map(scx_brep::Face::id),
    );
    all.sort_unstable();
    all.dedup();
    all
}

#[test]
fn a_block_edge_round_is_found_and_removed_back_to_the_block() {
    for r in [0.5, 2.0, 4.5] {
        let body = block();
        let got = rounded(&body, vec![edge_at(&body, p(5.0, 0.0, 10.0))], r);
        let out = &got.done.body;
        let chain = one_chain(out, &faces_of(&got));
        assert_eq!(chain.kinds(), &[RoundKind::Cylinder]);
        assert!(!chain.closed());
        let back = with_cx(|cx| remove(out, &[chain], cx)).unwrap().body;
        solid(&back);
        close(vol(&back), 1000.0);
        assert_eq!(back.faces().len(), 6);
    }
}

#[test]
fn a_cylinder_rim_torus_is_a_closed_ring_removed_back_to_the_cylinder() {
    for r in [0.5, 1.0, 2.0] {
        let body = made::cylinder(&Frame::WORLD, mm(5.0), mm(4.0), &Document::default())
            .unwrap()
            .body;
        let got = rounded(&body, vec![edge_at(&body, p(-5.0, 0.0, 4.0))], r);
        let out = &got.done.body;
        let chain = one_chain(out, &faces_of(&got));
        assert_eq!(chain.kinds(), &[RoundKind::Torus]);
        assert!(chain.closed());
        let back = with_cx(|cx| remove(out, &[chain], cx)).unwrap().body;
        solid(&back);
        close(vol(&back), PI * 25.0 * 4.0);
        assert_eq!(back.faces().len(), body.faces().len());
    }
}

/// Removal of chains past one round or ring: open (research 78, "LO6 as built"), refused
/// by name.
fn not_yet(body: &Brep, chain: &FilletChain) {
    let got = with_cx(|cx| remove(body, core::slice::from_ref(chain), cx));
    assert!(matches!(got, Err(LocalError::Unsupported(_))), "{got:?}");
}

#[test]
fn the_four_top_rounds_of_a_block_are_one_closed_chain_of_turns() {
    let body = block();
    let top = [
        p(5.0, 0.0, 10.0),
        p(10.0, 5.0, 10.0),
        p(5.0, 10.0, 10.0),
        p(0.0, 5.0, 10.0),
    ]
    .map(|q| edge_at(&body, q));
    let got = rounded(&body, top.to_vec(), 1.0);
    let out = &got.done.body;
    let chain = one_chain(out, &faces_of(&got));
    assert_eq!(chain.kinds(), &[RoundKind::Cylinder; 4]);
    assert!(chain.closed());
    not_yet(out, &chain);
}

#[test]
fn a_ball_corner_is_one_chain_from_each_of_its_four_faces() {
    let body = block();
    let corner =
        [p(5.0, 10.0, 10.0), p(10.0, 5.0, 10.0), p(10.0, 10.0, 5.0)].map(|q| edge_at(&body, q));
    let got = rounded(&body, corner.to_vec(), 1.0);
    let out = &got.done.body;
    let chain = one_chain(out, &faces_of(&got));
    let mut kinds = chain.kinds().to_vec();
    kinds.sort_unstable();
    assert_eq!(
        kinds,
        [
            RoundKind::Cylinder,
            RoundKind::Cylinder,
            RoundKind::Cylinder,
            RoundKind::Sphere
        ]
    );
    assert!(!chain.closed());
    not_yet(out, &chain);
}

#[test]
fn every_edge_of_a_block_rounded_is_one_closed_chain_of_twenty() {
    let body = block();
    let all: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).collect();
    let got = rounded(&body, all, 1.5);
    let out = &got.done.body;
    let chain = one_chain(out, &faces_of(&got));
    assert_eq!(chain.faces().len(), 12 + 8);
    assert!(chain.closed());
}

#[test]
fn a_tangent_line_and_arc_round_is_one_chain_of_two() {
    let doc = Document::default();
    let segs = vec![
        Segment::line(Point2::new(0.0, 0.0), Point2::new(10.0, 0.0)),
        Segment::arc(
            Point2::new(10.0, 5.0),
            Point2::new(10.0, 0.0),
            Point2::new(15.0, 5.0),
            Sense::Forward,
        ),
        Segment::line(Point2::new(15.0, 5.0), Point2::new(0.0, 5.0)),
        Segment::line(Point2::new(0.0, 5.0), Point2::new(0.0, 0.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let body = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(4.0)), &doc)
        .unwrap()
        .body;
    let k = 5.0 * core::f64::consts::FRAC_1_SQRT_2;
    let edges = vec![
        edge_at(&body, p(5.0, 0.0, 4.0)),
        edge_at(&body, p(10.0 + k, 5.0 - k, 4.0)),
    ];
    let got = rounded(&body, edges, 1.0);
    let out = &got.done.body;
    let chain = one_chain(out, &faces_of(&got));
    let mut kinds = chain.kinds().to_vec();
    kinds.sort_unstable();
    assert_eq!(kinds, [RoundKind::Cylinder, RoundKind::Torus]);
    assert!(!chain.closed());
    not_yet(out, &chain);
}
