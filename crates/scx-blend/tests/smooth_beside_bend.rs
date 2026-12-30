// Written for solidcorex. Apache-2.0.
//! Smooth rounds ([`Section::Smooth`]) beside a face that bends across them (issue #3382): their
//! sections stay between the two faces, or the size is refused by name.
//!
//! The part is a round bar of radius 12 cut flat along it, 6 from its axis, and the round runs along a
//! long edge of the flat. Every section is the same plane curve, so what a round takes off is its
//! height times the area between the flat, the circle and the section.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{
    BlendAsk, Blended, Chain, InsertError, PlanError, Size, SizeError, TraceError, blend, trace,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{Fullness, Section, SmoothOrder};
use scx_testkit::bodies::made;

const TALL: f64 = 14.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn smooth(order: SmoothOrder, fullness: Fullness) -> Section {
    Section::Smooth { order, fullness }
}

/// The bar cut flat at x = 6: the larger part of it, whose edges are 120 degrees, or the smaller, of
/// 60.
fn bar(larger: bool) -> Brep {
    let doc = Document::default();
    let bar = made::cylinder(&Frame::WORLD, mm(12.0), mm(TALL), &doc)
        .unwrap()
        .body;
    let from = if larger { -20.0 } else { 6.0 };
    let corner = Frame::new(Point3::new(from, -20.0, -1.0), Vec3::Z, Vec3::X).unwrap();
    let keep = made::block(&corner, [26.0, 40.0, 20.0].map(mm), &doc)
        .unwrap()
        .body;
    boolean(
        &bar,
        &keep,
        BooleanOp::Intersect,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The long edge of the flat at y > 0.
fn long_edge(body: &Brep) -> EdgeId {
    let q = Point3::new(6.0, 108.0_f64.sqrt(), 0.5 * TALL);
    let mut on = body.edges().filter(|e| match e.shape() {
        EdgeShape::Curve { curve, interval } => (curve.point(interval.mid()) - q).length() < 1e-6,
        EdgeShape::Collapsed => false,
    });
    let e = on.next().expect("the edge");
    assert!(on.next().is_none());
    e.id()
}

fn round(body: &Brep, radius: f64, section: Section) -> Result<Blended, InsertError> {
    let ask = BlendAsk {
        edges: vec![long_edge(body)],
        size: Size::Radius(mm(radius)),
        section,
    };
    blend(body, &[ask], &mut PlainCx::new().cx(&Document::default()))
}

/// What the round is refused with, from the blend and from a trace on its own.
fn refusals(body: &Brep, radius: f64, section: Section) -> [SizeError; 2] {
    let blended = match round(body, radius, section).map(|b| volume_of(&b.done.body)) {
        Err(InsertError::Plan(PlanError::Read {
            cause: TraceError::Size { cause, .. },
            ..
        })) => cause,
        other => panic!("{radius} {section}: {other:?}"),
    };
    let chain = Chain::new(body, &[long_edge(body)]).unwrap();
    let (tol, mut budget) = (body.resolution().approx(), Budget::unlimited());
    let size = Size::Radius(mm(radius));
    let traced = match trace(body, &chain, &size, section, tol, &mut budget, &Stop::new()) {
        Err(TraceError::Size { cause, .. }) => cause,
        other => panic!("{radius} {section}: {:?}", other.map(|t| t.runs().len())),
    };
    [blended, traced]
}

fn volume_of(body: &Brep) -> f64 {
    let share = RelAccuracy::new(1e-9).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(body, share, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}
/// A size whose section would pass out through a face is refused by name, with how far it would, by a
/// blend and by a trace on its own. How far is the most the plane curve worked out apart from this
/// code stands past the circle; the places read on a section miss at most a tenth of it.
#[test]
fn a_section_that_leaves_the_part_is_refused_by_name() {
    let body = bar(true);
    for (order, fullness, radius, want) in [
        (SmoothOrder::G2, Fullness::Unimodal, 1.5, 2.9e-4),
        (SmoothOrder::G2, Fullness::EqualArea, 3.0, 5.0e-4),
        (SmoothOrder::G3, Fullness::Unimodal, 1.5, 1.31e-4),
        (SmoothOrder::G3, Fullness::Unimodal, 3.0, 6.64e-3),
    ] {
        for got in refusals(&body, radius, smooth(order, fullness)) {
            let SizeError::SectionLeavesFace { by, .. } = got else {
                panic!("{got:?}");
            };
            assert_eq!(got.name(), "size_section_leaves_face");
            assert!((by / want - 1.0).abs() < 0.1, "{radius}: {by} for {want}");
        }
    }
}

/// One that stays inside to the resolution builds as it did.
#[test]
fn a_section_inside_to_the_resolution_builds() {
    let on = smooth(SmoothOrder::G2, Fullness::EqualArea);
    let v = volume_of(&round(&bar(true), 1.5, on).unwrap().done.body);
    assert!((v - 5093.4192).abs() < 2e-3, "{v}");
}
