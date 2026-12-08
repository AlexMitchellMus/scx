// Written for solidcorex. Apache-2.0.
//! A front top round wider than the strip in front of a groove (row `PF2007`): a plate
//! 40 x 20 x 3 whose vertical corners are rounded at 4, less a groove `-10 <= x <= 10`,
//! `1 <= y <= 3`, `z >= 1`. The round of the front top edge (`y = 0`, `z = 3`) at a radius
//! over 1 is wider than the top's strip in front of the groove (an `Off` overflow): the pin's
//! crease trim runs it on across the groove's rim to its front wall, and at both ends on
//! through the corner cylinders, where the region is cut by the body. The region's cut faces
//! across the strip it is off (the groove's front wall) are the creases it runs on to, as
//! along the edge. The back top edge's round (radius 0.5) is asked beside it, or not.
//!
//! The pin builds all eight; its removed volumes and counts (faces, edges, vertices) are
//! recorded here (pin probe, `blend(Round, Corners::Filled)`).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn edge_at(body: &Brep, p: Point3) -> EdgeId {
    body.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=64).any(|i| {
                let t = interval.min() + interval.length() * f64::from(i) / 64.0;
                (curve.point(t) - p).length() < 1e-6
            }),
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

fn mass(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The plate less the groove.
fn part(cx: &mut Cx<'_>) -> Brep {
    let doc = Document::default();
    let mm = Length::from_mm;
    let p = Point2::new;
    let c = 4.0;
    let segs = vec![
        Segment::line(p(-16.0, 0.0), p(16.0, 0.0)),
        Segment::arc(p(16.0, c), p(16.0, 0.0), p(20.0, c), Sense::Forward),
        Segment::line(p(20.0, c), p(20.0, 20.0 - c)),
        Segment::arc(
            p(16.0, 20.0 - c),
            p(20.0, 20.0 - c),
            p(16.0, 20.0),
            Sense::Forward,
        ),
        Segment::line(p(16.0, 20.0), p(-16.0, 20.0)),
        Segment::arc(
            p(-16.0, 20.0 - c),
            p(-16.0, 20.0),
            p(-20.0, 20.0 - c),
            Sense::Forward,
        ),
        Segment::line(p(-20.0, 20.0 - c), p(-20.0, c)),
        Segment::arc(p(-16.0, c), p(-20.0, c), p(-16.0, 0.0), Sense::Forward),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let plate = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(3.0)), &doc)
        .unwrap()
        .body;
    let up = Frame::new(
        Point3::new(-10.0, 1.0, 1.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let groove = made::block(&up, [mm(20.0), mm(2.0), mm(5.0)], &doc)
        .unwrap()
        .body;
    scx_boolean::boolean(&plate, &groove, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body
}

/// The front top edge at `r` (and the back one at 0.5 with `back`) builds a solid that
/// takes the pin's volume, with the pin's counts.
fn judge(r: f64, back: bool, removed: f64, counts: [usize; 3]) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let part = part(&mut cx);
    let v0 = mass(&part);
    let mut asked = vec![(edge_at(&part, Point3::new(0.0, 0.0, 3.0)), r)];
    if back {
        asked.push((edge_at(&part, Point3::new(0.0, 20.0, 3.0)), 0.5));
    }
    let asks: Vec<BlendAsk> = asked
        .iter()
        .map(|&(e, r)| BlendAsk {
            edges: vec![e],
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        })
        .collect();
    let body = blend_with(&part, &asks, &BlendOptions::default(), &mut cx)
        .unwrap_or_else(|e| panic!("r {r} back {back}: {e:?}"))
        .done
        .body;
    let report = scx_check::check(&body, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "r {r} back {back}: {report:?}");
    scx_check::contract(&body, &mut cx, Contacts::Refused).unwrap();
    let got = v0 - mass(&body);
    assert!(
        ((got - removed) / removed).abs() < 1e-9,
        "r {r} back {back}: removed {got}, the pin {removed}"
    );
    let n = [
        body.faces().len(),
        body.edges().len(),
        body.vertices().len(),
    ];
    assert_eq!(n, counts, "r {r} back {back}");
}

#[test]
fn a_front_round_under_the_strip_s_width_builds_as_the_pin() {
    judge(0.5, false, 1.807_426_940_707, [16, 39, 26]);
    judge(0.5, true, 3.614_853_881_379, [17, 42, 28]);
}

#[test]
fn a_front_round_wider_than_the_strip_runs_on_to_the_groove_wall_as_the_pin() {
    for (r, alone, both) in [
        (1.2, 10.663_749_260_021, 12.471_176_200_693),
        (1.5, 16.552_776_473_583, 18.360_203_414_255),
        (2.5, 42.997_255_997_670, 44.804_682_938_343),
    ] {
        judge(r, false, alone, [16, 42, 28]);
        judge(r, true, both, [17, 45, 30]);
    }
}
