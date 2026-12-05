// Written for solidcorex. Apache-2.0.
//! A corner round whose rail ends past the top under a foot round (the pin's #15767,
//! `tangent_rollover.rs`, SolidCraft #15641's test9: Fillet4 alone with Fillet3 present).
//!
//! The arm: the profile `(0,-65) (0,-40) (-72,-40) (-72,-90)`, the arc about `(-54,-90)` of
//! radius 18 through `(-54,-108)` to `(-36,-90)`, then `(-36,-65)`, swept 5 along z. The boss:
//! the cylinder about `(-54,-90)` of radius 18 and height 20, joined on. The boss's foot on
//! the arm's top rounded 5 (Fillet3). Then the arm's inner corner C = `(-36,-65)` rounded
//! `r4`: its rails are the lines along z through `(-36 + r4, -65)` and `(-36, -65 - r4)`, and
//! the round fills the section `r4^2 (1 - pi/4)` over the arm's height 5. Past
//! `r4 = 25 - sqrt 205` the rail on the side x = -36 reaches z = 5 past W, where the top's
//! edge on the side ends under the foot round.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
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

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

/// The edge whose curve passes nearest `p` at its middle.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let q = Point3::new(p[0], p[1], p[2]);
    let mut best = (f64::INFINITY, None);
    for e in b.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}: {}", best.0);
    best.1.unwrap()
}

fn round(case: &str, b: &Brep, e: EdgeId, r: f64) -> Brep {
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx))
        .unwrap_or_else(|err| panic!("{case}: {err:?}"))
        .done
        .body
}

/// The arm and boss, the boss's foot rounded 5 (the pin's `arm_boss_foot_only`).
fn arm_boss_foot() -> Brep {
    let doc = Document::default();
    let p = |x: f64, y: f64| Point2::new(x, y);
    let segs = vec![
        Segment::line(p(0.0, -65.0), p(0.0, -40.0)),
        Segment::line(p(0.0, -40.0), p(-72.0, -40.0)),
        Segment::line(p(-72.0, -40.0), p(-72.0, -90.0)),
        Segment::arc(p(-54.0, -90.0), p(-72.0, -90.0), p(-36.0, -90.0), Sense::Forward),
        Segment::line(p(-36.0, -90.0), p(-36.0, -65.0)),
        Segment::line(p(-36.0, -65.0), p(0.0, -65.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let arm = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(5.0)), &doc)
        .unwrap()
        .body;
    let axis = Frame::new(
        Point3::new(-54.0, -90.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let boss = with_cx(|cx| scx_make::cylinder(&axis, mm(18.0), mm(20.0), cx))
        .unwrap()
        .body;
    let b = with_cx(|cx| boolean(&arm, &boss, BooleanOp::Union, cx))
        .unwrap()
        .body;
    let foot = edge_at(&b, [-54.0, -72.0, 5.0]);
    round("the foot", &b, foot, 5.0)
}

/// The corner round `r4`: a sound solid, the round's section over the arm's height added.
fn corner_round_builds(r4: f64) {
    let b = arm_boss_foot();
    let before = vol(&b);
    let case = format!("r4 {r4}");
    let got = round(&case, &b, edge_at(&b, [-36.0, -65.0, 2.5]), r4);
    assert_eq!(class(&got), Class::Solid, "{case}");
    let want = before + 5.0 * r4 * r4 * (1.0 - PI / 4.0);
    let after = vol(&got);
    assert!(
        (after - want).abs() < 1e-6,
        "{case}: the volume {after}, not {want}"
    );
}

/// #15767: past `r4 = 25 - sqrt 205` (10.68) the rail on the side ends past the top's edge,
/// inside the side's lobe under the foot round; up to 25, where it reaches the side's
/// tangent edge into the boss.
#[test]
fn a_corner_round_whose_rail_ends_past_the_top_under_the_foot_round_builds() {
    for r4 in [10.8, 12.0, 15.0, 20.0, 24.0] {
        corner_round_builds(r4);
    }
}

/// Controls: below 10.68 the rail on the side meets the top on its edge, short of W.
#[test]
fn a_corner_round_whose_rail_ends_on_the_top_s_edge_builds() {
    for r4 in [8.0, 10.0, 10.6] {
        corner_round_builds(r4);
    }
}
