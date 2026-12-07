// Written for solidcorex. Apache-2.0.
//! The four top rims of a rectangular through hole rounded together in one call (row
//! `PF1932`). A 30 x 20 x 10 block with a 10 x 6 hole through its middle; the hole's top rims
//! (32 long in all) rounded `r = 1`. The rims are convex and the hole's upright corner edges
//! concave, so at each corner the rounds and the side edge differ in convexity.
//!
//! - scx's default turn ([`TurnChoice::Auto`], row `PF505`) swings the ball round the upright
//!   edge, the corner the swept turn's horn torus: per corner it keeps
//!   `(1 - pi/4)(5/3 - pi/2) r^3` that a mitre cuts, so
//!   `V = 5400 - 32 (1 - pi/4) r^2 - pi (5/3 - pi/2) r^3`.
//! - The pin's default, and [`TurnChoice::Mitre`] here, mitres each corner on the bisector
//!   plane: `V = 5400 - (1 - pi/4)(32 + 8 c) r^2`, `c = (5/6 - pi/4) / (1 - pi/4)`
//!   (the pin's answer, 5392.7492598692).
//!
//! The two differ by `4 (1 - pi/4)(5/3 - pi/2)` = 0.0823: `bug:mitred-round-turn` in docs/12.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Size, TurnChoice, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

/// How far a volume may lie from its closed form, relative: the pin's `CLOSED_FORM_REL`.
const CLOSED_FORM_REL: f64 = 1e-9;

fn block(o: [f64; 3], size: [f64; 3]) -> Brep {
    let doc = Document::default();
    let f = Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(&f, size.map(Length::from_mm), &doc)
        .unwrap()
        .body
}

fn pick(b: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    b.edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (curve.point(interval.mid()) - q).length() < 0.1
        })
        .expect("an edge there")
        .id()
}

/// The block with its hole, the hole's top rims rounded r 1 with `turn`: one sound solid; its
/// volume and how many tori it has.
fn rounded(turn: TurnChoice) -> (f64, usize) {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let body = block([0.0; 3], [30.0, 20.0, 10.0]);
    let hole = block([10.0, 7.0, -1.0], [10.0, 6.0, 12.0]);
    let b = boolean(&body, &hole, BooleanOp::Subtract, &mut plain.cx(&doc))
        .unwrap()
        .body;
    let edges = vec![
        pick(&b, [15.0, 7.0, 10.0]),
        pick(&b, [15.0, 13.0, 10.0]),
        pick(&b, [10.0, 10.0, 10.0]),
        pick(&b, [20.0, 10.0, 10.0]),
    ];
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(1.0)),
        section: Section::Circle,
    };
    let opts = BlendOptions {
        turn,
        ..BlendOptions::default()
    };
    let out = blend_with(&b, &[ask], &opts, &mut plain.cx(&doc))
        .unwrap()
        .done
        .body;
    let report = scx_check::check(&out, &mut plain.cx(&doc), Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    let v = volume(
        &out,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let tori = out
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Torus(_)))
        .count();
    (v, tori)
}

fn assert_near(v: f64, want: f64) {
    assert!(
        (v - want).abs() <= CLOSED_FORM_REL * want,
        "volume {v:.12}, closed form {want:.12}"
    );
}

/// The default turn: the ball's horn torus at each of the four corners.
#[test]
fn hole_rims_rounded_turn_the_ball_round_each_corner() {
    let (v, tori) = rounded(TurnChoice::Auto);
    assert_eq!(tori, 4);
    let s = 1.0 - PI / 4.0;
    assert_near(v, 5400.0 - 32.0 * s - PI * (5.0 / 3.0 - PI / 2.0));
}

/// The mitre asked: the pin's volume, the mitred closed form.
#[test]
fn hole_rims_rounded_with_the_mitre_take_the_pin_s_volume() {
    let (v, tori) = rounded(TurnChoice::Mitre);
    assert_eq!(tori, 0);
    let s = 1.0 - PI / 4.0;
    let c = (5.0 / 6.0 - PI / 4.0) / s;
    let want = 5400.0 - s * (32.0 + 8.0 * c);
    assert_near(v, want);
    assert_near(want, 5392.7492598692);
}
