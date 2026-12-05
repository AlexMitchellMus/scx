// Written for solidcorex. Apache-2.0.
//! A sphere of radius 25 less a cylinder of radius 15 along y, its axis 10.1 above the
//! centre (the pin's #17224, row `PF1138`): the cylinder's top pokes out of the sphere, so
//! their one intersection loop runs round the hole at both sides and over the top through
//! two knife tips, where the faces meet at about 4 degrees. The loop's three edges are one
//! chain. Its long edge turns back on itself in the cylinder's angle at a tip (its trace
//! folds there and runs on the centre curve), and each support's seam ends on the chain,
//! so the rails cross both seams.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_make::{cylinder, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The sphere less the cylinder.
fn cut() -> Brep {
    let doc = Document::default();
    let ball = sphere(&Frame::WORLD, mm(25.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let axis = Frame::new(
        Point3::new(0.0, -30.0, 10.1),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let bar = cylinder(&axis, mm(15.0), mm(60.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&ball, &bar, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The loop's edges: those on both the sphere and the cylinder.
fn loop_edges(body: &Brep) -> Vec<scx_brep::EdgeId> {
    body.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let p = curve.point(interval.mid());
                let on_sphere = (p.to_vec().length() - 25.0).abs() < 1e-6;
                let on_bar = (scx_num::fmath::hypot(p.x, p.z - 10.1) - 15.0).abs() < 1e-6;
                on_sphere && on_bar
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The loop rounded at radius `r`: its volume, the body checked clean.
fn rounded(body: &Brep, r: f64) -> f64 {
    let asks = [BlendAsk {
        edges: loop_edges(body),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    assert_eq!(asks[0].edges.len(), 3, "the loop is three edges");
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = blend_with(body, &asks, &BlendOptions::default(), &mut cx)
        .unwrap_or_else(|e| panic!("r {r}: {e:?}"));
    let out = &done.done.body;
    let found = scx_check::check(out, &mut cx, scx_check::Scope::Import).unwrap();
    assert!(found.list.is_empty(), "r {r}: {:?}", found.list);
    vol(out)
}

/// Before `PF1138` the long edge's trace folded at the far tip and its centre-curve march
/// ended at its first step (the edge's end plane faces its start), so the blend was refused
/// there; past that, the rail ending on the sphere's seam closed with a span an ulp long,
/// and the cylinder's loop, all rails once its seam was taken, was left a period open.
/// At 2 the pin builds it, 36554.03 (its #17224 replay); scx agrees.
#[test]
fn a_loop_through_two_knife_tips_rounds_as_the_pin_does() {
    let body = cut();
    let v = rounded(&body, 2.0);
    assert!((v - 36554.03).abs() < 0.01, "volume {v}");
}

/// At 6 the pin refuses the round as too large, naming about 3.72: the largest ball that
/// touches the cylinder's seam, `(297.99 - y^2) / 80`, since its rails no longer cross that
/// seam. The seam is no edge of the solid: the ball's centres at 6 are
/// the closed loop `y^2 = 22.01 - 20.2 z` on the sphere of radius 19 and the cylinder of
/// radius 21, so the round exists, and scx builds it: 29812.25, less than at 2 (the
/// volumes at 1, 2, 3, 4, 5 and 6 fall in turn).
#[test]
fn a_loop_through_two_knife_tips_rounds_past_the_cylinder_seam() {
    let body = cut();
    let v = rounded(&body, 6.0);
    assert!((v - 29812.25).abs() < 0.01, "volume {v}");
}
