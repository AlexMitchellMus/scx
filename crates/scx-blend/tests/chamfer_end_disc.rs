// Written for solidcorex. Apache-2.0.
//! A chamfer on a half cylinder's base edge that ends on the cylinder's end disc (the pin's
//! `issue_2843_round_on_tangent_line::the_chamfer_ends_on_the_end_disc`, #2843): the rail on
//! the flat runs on past the disc on its own face, and the disc's plane ends the chamfer
//! wherever the cylinder stands on the flat (PF1598).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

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

/// The edge whose middle is at `p`.
fn edge_at(b: &Brep, p: Point3) -> EdgeId {
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - p).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap_or_else(|| panic!("no edge at {p:?}"))
        .id()
}

/// The pin's operand: the box 30 x 20 x 20 with its vertical edge at the origin rounded R5,
/// joined with the r2 cylinder 6 long along +x through (x0, 0, 15), half of it out of the
/// box's front face y = 0. At `x0` = 5 its end disc stands on the line where the front face
/// runs tangent into the round.
fn operand(x0: f64) -> Brep {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let corner = Frame::new(Point3::ORIGIN, z, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let b = with_cx(|cx| scx_make::block(&corner, [mm(30.0), mm(20.0), mm(20.0)], cx))
        .unwrap()
        .body;
    let ask = BlendAsk {
        edges: vec![edge_at(&b, Point3::new(0.0, 0.0, 10.0))],
        size: Size::Radius(mm(5.0)),
        section: Section::Circle,
    };
    let b = with_cx(|cx| blend(&b, &[ask], cx)).unwrap().done.body;
    let axis = Frame::new(Point3::new(x0, 0.0, 15.0), Vec3::new(1.0, 0.0, 0.0), z).unwrap();
    let c = with_cx(|cx| scx_make::cylinder(&axis, mm(2.0), mm(6.0), cx))
        .unwrap()
        .body;
    with_cx(|cx| boolean(&b, &c, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The 0.5 chamfer (the chord of the 0.5 ball) on the cylinder's base edge at z = 13, the
/// line between it and the front face, ends on the disc's plane at both ends, wherever the
/// cylinder stands on the flat: the operand plus the prism 6 long over the section between
/// the chord, the face and the circle. The ball's centre is 0.5 off the face and 2.5 from
/// the axis, so its feet are (0, 15 - sqrt 6) on the face and 0.2 of the way round the
/// circle (sin) from the edge at (0, 13): the triangle of the feet and the edge,
/// 0.2 (sqrt 6 - 2), less the circle's segment between the edge and its foot,
/// 2 (asin 0.2 - 0.2). At 5 the rail on the flat ends on the seam; at 6 it runs on past
/// the disc on the flat and ends where the disc's plane crosses it.
#[test]
fn the_chamfer_ends_on_the_end_disc() {
    let base = 12000.0 - 500.0 * (1.0 - PI / 4.0) + 12.0 * PI;
    let section = 0.2 * (6.0_f64.sqrt() - 2.0) - 2.0 * (fmath::asin(0.2) - 0.2);
    let want = base + 6.0 * section;
    for x0 in [5.0, 6.0] {
        let b = operand(x0);
        let ask = BlendAsk {
            edges: vec![edge_at(&b, Point3::new(x0 + 3.0, 0.0, 13.0))],
            size: Size::Radius(mm(0.5)),
            section: Section::Chord,
        };
        let got = with_cx(|cx| blend(&b, &[ask], cx))
            .unwrap_or_else(|e| panic!("x0 {x0}: {e:?}"))
            .done
            .body;
        let class = with_cx(|cx| scx_check::check(&got, cx, Scope::Import).unwrap().class);
        assert_eq!(class, Class::Solid, "x0 {x0}");
        let v = vol(&got);
        assert!((v - want).abs() < 1e-6, "x0 {x0}: {v}, expected {want}");
    }
}
