// Written for solidcorex. Apache-2.0.
//! The pin's #24189 (tangency-labs/solidcore#3441): a round on a hole's rim whose piece on a
//! side face ends on a chamfer face at both ends.
//!
//! A block 100 x 60 x 80 whose upright edge at x = y = 0 is chamfered 30, cut by a hole of
//! radius 12 square to the chamfer face (axis (1, 1, 0) through (6, -16, 50)). The hole's rim
//! crosses the chamfer's edge with the side face y = 0 at z = 50 -+ sqrt(144 - 32): the rim's
//! piece on the side face is half an ellipse's arc and ends on the chamfer face at both ends.
//! At its far point P = (22 + 12 sqrt 2, 0, 50) the side face and the hole's wall meet at 45
//! degrees, so the round's section there is the ball's circle in the plane z = 50, its centre
//! r / sin(22.5 deg) from P along the wedge's bisector: the round lies r / sin(22.5 deg) - r
//! from P along it.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_bodyq::{PointClass, classify_point};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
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
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn blended(b: &Brep, edges: Vec<EdgeId>, size: Size, section: Section) -> Brep {
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    with_cx(|cx| blend(b, &[ask], cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .done
        .body
}

/// The edges whose curve's points at a few parameters all satisfy `on`.
fn edges(b: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=8).all(|i| {
                let t = interval.min() + interval.length() * f64::from(i) / 8.0;
                on(curve.point(t))
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

fn inside(b: &Brep, p: [f64; 3]) -> bool {
    let at = Point3::new(p[0], p[1], p[2]);
    match classify_point(b, at, &mut Budget::unlimited(), &Stop::new()).unwrap() {
        PointClass::In(r) => r != b.outside().id(),
        other => panic!("{p:?}: {other:?}"),
    }
}

/// #24189: the rim's pieces on the side face y = 0 rounded r 1.5 build one solid; the
/// corner at P is taken off up to the round, the material past it kept. The pin's counts go
/// from [8, 23, 16] to [10, 28, 19].
#[test]
fn a_round_on_a_holes_rim_ending_on_a_chamfer_face_at_both_ends_builds() {
    let s = 0.5_f64.sqrt();
    let cx = &mut PlainCx::new();
    let doc = Document::default();
    let block = scx_make::block(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [100.0, 60.0, 80.0].map(mm),
        &mut cx.cx(&doc),
    )
    .unwrap()
    .body;
    let upright = edges(&block, |p| p.x.abs() < 1e-9 && p.y.abs() < 1e-9);
    assert_eq!(upright.len(), 1);
    let chamfered = blended(
        &block,
        upright,
        Size::Chamfer(Chamfer::Equal(mm(30.0))),
        Section::Chord,
    );
    let hole = scx_make::cylinder(
        &frame([6.0, -16.0, 50.0], [s, s, 0.0], [-s, s, 0.0]),
        mm(12.0),
        mm(120.0),
        &mut cx.cx(&doc),
    )
    .unwrap()
    .body;
    let b = with_cx(|cx| boolean(&chamfered, &hole, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let was = counts(&b);
    assert_eq!(was[0], 8, "before: {was:?}");
    let axis_dist = |p: Point3| {
        let d = Vec3::new(p.x - 6.0, p.y + 16.0, p.z - 50.0);
        let along = (d.x + d.y) * s;
        (d.length() * d.length() - along * along).sqrt()
    };
    let rim = edges(&b, |p| {
        p.y.abs() < 1e-7 && (axis_dist(p) - 12.0).abs() < 1e-6
    });
    assert!(!rim.is_empty(), "no rim on y = 0");
    let r = 1.5;
    let p = [22.0 + 12.0 * 2.0_f64.sqrt(), 0.0, 50.0];
    let (c, d) = (scx_num::fmath::cos(PI / 8.0), scx_num::fmath::sin(PI / 8.0));
    let along = |t: f64| [p[0] + t * c, p[1] + t * d, p[2]];
    let reach = r / d - r;
    assert!(inside(&b, along(0.9 * reach)));
    let before = vol(&b);
    let pieces = rim.len();
    let got = blended(&b, rim, Size::Radius(mm(r)), Section::Circle);
    let class = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap().class);
    assert_eq!(class, Class::Solid);
    let now = counts(&got);
    assert_eq!(now[0], 8 + pieces, "after: {now:?} from {was:?}");
    assert!(vol(&got) < before);
    assert!(!inside(&got, along(0.9 * reach)));
    assert!(inside(&got, along(1.1 * reach)));
}
