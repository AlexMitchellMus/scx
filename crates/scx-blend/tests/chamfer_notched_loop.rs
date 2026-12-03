// Written for solidcorex. Apache-2.0.
//! A chamfer wider than a short edge of its loop builds (the pin's #22797, its
//! `calc_line_spine_chamfer_geom`): scx builds a chamfer between planes on a line edge as
//! its plane in closed form, so the short notch sides take their chamfer as the loop's
//! longer edges do.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn block(at: Point3, size: [f64; 3]) -> Brep {
    let frame = Frame::new(at, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    made::block(&frame, size.map(mm), &Document::default())
        .unwrap()
        .body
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

/// The edge through `q`: its ends' segment holds it.
fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let point = |v| body.vertex(v).unwrap().point();
    body.edges()
        .find(|e| {
            let [a, b] = e.ends().map(point);
            let (ab, aq) = (b - a, q - a);
            let t = aq.dot(ab) / ab.dot(ab);
            (0.0..=1.0).contains(&t) && (aq - ab * t).length() < 1e-9
        })
        .unwrap_or_else(|| panic!("no edge at {q:?}"))
        .id()
}

fn top(body: &Brep) -> FaceId {
    body.faces()
        .find(|f| match f.surface() {
            Surface::Plane(s) => {
                let o = s.frame().origin();
                s.frame()
                    .z()
                    .as_vec()
                    .cross(Vec3::new(0.0, 0.0, 1.0))
                    .length()
                    < 1e-12
                    && (o.z - 25.0).abs() < 1e-9
            }
            _ => false,
        })
        .unwrap()
        .id()
}

/// The pin's notched block (#22797): 60 x 40 x 25, less a 4.8 x 4.8 notch 12.5 deep centred
/// on its top's +Y edge.
fn notched_block() -> Brep {
    let b = block(p(-30.0, -20.0, 0.0), [60.0, 40.0, 25.0]);
    let cut = block(p(-2.4, 17.6, 12.5), [4.8, 4.8, 12.5]);
    with_cx(|cx| boolean(&b, &cut, BooleanOp::Subtract, cx).unwrap().body)
}

/// The top's outer loop, the notch's three edges with it.
fn notched_loop(b: &Brep) -> Vec<EdgeId> {
    [
        p(0.0, -20.0, 25.0),
        p(30.0, 0.0, 25.0),
        p(-30.0, 0.0, 25.0),
        p(-15.0, 20.0, 25.0),
        p(15.0, 20.0, 25.0),
        p(0.0, 17.6, 25.0),
        p(-2.4, 18.8, 25.0),
        p(2.4, 18.8, 25.0),
    ]
    .into_iter()
    .map(|q| edge_at(b, q))
    .collect()
}

/// The pin's closed form: at depth `d <= b` each chamfer plane has moved in by
/// `t = a (1 - d / b)`, the section the top's outline offset by `t` with sharp corners,
/// `A(t) = (60 - 2t)(40 - 2t) - 2.4 (4.8 + 2t)`; the notch is deeper than `b`, so
/// `V = 59856 - b (102.4 a - 4 a^2 / 3)`.
fn notched_volume(a: f64, b: f64) -> f64 {
    59856.0 - b * (102.4 * a - 4.0 * a * a / 3.0)
}

/// The pin's `a_notched_loop_s_chamfer_wider_than_the_notch_s_side_edges_builds`: the top's
/// loop chamfered `a` across the top and `b` down the walls; the notch's side edges are 2.4
/// long, shorter than `a` in all but the first.
#[test]
fn a_notched_loop_s_chamfer_wider_than_the_notch_s_side_edges_builds() {
    let body = notched_block();
    assert!((vol(&body) - 59856.0).abs() <= 1e-9 * 59856.0);
    let edges = notched_loop(&body);
    let along = top(&body);
    for (a, b) in [(2.0, 1.0), (4.0, 2.0), (3.0, 3.0), (2.8, 2.8), (4.0, 4.0)] {
        let asks = [BlendAsk {
            edges: edges.clone(),
            size: Size::Chamfer(Chamfer::Distances {
                first: mm(a),
                second: mm(b),
                along,
            }),
            section: Section::Chord,
        }];
        let done = with_cx(|cx| blend(&body, &asks, cx));
        let done = done.unwrap_or_else(|e| panic!("{a} x {b}: {e:?}"));
        let out = &done.done.body;
        let (v, want) = (vol(out), notched_volume(a, b));
        assert!((v - want).abs() <= 1e-9 * want, "{a} x {b}: {v} vs {want}");
        assert_eq!(out.faces().count(), 18, "{a} x {b}");
    }
}
