// Written for solidcorex. Apache-2.0.
//! Rounds that roll wholly over a narrow face onto the smooth face beyond (row `PF80`, the
//! pin's #23575 tests `a_tangent_chain_round_rolls_over_a_narrow_face_onto_the_smooth_face_beyond`
//! and `a_lone_curved_round_rolls_over_a_narrow_face_onto_the_smooth_face_beyond`).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment, Sense};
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
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn sound(case: &str, b: &Brep) {
    let class = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid, "{case}");
}

/// The edge of `b` whose middle is nearest `p`.
fn edge_near(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    let far = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => (0..=64)
            .map(|i| interval.min() + interval.length() * f64::from(i) / 64.0)
            .map(|t| (curve.point(t) - p).length())
            .fold(f64::INFINITY, f64::min),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    b.edges()
        .min_by(|a, b| far(a).total_cmp(&far(b)))
        .unwrap()
        .id()
}

fn round(b: &Brep, edges: &[EdgeId], r: f64) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx).map(|d| d.done.body))
}

fn prism(outer: Vec<Segment>, height: f64) -> Brep {
    with_cx(|cx| {
        let region = Region::new(outer, Vec::new(), cx.doc.resolution()).unwrap();
        extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(height)), cx)
            .unwrap()
            .body
    })
}

#[test]
fn a_tangent_chain_round_rolls_over_a_narrow_face_onto_the_smooth_face_beyond() {
    let p = Point2::new;
    let b = prism(
        vec![
            Segment::line(p(0.0, 0.0), p(20.0, 0.0)),
            Segment::line(p(20.0, 0.0), p(20.0, 20.0)),
            Segment::line(p(20.0, 20.0), p(0.0, 20.0)),
            Segment::line(p(0.0, 20.0), p(0.0, 0.0)),
        ],
        6.0,
    );
    let b = round(&b, &[edge_near(&b, [20.0, 0.0, 3.0])], 8.0).unwrap();
    let d = 8.0 * core::f64::consts::FRAC_1_SQRT_2;
    let bottom = [
        edge_near(&b, [6.0, 0.0, 0.0]),
        edge_near(&b, [12.0 + d, 8.0 - d, 0.0]),
        edge_near(&b, [20.0, 14.0, 0.0]),
    ];
    // a 0.1 strip (z 5.9 to 6) left tangent to the round of 5.9
    let b = round(&b, &bottom, 5.9).unwrap();
    sound("bottom", &b);
    let before = vol(&b);
    let top = [
        edge_near(&b, [6.0, 0.0, 6.0]),
        edge_near(&b, [12.0 + d, 8.0 - d, 6.0]),
        edge_near(&b, [20.0, 14.0, 6.0]),
    ];
    let a = round(&b, &top, 1.0).unwrap_or_else(|e| panic!("{e:?}"));
    sound("top", &a);
    assert!(vol(&a) < before);
}

#[test]
fn a_lone_curved_round_rolls_over_a_narrow_face_onto_the_smooth_face_beyond() {
    let p = Point2::new;
    let b = prism(
        vec![
            Segment::line(p(0.0, 0.0), p(12.0, 0.0)),
            Segment::arc(p(0.0, 0.0), p(12.0, 0.0), p(0.0, 12.0), Sense::Forward),
            Segment::line(p(0.0, 12.0), p(0.0, 0.0)),
        ],
        10.0,
    );
    let mid = 12.0 * core::f64::consts::FRAC_1_SQRT_2;
    // a 1.5 band of the cylinder (z 8.5 to 10) left tangent to the torus of 8.5
    let b = round(&b, &[edge_near(&b, [mid, mid, 0.0])], 8.5).unwrap();
    sound("bottom", &b);
    let before = vol(&b);
    let a = round(&b, &[edge_near(&b, [mid, mid, 10.0])], 3.0).unwrap_or_else(|e| panic!("{e:?}"));
    sound("top", &a);
    assert!(vol(&a) < before);
}
