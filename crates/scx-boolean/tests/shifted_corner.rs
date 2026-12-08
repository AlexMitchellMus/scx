// Written for solidcorex. Apache-2.0.
//! Thin plates joined where one corner is shifted by a hair (pin #22139, #26521; PF1280's
//! operand-tolerance rows). A plate `[0, 70] x [0, 35] x [0, 0.3]` and, under it, a plate
//! `0.6` thick over the same rectangle with its first corner at `(d, d)`, `d = 2e-5`: the
//! pin's two drops of that corner on the upper plate's two edges at the origin were two
//! places within its intersection band, and its join failed until it set the operands'
//! resolution from their separation. The join is one closed solid whose volume is the two
//! plates' (the shoelace takes `d (70 + 35) / 2` from the lower rectangle's area).

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_testkit::bodies::made::{Region, Segment, Span, extrude};

fn plate(corners: &[[f64; 2]], z: [f64; 2], doc: Document) -> Brep {
    let segs = corners
        .iter()
        .zip(corners.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1])))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(z[0]), Length::from_mm(z[1]));
    extrude(&region, &Frame::WORLD, span, &doc).unwrap().body
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
fn joining_thin_plates_with_a_slightly_shifted_corner_builds() {
    let doc = Document::default();
    let d = 2e-5;
    let top = plate(
        &[[0.0, 0.0], [70.0, 0.0], [70.0, 35.0], [0.0, 35.0]],
        [0.0, 0.3],
        doc,
    );
    let lower = plate(
        &[[d, d], [70.0, 0.0], [70.0, 35.0], [0.0, 35.0]],
        [-0.6, 0.0],
        doc,
    );
    let mut px = PlainCx::new();
    let cx = &mut px.cx(&doc);
    let body = boolean(&top, &lower, BooleanOp::Union, cx).unwrap().body;
    scx_check::contract(&body, cx, Contacts::Refused).unwrap();
    assert_eq!(body.regions().count(), 2, "the outside and one solid");
    let want = 70.0 * 35.0 * 0.3 + (70.0 * 35.0 - d * (70.0 + 35.0) / 2.0) * 0.6;
    let got = volume(&body);
    assert!((got - want).abs() <= 1e-8 * want, "volume {got} vs {want}");
}
