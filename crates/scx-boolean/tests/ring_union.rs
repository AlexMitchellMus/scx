// Written for solidcorex. Apache-2.0.
//! Unions that close a ring (`sweeps/5324`): the two operands' top faces join along
//! two separate edges into one face with a hole, whose outer loop the merge must write
//! first. Square ring 64 x 44 outside, 56 x 36 inside, 4 thick, cut straight or mitred at a
//! corner: one body of ten faces, V = 4 (64*44 - 56*36) = 3200 and A = 3200, in either
//! operand order.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::made::{Span, extrude};

/// The closed polygon through `pts`, extruded z -2..2.
fn prism(pts: &[(f64, f64)]) -> Brep {
    let doc = Document::default();
    let segs = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(Point3::new(0.0, 0.0, -2.0), Vec3::Z, Vec3::X).unwrap();
    extrude(
        &region,
        &frame,
        Span::new(Length::from_mm(0.0), Length::from_mm(4.0)),
        &doc,
    )
    .unwrap()
    .body
}

fn union(a: &Brep, b: &Brep) -> Brep {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Union, &mut cx).unwrap().body
}

fn mass(b: &Brep) -> (f64, f64) {
    let acc = scx_mass::RelAccuracy::new(1e-9).unwrap();
    let v = scx_mass::volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let a = scx_mass::area(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    (v, a)
}

fn ring_of(a: &Brep, b: &Brep) {
    for (x, y) in [(a, b), (b, a)] {
        let r = union(x, y);
        let (v, area) = mass(&r);
        assert!((v - 3200.0).abs() < 1e-6, "volume {v}");
        assert!((area - 3200.0).abs() < 1e-6, "area {area}");
        assert_eq!(r.faces().count(), 10);
        let holed = r.faces().filter(|f| f.loops().count() == 2).count();
        assert_eq!(holed, 2, "the top and bottom faces each have a hole");
    }
}

#[test]
fn ring_closed_by_a_square_cut_bar() {
    let a = prism(&[
        (0.0, -22.0),
        (32.0, -22.0),
        (32.0, 22.0),
        (-32.0, 22.0),
        (-32.0, -22.0),
        (-10.0, -22.0),
        (-10.0, -18.0),
        (-28.0, -18.0),
        (-28.0, 18.0),
        (28.0, 18.0),
        (28.0, -18.0),
        (0.0, -18.0),
    ]);
    let b = prism(&[(-10.0, -22.0), (0.0, -22.0), (0.0, -18.0), (-10.0, -18.0)]);
    ring_of(&a, &b);
}

#[test]
fn ring_closed_by_a_mitred_bar() {
    let a = prism(&[
        (0.0, -22.0),
        (32.0, -22.0),
        (32.0, 22.0),
        (-32.0, 22.0),
        (-32.0, -22.0),
        (-28.0, -18.0),
        (-28.0, 18.0),
        (28.0, 18.0),
        (28.0, -18.0),
        (0.0, -18.0),
    ]);
    let b = prism(&[(-32.0, -22.0), (0.0, -22.0), (0.0, -18.0), (-28.0, -18.0)]);
    ring_of(&a, &b);
}
