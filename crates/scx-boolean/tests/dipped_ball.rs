// Written for solidcorex. Apache-2.0.
//! A ball dipped twice the zone tolerance into a block's face joins it (pin
//! `a_ball_dipped_twice_the_tolerance_into_a_swept_block_face_joins_it`, solidcore#23245, from
//! solidcraft#20878): the ball, r 15 centred at x = 64.99998, dips d = 2e-5 into the face
//! x = 50 of a 50 mm cube, on the block built as a box and on the block built as a square
//! extruded 50 along +z (four line walls). The union is one solid of volume
//! 125000 + 4500 pi - pi d^2 (3 r - d) / 3, judged against that closed form.
#![allow(
    clippy::disallowed_methods, // the closed form; the tested paths use fmath
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const D: f64 = 2e-5;
const R: f64 = 15.0;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn union(a: &Brep, b: &Brep) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Union, &mut cx)
        .unwrap_or_else(|e| panic!("union: {e:?}"))
        .body
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn ball() -> Brep {
    let at = Frame::new(Point3::new(50.0 + R - D, 25.0, 25.0), Vec3::Z, Vec3::X).unwrap();
    made::sphere(&at, mm(R), &Document::default()).unwrap().body
}

fn joins(block: &Brep, what: &str) {
    let u = union(block, &ball());
    let solids = u.regions().filter(|r| r.is_solid()).count();
    assert_eq!(solids, 1, "{what}: one solid");
    let want = 125_000.0 + 4.0 / 3.0 * PI * R.powi(3) - PI * D * D * (3.0 * R - D) / 3.0;
    let got = volume(&u);
    assert!(
        (got - want).abs() <= 1e-10 * want,
        "{what}: volume {got}, want {want}"
    );
}

#[test]
fn a_ball_dipped_twice_the_tolerance_into_a_box_face_joins_it() {
    let doc = Document::default();
    let block = made::block(&Frame::WORLD, [mm(50.0); 3], &doc)
        .unwrap()
        .body;
    joins(&block, "box");
}

#[test]
fn a_ball_dipped_twice_the_tolerance_into_a_swept_block_face_joins_it() {
    let doc = Document::default();
    let c = [[0.0, 0.0], [50.0, 0.0], [50.0, 50.0], [0.0, 50.0]];
    let segs = (0..4)
        .map(|i| {
            let (a, b) = (c[i], c[(i + 1) % 4]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let block = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(50.0)), &doc)
        .unwrap()
        .body;
    joins(&block, "swept");
}
