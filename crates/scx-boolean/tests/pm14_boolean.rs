// Written for solidcorex. Apache-2.0.
//! Two fixes of the pin's range 4b559ca428 to 02ff0aab6e that its tests state and scx's Boolean
//! must hold (research 80, PM1-4-d rows #22970 and #23465, built under `BO23m`).
//!
//! - #22970: two bodies that touch at one point of a cylinder's rim intersect to nothing, with
//!   no "an intersection was missed".
//! - #23465: a through cut whose profile joints are rounded to 9 decimals (the ends of
//!   consecutive segments 1e-9 mm apart, under the resolution) builds on an end face, closed,
//!   at the closed-form volume.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the tests check against, not code under test.
#![allow(clippy::disallowed_methods)]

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
use scx_testkit::bodies::made::{self, Region, Segment, Span, cylinder};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn volume(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-9).unwrap();
    scx_mass::volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn run(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    doc: Document,
) -> Result<Brep, scx_boolean::BooleanError> {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).map(|o| o.body)
}

fn block(lo: [f64; 3], hi: [f64; 3], doc: Document) -> Brep {
    let f = Frame::new(
        Point3::new(lo[0], lo[1], lo[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(
        &f,
        [mm(hi[0] - lo[0]), mm(hi[1] - lo[1]), mm(hi[2] - lo[2])],
        &doc,
    )
    .unwrap()
    .body
}

/// #22970: a cylinder of radius 5 and height 10 on the z axis, and a block whose lower corner
/// lies on the top rim at (5, 0, 10) and which is otherwise outside it.
#[test]
fn bodies_touching_at_one_point_of_a_cylinders_rim_intersect_to_nothing() {
    let doc = Document::default();
    let f = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let cyl = cylinder(&f, mm(5.0), mm(10.0), &doc).unwrap().body;
    let bx = block([5.0, 0.0, 10.0], [9.0, 4.0, 14.0], doc);
    match run(&cyl, &bx, BooleanOp::Intersect, doc) {
        Ok(b) => assert!(volume(&b).abs() < 1e-9 || b.faces().count() == 0),
        Err(e) => panic!("{e:?}: an intersection that is empty is not a failure"),
    }
    // and the union keeps both volumes
    let u = run(&cyl, &bx, BooleanOp::Union, doc).unwrap();
    let want = PI * 25.0 * 10.0 + 4.0 * 4.0 * 4.0;
    assert!(
        (volume(&u) - want).abs() <= 1e-9 * want,
        "{} against {want}",
        volume(&u)
    );
}

/// #23465: a 10 mm block cut through its end faces by a hexagonal prism whose profile's
/// joints are 1e-9 mm apart.
#[test]
fn a_through_cut_with_joints_rounded_to_nine_decimals_builds_closed() {
    let doc = Document::default();
    let r = 3.0_f64;
    let corner = |i: usize| {
        let a = PI / 3.0 * i as f64;
        [5.0 + r * a.cos(), 5.0 + r * a.sin()]
    };
    // each segment's own start is its corner moved 1e-9 mm, so the joint is 1e-9 mm open
    let segs = (0..6)
        .map(|i| {
            let (a, b) = (corner(i), corner((i + 1) % 6));
            let s = 1e-9;
            Segment::line(Point2::new(a[0] + s, a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let tool = made::extrude(&region, &Frame::WORLD, Span::new(mm(-1.0), mm(11.0)), &doc)
        .unwrap()
        .body;
    let plate = block([0.0, 0.0, 0.0], [10.0, 10.0, 10.0], doc);
    let cut = run(&plate, &tool, BooleanOp::Subtract, doc).unwrap();
    let hex = 3.0 * 3.0_f64.sqrt() / 2.0 * r * r;
    let want = 1000.0 - hex * 10.0;
    assert!(
        (volume(&cut) - want).abs() <= 1e-6 * want,
        "{} against {want}",
        volume(&cut)
    );
    scx_boolean::manifold(&cut).unwrap();
}
