// Written for solidcorex. Apache-2.0.
//! A cutter whose face a pocket's upright edge touches along its length (PF902): block
//! 20 x 20 x 10 with a pocket (2.5, 2.5)-(6.5, 6.5) from z = 5 up, less the corner prism
//! x + y < 5. The prism's slanted face meets the pocket only along the pocket's corner edge
//! (2.5, 2.5, 5..10), and the face's first inside point fell on that edge: the subtraction
//! stopped at `Defect(Classify { operand: 1 })`. A point on the other operand's boundary
//! says nothing of the side (the pin's `classify_remaining` takes its next point), so the
//! face's other inside points place it.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::made::{Span, extrude};

/// The closed polygon through `pts`, extruded over `z`.
fn prism(pts: &[(f64, f64)], z: [f64; 2]) -> Brep {
    let doc = Document::default();
    let segs = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(Point3::new(0.0, 0.0, z[0]), Vec3::Z, Vec3::X).unwrap();
    extrude(
        &region,
        &frame,
        Span::new(Length::from_mm(0.0), Length::from_mm(z[1] - z[0])),
        &doc,
    )
    .unwrap()
    .body
}

fn cut(a: &Brep, b: &Brep) -> Result<Brep, BooleanError> {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = scx_num::budget::Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Subtract, &mut cx).map(|r| r.body)
}

fn square(lo: f64, hi: f64) -> [(f64, f64); 4] {
    [(lo, lo), (hi, lo), (hi, hi), (lo, hi)]
}

#[test]
fn a_cutter_face_touched_along_a_pocket_edge_is_placed() {
    let block = prism(&square(0.0, 20.0), [0.0, 10.0]);
    let corner = prism(&[(0.0, 0.0), (5.0, 0.0), (0.0, 5.0)], [0.0, 10.0]);
    // from 5 the slanted face's first inside point is on the pocket's edge; from 6 it is
    // below the pocket's floor, in the block
    for from in [5.0, 6.0] {
        let pocketed = cut(&block, &prism(&square(2.5, 6.5), [from, 12.0])).unwrap();
        let r = cut(&pocketed, &corner).unwrap_or_else(|e| panic!("from {from}: {e:?}"));
        // the block, the pocket's walls and floor, and the slanted face
        assert_eq!(r.faces().count(), 12, "from {from}");
        let v = volume(&r);
        let want = 4000.0 - 16.0 * (10.0 - from) - 125.0;
        assert!(
            (v - want).abs() < 1e-6,
            "from {from}: volume {v}, want {want}"
        );
    }
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut scx_num::budget::Budget::unlimited(),
        &scx_num::budget::Stop::new(),
    )
    .unwrap()
    .value
}
