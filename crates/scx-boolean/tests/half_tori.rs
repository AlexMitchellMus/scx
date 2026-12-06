// Written for solidcorex. Apache-2.0.
//! brep-bench's `tangent/half-tori-overlapping`: the upper half of a torus (major 10, minor
//! 3, axis `z`) united with the half of the same torus on the side `x > 0`, made in a frame a
//! quarter turn about `z` from the first (its seams elsewhere). The two torus faces are one
//! surface over the quarter they share, and the union's torus face is the whole torus less
//! the quarter of its tube at `x < 0, z < 0`: a torus with one hole, which the merge cuts
//! along slits round both of its ways (`build::handles`). Its volume is three quarters of the
//! torus's, `3/4 * 2 pi^2 R r^2`; the pin gives 1332.3965941470638.

#![allow(
    missing_docs,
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
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, torus};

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

fn op(a: &Brep, b: &Brep, which: BooleanOp, doc: Document) -> Brep {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, which, &mut cx)
        .unwrap_or_else(|e| panic!("{which:?}: {e}"))
        .body;
    scx_check::contract(&body, &mut cx, scx_check::Contacts::Refused)
        .unwrap_or_else(|e| panic!("{which:?}: contract {e:?}"));
    body
}

fn cuboid(lo: [f64; 3], hi: [f64; 3], doc: Document) -> Brep {
    let frame = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    let size = [0, 1, 2].map(|i| Length::from_mm(hi[i] - lo[i]));
    block(&frame, size, &doc).unwrap().body
}

fn ring(x: Vec3, doc: Document) -> Brep {
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, x).unwrap();
    torus(&frame, Length::from_mm(10.0), Length::from_mm(3.0), &doc)
        .unwrap()
        .body
}

/// Either way round, the union is one torus face with slits, two half discs and the half
/// annulus, and three quarters of the torus.
#[test]
fn half_tori_overlapping_unite_into_a_torus_with_one_hole() {
    let doc = Document::default();
    let top = op(
        &ring(Vec3::X, doc),
        &cuboid([-14.0, -14.0, -4.0], [14.0, 14.0, 0.0], doc),
        BooleanOp::Subtract,
        doc,
    );
    let side = op(
        &ring(Vec3::Y, doc),
        &cuboid([-14.0, -14.0, -4.0], [0.0, 14.0, 4.0], doc),
        BooleanOp::Subtract,
        doc,
    );
    let want = 0.75 * 2.0 * PI * PI * 10.0 * 9.0;
    for (a, b) in [(&top, &side), (&side, &top)] {
        let union = op(a, b, BooleanOp::Union, doc);
        assert_eq!(
            union.faces().count(),
            4,
            "torus, two half discs, half annulus"
        );
        let got = volume(&union);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "volume {got}, want {want}"
        );
    }
}
