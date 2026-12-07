// Written for solidcorex. Apache-2.0.
//! PF1685: a rod running into a round thread's first part. The thread is a circle of radius
//! `0.4` about `(5.5, 0.5)` swept half a turn about the y axis at pitch 2; the rod's end
//! circle is the thread's start rim and the rod runs into the thread (`-z`). The rod's wall
//! and the screw wall hold the rim circle and touch at its two points on `y = 0.5`, where
//! the curve the rod's wall leaves the thread along meets the rim.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{Screw, ScrewAxis, Walls, cylinder, screw};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::check::{Tolerance, violations};

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("{e:?}"))
    .value
}

/// The thread less the rod builds, contract-clean, at the pin's volume (`8.215501084680806`;
/// a Monte Carlo of the overlap, 4e6 samples, gives `0.46971 +- 6e-5` of the rod's `0.16 pi`,
/// so `8.21554 +- 6e-5`). The march's exit on the shared rim, which is all intersection
/// there, is placed where the walls touch (`March::stretch_touch`), not where the exit solve
/// happened to land 1.3e-3 along the rim (once `SsiPair { Cylinder, Procedural,
/// Uncertified }`). The union and the rod less the thread still refuse (`Nurbs { Imprint }`:
/// a pcurve on the screw wall off it by up to 1.8e-5), docs/88 ssi48 slice 1.
#[test]
fn the_thread_less_a_rod_run_into_its_first_part_builds() {
    let doc = Document::default();
    let plain = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let seg = Segment::circle_seamed_at(
        Point2::new(5.5, 0.5),
        0.4,
        Point2::new(5.9, 0.5),
        Sense::Forward,
    )
    .unwrap();
    let region = Region::new(vec![seg], vec![], doc.resolution()).unwrap();
    let motion = Screw {
        pitch: 2.0,
        turns: 0.5,
        law: vec![],
        walls: Walls::Pieces,
    };
    let wound = screw(
        &region,
        &plain,
        ScrewAxis::of(&plain),
        &motion,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let rod = cylinder(
        &frame([5.5, 0.5, 0.0], [0.0, 0.0, -1.0], [0.0, -1.0, 0.0]),
        Length::from_mm(0.4),
        Length::from_mm(1.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let settings = Settings::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = boolean(&wound, &rod, BooleanOp::Subtract, &mut cx)
        .unwrap_or_else(|e| panic!("{e:?}"))
        .body;
    let bad = violations(
        &got.edit(),
        Tolerance {
            space: 1e-5,
            uv: 1e-9,
        },
    );
    assert!(bad.is_empty(), "{bad:?}");
    let (v, pin) = (volume(&got), 8.215_501_084_680_806);
    assert!((v - pin).abs() <= 1e-6 * pin, "{v} vs the pin's {pin}");
    // The thread's own volume, by Pappus, less the most the rod can take.
    assert!(v < 0.5 * 2.0 * PI * 5.5 * PI * 0.16);
}
