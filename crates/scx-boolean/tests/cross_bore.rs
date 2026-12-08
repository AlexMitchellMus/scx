// Written for solidcorex. Apache-2.0.
//! A radial bore through a cylinder: an R20 cylinder about `z` (`z` 0..50) less an R3
//! cylinder along `x` (`x` -30..30) whose axis crosses it at `z = 25` (PF2054). The bore's
//! rims are the closed quartics where the walls meet, one vertex each where the bore's seam
//! crosses them. The boolean's own body must pass the full check: a rim cut a few
//! thousandths of a micron short of its closing point kept a span of coincident control
//! points there, which the check refuses as an inner pole (the pin's `HasInternalPole`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::cylinder;

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// The bore of radius `rb`, its axis moved by `off` (along `y`, along `z`), both seams
/// turned to `(cos, sin)` = `seam` about their axes.
fn bore(seam: [f64; 2], rb: f64, off: [f64; 2]) -> Brep {
    let doc = Document::default();
    let mm = Length::from_mm;
    let [c, s] = seam;
    let a = cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [c, s, 0.0]),
        mm(20.0),
        mm(50.0),
        &doc,
    )
    .unwrap()
    .body;
    let b = cylinder(
        &frame([-30.0, off[0], 25.0 + off[1]], [1.0, 0.0, 0.0], [0.0, c, s]),
        mm(rb),
        mm(60.0),
        &doc,
    )
    .unwrap()
    .body;
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&a, &b, BooleanOp::Subtract, &mut cx).unwrap().body
}

/// Holds `body` to the full check and the contract.
fn passes(body: &Brep, label: &str) {
    let doc = Document::default();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(body, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{label}: {:?}", found.list);
    assert!(found.undecided.is_empty(), "{label}: {:?}", found.undecided);
    scx_check::contract(body, &mut cx, Contacts::Refused)
        .unwrap_or_else(|e| panic!("{label}: contract {e:?}"));
}

/// SolidCraft's bore: both seams turned 0.6131 rad (the right rim closed 2.3e-9 short of
/// the seam's vertex before), and two more turns, one of which (0.6, 0.8) left both rims a
/// pole span.
#[test]
fn a_radial_bore_passes_the_full_check() {
    for seam in [
        [0.817_868_193_157_977_4, 0.575_405_612_260_173_8],
        [1.0, 0.0],
        [0.6, 0.8],
    ] {
        passes(&bore(seam, 3.0, [0.0, 0.0]), &format!("seam {seam:?}"));
    }
}

/// Bores off the axis and of other radii, each at its own seam turn.
#[test]
fn bores_off_the_axis_pass_the_full_check() {
    for (seam, rb, off) in [
        (0.013_f64, 2.5, [7.0, 0.0]),
        (1.584, 5.0, [0.0, 3.3]),
        (3.154, 0.8, [0.0, 0.0]),
        (4.725, 2.5, [7.0, 0.0]),
    ] {
        let (s, c) = fmath::sin_cos(seam);
        passes(
            &bore([c, s], rb, off),
            &format!("seam {seam} rb {rb} off {off:?}"),
        );
    }
}
