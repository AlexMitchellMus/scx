// Written for solidcorex. Apache-2.0.
//! A closed shell of a cut ball with seven holes (rig 19692, the pin's #19692, row PF1277).
//! A ball r 1200 is cut flat at z = 720, where its rim is the circle r 960. It has a blind
//! hole r 115, 960 deep from z = -240, on an axis at x = 844.9999 (its side runs 1e-4 inside
//! the rim). It also has six holes r 95, 770 deep from z = -50, on a circle r 285. Shelled
//! closed with walls of 120, the big hole's offset r 235 breaks through the cut's offset plane
//! at z = 600, and the six holes' offsets r 215 run into each other. The offset refuses that
//! change of topology, and the shell is built by the feature split (`features`): the cut ball
//! moved in, less each hole grown out, less from the body.
//!
//! Closed form (the case's): the cut ball, (4/3) pi 1200^3 - pi 480^2 (3 1200 - 480) / 3,
//! less the holes, pi 115^2 960 + 6 pi 95^2 770: 6314577671.7705825. Less the void, the
//! integral over z in [-1080, 600] of its section, exact by Green's theorem between the
//! section's kinks: 3934330207.5531203. Shell 2380247464.2174622.
//!
//! This is the pin's kernel case `shell/19692-shell-closed-cut-sphere-hole-by-rim` run in scx
//! (row TG58): its operands, cuts, wall and closed form, in two shells (the outer and the
//! void's). The pin's file extrudes the cuts' profiles; here they are the primitives
//! (`scx_make`), as the file's own note says its cut bodies could not be stored as records.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn up(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

fn hole(o: [f64; 3], r: f64, h: f64) -> Brep {
    with_cx(|cx| scx_make::cylinder(&up(o), mm(r), mm(h), cx))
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

fn part() -> Brep {
    let ball = with_cx(|cx| scx_make::sphere(&up([0.0; 3]), mm(1200.0), cx))
        .unwrap()
        .body;
    let above = with_cx(|cx| {
        scx_make::block(
            &up([-1201.0, -1201.0, 720.0]),
            [2402.0, 2402.0, 1200.0].map(mm),
            cx,
        )
    })
    .unwrap()
    .body;
    let mut b = op(&ball, &above, BooleanOp::Subtract);
    b = op(
        &b,
        &hole([844.9999, 0.0, -240.0], 115.0, 960.0),
        BooleanOp::Subtract,
    );
    for k in 0..6 {
        let a = f64::from(k) * core::f64::consts::FRAC_PI_3;
        let o = [
            285.0 * scx_num::fmath::cos(a),
            285.0 * scx_num::fmath::sin(a),
            -50.0,
        ];
        b = op(&b, &hole(o, 95.0, 770.0), BooleanOp::Subtract);
    }
    b
}

#[test]
fn a_cut_ball_with_seven_holes_shells_closed_to_its_closed_form() {
    let b = part();
    let out = with_cx(|cx| shell(&b, &[], mm(-120.0), Join::Extend, cx))
        .unwrap()
        .body;
    let want = 2_380_247_464.217_462_2;
    let v = vol(&out);
    assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
    let class = with_cx(|cx| scx_check::check(&out, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
    // the pin's case file: one body, two shells (the outer and the void's). The solid's region
    // holds them; the body's own shells count each closed surface once per side, four here.
    let solids: Vec<_> = out.regions().filter(|r| r.is_solid()).collect();
    assert_eq!(solids.len(), 1);
    assert_eq!(solids[0].shells().count(), 2);
}
