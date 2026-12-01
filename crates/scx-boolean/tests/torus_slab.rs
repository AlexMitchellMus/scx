// Written for solidcorex. Apache-2.0.
//! A torus through a square slab (brep-bench `tangent/torus-through-a-square-slab`, `MR1p`,
//! research 74, seam loops): major radius 10, minor 3, about `z`, united with the slab
//! `[-13, 13]² × [-1, 1]`. The torus's outer equator touches the slab's four side planes at
//! `(±13, 0, 0)` and `(0, ±13, 0)`.
//!
//! The slab holds the torus's band `|z| <= 1`, whose volume is `∫ 40π√(9 − z²) dz` over
//! `[-1, 1]` (the annulus at height `z` is `π((10 + s)² − (10 − s)²)` with `s = √(9 − z²)`),
//! that is `40π(2√2 + 9 asin(1/3))`. The union is the torus (`2π²·10·9`) and the slab
//! (`26·26·2`) less that band.
//!
//! Moved a million out (the bench's far map: turned, then translated), a side plane lies
//! `4.3e-11` inside the torus, so its section is a real loop about `3e-5` across, below the
//! coincidence, about the torus's `u = v = 0` corner: both periodic seams cut it into four
//! arcs. The lens proof joins them across the seams and proves the loop a touch, so the far
//! union builds as the one in place does.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, torus};

fn world(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The bench's far map: a turn about an oblique axis, then a move of a million.
fn far() -> Affine {
    let r = Affine::rotation(Point3::new(1.0, -2.0, 3.0), Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    Affine::translation(Vec3::new(1.0e6, -1.0e6, 1.0e6))
        * Affine::translation(Vec3::new(3.0, -4.0, 5.0))
        * r
}

fn moved(b: &Brep, map: &Affine) -> Brep {
    let doc = Document::with_resolution(b.resolution());
    let mut d = b.edit();
    d.transform(map, &doc).unwrap();
    d.finish(&doc).map(|(b, _)| b).unwrap()
}

/// The operands, carried by `map` when given.
fn operands(map: Option<&Affine>) -> (Brep, Brep) {
    let doc = Document::default();
    let mm = Length::from_mm;
    let t = torus(&world([0.0; 3]), mm(10.0), mm(3.0), &doc)
        .unwrap()
        .body;
    let s = block(
        &world([-13.0, -13.0, -1.0]),
        [mm(26.0), mm(26.0), mm(2.0)],
        &doc,
    )
    .unwrap()
    .body;
    match map {
        Some(m) => (moved(&t, m), moved(&s, m)),
        None => (t, s),
    }
}

fn union(a: &Brep, b: &Brep) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, BooleanOp::Union, &mut cx)
        .unwrap_or_else(|e| panic!("union: {e:?}"))
        .body;
    scx_check::contract(&body, &mut cx, Contacts::Refused)
        .unwrap_or_else(|e| panic!("contract {e:?}"));
    body
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The union's volume (module docs).
fn truth() -> f64 {
    let band = 40.0 * PI * (2.0 * 2.0_f64.sqrt() + 9.0 * (1.0_f64 / 3.0).asin());
    2.0 * PI * PI * 90.0 + 1352.0 - band
}

#[test]
fn the_union_in_place_matches_its_closed_form() {
    let (t, s) = operands(None);
    let v = volume(&union(&t, &s));
    assert!(
        (v - truth()).abs() <= 1e-7 * truth(),
        "{v} against {}",
        truth()
    );
}

#[test]
fn the_union_far_out_builds_as_in_place() {
    let map = far();
    let (t, s) = operands(Some(&map));
    let v = volume(&union(&t, &s));
    // The move rounds each point by up to a few ulps of a million: the moved operands' own
    // volumes differ from the truth by about that times their area (bbench's MR1q grade).
    let slack = 1e-7 * truth() + 8.0 * f64::EPSILON * 1.0e6 * 4000.0;
    assert!((v - truth()).abs() <= slack, "{v} against {}", truth());
}
