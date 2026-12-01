// Written for solidcorex. Apache-2.0.
//! Two 10 mm cubes on one axis, the second turned by 0.001 degrees about it (brep-bench
//! `tangent/cube-turned-a-hair`, `MR1o`, research 74): built in place, turned and a
//! million out, each against its closed form.
//!
//! The common square of two squares of half-side `a` turned by `t` about their centre is an
//! octagon of area `8a^2 / (1 + sin t + cos t)`, so with height `h` the intersection is
//! `h` times that, the union `2 (2a)^2 h` less it, and `a` less `b` the cube less it.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::block;

const A: f64 = 5.0;
const H: f64 = 10.0;

fn cubes(doc: Document) -> (Brep, Brep) {
    let t = 0.001_f64.to_radians();
    let (c, s) = (t.cos(), t.sin());
    let size = [
        Length::from_mm(2.0 * A),
        Length::from_mm(2.0 * A),
        Length::from_mm(H),
    ];
    let fa = Frame::new(
        Point3::new(-A, -A, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let fb = Frame::new(
        Point3::new(-A * c + A * s, -A * s - A * c, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(c, s, 0.0),
    )
    .unwrap();
    (
        block(&fa, size, &doc).unwrap().body,
        block(&fb, size, &doc).unwrap().body,
    )
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `body` moved by `map`.
fn moved(body: &Brep, map: Affine, doc: Document) -> Brep {
    let mut d = body.edit();
    d.transform(&map, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

/// A turn about an oblique axis, then a move (the bench's `turned` map).
fn turned() -> Affine {
    let r = Affine::rotation(Point3::new(1.0, -2.0, 3.0), Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    Affine::translation(Vec3::new(3.0, -4.0, 5.0)) * r
}

/// [`turned`], then a million out on each axis (the bench's `far` map).
fn far() -> Affine {
    Affine::translation(Vec3::new(1.0e6, -1.0e6, 1.0e6)) * turned()
}

/// Each Boolean of the pair moved by `map` passes the contract and measures its closed form.
fn holds(name: &str, map: Affine) {
    let doc = Document::default();
    let (a, b) = cubes(doc);
    let (a, b) = (moved(&a, map, doc), moved(&b, map, doc));
    let t = 0.001_f64.to_radians();
    let common = H * 8.0 * A * A / (1.0 + t.sin() + t.cos());
    let cube = 4.0 * A * A * H;
    for (op, want) in [
        (BooleanOp::Union, 2.0 * cube - common),
        (BooleanOp::Intersect, common),
        (BooleanOp::Subtract, cube - common),
    ] {
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let done = boolean(&a, &b, op, &mut cx).unwrap_or_else(|e| panic!("{name} {op:?}: {e:?}"));
        scx_check::contract(&done.body, &mut cx, Contacts::Refused)
            .unwrap_or_else(|e| panic!("{name} {op:?}: contract {e:?}"));
        let v = volume(&done.body);
        // The map rounds each point it writes by a few units of its largest coordinate; the
        // moved operands' volumes differ from the truth by up to that times their area.
        let slack = 1e-9 * want.max(1.0) + 600.0 * 8.0 * f64::EPSILON * 2e6;
        assert!(
            (v - want).abs() <= slack,
            "{name} {op:?}: volume {v} against {want}"
        );
    }
}

#[test]
fn the_pair_holds_its_closed_forms_in_place() {
    holds("in place", Affine::IDENTITY);
}

#[test]
fn the_pair_holds_its_closed_forms_turned() {
    holds("turned", turned());
}

#[test]
fn the_pair_holds_its_closed_forms_a_million_out() {
    holds("far", far());
}
