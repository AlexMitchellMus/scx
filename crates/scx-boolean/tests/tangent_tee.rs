// Written for solidcorex. Apache-2.0.
//! The volumes of the tangent tee's Booleans (`CO6c`, research 74 §85.1): a main cylinder of
//! radius 5 along `x` and a branch of radius 3 along `y` whose axis is raised to `z = 2`, so
//! the branch touches the main wall from inside at `(0, 0, 5)` and the walls meet in two
//! exact lobes through that node (74 §82).
//!
//! Hand-derived truth: at height `z` the common part is a rectangle `2 sqrt(9 - (z - 2)^2)`
//! wide in `x` by `2 sqrt(25 - z^2)` in `y`, so
//! `V = int_{-1}^{5} 4 sqrt(9 - (z - 2)^2) sqrt(25 - z^2) dz = 96 sqrt(15) - 128 L`,
//! `L = asinh(sqrt(6) / 2)` (with `z = 2 - 3 cos t` the integrand is elementary; checked by
//! quadrature to `1e-13`). The cut is the main's `750 pi` less it, the union the main and
//! the branch (`270 pi`) less it. Before `CO6c` the lobes, closed curves through the node,
//! were never cut there, and the build refused `non_manifold` at the node; the lobes are
//! exact, so the volumes are judged to `1e-7` of the value, and each body passes the
//! contract.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// The main cylinder and the branch, each 30 long, their seam rulings away from the node.
fn tee(doc: Document) -> (Brep, Brep) {
    let main = made::cylinder(
        &frame([-15.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        Length::from_mm(5.0),
        Length::from_mm(30.0),
        &doc,
    )
    .unwrap()
    .body;
    let branch = made::cylinder(
        &frame([0.0, -15.0, 2.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
        Length::from_mm(3.0),
        Length::from_mm(30.0),
        &doc,
    )
    .unwrap()
    .body;
    (main, branch)
}

fn run(a: &Brep, b: &Brep, op: BooleanOp, doc: Document) -> Brep {
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, op, &mut cx)
        .unwrap_or_else(|e| panic!("{op:?}: {e:?}"))
        .body;
    scx_check::contract(&body, &mut cx, Contacts::Refused)
        .unwrap_or_else(|e| panic!("{op:?}: contract: {e:?}"));
    body
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
fn tangent_tee_volumes() {
    let doc = Document::default();
    let (main, branch) = tee(doc);
    // `asinh(sqrt(6) / 2) = ln((sqrt(6) + sqrt(10)) / 2)`, to the last place.
    let l = 1.031_718_534_447_780_2;
    let common = 96.0 * 15.0_f64.sqrt() - 128.0 * l;
    for (op, want) in [
        (BooleanOp::Intersect, common),
        (BooleanOp::Subtract, 750.0 * PI - common),
        (BooleanOp::Union, 1020.0 * PI - common),
    ] {
        let got = volume(&run(&main, &branch, op, doc));
        assert!(
            (got - want).abs() <= 1e-7 * want,
            "{op:?}: {got} against {want}"
        );
    }
}
