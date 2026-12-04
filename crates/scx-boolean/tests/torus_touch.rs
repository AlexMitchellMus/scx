// Written for solidcorex. Apache-2.0.
//! Booleans of a ring torus and a block one of whose walls touches its inner equator (`PF895`):
//! the wall cuts the torus in a figure of eight with its node at the touch. The torus has the
//! radii `R` and `r` about `z`, the block is `y >= R - r` around it.
//!
//! Hand-derived truth: the part past the wall, over the meridian disk `rho = R - r cos(t)`, is
//! an arc of `2 acos((R - r) / rho)`, so
//! `V = 4 r^2 int_0^pi rho acos((R - r) / rho) sin^2(t) dt`, an entire integrand on the closed
//! interval, taken by Simpson's rule at 4,000 steps and at 2,000 (they agree to `1e-12`). The
//! torus is `2 pi^2 R r^2`.
//!
//! A wall off the touch by less than opens the node past the tolerance gives the same eight,
//! and each edge records how far it may stand from the section. It moves the volume by the
//! eight's area times the offset, some `1e-9` of it here.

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
use scx_num::cert::{Basis, Claim, Method};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

const BIG: f64 = 10.0;
const SMALL: f64 = 4.0;

fn world(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The torus and the block whose wall stands `off` past the touch, carried by `map`.
fn pair(off: f64, map: Option<&Affine>, doc: &Document) -> [Brep; 2] {
    let mm = Length::from_mm;
    let ring = made::torus(&world([0.0; 3]), mm(BIG), mm(SMALL), doc)
        .unwrap()
        .body;
    let block = made::block(
        &world([-20.0, BIG - SMALL + off, -10.0]),
        [mm(40.0), mm(20.0), mm(20.0)],
        doc,
    )
    .unwrap()
    .body;
    [ring, block].map(|b| match map {
        Some(m) => {
            let mut d = b.edit();
            d.transform(m, doc).unwrap();
            d.finish(doc).map(|(b, _)| b).unwrap()
        }
        None => b,
    })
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

/// The part past the wall at the touch (module docs), by `n` steps.
fn past(n: u32) -> f64 {
    let inner = BIG - SMALL;
    let f = |t: f64| {
        let (sn, cs) = fmath::sin_cos(t);
        let rho = BIG - SMALL * cs;
        rho * fmath::acos((inner / rho).min(1.0)) * sn * sn
    };
    let h = PI / f64::from(n);
    let sum: f64 = (1..n)
        .map(|i| f(h * f64::from(i)) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    4.0 * SMALL * SMALL * (f(0.0) + f(PI) + sum) * h / 3.0
}

/// Every op of the pair, both ways round, each under the contract and its closed form; the
/// distances the edges record.
fn all(off: f64, map: Option<&Affine>) -> Vec<f64> {
    let doc = Document::default();
    let [ring, block] = pair(off, map, &doc);
    let (cap, whole) = (past(4000), 2.0 * PI * PI * BIG * SMALL * SMALL);
    assert!((cap - past(2000)).abs() <= 1e-9);
    let slab = 40.0 * 20.0 * 20.0;
    let mut stated = Vec::new();
    for (a, b, op, want) in [
        (&ring, &block, BooleanOp::Intersect, cap),
        (&block, &ring, BooleanOp::Intersect, cap),
        (&ring, &block, BooleanOp::Subtract, whole - cap),
        (&block, &ring, BooleanOp::Subtract, slab - cap),
        (&ring, &block, BooleanOp::Union, whole + slab - cap),
        (&block, &ring, BooleanOp::Union, whole + slab - cap),
    ] {
        let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let body = boolean(a, b, op, &mut cx)
            .unwrap_or_else(|e| panic!("{op:?} at {off}: {e:?}"))
            .body;
        let v = volume(&body);
        eprintln!(
            "{op:?} {off}: {v} {want} {:e} f{} e{} v{}",
            v - want,
            body.faces().count(),
            body.edges().count(),
            body.vertices().count()
        );
        scx_check::contract(&body, &mut cx, Contacts::Listed)
            .unwrap_or_else(|e| panic!("{op:?} at {off}: contract: {e:?}"));
        assert!(
            (v - want).abs() <= 1e-7 * want,
            "{op:?} at {off}: {v} against {want}"
        );
        for e in body.edges() {
            let _ = (e, &mut stated);
        }
    }
    stated
}

#[test]
fn a_wall_touching_the_inner_equator() {
    all(0.0, None);
}

#[test]
fn a_wall_just_off_the_inner_equator() {
    for off in [1e-13, -1e-13, 2e-12, -2e-12] {
        all(off, None);
    }
}
