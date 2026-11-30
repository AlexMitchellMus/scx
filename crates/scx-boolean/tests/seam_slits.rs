// Written for solidcorex. Apache-2.0.
//! Unions of coaxial collars of one radius whose seams lie at different angles (PR1b): the
//! merged side face keeps edges inside as slits so its seams join, and every union is one
//! cylinder with its closed-form volume, area and three faces, in either operand order.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

const R: f64 = 1.3;

/// A cylinder of radius [`R`] on the x axis from `x0` to `x1`, its seam turned `turn`
/// radians about +x from +y.
fn collar(x0: f64, x1: f64, turn: f64) -> Brep {
    let frame = Frame::new(
        Point3::new(x0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, fmath::cos(turn), fmath::sin(turn)),
    )
    .unwrap();
    scx_testkit::bodies::made::cylinder(
        &frame,
        Length::from_mm(R),
        Length::from_mm(x1 - x0),
        &Document::default(),
    )
    .unwrap()
    .body
}

fn union(a: &Brep, b: &Brep) -> Brep {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Union, &mut cx).unwrap().body
}

fn mass(b: &Brep) -> (f64, f64) {
    let acc = scx_mass::RelAccuracy::new(1e-9).unwrap();
    let v = scx_mass::volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let a = scx_mass::area(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    (v, a)
}

/// `b` is the cylinder of radius [`R`] and length `len`: volume, area and its three faces.
fn is_cylinder(what: &str, b: &Brep, len: f64) {
    let (v, a) = mass(b);
    let (wv, wa) = (PI * R * R * len, 2.0 * PI * R * len + 2.0 * PI * R * R);
    assert!(
        (v - wv).abs() <= 1e-6 * wv,
        "{what}: volume {v} against {wv}"
    );
    assert!((a - wa).abs() <= 1e-6 * wa, "{what}: area {a} against {wa}");
    assert_eq!(b.faces().len(), 3, "{what}: faces");
}

#[test]
fn abutting_collars_with_seams_apart_unite_into_one_cylinder() {
    for turn in [0.0, 0.7, PI / 2.0, 2.5, PI] {
        let a = collar(0.0, 4.0, 0.0);
        let b = collar(4.0, 7.0, turn);
        is_cylinder(&format!("{turn} ab"), &union(&a, &b), 7.0);
        is_cylinder(&format!("{turn} ba"), &union(&b, &a), 7.0);
    }
}

#[test]
fn overlapping_collars_with_seams_apart_unite_into_one_cylinder() {
    for turn in [0.7, 2.5] {
        let a = collar(0.0, 4.0, 0.0);
        let b = collar(3.0, 7.0, turn);
        is_cylinder(&format!("{turn} ab"), &union(&a, &b), 7.0);
        is_cylinder(&format!("{turn} ba"), &union(&b, &a), 7.0);
    }
}

#[test]
fn a_third_collar_with_its_own_seam_joins_the_union() {
    let ab = union(&collar(0.0, 3.0, 0.0), &collar(3.0, 6.0, 1.1));
    let c = collar(6.0, 9.0, 2.9);
    is_cylinder("ab c", &union(&ab, &c), 9.0);
    is_cylinder("c ab", &union(&c, &ab), 9.0);
}
