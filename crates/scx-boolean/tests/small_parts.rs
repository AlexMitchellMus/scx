// Written for solidcorex. Apache-2.0.
//! A part 0.0015 across whose faces are a hundredth of it apart (the pin's #3528 fix,
//! `boolean::operand_tolerances::sized_tolerances`, brep-bench tangent/small-*). The pin's
//! operands carried their own tolerances, 1e-5 by default, and merged faces 1.5e-5 apart, so
//! it tightened small operands to the zone of their size before each boolean. scx's operands
//! carry the document's resolution, which no operation rewrites: at the default 1e-5 the
//! 1.5e-5 slab is already apart from both faces, and every result matches the closed forms.
//! The same cut a thousand times larger is the pin's normal-size test.
//!
//! Closed forms: the cube `s` and its copy raised `h = s / 100` leave the slab `s^2 h`, area
//! `2 s^2 + 4 s h`, cut; `s^2 (s - h)` and `2 s^2 + 4 s (s - h)` in common; `s^2 (s + h)` and
//! `2 s^2 + 4 s (s + h)` united. Two cylinders `r = s / 2` tall `s`, one raised `h`, have the
//! common `pi r^2 (s - h)`, area `2 pi r^2 + 2 pi r (s - h)`.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

fn at(z: f64) -> Frame {
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

fn mass(b: &Brep) -> (f64, f64) {
    let acc = scx_mass::RelAccuracy::new(1e-10).unwrap();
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

/// Every result of the cube cut, common and union and the cylinders' common at size `s`, at
/// its closed form's volume and area within 1e-9, through the contract.
fn closed_forms(s: f64) -> Vec<String> {
    let h = s / 100.0;
    let doc = Document::default();
    let cube = |z: f64| {
        block(&at(z), [s; 3].map(Length::from_mm), &doc)
            .unwrap()
            .body
    };
    let r = s / 2.0;
    let rod = |z: f64| {
        cylinder(&at(z), Length::from_mm(r), Length::from_mm(s), &doc)
            .unwrap()
            .body
    };
    let cases = [
        (
            "cut",
            cube(0.0),
            cube(h),
            BooleanOp::Subtract,
            s * s * h,
            2.0 * s * s + 4.0 * s * h,
        ),
        (
            "common",
            cube(0.0),
            cube(h),
            BooleanOp::Intersect,
            s * s * (s - h),
            2.0 * s * s + 4.0 * s * (s - h),
        ),
        (
            "union",
            cube(0.0),
            cube(h),
            BooleanOp::Union,
            s * s * (s + h),
            2.0 * s * s + 4.0 * s * (s + h),
        ),
        (
            "cylinder common",
            rod(0.0),
            rod(h),
            BooleanOp::Intersect,
            PI * r * r * (s - h),
            2.0 * PI * r * r + 2.0 * PI * r * (s - h),
        ),
    ];
    let rel = |got: f64, want: f64| (got - want).abs() <= 1e-9 * want;
    let mut failures = Vec::new();
    for (what, a, b, op, v, area) in cases {
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let done = match boolean(&a, &b, op, &mut cx) {
            Ok(d) => d,
            Err(e) => {
                failures.push(format!("{s} {what}: refused {e:?}"));
                continue;
            }
        };
        if let Err(e) = scx_check::contract(&done.body, &mut cx, Contacts::Refused) {
            failures.push(format!("{s} {what}: contract {e:?}"));
        }
        let (gv, ga) = mass(&done.body);
        if !rel(gv, v) || !rel(ga, area) {
            failures.push(format!(
                "{s} {what}: V {gv:e} A {ga:e}, want {v:e} {area:e}"
            ));
        }
    }
    failures
}

/// The pin's `a_part_a_thousandth_across_keeps_features_a_hundredth_of_it_apart`.
#[test]
fn a_part_a_thousandth_across_keeps_features_a_hundredth_of_it_apart() {
    let failures = closed_forms(0.0015);
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// The pin's `the_size_rule_leaves_a_part_of_normal_size_at_the_default_tolerance`: the same
/// cases a thousand times larger.
#[test]
fn a_part_of_normal_size_keeps_the_same_closed_forms() {
    let failures = closed_forms(1.5);
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
