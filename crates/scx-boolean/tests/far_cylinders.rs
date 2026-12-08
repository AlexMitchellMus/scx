// Written for solidcorex. Apache-2.0.
//! Two nearly parallel cylinders far from the origin cut each other (pin
//! tangency-labs/solidcraft#27195, #27548; group boolean-far-cylinders): radius 5, length
//! 20, axes 7 apart, the second turned by `t` about its base's y line, at (1e5, 0, 0), at
//! (3e4, 0, 3e4) and at the origin. The pin dropped both crossing lines out there (its
//! parallel-wall branch checked them against a fixed `EFF_ZERO * 11`, which the coordinates'
//! rounding passes), so nothing was cut. Each answer here is the lens's closed form (the tilt
//! moves the volumes by under 1e-7 of them) and passes the contract.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::cylinder;

const R: f64 = 5.0;
const D: f64 = 7.0;
const LEN: f64 = 20.0;

/// A cylinder of radius 5 and length 20 from `base`, its axis z turned by `t` about y.
fn rod(base: [f64; 3], t: f64, doc: Document) -> Brep {
    let (s, c) = scx_num::fmath::sin_cos(t);
    let frame = Frame::new(
        Point3::new(base[0], base[1], base[2]),
        Vec3::new(s, 0.0, c),
        Vec3::new(c, 0.0, -s),
    )
    .unwrap();
    cylinder(&frame, Length::from_mm(R), Length::from_mm(LEN), &doc)
        .unwrap()
        .body
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
fn two_far_nearly_parallel_cylinders_cut_each_other() {
    let lens = LEN
        * (2.0 * R * R * scx_num::fmath::acos(D / (2.0 * R))
            - 0.5 * D * (4.0 * R * R - D * D).sqrt());
    let one = PI * R * R * LEN;
    let doc = Document::default();
    let mut wrong = Vec::new();
    for (base, t) in [
        ([100_000.0, 0.0, 0.0], 1e-10),
        ([30_000.0, 0.0, 30_000.0], 1.5e-12),
        ([30_000.0, 0.0, 30_000.0], 1e-8),
        ([0.0, 0.0, 0.0], 1e-10),
    ] {
        for (op, want) in [
            (BooleanOp::Union, 2.0 * one - lens),
            (BooleanOp::Intersect, lens),
            (BooleanOp::Subtract, one - lens),
        ] {
            let a = rod(base, 0.0, doc);
            let b = rod([base[0] + D, base[1], base[2]], t, doc);
            let mut px = PlainCx::new();
            let cx = &mut px.cx(&doc);
            let out = match boolean(&a, &b, op, cx) {
                Ok(o) => o.body,
                Err(e) => {
                    wrong.push(format!("{base:?} {t:e} {op:?}: {e:?}"));
                    continue;
                }
            };
            if let Err(e) = scx_check::contract(&out, cx, Contacts::Refused) {
                wrong.push(format!("{base:?} {t:e} {op:?}: contract {e:?}"));
                continue;
            }
            let v = volume(&out);
            if (v - want).abs() > 1e-7 * want {
                wrong.push(format!("{base:?} {t:e} {op:?}: {v}, closed form {want}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
