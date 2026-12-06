// Written for solidcorex. Apache-2.0.
//! The union of a cylinder and a block standing a hair off its tangent plane (PF1654): the
//! cylinder of radius 12.5 and height 50 on the origin and the block 50 x (25 - d) x 25 from
//! its axis along x, one side in the tangent plane y = 12.5 and the other `d` inside the
//! tangent plane y = -12.5 (outside for a negative `d`). Each `d`, on both sides of the
//! coincidence reach (1e-5), builds one valid solid at the closed form: the cylinder plus the
//! block less the half-disc segment they share over the block's height. Before PF1654, 9e-6
//! to 1e-5 refused `LooseSpan`: the cylinder's bottom rim leaves the block's bottom face at
//! its grazing crossing with the side's edge, a hair past the block's corner the merge holds
//! on the rim, and the gap between them (never more than `d` off that edge) was read by its
//! sagitta bound, `d` plus 2.25e-6, past the reach.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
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

fn operands(d: f64) -> (Brep, Brep) {
    let axis = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let doc = Document::default();
    let cylinder = made::cylinder(&axis, Length::from_mm(12.5), Length::from_mm(50.0), &doc)
        .unwrap()
        .body;
    let corner = Frame::new(
        Point3::new(0.0, -(12.5 - d), 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let size = [
        Length::from_mm(50.0),
        Length::from_mm(25.0 - d),
        Length::from_mm(25.0),
    ];
    let block = made::block(&corner, size, &doc).unwrap().body;
    (cylinder, block)
}

/// The cylinder plus the block less the part of the disc the block covers (the half disc
/// x >= 0 less the segment beyond y = -(12.5 - d) for a positive `d`) over the block's height.
fn union_volume(d: f64) -> f64 {
    let (big, height, top, length) = (12.5_f64, 50.0, 25.0, 50.0);
    let lo = big - d;
    let segment = if d > 0.0 {
        big * big * fmath::acos(lo / big) - lo * (big * big - lo * lo).sqrt()
    } else {
        0.0
    };
    let shared = (PI * big * big / 2.0 - segment / 2.0) * top;
    PI * big * big * height + length * (2.0 * big - d) * top - shared
}

#[test]
fn a_block_a_hair_off_a_cylinders_tangent_plane_joins_it() {
    let mut bad = Vec::new();
    for d in [
        0.0, 1e-10, 1e-7, 1e-6, 5e-6, 9e-6, 9.9e-6, 1e-5, 1.01e-5, 1.1e-5, 2e-5, 1e-4, -1e-7,
        -9e-6, -1e-5, -1.1e-5, -2e-5, -1e-4,
    ] {
        let (a, b) = operands(d);
        let got = match with_cx(|cx| boolean(&a, &b, BooleanOp::Union, cx)) {
            Ok(r) => r.body,
            Err(e) => {
                bad.push(format!("{d:e}: {e:?}"));
                continue;
            }
        };
        let class = with_cx(|cx| scx_check::check(&got, cx, Scope::Import).unwrap().class);
        let (v, want) = (vol(&got), union_volume(d));
        if class != Class::Solid || ((v - want) / want).abs() >= 1e-9 {
            bad.push(format!("{d:e}: {class:?} {v} {want}"));
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}
