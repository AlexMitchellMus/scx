// Written for solidcorex. Apache-2.0.
//! A ball poking a hair through a box's face (TP-surface-b E3, pin tangency-labs/solidcore#396
//! and #2412): a 10 mm cube `[0, 10]^3` and a ball of radius 3 whose centre is `7 + gap` above
//! the floor (the difference: the ball is inside and its top pokes out by `gap`) or `13 - gap`
//! (the union: it sits on top and its bottom dips in by `gap`). The circle where they cross has
//! radius `sqrt(6 gap)`, from 1e-3 mm at the gap 1e-7 to 3e-6 at 1e-12, in every case at or
//! under the resolution's zone.
//!
//! Each is the solid its closed-form volume says, `scx_check::contract` holding: the ball's
//! volume less the cap of height `gap` outside the cube (`pi gap^2 (3 R - gap) / 3`), taken
//! from the cube for the difference and the ball's side of the face added for the union.
//! Truth, whatever the topology the merge settles on: a cap that thin is within the zone.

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
use scx_testkit::bodies::made::{block, sphere};

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// The ball's axes: z (a pole at the poke), and tilted (the pole off the face's centre).
const AXES: [([f64; 3], [f64; 3]); 2] = [
    ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
    ([0.48, 0.6, 0.64], [0.8, -0.6, 0.0]),
];

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The box and the poking ball combined: the answer's volume, or why there is none.
fn poke(gap: f64, union: bool, axes: ([f64; 3], [f64; 3])) -> Result<f64, String> {
    let doc = Document::default();
    let a = block(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [Length::from_mm(10.0); 3],
        &doc,
    )
    .unwrap()
    .body;
    let z = if union { 13.0 - gap } else { 7.0 + gap };
    let b = sphere(
        &frame([5.0, 5.0, z], axes.0, axes.1),
        Length::from_mm(3.0),
        &doc,
    )
    .unwrap()
    .body;
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let op = if union {
        BooleanOp::Union
    } else {
        BooleanOp::Subtract
    };
    let body = boolean(&a, &b, op, &mut cx)
        .map_err(|e| format!("{e:?}"))?
        .body;
    scx_check::contract(&body, &mut cx, Contacts::Refused)
        .map_err(|e| format!("contract {e:?}"))?;
    Ok(volume(&body))
}

fn exact_volume(gap: f64, union: bool) -> f64 {
    let cap = PI * gap * gap * (9.0 - gap) / 3.0;
    if union {
        1000.0 + 36.0 * PI - cap
    } else {
        1000.0 - 36.0 * PI + cap
    }
}

#[test]
fn a_ball_poking_a_hair_through_a_face_gives_the_closed_form_solid() {
    let mut failures = Vec::new();
    for gap in [1e-7, 1e-8, 1e-9, 1e-6, 4e-6, 1e-5, 1e-11] {
        for union in [false, true] {
            for (k, axes) in AXES.into_iter().enumerate() {
                let want = exact_volume(gap, union);
                match poke(gap, union, axes) {
                    Err(e) => failures.push(format!("gap {gap} union {union} axes {k}: {e}")),
                    Ok(v) if (v - want).abs() > 1e-7 * want => failures.push(format!(
                        "gap {gap} union {union} axes {k}: volume {v} against {want}"
                    )),
                    Ok(_) => {}
                }
            }
        }
    }
    assert!(failures.is_empty(), "{failures:#?}");
}
