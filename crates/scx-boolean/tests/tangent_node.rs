// Written for solidcorex. Apache-2.0.
//! Two cylinders that touch inside at one point (the pin's
//! `tests/issue_2110_tangent_cylinders_union.rs`, solidcore#2110, and its #24789 follow-up,
//! which proves each moved UV curve of a split at the node inside its domain). A (r 10) runs
//! along x through (y, z) = (0, -10), x -20..20; B (r 5) runs along y through
//! (x, z) = (0, -5), y -20..20. Both tops pass through the origin with the tangent plane
//! z = 0, and B leaves A through its wall at both ends. Their intersection is two loops round
//! B that meet at the origin, a node where the normals are parallel.
//!
//! The union is `V = 4000 pi + 1000 pi - V_int`, `V_int` the integral over the disc
//! `x^2 + (z + 5)^2 <= 25` of `2 sqrt(100 - (z + 10)^2)`: 1270.6644838213565 (the pin's
//! tanh-sinh 1270.66448382136; the midpoint rule in `t`, `z = -5 - 5 cos t`, at 2e5 points
//! agrees to 1e-12). The pin asserts it to 1e-6 at every seam placement, 45 degrees apart on
//! each cylinder: the split's moved UV curves must stay in their domains wherever the seams
//! lie, or a loop opens across the cut.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::cylinder;

/// `5000 pi - V_int` (the module doc).
const EXPECTED: f64 = 5000.0 * PI - 1_270.664_483_821_356_5;

/// The cylinder of `radius`, 40 long from `base` along `axis`, its seam along `seam`.
fn rod(base: [f64; 3], axis: [f64; 3], seam: [f64; 3], radius: f64, doc: Document) -> Brep {
    let frame = Frame::new(
        Point3::new(base[0], base[1], base[2]),
        Vec3::new(axis[0], axis[1], axis[2]),
        Vec3::new(seam[0], seam[1], seam[2]),
    )
    .unwrap();
    cylinder(&frame, Length::from_mm(radius), Length::from_mm(40.0), &doc)
        .unwrap()
        .body
}

/// The union with A's seam `seam_a` degrees round from its bottom line (180 is its top,
/// through the origin) and B's `seam_b` round from its +x side (270 is its top), as the pin
/// turns them; or what is wrong with it.
fn union_with(seam_a: f64, seam_b: f64) -> Result<(), String> {
    let doc = Document::default();
    let (sa, ca) = fmath::sin_cos(seam_a.to_radians());
    let (sb, cb) = fmath::sin_cos(seam_b.to_radians());
    let a = rod(
        [-20.0, 0.0, -10.0],
        [1.0, 0.0, 0.0],
        [0.0, sa, -ca],
        10.0,
        doc,
    );
    let b = rod(
        [0.0, -20.0, -5.0],
        [0.0, 1.0, 0.0],
        [cb, 0.0, -sb],
        5.0,
        doc,
    );
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let label = format!("seams {seam_a} {seam_b}");
    let u = boolean(&a, &b, BooleanOp::Union, &mut cx)
        .map_err(|e| format!("{label}: {e:?}"))?
        .body;
    scx_check::contract(&u, &mut cx, Contacts::Refused)
        .map_err(|e| format!("{label}: contract {e:?}"))?;
    let solids = u.regions().filter(|r| r.is_solid()).count();
    let v = scx_mass::volume(
        &u,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map_err(|e| format!("{label}: volume {e:?}"))?
    .value;
    if solids != 1 || (v - EXPECTED).abs() > 1e-6 * EXPECTED {
        return Err(format!(
            "{label}: {solids} solids, volume {v} against {EXPECTED}"
        ));
    }
    Ok(())
}

/// The pin's named placements: the issue's seams, where the pin's upstream dropped B, failed
/// to build, or put a seam through the node.
#[test]
fn tangent_cylinders_unite_at_the_pins_named_seams() {
    let failures: Vec<String> = [
        (135.0, 225.0),
        (0.0, 90.0),
        (0.0, 0.0),
        (270.0, 315.0),
        (90.0, 45.0),
        (225.0, 135.0),
        (180.0, 270.0),
    ]
    .into_iter()
    .filter_map(|(a, b)| union_with(a, b).err())
    .collect();
    assert!(failures.is_empty(), "{failures:#?}");
}

/// Every placement, 45 degrees apart on each cylinder (the pin's
/// `split_with_uv_spans_kept_checks_clean_at_every_seam`).
#[test]
fn tangent_cylinders_unite_at_every_seam() {
    let mut failures = Vec::new();
    for ia in 0..8 {
        for ib in 0..8 {
            if let Err(e) = union_with(45.0 * f64::from(ia), 45.0 * f64::from(ib)) {
                failures.push(e);
            }
        }
    }
    assert!(
        failures.is_empty(),
        "{} failed: {failures:#?}",
        failures.len()
    );
}
