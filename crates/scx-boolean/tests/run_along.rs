// Written for solidcorex. Apache-2.0.
//! The pin's run-along certificates (its `curve_class::p3` `classify_edge_interval`, WR-305,
//! #18065): a section piece that runs along a face's boundary edge, within the coincidence
//! of it over its whole length, is on that edge, not inside the face.
//!
//! - tangency-labs/solidcore#1057: the square column `[0, 1.5]^2`, z from -3.9 to 3.2, less
//!   a cylinder of radius 1.5 about `x = 0.0003, y = 0`. The cylinder touches the face
//!   `y = 1.5` along `x = 0.0003` and passes 3e-8 inside the column's edge at `x = 0`,
//!   `y = 1.5`, so on each cap its arc runs within 3e-8 of the edge `y = 1.5` between the
//!   tangent point and the edge's vertex. That arc is on the edge: the difference is one
//!   solid, with no sliver 3e-8 thick, of the closed-form volume. The arc's run along the
//!   edge is proved (`scx_curve::Curve::proved_along`), so nothing owes
//!   `Owed::RunAlongSampled`.
//! - A cylinder of radius 5 lying along a block's top, sunk `1e-5` (the coincidence) into
//!   it: its cap circles cross the block's top edges at the coincidence, where the
//!   certificate cannot close. The pieces are read along those edges by their samples, as
//!   the pin reads them by their midpoint, and the union owes `Owed::RunAlongSampled`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind, sampled_warnings};
use scx_brep::{Brep, Document};
use scx_check::{Contacts, ContractError};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, op, &mut cx)
        .unwrap_or_else(|e| panic!("{op:?} refused: {e:?}"))
        .body;
    match scx_check::contract(&body, &mut cx, Contacts::Radial) {
        Ok(_) | Err(ContractError::Mass(_)) => body,
        Err(e) => panic!("{op:?}: {e:?}"),
    }
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn solids(body: &Brep) -> usize {
    body.regions().filter(|r| r.is_solid()).count()
}

/// The integral of `sqrt(r^2 - u^2)` over `u` from `a` to `b`.
fn half_disc(r: f64, a: f64, b: f64) -> f64 {
    let f = |u: f64| 0.5 * (u * (r * r - u * u).sqrt() + r * r * fmath::asin(u / r));
    f(b) - f(a)
}

#[test]
fn a_cylinder_grazing_a_column_edge_cuts_one_solid() {
    let doc = Document::default();
    let (r, x0) = (1.5, 0.0003);
    let column = block(
        &frame([0.0, 0.0, -3.9], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [1.5, 1.5, 7.1].map(Length::from_mm),
        &doc,
    )
    .unwrap()
    .body;
    let tool = cylinder(
        &frame([x0, 0.0, -4.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(r),
        Length::from_mm(7.5),
        &doc,
    )
    .unwrap()
    .body;
    let cut = run(&column, &tool, BooleanOp::Subtract);
    let want = 7.1 * (2.25 - half_disc(r, -x0, 1.5 - x0));
    let v = volume(&cut);
    assert_eq!(solids(&cut), 1, "no sliver solid along the grazed edge");
    assert!((v - want).abs() <= 1e-6 * want, "volume {v}, want {want}");
    assert!(!owes_run_along(&cut), "{:?}", sampled_warnings(&cut));
}

/// Whether `body` records a piece read along an edge by its samples alone.
fn owes_run_along(body: &Brep) -> bool {
    sampled_warnings(body).iter().any(|w| {
        w.kind
            == WarningKind::Sampled {
                owed: Owed::RunAlongSampled,
            }
    })
}

#[test]
fn a_cylinder_sunk_the_coincidence_into_a_block_owes_its_run_along() {
    let doc = Document::default();
    let (r, d) = (5.0, 1e-5);
    let bk = block(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [40.0, 30.0, 10.0].map(Length::from_mm),
        &doc,
    )
    .unwrap()
    .body;
    let c = cylinder(
        &frame(
            [-5.0, 15.0, 10.0 + r - d],
            [1.0, 0.0, 0.0],
            [0.0, 0.0, -1.0],
        ),
        Length::from_mm(r),
        Length::from_mm(50.0),
        &doc,
    )
    .unwrap()
    .body;
    let u = run(&c, &bk, BooleanOp::Union);
    // the block, the cylinder, less their overlap: a segment of depth `d` along the block
    let segment = r * r * fmath::acos((r - d) / r) - (r - d) * (r * r - (r - d) * (r - d)).sqrt();
    let want = 12000.0 + 1250.0 * core::f64::consts::PI - 40.0 * segment;
    let v = volume(&u);
    assert!((v - want).abs() <= 1e-9 * want, "volume {v}, want {want}");
    assert!(owes_run_along(&u), "{:?}", sampled_warnings(&u));
}
