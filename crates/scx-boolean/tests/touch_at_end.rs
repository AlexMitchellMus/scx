// Written for solidcorex. Apache-2.0.
//! A tangent touch that reaches a curve's end (pin solidcraft#26813, #27444; group
//! boolean-touch-end). A cone of revolution (base radius 100, top radius 50, height 100) cut
//! flat at `y = 50`: the flat touches the top rim at one point and meets the cone along a
//! hyperbola. A bar along x, the material outside a round of radius `r` in the corner between
//! `y = 50` and `z = 100`, is taken away: its cylinder is tangent to the flat along a line
//! that crosses the hyperbola, so the curve the cylinder cuts in the cone arrives at that
//! crossing tangent to the hyperbola and ends there. The pin split the hyperbola at the end
//! and at its intersector's touch a hair before it, leaving a face of no area at r = 4 and
//! refusing r = 3.75. Each cut is one vertex at each crossing: 5 faces (bottom, top, side,
//! flat, round), 9 edges (the bottom's arc and line, the top's arc and its line on the round,
//! the round's tangent line on the flat, two round-cone curves, the hyperbola's two pieces)
//! and 6 vertices (two on each rim, one at each crossing). The pin's 6, 12, 8 count its
//! revolved cone's seam topology, which scx's closed cone side does not carry. The cuts
//! remove the pin test's volumes (the integral over the bar's section of the cone's chord, closed
//! form along z, Simpson's rule across y).

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cone, cylinder};

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

const UP: [f64; 3] = [0.0, 0.0, 1.0];
const X: [f64; 3] = [1.0, 0.0, 0.0];
const Y: [f64; 3] = [0.0, 1.0, 0.0];

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn run(a: &Brep, b: &Brep, op: BooleanOp, doc: Document) -> Result<Brep, String> {
    let mut px = PlainCx::new();
    let cx = &mut px.cx(&doc);
    let out = boolean(a, b, op, cx).map_err(|e| format!("{e:?}"))?.body;
    scx_check::contract(&out, cx, Contacts::Refused).map_err(|e| format!("contract {e:?}"))?;
    Ok(out)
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

/// The cone cut flat at `y = 50`.
fn cone_cut_flat_through_its_rim(doc: Document) -> Brep {
    let c = cone(
        &frame([0.0; 3], UP, X),
        [mm(100.0), mm(50.0)],
        mm(100.0),
        &doc,
    )
    .unwrap()
    .body;
    let b = block(
        &frame([-150.0, 50.0, -10.0], UP, X),
        [mm(300.0), mm(200.0), mm(120.0)],
        &doc,
    )
    .unwrap()
    .body;
    run(&c, &b, BooleanOp::Subtract, doc).unwrap()
}

/// The material outside a round of radius `r` in the corner between `y = 50` and `z = 100`,
/// as a bar along x from `-half` to `half`: the square `[50 - r, 50] x [100 - r, 100]` less
/// the quarter disc about `(50 - r, 100 - r)`.
fn corner_round_bar(r: f64, doc: Document) -> Brep {
    let half = 7500.0_f64.sqrt() + r;
    let square = block(
        &frame([-half, 50.0 - r, 100.0 - r], UP, X),
        [mm(2.0 * half), mm(r), mm(r)],
        &doc,
    )
    .unwrap()
    .body;
    let round = cylinder(
        &frame([-half - 1.0, 50.0 - r, 100.0 - r], X, Y),
        mm(r),
        mm(2.0 * half + 2.0),
        &doc,
    )
    .unwrap()
    .body;
    run(&square, &round, BooleanOp::Subtract, doc).unwrap()
}

#[test]
fn a_cut_tangent_to_a_flat_at_a_point_of_its_hyperbola_makes_one_vertex_there() {
    let doc = Document::default();
    let mut wrong = Vec::new();
    for (r, removed) in [
        (3.75, 65.565_344_066_228),
        (4.0, 77.030_701_699_097),
        (5.0, 134.464_871_349_726),
    ] {
        let body = cone_cut_flat_through_its_rim(doc);
        let before = volume(&body);
        let cut = match run(&body, &corner_round_bar(r, doc), BooleanOp::Subtract, doc) {
            Ok(c) => c,
            Err(e) => {
                wrong.push(format!("radius {r}: {e}"));
                continue;
            }
        };
        let counts = [
            cut.faces().count(),
            cut.edges().count(),
            cut.vertices().count(),
        ];
        let got = before - volume(&cut);
        if counts != [5, 9, 6] || (got - removed).abs() >= 1e-5 {
            wrong.push(format!("radius {r}: {counts:?}, removed {got}"));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
