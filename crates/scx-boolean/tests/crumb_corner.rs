// Written for solidcorex. Apache-2.0.
//! A tool whose flat side stands the resolution over its target's, its corner beside the target's corner
//! (row PF10170). The cube `[0, 20]^3` is cut by a tool on `z = 1e-5`, its end in the cube's side `y = 20`
//! and its slanted side `0.894 x + 0.447 z + y = 20 + 0.894 w + 4.47e-6` ending there at `(w, 20, 1e-5)`:
//! the plane a wide chamfer's cone comes to at that corner (scx-blend `touching_bore_rim.rs`).
//!
//! - `w` from just over 0 to the resolution: the two pieces of the cube's edges between its corner and the
//!   tool's are each too short for a body, and were refused (`ShorterThanResolution`);
//! - `w` about -1e-5: the tool's edge on the bottom leaves the cube within the resolution of its corner, and
//!   further than that from the tool's own (`LooseSpan`).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use scx_boolean::{BooleanOp, NoItems, boolean};
use scx_brep::op::{Cx, Done, NoTrace, Removal, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{Region, Segment, Span, extrude};

const UP: f64 = 1e-5;
/// The slanted side's slopes, `A x + B z + y = D`.
const A: f64 = 0.894;
const B: f64 = 0.447;

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn plus(o: Point3, by: [f64; 3], at: &Frame) -> Point3 {
    let [x, y, z] = [at.x(), at.y(), at.z()].map(scx_num::math::UnitVec3::as_vec);
    o + x * by[0] + y * by[1] + z * by[2]
}

/// The box from `lo` to `hi` in the frame `at`.
fn block(at: &Frame, lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let doc = Document::default();
    let p = [
        [lo[0], lo[1]],
        [hi[0], lo[1]],
        [hi[0], hi[1]],
        [lo[0], hi[1]],
    ]
    .map(|[x, y]| Point2::new(x, y));
    let segs = (0..4)
        .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(lo[2]), Length::from_mm(hi[2]));
    extrude(&region, at, span, &doc).unwrap().body
}

fn op(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs) -> Result<Done<NoItems>, String> {
    with_cx(proofs, |cx| boolean(a, b, op, cx)).map_err(|e| format!("{e:?}"))
}

/// The tool in the frame `at`, its corner at `w`.
fn tool(at: &Frame, w: f64) -> Brep {
    let whole = block(at, [-8.0, -5.0, UP], [10.0, 20.0, 10.0]);
    // all of it on the near side of the slanted plane through (w, 20, UP)
    let n = Vec3::new(A, 1.0, B);
    let n = n / n.length();
    let along = Vec3::new(1.0, -A, 0.0);
    let turn = |v: Vec3| at.x().as_vec() * v.x + at.y().as_vec() * v.y + at.z().as_vec() * v.z;
    let on = plus(at.origin(), [w, 20.0, UP], at);
    let side = Frame::new(on, turn(-n), turn(along)).unwrap();
    let off = block(&side, [-60.0, -60.0, 0.0], [60.0, 60.0, 60.0]);
    op(&whole, &off, BooleanOp::Subtract, Proofs::Prove)
        .unwrap()
        .body
}

/// The cube less the tool: the tool's section at `z` is a right triangle with the legs `10 - x` and
/// `A (10 - x)`, `x` where the slanted side meets `y = 20`, less its part past the cube's side.
fn left(w: f64) -> f64 {
    let (n, h) = (20_000, 10.0 - UP);
    let step = h / f64::from(n);
    let taken: f64 = (0..n)
        .map(|i| {
            let z = step * (f64::from(i) + 0.5);
            let x = w - z * B / A;
            0.5 * A * ((10.0 - x).powi(2) - (-x).max(0.0).powi(2)) * step
        })
        .sum();
    8000.0 - taken
}

/// `made` is sound and is the cube less the tool, within the film the tool stands over the bottom.
fn right(case: &str, made: &Done<NoItems>, w: f64, warned: bool) {
    let b = &made.body;
    let clean = with_cx(Proofs::Prove, |cx| {
        scx_check::check(b, cx, Scope::Full).unwrap().is_clean()
    });
    assert!(clean, "{case}: unclean");
    let got = volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    // the tool's foot is 45 mm^2, 1e-5 over the bottom
    let want = left(w);
    assert!((got - want).abs() < 5e-4, "{case}: {got} for {want}");
    let gone = WarningKind::FeatureRemoved {
        how: Removal::Collapsed,
    };
    if warned {
        let said = made.report.warnings.iter().any(|x| x.kind == gone);
        assert!(said, "{case}: {:?}", made.report.warnings);
    }
}

/// Where the tool's corner may stand beside the cube's: both refused bands, their ends and the sizes
/// around them, which built before.
const CORNERS: [f64; 16] = [
    2.0e-5, 1.2e-5, 1.01e-5, 0.99e-5, 6e-6, 1e-6, 1e-8, 1e-9, 0.0, -6e-6, -7.5e-6, -8.2e-6,
    -9.6e-6, -1.2e-5, -1.4e-5, -2.4e-5,
];

#[test]
fn a_tools_corner_beside_a_cubes_is_one_place_or_two() {
    let cube = block(&Frame::WORLD, [0.0; 3], [20.0; 3]);
    let mut bad = Vec::new();
    for w in CORNERS {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let case = format!("{w}, {proofs:?}");
            match op(&cube, &tool(&Frame::WORLD, w), BooleanOp::Subtract, proofs) {
                Ok(made) => right(&case, &made, w, w > 0.0 && w < 1e-5),
                Err(e) => bad.push(format!("{case}: {e}")),
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// The same moved far out and turned about a slanted axis, and as an intersection with what is left of a
/// larger block, the operands either way round.
#[test]
fn a_tools_corner_beside_a_cubes_elsewhere_and_the_operands_swapped() {
    let turned = Frame::new(
        Point3::new(5000.0, -3000.0, 700.0),
        Vec3::new(0.3, -0.5, 0.8),
        Vec3::new(1.0, 0.4, 0.1),
    )
    .unwrap();
    let mut bad = Vec::new();
    for (name, at) in [("home", Frame::WORLD), ("turned", turned)] {
        let cube = block(&at, [0.0; 3], [20.0; 3]);
        let larger = block(&at, [-9.0, -9.0, -9.0], [29.0, 20.0, 29.0]);
        for w in [1.2e-5, 6e-6, -6e-6, -9.6e-6, -2.4e-5] {
            let tool = tool(&at, w);
            let rest = op(&larger, &tool, BooleanOp::Subtract, Proofs::Prove)
                .unwrap()
                .body;
            for (how, made) in [
                ("less", op(&cube, &tool, BooleanOp::Subtract, Proofs::Prove)),
                ("and", op(&cube, &rest, BooleanOp::Intersect, Proofs::Prove)),
                (
                    "and, swapped",
                    op(&rest, &cube, BooleanOp::Intersect, Proofs::Prove),
                ),
            ] {
                let case = format!("{name}, {w}, {how}");
                match made {
                    Ok(made) => right(&case, &made, w, false),
                    Err(e) => bad.push(format!("{case}: {e}")),
                }
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// The cube and the tool as nets: right, or an error and no body.
#[test]
fn a_nets_corner_beside_a_nets_is_right_or_refused() {
    let net = |b: &Brep| scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
    let cube = net(&block(&Frame::WORLD, [0.0; 3], [20.0; 3]));
    for w in [1.2e-5, 6e-6, -6e-6, -9.6e-6, -2.4e-5] {
        let made = op(
            &cube,
            &net(&tool(&Frame::WORLD, w)),
            BooleanOp::Subtract,
            Proofs::Prove,
        );
        println!("net {w}: {:?}", made.as_ref().map(|_| ()));
        match made {
            Ok(made) => right(&format!("net {w}"), &made, w, false),
            // At 6e-6 the net's bottom is not traced (`Defect(Trace)`), before PF10170 too: an error, no body.
            Err(e) => assert!(
                e.contains("Refused") || (w == 6e-6 && e.contains("Defect(Trace")),
                "net {w}: {e}"
            ),
        }
    }
}
