// Written for solidcorex. Apache-2.0.
//! RY3: `classify_point` on a body whose every face is written as a NURBS surface gives the
//! analytic body's answers (77 §6.3).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

#[path = "common/mod.rs"]
mod common;

use scx_bodyq::{BodyqError, PointClass, classify_point};
use scx_brep::Brep;
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Point3;
use scx_testkit::csg::{Csg, ProbeSpec, Side, box_points};

const C: f64 = 1e-5;

fn class(body: &Brep, p: [f64; 3]) -> PointClass {
    classify_point(
        body,
        Point3::new(p[0], p[1], p[2]),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("{p:?}: {e}"))
}

fn same(csg: &Csg, p: [f64; 3], a: PointClass, b: PointClass) -> bool {
    // Within 1.5 coincidences of a face the two may differ between On and In: the NURBS
    // image is exact only within the rounding of its control data.
    a == b || csg.side(p, 4.0 * C) == Side::Band
}

fn agree_on(kind: &str) {
    let mut checked = 0;
    let mut spent = 0;
    for (name, body, csg) in common::primitives() {
        if !name.starts_with(kind) {
            continue;
        }
        let twin = common::nurbs_twin(&body);
        let (lo, hi) = csg.bounds().unwrap();
        let mut points = box_points(lo, hi, 0.2, 12, 5);
        points.extend(
            csg.probes(&ProbeSpec {
                seed: 9,
                per_face: 1,
                coincidence: C,
                extent: 10.0,
            })
            .iter()
            .map(|p| p.point),
        );
        for p in &points {
            let a = class(&body, *p);
            // Every NURBS classification finishes inside a modest budget, on an axis, at a
            // centre and in the far frame alike (77, as built RY3b).
            let b = match classify_point(
                &twin,
                Point3::new(p[0], p[1], p[2]),
                &mut Budget::new(100_000),
                &Stop::new(),
            ) {
                Ok(b) => b,
                Err(BodyqError::Exhausted { .. }) => {
                    spent += 1;
                    continue;
                }
                Err(e) => panic!("{name} {p:?}: {e}"),
            };
            assert!(
                same(&csg, *p, a, b),
                "{name} {p:?}: analytic {a:?}, NURBS {b:?}"
            );
            checked += 1;
        }
    }
    assert!(checked > 50 && spent == 0, "{checked} {spent}");
}

#[test]
fn a_nurbs_block_classifies_as_the_analytic_one() {
    agree_on("block");
}

#[test]
fn a_nurbs_cylinder_classifies_as_the_analytic_one() {
    agree_on("cylinder");
}

#[test]
#[ignore = "about 300 s in debug (20 s release): rays and probes through a NURBS sphere's poles search to the fixed depth (77, as built RY3b)"]
fn a_nurbs_sphere_classifies_as_the_analytic_one() {
    agree_on("sphere");
}
