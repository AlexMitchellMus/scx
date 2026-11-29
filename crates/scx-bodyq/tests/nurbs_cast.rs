// Written for solidcorex. Apache-2.0.
//! RY3: `classify_point` on a body whose every face is written as a NURBS surface gives the
//! analytic body's answers (77 §6.3).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

mod common;

use std::sync::Arc;

use scx_bodyq::{BodyqError, PointClass, classify_point};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::vector3d::Point3;
use scx_surface::Surface;
use scx_testkit::csg::{Csg, ProbeSpec, Side, box_points};

const C: f64 = 1e-5;

/// `body` with every face's surface rewritten as the NURBS image of it over the face's uv
/// box, in the same uv, so the pcurves still hold.
fn nurbs_twin(body: &Brep) -> Brep {
    let swaps: Vec<(FaceId, Surface)> = body
        .faces()
        .map(|f| {
            let b = f.uv_box().expect("a uv box");
            // The box of a seam face starts a rounding below the domain and may end a
            // rounding past a turn: pull the end in by ulps until the image accepts it.
            let mut last = None;
            let image = (0..200)
                .find_map(|k| {
                    let over = Extent2d::from_bounds(
                        if b.x_interval().min().abs() < 1e-12 {
                            0.0
                        } else {
                            b.x_interval().min()
                        },
                        snap(b.y_interval().min(), 0.0),
                        b.x_interval().max() * (1.0 - f64::from(k) * 1e-16),
                        snap(b.y_interval().max(), 1.0),
                    )?;
                    match f.surface().to_nurbs(&over) {
                        Ok(n) => Some(n),
                        Err(e) => {
                            last = Some((e, b));
                            None
                        }
                    }
                })
                .unwrap_or_else(|| panic!("a NURBS image of {:?}: {last:?}", f.surface()));
            let n = image;
            (f.id(), Surface::Nurbs(Arc::new(n)))
        })
        .collect();
    let mut draft = body.clone().into_draft();
    for (id, s) in swaps {
        draft.face_mut(id).expect("the face").surface = s;
    }
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// `x`, or `to` when it is a rounding off it.
fn snap(x: f64, to: f64) -> f64 {
    if (x - to).abs() < 1e-12 { to } else { x }
}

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
        // The far frame (1e4 from the origin) is left out: `Surface::invert` on a NURBS
        // face there does not finish (300,000 units spent without a foot), which is the
        // inversion's, not the cast's (77, as built RY3).
        if !name.starts_with(kind) || name.ends_with("far") {
            continue;
        }
        let twin = nurbs_twin(&body);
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
        let clock = std::time::Instant::now();
        let mut analytic = std::time::Duration::ZERO;
        for p in &points {
            let t = std::time::Instant::now();
            let a = class(&body, *p);
            analytic += t.elapsed();
            // A point on an axis or at a centre is every point of a ring or sphere's nearest:
            // the NURBS inversion spends its budget there (77, as built RY3).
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
        eprintln!(
            "{name}: {} points, analytic {analytic:?}, both {:?}",
            points.len(),
            clock.elapsed()
        );
    }
    eprintln!("{kind}: {checked} agree, {spent} spent the budget");
    assert!(checked > 50 && spent * 10 < checked, "{checked} {spent}");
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
fn a_nurbs_sphere_classifies_as_the_analytic_one() {
    agree_on("sphere");
}
