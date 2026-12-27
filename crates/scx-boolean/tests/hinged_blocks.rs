// Written for solidcorex. Apache-2.0.
//! Two blocks meeting along a hinge (#640). The end walls cross inside a strip
//! bounded by two different rims. Their common volume comes from the section
//! normal to the hinge, independently of the Boolean and its mass properties.
#![allow(clippy::unwrap_used, clippy::disallowed_methods)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Contacts, Scope};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::block;

const ANGLES: [f64; 7] = [1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 0.1, 0.5];

fn slab(at: Point3, angle: f64, size: [f64; 3]) -> Brep {
    let (s, c) = angle.sin_cos();
    let f = Frame::new(at, Vec3::new(s, 0.0, c), Vec3::new(c, 0.0, -s)).unwrap();
    block(&f, size.map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

fn read(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs) -> Result<f64, String> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, op, &mut cx)
        .map_err(|e| format!("{e:?}"))?
        .body;
    let solids = body.regions().filter(|r| r.is_solid()).count();
    if solids != 1 {
        return Err(format!("{solids} solids"));
    }
    scx_check::contract(&body, &mut cx, Contacts::Refused).map_err(|e| format!("{e:?}"))?;
    let report = scx_check::check(&body, &mut cx, Scope::Full).map_err(|e| format!("{e:?}"))?;
    if !report.is_clean() || !report.undecided.is_empty() {
        return Err(format!("{report:?}").chars().take(400).collect());
    }
    let v = scx_mass::volume(
        &body,
        RelAccuracy::new(1e-11).unwrap(),
        &mut scratch,
        &mut Budget::new(1 << 30),
        &stop,
    )
    .map_err(|e| format!("{e:?}"))?;
    Ok(v.value)
}

#[test]
fn the_end_walls_cross_between_the_two_rims() {
    let mut failures = Vec::new();
    let a = slab(Point3::new(-10.0, -10.0, 0.0), 0.0, [20.0; 3]);
    for angle in ANGLES {
        let b = slab(Point3::new(-10.0, -10.0, 20.0), angle, [20.0; 3]);
        // The bisector divides the common quadrilateral into two right
        // triangles of base L and height L tan(angle/2), extruded by L.
        let common = 8000.0 * (angle / 2.0).tan();
        for (op, want) in [
            (BooleanOp::Union, 16000.0 - common),
            (BooleanOp::Subtract, 8000.0 - common),
            (BooleanOp::Intersect, common),
        ] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let left = read(&a, &b, op, proofs);
                let right = read(&b, &a, op, proofs);
                if let (Ok(x), Ok(y)) = (&left, &right)
                    && (x - want).abs() <= 1e-6
                    && (y - want).abs() <= 1e-6
                    && (x - y).abs() <= 1e-6
                {
                    continue;
                }
                failures.push(format!(
                    "{angle:e} {op:?} {proofs:?} want {want}, got {left:?} and {right:?}"
                ));
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn a_rim_inside_or_beyond_the_lower_block() {
    let a = slab(Point3::new(-10.0, -10.0, 0.0), 0.0, [20.0; 3]);
    for angle in ANGLES {
        for (x, y, w) in [
            (-5.0, -5.0, 10.0),
            (-10.0, -5.0, 10.0),
            (-10.0, -15.0, 30.0),
        ] {
            let b = slab(Point3::new(x, y, 20.0), angle, [w, w, 20.0]);
            // Below the top the triangle ends on the tool's end wall for
            // the small tools and on the cube's end wall for the large one.
            let side = w.min(20.0);
            let want = 8000.0 + 20.0 * w * w - 0.5 * side * side * side * angle.tan();
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let got = read(&a, &b, BooleanOp::Union, proofs).unwrap();
                assert!(
                    (got - want).abs() <= 1e-6,
                    "{angle:e} {x} {w} {got} vs {want}"
                );
            }
        }
    }
}

#[test]
fn the_same_angle_with_and_without_nearby_end_walls() {
    let a = slab(Point3::ORIGIN, 0.0, [20.0; 3]);
    for degrees in [0.0001_f64, 0.001, 0.01] {
        let angle = degrees.to_radians();
        let b = slab(Point3::new(0.0, 0.0, 20.0), angle, [20.0; 3]);
        let want = 8000.0 * (1.0 - (angle / 2.0).tan());
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let got = read(&a, &b, BooleanOp::Subtract, proofs).unwrap();
            assert!((got - want).abs() <= 1e-6, "{degrees} {got} vs {want}");
        }
    }

    // The oversized cutter leaves z <= x tan(angle) across the entire cube.
    let a = slab(Point3::ORIGIN, 0.0, [100.0; 3]);
    let angle = 0.001_f64.to_radians();
    let start = Point3::new(-50.0, -50.0, -50.0 * angle.tan());
    let b = slab(start, -angle, [200.0; 3]);
    let want = 500_000.0 * angle.tan();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let got = read(&a, &b, BooleanOp::Subtract, proofs).unwrap();
        assert!((got - want).abs() <= 1e-9, "{got} vs {want}");
    }
}
