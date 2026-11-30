// Written for solidcorex. Apache-2.0.
//! Cylinder and cone volumes against `pi r^2 h` and `pi r^2 h / 3`, with the body carried far
//! from the origin (research 83, TV14; 02 §8.5). The generated cylinder is radius 1, height 2;
//! the cone is radius 1 to an apex, height 1 (`scx_testkit::solid` holds the same sizes).

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::f64::consts::PI;

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::{Kind, generate};

fn at(kind: Kind, origin: [f64; 3]) -> Brep {
    let doc = Document::default();
    let mut d = generate(kind, 0, 1).unwrap().draft;
    let map = Affine::from_axes(
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Point3::new(origin[0], origin[1], origin[2]),
    );
    d.transform(&map, &doc).unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

fn vol(b: &Brep, acc: f64) -> f64 {
    volume(
        b,
        RelAccuracy::new(acc).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// A volume is the same wherever the body stands: at the origin and thousands out, to the
/// accuracy asked.
#[test]
fn cylinder_and_cone_volumes_are_their_closed_forms_far_from_the_origin() {
    for origin in [[0.0; 3], [5000.0, -3000.0, 8000.0], [-1.0e5, 2.0e5, 3.0e4]] {
        for (kind, want) in [(Kind::Cylinder, PI * 2.0), (Kind::Cone, PI / 3.0)] {
            let got = vol(&at(kind, origin), 1e-9);
            assert!(
                (got - want).abs() <= 1e-8 * want,
                "{} at {origin:?}: {got} against {want}",
                kind.name()
            );
        }
    }
}
