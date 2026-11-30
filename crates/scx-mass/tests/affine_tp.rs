// Written for solidcorex. Apache-2.0.
//! Truth tests for a body under an affine map (TP-sctests-b, research 81 §48; 83 §5): the
//! pin's `issue_1570_transform_matrix` cases on the unit cube. A map `p' = A p + t` takes
//! every vertex to its image, and the volume of the image is `|det A|` whatever the map: a
//! shear keeps it, a stretch scales it by the product of the factors, and a reflection keeps
//! it positive (the body stays outward, so the volume does not turn negative). The
//! determinant is the closed form; no number is read from the pin or from a run of scx.
//!
//! Not ported, by intent: the pin's `SVDecompose` reconstruction (`issue_1570_sv_decompose_...`)
//! tests a matrix routine scx has no counterpart for: `Affine` is applied as given, never
//! decomposed.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::block;

fn cube() -> Brep {
    let one = Length::from_mm(1.0);
    block(&Frame::WORLD, [one; 3], &Document::default())
        .unwrap()
        .body
}

fn det(x: Vec3, y: Vec3, z: Vec3) -> f64 {
    x.x * (y.y * z.z - y.z * z.y) - y.x * (x.y * z.z - x.z * z.y) + z.x * (x.y * y.z - x.z * y.y)
}

fn vertices(b: &Brep) -> Vec<Point3> {
    b.vertices().map(|v| v.point()).collect()
}

fn check(name: &str, x: Vec3, y: Vec3, z: Vec3, t: Point3) {
    let cube = cube();
    let a = Affine::from_axes(x, y, z, t);
    let mut d = cube.edit();
    d.transform(&a, &Document::default()).unwrap();
    let moved = d
        .finish(&Document::default())
        .unwrap_or_else(|u| panic!("{name}: {}", u.cause))
        .0;
    // every corner of the cube went to the map's image of it
    let got = vertices(&moved);
    assert_eq!(got.len(), 8, "{name}");
    for v in vertices(&cube) {
        let want = Point3::new(
            x.x * v.x + y.x * v.y + z.x * v.z + t.x,
            x.y * v.x + y.y * v.y + z.y * v.z + t.y,
            x.z * v.x + y.z * v.y + z.z * v.z + t.z,
        );
        assert!(
            got.iter().any(|g| (*g - want).length() <= 1e-12),
            "{name}: no vertex at {want:?}"
        );
    }
    // the volume is |det A|, positive: the body stays outward (a reflection included)
    let v = volume(
        &moved,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let want = det(x, y, z).abs();
    assert!(
        (v.value - want).abs() <= 1e-12 * want + v.error,
        "{name}: volume {}, |det| {want}",
        v.value
    );
}

#[test]
fn a_shear_keeps_the_volume() {
    check(
        "shear",
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.6, 1.0, 0.0),
        Vec3::new(0.2, -0.4, 1.0),
        Point3::new(1.0, 2.0, 3.0),
    );
}

#[test]
fn a_stretch_scales_the_volume_by_the_product_of_its_factors() {
    check(
        "stretch",
        Vec3::new(2.0, 0.0, 0.0),
        Vec3::new(0.0, 3.0, 0.0),
        Vec3::new(0.0, 0.0, 0.5),
        Point3::new(-4.0, 0.0, 1.0),
    );
}

#[test]
fn a_reflection_and_a_general_map_stay_outward_at_their_determinant() {
    check(
        "reflection",
        Vec3::new(-1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Point3::new(5.0, 0.0, 0.0),
    );
    // a reflecting shear and stretch: det = -(1.5 * 0.8 * 2.2) up to the shear's zero terms
    check(
        "reflecting general",
        Vec3::new(-1.5, 0.1, 0.0),
        Vec3::new(0.3, 0.8, 0.2),
        Vec3::new(0.0, -0.5, 2.2),
        Point3::new(0.0, 0.0, -2.0),
    );
}
