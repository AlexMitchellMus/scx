// Written for solidcorex. Apache-2.0.
//! [`far_from`] judged against closed forms: a box's farthest distance from a plane is its
//! largest height, from a cylinder or sphere its radial range's larger gap to the radius.
//! The bound must hold (never below the truth) and stay tight (within rounding of it).
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Plane, Sphere, Surface};

use super::far_from;

fn corners(lo: [f64; 3], hi: [f64; 3]) -> [Point3; 8] {
    core::array::from_fn(|i| {
        let pick = |k: usize| if i >> k & 1 == 0 { lo[k] } else { hi[k] };
        Point3::new(pick(0), pick(1), pick(2))
    })
}

fn world() -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn holds(got: Option<f64>, truth: f64) {
    let got = got.unwrap();
    assert!(
        got >= truth && got <= truth + 1e-12,
        "{got} against {truth}"
    );
}

#[test]
fn a_plane_bounds_the_largest_height() {
    let s = Surface::Plane(Plane::new(world()));
    // A strip grazing the plane, 3012's 1e-4 apart fillet run-out: within coincidence.
    holds(
        far_from(&s, &corners([38.0, 0.0, -1e-9], [38.00005, 30.0, 2e-9])),
        2e-9,
    );
    holds(
        far_from(&s, &corners([0.0, 0.0, -3.0], [1.0, 1.0, 2.0])),
        3.0,
    );
}

#[test]
fn a_cylinder_bounds_the_radial_gap() {
    let r = 5.0;
    let s = Surface::Cylinder(Cylinder::new(world(), Length::from_mm(r), Sense::Forward).unwrap());
    // Outside the radius only.
    holds(
        far_from(&s, &corners([5.1, 0.0, 0.0], [5.2, 0.0, 9.0])),
        0.2,
    );
    // Across it: inside by r - sqrt(18), outside by sqrt(32) - r; the larger.
    let (near, far) = (18.0_f64.sqrt(), 32.0_f64.sqrt());
    holds(
        far_from(&s, &corners([3.0, 3.0, -1.0], [4.0, 4.0, 1.0])),
        (r - near).max(far - r),
    );
    // Round the axis: the axis itself is r away.
    holds(
        far_from(&s, &corners([-1.0, -1.0, 0.0], [1.0, 1.0, 0.0])),
        r,
    );
}

#[test]
fn a_sphere_bounds_the_radial_gap() {
    let r = 2.0;
    let s = Surface::Sphere(Sphere::new(world(), Length::from_mm(r), Sense::Forward).unwrap());
    holds(
        far_from(&s, &corners([2.0, 0.0, 0.0], [2.0, 0.0, 1.0])),
        5.0_f64.sqrt() - r,
    );
    holds(
        far_from(&s, &corners([-0.5, -0.5, -0.5], [0.5, 0.5, 0.5])),
        r,
    );
}
