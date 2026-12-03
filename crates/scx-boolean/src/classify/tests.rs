// Written for solidcorex. Apache-2.0.
//! [`far_from`] judged against closed forms: a box's farthest distance from a plane is its
//! largest height, from a cylinder or sphere its radial range's larger gap to the radius.
//! The bound must hold (never below the truth) and stay tight (within rounding of it).
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Plane, Sphere, Surface};

use super::{far_from, strip_gap};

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

/// The strips of a wall of radius 1.5 from where it crosses another surface to a seam beside
/// the crossing, 3 long, against a wall off it by `d` (straight or leaning) and a plane: the
/// bound covers every point sampled, and is the farthest one's but for the lean's part.
#[test]
fn a_strip_bounds_its_gap_from_a_crossing_wall_or_plane() {
    let wall = |at: [f64; 3], z: Vec3| {
        let f = Frame::new(
            Point3::new(at[0], at[1], at[2]),
            z,
            Vec3::new(1.0, 0.0, 0.0),
        );
        Cylinder::new(f.unwrap(), Length::from_mm(1.5), Sense::Forward).unwrap()
    };
    let up = Vec3::new(0.0, 0.0, 1.0);
    let c = wall([0.0; 3], up);
    let side = Frame::new(
        Point3::new(1.49, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    );
    let cases = [
        (Surface::Cylinder(wall([0.0, -3.92e-4, 0.0], up)), 0.0),
        (Surface::Cylinder(wall([0.0, 8.5e-3, 0.0], up)), 0.0),
        (
            Surface::Cylinder(wall([0.0, -3.92e-4, 0.0], Vec3::new(0.0, 1e-5, 1.0))),
            1e-5,
        ),
        (Surface::Plane(Plane::new(side.unwrap())), 0.0),
    ];
    for (i, (s, lean)) in cases.iter().enumerate() {
        for [lo, hi] in [[-3e-3, 0.0], [-1e-4, 1.3e-4], [0.1, 0.2], [-0.2, 0.1]] {
            let uv = Extent2d::from_bounds(lo, 0.0, hi, 3.0).unwrap();
            let (gap, with) = strip_gap(&c, &uv, s).unwrap();
            assert!(with, "{i}");
            let mut most: f64 = 0.0;
            for (u, v) in (0..=400).flat_map(|u| [0.0, 1.5, 3.0].map(|v| (u, v))) {
                let x = c.point(Point2::new(lo + (hi - lo) * f64::from(u) / 400.0, v));
                let off = match s {
                    Surface::Cylinder(k) => {
                        let d = x - k.frame().origin();
                        let z = k.frame().z().as_vec();
                        ((d - z * d.dot(z)).length() - 1.5).abs()
                    }
                    _ => (x.x - 1.49).abs(),
                };
                most = most.max(off);
            }
            assert!(gap >= most - 1e-14, "{i} {lo} {hi}: {gap} under {most}");
            let step = (hi - lo) / 400.0;
            // the grid misses the farthest point by at most half a step
            let slack = 2.0 * lean * 3.0 + 1.5 * step * step + 1e-14;
            assert!(gap <= most + slack, "{i} {lo} {hi}: {gap} over {most}");
        }
    }
    // `u` is a length: a strip round nearly a half turn is none
    let uv = Extent2d::from_bounds(0.0, 0.0, 4.5, 3.0).unwrap();
    assert!(strip_gap(&c, &uv, &cases[0].0).is_none());
}
