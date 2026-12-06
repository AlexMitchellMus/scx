// Written for solidcorex. Apache-2.0.
//! PF1280: a traced branch's end on a surface's pole takes the limit along the branch
//! (`sampled::PoleLimit`, the pin's `StepBackFromSingularity`), on an analytic sphere and on
//! its exact NURBS form.

use std::sync::Arc;

use scx_num::extent2d::Extent2d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_surface::{Sphere, Surface};

use super::{frame, mm};
use crate::general::sampled::PoleLimit;

fn sphere() -> Sphere {
    Sphere::new(
        frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        mm(3.0),
        scx_num::frame::Sense::Forward,
    )
    .unwrap()
}

/// The limit leaves the south pole along `d`, its normal is the pole's, and the uv
/// velocity moves only across the pole.
fn check(s: &Surface, uv: Point2, d: Vec3) {
    let p = PoleLimit::of(s, uv, d).unwrap();
    let across = Vec3::from(p.across.normalized().unwrap());
    assert!((across.dot(d) - 1.0).abs() < 1e-12, "across {:?}", p.across);
    assert!((p.normal.dot(Vec3::new(0.0, 0.0, -1.0)) - 1.0).abs() < 1e-12);
    assert_eq!(p.uv.y, 0.0);
    let [du, dv] = p.velocity(d * 2.0).unwrap();
    assert_eq!(du, 0.0);
    assert!((p.across * dv - d * 2.0).length() < 1e-12);
}

#[test]
fn an_end_at_a_sphere_pole_leaves_along_the_branch() {
    let s = Surface::Sphere(sphere());
    for d in [Vec3::new(0.0, 1.0, 0.0), Vec3::new(-0.6, -0.8, 0.0)] {
        check(&s, Point2::new(0.5, 0.0), d);
    }
    // Off the pole there is no limit to take.
    assert!(PoleLimit::of(&s, Point2::new(0.5, 0.25), Vec3::new(0.0, 1.0, 0.0)).is_none());
}

#[test]
fn an_end_at_a_nurbs_sphere_pole_leaves_along_the_branch() {
    let e = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let s = Surface::Nurbs(Arc::new(sphere().to_nurbs(&e).unwrap()));
    for d in [Vec3::new(0.0, 1.0, 0.0), Vec3::new(-0.6, -0.8, 0.0)] {
        check(&s, Point2::new(0.5, 0.0), d);
    }
}
