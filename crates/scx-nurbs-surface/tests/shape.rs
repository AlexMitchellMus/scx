// Written for solidcorex. Apache-2.0.
//! [`NurbsSurface::shape`], the pin's `surface_type` (`N_SrfType`): every kind its goldens'
//! generator reaches (`nlib.srf_nurb`: planes, cylinders, cones, spheres, tori, general
//! revolutions, extrusions, ruled and free-form surfaces), built here from curves as the
//! generator builds them, and the pin's own `normal_and_type_of_plane`.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::panic
)]

use scx_num::cert::Owed;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::shape::{Revolved, Rulings, SurfaceShape};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

const TOL: f64 = 1e-6;
const S: f64 = core::f64::consts::FRAC_1_SQRT_2;

fn kv(p: usize, k: &[f64]) -> KnotVector {
    KnotVector::new(p, k.to_vec()).unwrap()
}

fn curve2(p: usize, k: &[f64], pts: &[[f64; 2]], w: Option<&[f64]>) -> NurbsCurve<2> {
    NurbsCurve::new(kv(p, k), pts.to_vec(), w.map(<[f64]>::to_vec)).unwrap()
}

fn curve3(p: usize, k: &[f64], pts: &[[f64; 3]]) -> NurbsCurve<3> {
    NurbsCurve::new(kv(p, k), pts.to_vec(), None).unwrap()
}

const CIRCLE_KNOTS: [f64; 12] = [
    0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
];
const CIRCLE_WEIGHTS: [f64; 9] = [1.0, S, 1.0, S, 1.0, S, 1.0, S, 1.0];

/// The circle of `radius` about `center`, from its point at angle 0, of nine points.
fn circle(center: [f64; 2], radius: f64) -> NurbsCurve<2> {
    let unit = [
        [1.0, 0.0],
        [1.0, 1.0],
        [0.0, 1.0],
        [-1.0, 1.0],
        [-1.0, 0.0],
        [-1.0, -1.0],
        [0.0, -1.0],
        [1.0, -1.0],
        [1.0, 0.0],
    ];
    let pts: Vec<[f64; 2]> = unit
        .iter()
        .map(|&[x, y]| [center[0] + radius * x, center[1] + radius * y])
        .collect();
    curve2(2, &CIRCLE_KNOTS, &pts, Some(&CIRCLE_WEIGHTS))
}

/// `profile`, in `[x, z]`, revolved about z: circles along v.
fn revolved(profile: &NurbsCurve<2>) -> NurbsSurface<3> {
    NurbsSurface::swung(profile, &circle([0.0, 0.0], 1.0), 1.0).unwrap()
}

fn revolution(s: &NurbsSurface<3>) -> scx_nurbs_surface::shape::Revolution {
    match s.shape(TOL).unwrap() {
        SurfaceShape::Revolution(r) => {
            assert_eq!(r.circles_along, ParamAxis::V);
            assert_eq!(r.owed, Owed::SurfaceShapeSamples);
            assert!((r.angle - 360.0).abs() < TOL, "{}", r.angle);
            let a = r.axis;
            assert!(
                a[0].abs() < TOL && a[1].abs() < TOL && (a[2].abs() - 1.0).abs() < TOL,
                "{a:?}"
            );
            r
        }
        other => panic!("{other:?}"),
    }
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-9
}

/// The pin's `normal_and_type_of_plane`: the bilinear `flat()` is a plane, its third corner
/// `(2, 1, 0)`.
#[test]
fn the_pins_flat_patch_is_a_plane() {
    let pts = vec![
        [0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [2.0, 0.0, 0.0],
        [2.0, 1.0, 0.0],
    ];
    let s = NurbsSurface::<3>::new(
        kv(1, &[0.0, 0.0, 1.0, 1.0]),
        kv(1, &[0.0, 0.0, 1.0, 1.0]),
        Net::new(2, 2, pts).unwrap(),
        None,
    )
    .unwrap();
    let SurfaceShape::Plane { corners } = s.shape(TOL).unwrap() else {
        panic!()
    };
    assert_eq!(corners[2], [2.0, 1.0, 0.0]);
    assert_eq!(
        corners,
        [[0.0; 3], [2.0, 0.0, 0.0], [2.0, 1.0, 0.0], [0.0, 1.0, 0.0]]
    );
}

/// A flat net with a curved boundary is not a plane here (its boundary is not straight),
/// and not a revolution or ruled surface either.
#[test]
fn a_flat_net_with_a_bent_side_is_not_a_plane() {
    let mut pts = Vec::new();
    for i in 0..3 {
        for j in 0..3 {
            let bulge = if i == 0 && j == 1 { 0.3 } else { 0.0 };
            pts.push([i as f64 - bulge, j as f64, 0.0]);
        }
    }
    let k = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let s =
        NurbsSurface::<3>::new(kv(2, &k), kv(2, &k), Net::new(3, 3, pts).unwrap(), None).unwrap();
    assert!(!matches!(s.shape(TOL).unwrap(), SurfaceShape::Plane { .. }));
}

#[test]
fn a_straight_profile_parallel_to_the_axis_is_a_cylinder() {
    let s = revolved(&curve2(
        1,
        &[0.0, 0.0, 1.0, 1.0],
        &[[2.0, 0.0], [2.0, 3.0]],
        None,
    ));
    let Revolved::Cylinder(l) = revolution(&s).revolved else {
        panic!()
    };
    assert!(
        close(l.radii[0], 2.0) && close(l.radii[1], 2.0),
        "{:?}",
        l.radii
    );
    assert!(close(l.height, 3.0));
    assert_eq!(l.start, [2.0, 0.0, 0.0]);
}

#[test]
fn a_slanted_profile_is_a_cone() {
    let s = revolved(&curve2(
        1,
        &[0.0, 0.0, 1.0, 1.0],
        &[[1.0, 0.0], [3.0, 3.0]],
        None,
    ));
    let Revolved::Cone(l) = revolution(&s).revolved else {
        panic!()
    };
    assert!(
        close(l.radii[0], 1.0) && close(l.radii[1], 3.0),
        "{:?}",
        l.radii
    );
    // the radial direction is to the end further from the axis
    assert!(close(l.x_axis[0], 1.0), "{:?}", l.x_axis);
}

/// A half circle with its ends on the axis: the circles there are poles and are skipped.
#[test]
fn a_half_circle_on_the_axis_is_a_sphere() {
    let half = curve2(
        2,
        &[0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0],
        &[[0.0, -2.0], [2.0, -2.0], [2.0, 0.0], [2.0, 2.0], [0.0, 2.0]],
        Some(&[1.0, S, 1.0, S, 1.0]),
    );
    let Revolved::Sphere(c) = revolution(&revolved(&half)).revolved else {
        panic!()
    };
    assert!((c.radius - 2.0).abs() < TOL && c.offset < TOL, "{c:?}");
    assert!((c.angle - 180.0).abs() < TOL);
}

#[test]
fn a_circle_off_the_axis_is_a_torus() {
    let Revolved::Torus(c) = revolution(&revolved(&circle([5.0, 0.0], 1.0))).revolved else {
        panic!()
    };
    assert!(
        (c.radius - 1.0).abs() < TOL && (c.offset - 5.0).abs() < TOL,
        "{c:?}"
    );
    assert!((c.angle - 360.0).abs() < TOL);
}

#[test]
fn any_other_profile_is_a_general_revolution_in_its_plane() {
    let k = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let profile = curve2(
        3,
        &k,
        &[[1.0, 0.0], [2.0, 1.0], [1.5, 2.0], [3.0, 3.0]],
        None,
    );
    let Revolved::General {
        profile,
        plane_normal,
    } = revolution(&revolved(&profile)).revolved
    else {
        panic!()
    };
    assert_eq!(profile.points()[0], [1.0, 0.0, 0.0]);
    let n = plane_normal.unwrap();
    assert!(
        n[0].abs() < TOL && (n[1].abs() - 1.0).abs() < TOL && n[2].abs() < TOL,
        "{n:?}"
    );
}

/// A revolution turned off the coordinate axes keeps its kind; the axis follows.
#[test]
fn a_tilted_cylinder_is_still_one() {
    let s = revolved(&curve2(
        1,
        &[0.0, 0.0, 1.0, 1.0],
        &[[2.0, 0.0], [2.0, 3.0]],
        None,
    ));
    let (c, sn) = (0.6_f64, 0.8_f64);
    let pts = s
        .points()
        .map(|&[x, y, z]| [x, c * y - sn * z, sn * y + c * z]);
    let s = s.with_points(pts).unwrap();
    let SurfaceShape::Revolution(r) = s.shape(TOL).unwrap() else {
        panic!()
    };
    assert!(matches!(r.revolved, Revolved::Cylinder(_)));
    let a = r.axis;
    assert!(
        a[0].abs() < TOL && (a[1].abs() - sn).abs() < TOL && (a[2].abs() - c).abs() < TOL,
        "{a:?}"
    );
}

#[test]
fn a_curve_moved_along_a_line_is_an_extrusion() {
    let k = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let section = curve3(
        3,
        &k,
        &[[0.0; 3], [1.0, 2.0, 0.0], [2.0, -1.0, 0.0], [3.0, 0.0, 0.0]],
    );
    let path = curve3(1, &[0.0, 0.0, 1.0, 1.0], &[[0.0; 3], [0.0, 1.0, 4.0]]);
    let s = NurbsSurface::translational(&section, &path).unwrap();
    let SurfaceShape::Ruled(r) = s.shape(TOL).unwrap() else {
        panic!()
    };
    assert_eq!(r.rulings_along, ParamAxis::V);
    assert_eq!(r.owed, Owed::SurfaceShapeSamples);
    assert_eq!(r.first.points(), section.points());
    assert_eq!(
        r.rulings,
        Rulings::Extrusion {
            direction: [0.0, 1.0, 4.0]
        }
    );
}

#[test]
fn lines_between_two_unlike_curves_are_ruled() {
    let pts = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [0.0, 1.0, 1.0],
        [1.0, 1.0, 2.0],
        [2.0, 1.0, 1.0],
    ];
    let s = NurbsSurface::<3>::new(
        kv(1, &[0.0, 0.0, 1.0, 1.0]),
        kv(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
        Net::new(2, 3, pts).unwrap(),
        None,
    )
    .unwrap();
    let SurfaceShape::Ruled(r) = s.shape(TOL).unwrap() else {
        panic!()
    };
    assert_eq!(r.rulings_along, ParamAxis::U);
    assert_eq!(
        r.first.points(),
        &[[0.0; 3], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]]
    );
    let Rulings::Between { second } = r.rulings else {
        panic!()
    };
    assert_eq!(
        second.points(),
        &[[0.0, 1.0, 1.0], [1.0, 1.0, 2.0], [2.0, 1.0, 1.0]]
    );
}

#[test]
fn a_bump_is_free_form() {
    let mut pts = Vec::new();
    for i in 0..3 {
        for j in 0..3 {
            let z = if i == 1 && j == 1 {
                1.0
            } else {
                0.1 * (i * j) as f64
            };
            pts.push([i as f64, j as f64, z]);
        }
    }
    let k = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let s =
        NurbsSurface::<3>::new(kv(2, &k), kv(2, &k), Net::new(3, 3, pts).unwrap(), None).unwrap();
    assert_eq!(s.shape(TOL).unwrap(), SurfaceShape::FreeForm);
}
