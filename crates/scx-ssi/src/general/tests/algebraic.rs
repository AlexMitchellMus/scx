// Written for solidcorex. Apache-2.0.
//! The implicit forms fitted to patches (row PT600; the pin's `patches::algebraic`).

#![allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp)]

use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Sphere, Surface, Torus};

use super::super::algebraic::{Fitted, monomials, null_vector};

fn frame() -> Frame {
    Frame::new(
        Point3::new(0.3, -0.2, 0.7),
        Vec3::new(0.0, 0.6, 0.8),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The pin's test: the null vector of monomials at points of a sphere is the sphere.
#[test]
fn a_null_vector_of_points_on_a_sphere_is_the_sphere() {
    let ms = monomials(2);
    let points: Vec<[f64; 3]> = (0..40)
        .map(|k| {
            let (a, b) = (f64::from(k) * 0.37, f64::from(k) * 0.91);
            [
                0.8 * fmath::cos(a) * fmath::sin(b),
                0.8 * fmath::sin(a) * fmath::sin(b),
                0.8 * fmath::cos(b),
            ]
        })
        .collect();
    let columns: Vec<Vec<f64>> = ms
        .iter()
        .map(|m| {
            points
                .iter()
                .map(|x| {
                    fmath::powi(x[0], m[0] as i32)
                        * fmath::powi(x[1], m[1] as i32)
                        * fmath::powi(x[2], m[2] as i32)
                })
                .collect()
        })
        .collect();
    let (v, ratio) = null_vector(&columns).expect("a sphere");
    assert!(ratio < 1e-14, "{ratio}");
    let at = |e: [usize; 3]| v[ms.iter().position(|m| *m == e).unwrap()];
    let unit = at([0, 0, 0]) / -0.64;
    for e in [[2, 0, 0], [0, 2, 0], [0, 0, 2]] {
        assert!((at(e) - unit).abs() < 1e-12, "{e:?}");
    }
    for e in [
        [1, 0, 0],
        [0, 1, 0],
        [0, 0, 1],
        [1, 1, 0],
        [1, 0, 1],
        [0, 1, 1],
    ] {
        assert!(at(e).abs() < 1e-12, "{e:?}");
    }
}

/// The form fitted to a surface over `e` has `degree`, and is zero to its rounding at points
/// of the surface and not at points off it.
fn fits(s: &Surface, e: &Extent2d, degree: usize) -> Fitted {
    let form = Fitted::of(s, e).unwrap();
    assert_eq!(form.degree, degree, "{s:?}");
    assert!(form.residual <= 1e-11, "{}", form.residual);
    for i in 0..=6 {
        for j in 0..=6 {
            let uv = Point2::new(
                e.x_min() + (e.x_max() - e.x_min()) * f64::from(i) / 6.0,
                e.y_min() + (e.y_max() - e.y_min()) * f64::from(j) / 6.0,
            );
            let p = s.point(uv);
            let (f, _, size) = form.value([p.x, p.y, p.z]);
            assert!(f.abs() <= 1e-10 * size.max(1.0), "{uv:?}: {f} of {size}");
            let n = s.normal(uv, [scx_nurbs::Approach::Above; 2]).unwrap();
            let q = p + *n * 0.05;
            let (g, _, size) = form.value([q.x, q.y, q.z]);
            assert!(g.abs() > 1e-6 * size, "{uv:?} off: {g} of {size}");
        }
    }
    form
}

#[test]
fn a_cylinder_sphere_and_torus_have_forms_of_their_degrees() {
    let f = frame();
    let cyl = Surface::Cylinder(Cylinder::new(f, mm(1.5), Sense::Forward).unwrap());
    let e = Extent2d::from_bounds(0.0, -1.0, 3.0, 2.0).unwrap();
    fits(&cyl, &e, 2);
    let sph = Surface::Sphere(Sphere::new(f, mm(0.8), Sense::Forward).unwrap());
    fits(&sph, &Extent2d::from_bounds(0.1, 0.2, 0.9, 0.8).unwrap(), 2);
    let tor = Surface::Torus(Torus::new(f, mm(3.0), mm(1.25), Sense::Forward).unwrap());
    fits(
        &tor,
        &Extent2d::from_bounds(0.05, 0.1, 0.7, 0.9).unwrap(),
        4,
    );
}

/// A plane's form is of degree 1.
#[test]
fn a_plane_has_a_form_of_degree_one() {
    let p = Surface::Plane(scx_surface::Plane::new(frame()));
    fits(&p, &Extent2d::from_bounds(-1.0, -2.0, 3.0, 1.0).unwrap(), 1);
}
