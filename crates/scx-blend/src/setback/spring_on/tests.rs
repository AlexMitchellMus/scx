// Written for solidcorex. Apache-2.0.
//! The pin's `spring.rs` test, `spring_curves_lie_on_a_cylinder_a_cone_and_a_sphere`, against
//! each face's closed form.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::*;

/// The distance of `x` from `face`, in closed form.
fn distance(face: CurvedFace, x: Point3) -> f64 {
    match face {
        CurvedFace::Round {
            origin,
            axis,
            radius,
            slope,
        } => {
            let y = x - origin;
            let h = y.dot(axis);
            let rho = (y - axis * h).length();
            // the distance in the meridian half-plane from the line `rho = radius + slope h`
            (rho - radius - slope * h) / fmath::hypot(1.0, slope)
        }
        CurvedFace::Sphere { centre, radius } => (x - centre).length() - radius,
    }
}

/// The spring from `p` (leaving along `tp`) to `q` (arriving along `tq`) on `face` lies on it
/// to 1e-12 of `size` (65 stations), starts at P and ends at Q, its base point its middle,
/// and leaves and reaches them along their tangents to 1e-10 rad (each tangent passes
/// through the parameter plane's map and back, the pin's bound).
fn on_face(face: CurvedFace, p: Point3, tp: Vec3, q: Point3, tq: Vec3, size: f64) {
    let s = spring_on(face, p, tp, q, tq).unwrap();
    let Curve::Nurbs(c) = &s.curve else {
        panic!("not a NURBS spring")
    };
    for i in 0..=64 {
        let x = Point3::from_array(c.point(f64::from(i) / 64.0, Approach::Above).unwrap());
        let d = distance(face, x).abs();
        assert!(d <= 1e-12 * size, "{face:?}: {d} off at {i}");
    }
    let at = |u: f64| Point3::from_array(c.point(u, Approach::Above).unwrap());
    assert!(at(0.0).distance(p) <= 1e-12 * size);
    assert!(at(1.0).distance(q) <= 1e-12 * size);
    assert!(at(0.5).distance(s.base) <= 1e-12 * size);
    let angle = |a: Vec3, b: Vec3| fmath::atan2(a.cross(b).length(), a.dot(b));
    let h = c.points();
    let e = |k: usize| Point3::from_array(h[k]);
    let n = h.len() - 1;
    let leave = e(1) - e(0);
    let reach = e(n) - e(n - 1);
    assert!(angle(leave, tp) <= 1e-10, "{}", angle(leave, tp));
    assert!(angle(reach, tq) <= 1e-10, "{}", angle(reach, tq));
}

/// A point and the unit tangent of the curve `(theta, h)(s)` on a surface of revolution about
/// z of radius `rho(h)`, at `s` (central differences of the closed form, 1e-6).
fn on_revolution(
    rho: impl Fn(f64) -> f64,
    theta: impl Fn(f64) -> f64,
    h: impl Fn(f64) -> f64,
    s: f64,
) -> (Point3, Vec3) {
    let x = |s: f64| {
        let (t, z) = (theta(s), h(s));
        Point3::new(rho(z) * fmath::cos(t), rho(z) * fmath::sin(t), z)
    };
    let d = 1e-6;
    (x(s), unit(x(s + d) - x(s - d)).unwrap())
}

#[test]
fn spring_curves_lie_on_a_cylinder_a_cone_and_a_sphere() {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let origin = Point3::new(0.0, 0.0, 0.0);
    let cylinder = CurvedFace::Round {
        origin,
        axis: z,
        radius: 10.0,
        slope: 0.0,
    };
    let theta = |s: f64| 0.3 + 0.6 * s;
    let h = |s: f64| 2.0 + s + 0.5 * s * (1.0 - s);
    let (p, tp) = on_revolution(|_| 10.0, theta, h, 0.0);
    let (q, tq) = on_revolution(|_| 10.0, theta, h, 1.0);
    on_face(cylinder, p, tp, q, tq, 10.0);

    // a cone of apex the origin, radius h / 2 at h along z
    let cone = CurvedFace::Round {
        origin,
        axis: z,
        radius: 0.0,
        slope: 0.5,
    };
    let h = |s: f64| 6.0 + 2.0 * s + 0.5 * s * (1.0 - s);
    let (p, tp) = on_revolution(|z| 0.5 * z, theta, h, 0.0);
    let (q, tq) = on_revolution(|z| 0.5 * z, theta, h, 1.0);
    on_face(cone, p, tp, q, tq, 8.0);

    // a sphere of radius 10: latitude phi, longitude theta
    let sphere = CurvedFace::Sphere {
        centre: origin,
        radius: 10.0,
    };
    let x = |s: f64| {
        let (t, f) = (0.3 + 0.6 * s, 0.2 + 0.3 * s + 0.2 * s * (1.0 - s));
        Point3::new(
            10.0 * fmath::cos(f) * fmath::cos(t),
            10.0 * fmath::cos(f) * fmath::sin(t),
            10.0 * fmath::sin(f),
        )
    };
    let d = 1e-6;
    let tan = |s: f64| unit(x(s + d) - x(s - d)).unwrap();
    on_face(sphere, x(0.0), tan(0.0), x(1.0), tan(1.0), 10.0);
}

/// Ends that leave no corner region between the rails, or a half turn apart, are refused
/// with the pin's reasons.
#[test]
fn springs_with_no_corner_region_are_refused() {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let cylinder = CurvedFace::Round {
        origin: Point3::new(0.0, 0.0, 0.0),
        axis: z,
        radius: 10.0,
        slope: 0.0,
    };
    let theta = |s: f64| 0.3 + 0.6 * s;
    let h = |s: f64| 2.0 + s;
    let (p, tp) = on_revolution(|_| 10.0, theta, h, 0.0);
    let (q, tq) = on_revolution(|_| 10.0, theta, h, 1.0);
    // a helix maps to a line: the rails' images run parallel, or (their directions taken
    // by differences) cross far off, behind one end
    assert!(matches!(
        spring_on(cylinder, p, tp, q, tq).err(),
        Some(SpringWhy::Parallel | SpringWhy::Behind)
    ));
    // reversed tangents cross behind the ends
    let (p, tp) = on_revolution(|_| 10.0, theta, |s| 2.0 + s * s, 0.0);
    let (q, tq) = on_revolution(|_| 10.0, theta, |s| 2.0 + s * s, 1.0);
    assert_eq!(
        spring_on(cylinder, p, -tp, q, -tq).err(),
        Some(SpringWhy::Behind)
    );
    // a half turn apart
    let far = Point3::new(-10.0, 0.0, 3.0);
    let near = Point3::new(10.0, 0.0, 2.0);
    assert!(matches!(
        spring_on(cylinder, near, z, far, z).err(),
        Some(SpringWhy::Frame | SpringWhy::HalfTurn)
    ));
}
