// Written for solidcorex. Apache-2.0.
//! The pin's bound tests (`nurbs::b_spline_curve::p3`'s `radius_clears_on_surface` cases),
//! on scx's surfaces: each truth is closed form (a parabola's apex, a latitude circle's
//! radius, a great circle's).

use std::f64::consts::PI;
use std::sync::Arc;

use scx_num::fmath::{cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};

use super::{ImageBound, ImageRefusal, certify_image};
use crate::{Plane, Sphere, Surface};

/// The bilinear NURBS patch over the unit square spanning `x` by `y`.
fn patch(x: f64, y: f64) -> Surface {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = Net::new(
        2,
        2,
        vec![[0.0, 0.0, 0.0], [0.0, y, 0.0], [x, 0.0, 0.0], [x, y, 0.0]],
    )
    .unwrap();
    Surface::Nurbs(Arc::new(NurbsSurface::new(k(), k(), net, None).unwrap()))
}

/// One Bezier piece through `pts` on `[0, 1]`.
fn bezier(pts: &[[f64; 2]]) -> NurbsCurve<2> {
    let p = pts.len() - 1;
    let mut knots = vec![0.0; p + 1];
    knots.extend(vec![1.0; p + 1]);
    NurbsCurve::new(KnotVector::new(p, knots).unwrap(), pts.to_vec(), None).unwrap()
}

/// A quadratic through `pts` on the full knot vector `knots`.
fn quadratic(pts: &[[f64; 2]], knots: &[f64]) -> NurbsCurve<2> {
    NurbsCurve::new(
        KnotVector::new(2, knots.to_vec()).unwrap(),
        pts.to_vec(),
        None,
    )
    .unwrap()
}

fn radius(trim: &NurbsCurve<2>, s: &Surface, lo: f64, hi: f64, tol: f64) -> bool {
    certify_image(trim, s, lo, hi, ImageBound::Radius(tol)).is_ok()
}

/// The r 6 sphere about the origin, its poles on z.
fn sphere() -> (Surface, Sphere) {
    let f = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let s = Sphere::new(f, Length::from_mm(6.0), Sense::Forward).unwrap();
    (Surface::Sphere(s), s)
}

/// The (u, v) of longitude `lon` and latitude `lat` (radians) on the sphere.
fn lon_lat(s: &Sphere, lon: f64, lat: f64) -> [f64; 2] {
    let p = s.from_step(Point2::new(lon, lat));
    [p.x, p.y]
}

/// On a patch spanning 600 x 3 over the unit square, the quadratic trim whose image has the
/// control points `(-1, 1) (0, -1) (1, 1)` about the centre (a parabola 200 times as
/// narrow in (u, v) as on the patch) has its least radius, `a^2 / 2b = 0.5`, at its apex.
/// It clears 0.25 over the whole trim and does not clear 1 (as at the pin, refused for the
/// piece budget).
#[test]
fn a_trim_on_a_plane_clears_the_radius_of_its_image() {
    let s = patch(600.0, 3.0);
    let at = |x: f64, y: f64| [0.5 + x / 600.0, 0.5 + y / 3.0];
    let trim = bezier(&[at(-1.0, 1.0), at(0.0, -1.0), at(1.0, 1.0)]);
    assert!(radius(&trim, &s, 0.0, 1.0, 0.25));
    // Not cleared: the pieces about the apex halve until the piece budget runs out.
    let got = certify_image(&trim, &s, 0.0, 1.0, ImageBound::Radius(1.0));
    assert_eq!(got, Err(ImageRefusal::TooManyPieces));
}

/// The same parabola on the analytic plane, in its own millimetres: through the plane's
/// exact net, it clears 0.25 and does not clear 1.
#[test]
fn a_trim_on_the_analytic_plane_clears_the_radius_of_its_image() {
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    let mm = bezier(&[[-1.0, 1.0], [0.0, -1.0], [1.0, 1.0]]);
    assert!(radius(&mm, &plane, 0.0, 1.0, 0.25));
    assert!(!radius(&mm, &plane, 0.0, 1.0, 1.0));
}

/// The speed of a straight trim across the 600 x 3 patch, 0.6 of its u range at a constant
/// rate, is 360 in its parameter: it clears 300 and does not clear 400.
#[test]
fn a_trim_on_a_plane_clears_the_speed_of_its_image() {
    let s = patch(600.0, 3.0);
    let trim = bezier(&[[0.1, 0.5], [0.7, 0.5]]);
    let speed = |tol| certify_image(&trim, &s, 0.0, 1.0, ImageBound::Speed(tol)).is_ok();
    assert!(speed(300.0));
    assert!(!speed(400.0));
}

/// Near a pole: a straight trim along u at fixed v on a r 6 sphere is an arc of a circle of
/// latitude, whose radius is its distance from the axis. The bound clears half that radius
/// over the whole trim and does not clear twice it.
#[test]
fn a_trim_near_a_sphere_pole_clears_the_radius_of_its_image() {
    let (surface, _) = sphere();
    for v in [1e-6, 0.5, 1.0 - 1e-6] {
        let trim = bezier(&[[0.1, v], [0.7, v]]);
        let p = surface.point(Point2::new(0.4, v));
        let r = (p.x * p.x + p.y * p.y).sqrt();
        assert!(radius(&trim, &surface, 0.0, 1.0, 0.5 * r), "v {v}: {r}");
        assert!(!radius(&trim, &surface, 0.0, 1.0, 2.0 * r), "v {v}: {r}");
    }
}

/// The pin's trims on the boundary of the sphere's domain: a cubic run 3 % of the way down a
/// meridian from either pole (v from an end of its range), at u 0, 0.7 and 1 (either side of
/// the seam), and one along the seam at u 0 and 1, clear of the poles. Each is an arc of a
/// great circle of the r 6 ball, which clears the radius 3 and not 12. The end on the top of
/// the v range is enclosed through the span's control points.
#[test]
fn a_trim_on_the_boundary_of_a_sphere_s_domain_clears_the_radius_of_its_image() {
    let (surface, _) = sphere();
    let meridian = |u: f64, from: f64, to: f64| {
        let at = |f: f64| [u, from + f * (to - from)];
        bezier(&[at(0.0), at(1.0 / 3.0), at(2.0 / 3.0), at(1.0)])
    };
    let mut trims = Vec::new();
    for u in [0.0, 0.7, 1.0] {
        trims.push((
            meridian(u, 1.0, 0.97),
            format!("from the top pole at u {u}"),
        ));
        trims.push((
            meridian(u, 0.0, 0.03),
            format!("from the bottom pole at u {u}"),
        ));
    }
    for u in [0.0, 1.0] {
        trims.push((meridian(u, 0.2, 0.7), format!("along the seam at u {u}")));
    }
    for (trim, what) in &trims {
        assert!(radius(trim, &surface, 0.0, 1.0, 3.0), "{what}");
        assert!(!radius(trim, &surface, 0.0, 1.0, 12.0), "{what}");
    }
}

/// A C0 corner at a double knot is refused for the knot; the same double knot on a straight
/// run (a G1 join) is decided by the bound; a near-G1 corner of 1e-8 rad is still a corner,
/// but a corner changes no speed.
#[test]
fn a_c0_corner_at_a_knot_is_not_cleared() {
    let (surface, s) = sphere();
    let knots = [0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0];
    let ll = |lon, lat| lon_lat(&s, lon, lat);
    let corner = quadratic(
        &[
            ll(1.0, 0.3),
            ll(1.2, 0.3),
            ll(1.4, 0.3),
            ll(1.4, 0.1),
            ll(1.4, -0.1),
        ],
        &knots,
    );
    assert_eq!(
        certify_image(&corner, &surface, 0.0, 1.0, ImageBound::Radius(1e-3)),
        Err(ImageRefusal::CornerKnot { at: 0.5 })
    );
    let unit = patch(1.0, 1.0);
    let straight = quadratic(
        &[[0.2, 0.2], [0.3, 0.2], [0.4, 0.2], [0.5, 0.2], [0.6, 0.2]],
        &knots,
    );
    assert!(radius(&straight, &unit, 0.0, 1.0, 1e-3));
    let bend: f64 = 1e-8;
    let kinked = quadratic(
        &[
            [0.2, 0.2],
            [0.3, 0.2],
            [0.4, 0.2],
            [0.4 + 0.1 * cos(bend), 0.2 + 0.1 * sin(bend)],
            [0.4 + 0.2 * cos(bend), 0.2 + 0.2 * sin(bend)],
        ],
        &knots,
    );
    assert!(matches!(
        certify_image(&kinked, &unit, 0.0, 1.0, ImageBound::Radius(1e-3)),
        Err(ImageRefusal::CornerKnot { .. })
    ));
    assert!(certify_image(&kinked, &unit, 0.0, 1.0, ImageBound::Speed(0.1)).is_ok());
}

/// The pin's turn onto a latitude circle 0.01 rad from the pole, sharp in (u, v) but with a
/// least radius of about 6.8e-3 on the ball, then a corner back down a meridian whose radius
/// on the ball is about 5e-6 at t = 0.97: over `[0.9, 0.95]` the bound clears 1e-3, over
/// `[0.9, 1]`, which holds the corner, it does not.
#[test]
fn a_kink_on_the_ball_off_a_turns_parameter_is_not_cleared() {
    let (surface, s) = sphere();
    let top = 0.5 * PI - 0.01;
    let ll = |lon, lat| lon_lat(&s, lon, lat);
    let trim = quadratic(
        &[
            ll(0.0, 0.0),
            ll(0.0, top - 0.04),
            ll(0.0, top),
            ll(2.0, top),
            ll(2.06, top),
            ll(2.06, top - 0.3),
        ],
        &[0.0, 0.0, 0.0, 0.9, 0.95, 0.97, 1.0, 1.0, 1.0],
    );
    assert!(radius(&trim, &surface, 0.9, 0.95, 1e-3));
    assert!(!radius(&trim, &surface, 0.9, 1.0, 1e-3));
}

/// The typed refusals of the input.
#[test]
fn rational_trims_and_bad_input_are_refused() {
    let s = patch(1.0, 1.0);
    let line = bezier(&[[0.1, 0.1], [0.9, 0.9]]);
    let tol = ImageBound::Radius(1.0);
    assert!(matches!(
        certify_image(&line, &s, 1.0, 0.0, tol),
        Err(ImageRefusal::BadInput { .. })
    ));
    assert!(matches!(
        certify_image(&line, &s, 0.0, f64::NAN, tol),
        Err(ImageRefusal::BadInput { .. })
    ));
    let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let rational = NurbsCurve::new(
        k,
        vec![[0.1, 0.1], [0.5, 0.9], [0.9, 0.1]],
        Some(vec![1.0, 0.5, 1.0]),
    )
    .unwrap();
    assert_eq!(
        certify_image(&rational, &s, 0.0, 1.0, tol),
        Err(ImageRefusal::RationalTrim)
    );
}
