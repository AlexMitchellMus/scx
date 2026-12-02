// Written for solidcorex. Apache-2.0.
//! Pierce (`scx_sketch::pierce`, research 88 PT26): the pin's ten cases as truths. A line
//! through the plane pierces at its crossing; an end on the plane pierces there; a vertex
//! on the plane is one crossing; a curve off the plane or in it gives none; a U crosses
//! twice in order; the tolerance is relative to the curve's reach; the answer is in the
//! plane's own coordinates; and a pierced point held fixed solves there.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_sketch::pierce::{PierceError, pierce_point, pierce_points};

fn xy() -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn q(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

#[test]
fn a_line_through_the_plane_pierces_at_its_crossing() {
    let got = pierce_point(&xy(), &[q(2.0, 3.0, -1.0), q(4.0, 7.0, 3.0)]).unwrap();
    assert_eq!(got, Point2::new(2.5, 4.0));
}

#[test]
fn an_end_on_the_plane_pierces_there() {
    let got = pierce_points(&xy(), &[q(1.0, 2.0, 0.0), q(1.0, 2.0, 5.0)]).unwrap();
    assert_eq!(got, vec![Point2::new(1.0, 2.0)]);
}

#[test]
fn a_vertex_on_the_plane_is_one_crossing() {
    let got = pierce_points(
        &xy(),
        &[q(0.0, 0.0, -1.0), q(1.0, 1.0, 0.0), q(2.0, 0.0, 1.0)],
    )
    .unwrap();
    assert_eq!(got, vec![Point2::new(1.0, 1.0)]);
}

#[test]
fn a_curve_off_the_plane_does_not_pierce() {
    let c = [q(0.0, 0.0, 1.0), q(5.0, 0.0, 2.0), q(5.0, 5.0, 0.5)];
    assert_eq!(pierce_points(&xy(), &c).unwrap(), vec![]);
    assert_eq!(pierce_point(&xy(), &c), Err(PierceError::NoCrossing));
}

#[test]
fn a_curve_in_the_plane_has_no_single_crossing() {
    let c = [q(0.0, 0.0, 0.0), q(5.0, 0.0, 0.0), q(5.0, 5.0, 0.0)];
    assert_eq!(pierce_point(&xy(), &c), Err(PierceError::NoCrossing));
}

#[test]
fn a_u_crosses_twice_in_order() {
    let c = [
        q(0.0, 0.0, 2.0),
        q(0.0, 0.0, -2.0),
        q(6.0, 0.0, -2.0),
        q(6.0, 0.0, 2.0),
    ];
    assert_eq!(
        pierce_points(&xy(), &c).unwrap(),
        vec![Point2::new(0.0, 0.0), Point2::new(6.0, 0.0)]
    );
}

#[test]
fn the_tolerance_is_relative_to_the_reach() {
    // 1e-10 off the plane is on it (reach 10, tolerance 1e-8); 1e-3 is not.
    let near = [q(10.0, 0.0, 1e-10), q(10.0, 0.0, 5.0)];
    assert_eq!(
        pierce_points(&xy(), &near).unwrap(),
        vec![Point2::new(10.0, 0.0)]
    );
    let off = [q(10.0, 0.0, 1e-3), q(10.0, 0.0, 5.0)];
    assert_eq!(pierce_points(&xy(), &off).unwrap(), vec![]);
}

#[test]
fn the_crossing_is_in_the_planes_own_coordinates() {
    // The plane x = 5 with its x axis along world y and normal along world x.
    let plane = Frame::new(
        q(5.0, 1.0, 2.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let got = pierce_point(&plane, &[q(0.0, 4.0, 7.0), q(10.0, 4.0, 7.0)]).unwrap();
    let (x, y) = (plane.x().as_vec(), plane.y().as_vec());
    let world = q(5.0, 4.0, 7.0);
    let want = Point2::new(
        world.distance_along(plane.origin(), x),
        world.distance_along(plane.origin(), y),
    );
    assert!(got.distance(want) < 1e-12);
    assert!((got.x - 3.0).abs() < 1e-12 && (got.y.abs() - 5.0).abs() < 1e-12);
}

#[test]
fn too_short_or_not_finite_curves_are_refused() {
    assert_eq!(pierce_points(&xy(), &[]), Err(PierceError::NoCurve));
    assert_eq!(
        pierce_points(&xy(), &[q(0.0, 0.0, 1.0)]),
        Err(PierceError::NoCurve)
    );
    assert_eq!(
        pierce_points(&xy(), &[q(0.0, 0.0, 1.0), q(f64::NAN, 0.0, -1.0)]),
        Err(PierceError::NotFinite)
    );
}

#[test]
fn a_pierced_point_held_fixed_solves_at_the_crossing() {
    use scx_num::budget::{Budget, Stop};
    use scx_num::units::Resolution;
    use scx_sketch::{Constraint, System, solve};
    let at = pierce_point(&xy(), &[q(1.0, 2.0, -3.0), q(1.0, 2.0, 3.0)]).unwrap();
    let mut s = System::new();
    let pierced = s.fixed_point();
    let free = s.point();
    s.add(Constraint::Coincident {
        a: pierced,
        b: free,
    })
    .unwrap();
    let start = [at.x, at.y, 7.0, 9.0];
    let solved = solve(
        &s,
        &start,
        Resolution::DEFAULT,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let v = &solved.values;
    assert!(
        Point2::new(v[free.x.index()], v[free.y.index()]).distance(Point2::new(1.0, 2.0)) < 1e-9
    );
    assert_eq!((v[pierced.x.index()], v[pierced.y.index()]), (1.0, 2.0));
}
