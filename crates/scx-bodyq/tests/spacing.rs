// Written for solidcorex. Apache-2.0.
//! `spacing` against rows and bolt circles built to known gaps (the pin's #23124 tests; the
//! expectations are the rows' and circles' own measures).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_3, PI, SQRT_2};

use scx_bodyq::{BodyqError, BodyqRefusal, MAX_ITEMS, Pattern, spacing};
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};

const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-9
}

fn row(xs: &[f64]) -> Vec<(Point3, Vec3)> {
    xs.iter().map(|x| (p(*x, 0.0, 0.0), Z)).collect()
}

#[test]
fn a_row_of_five_holes_is_even() {
    // Five M3 holes at 88.75 along a panel edge, the cylinders' middles at varying depths.
    let items: Vec<_> = (0..5)
        .map(|k| {
            let k = f64::from(k);
            (p(22.5 + 88.75 * k, 20.0, k % 2.0), Z)
        })
        .collect();
    let s = spacing(&items).unwrap();
    assert_eq!(s.pattern, Pattern::Line);
    assert_eq!(s.order, vec![0, 1, 2, 3, 4]);
    assert_eq!(s.gaps.len(), 4);
    assert!(s.gaps.iter().all(|g| close(*g, 88.75)), "{:?}", s.gaps);
    assert!(close(s.span, 355.0));
    assert!(s.even);
    assert!(close(s.pitch.unwrap(), 88.75));
    assert!(s.odd_gaps.is_empty() && s.circle.is_none());
    // Each gap's ends are in the plane of the first centre.
    assert_eq!(s.gap_points[1], [p(111.25, 20.0, 0.0), p(200.0, 20.0, 0.0)]);
}

#[test]
fn a_hole_left_out_of_a_row_is_the_odd_gap() {
    let s = spacing(&row(&[0.0, 88.75, 266.25, 355.0])).unwrap();
    assert_eq!(s.pattern, Pattern::Line);
    assert!(!s.even);
    assert!(close(s.pitch.unwrap(), 88.75));
    assert_eq!(s.odd_gaps, vec![1]);
    assert!(close(s.gaps[1], 177.5));
    assert!(close(s.span, 355.0));
}

#[test]
fn picks_in_any_order_are_sorted_along_the_row() {
    // A slanted 3-4-5 row, given out of order: it runs from the end item given first.
    let at = |t: f64| (p(3.0 * t, 4.0 * t, 7.0), Vec3::new(0.0, 0.0, -2.0));
    let s = spacing(&[at(2.0), at(3.0), at(0.0), at(1.0)]).unwrap();
    assert_eq!(s.pattern, Pattern::Line);
    assert_eq!(s.order, vec![1, 0, 3, 2]);
    assert!(s.gaps.iter().all(|g| close(*g, 5.0)));
    assert!(s.even && close(s.span, 15.0));
}

#[test]
fn gaps_with_no_two_alike_have_no_pitch() {
    let s = spacing(&row(&[0.0, 10.0, 25.0, 45.0])).unwrap();
    assert!(!s.even && s.pitch.is_none() && s.odd_gaps.is_empty());
}

fn on_circle(centre: Point3, radius: f64, deg: f64) -> (Point3, Vec3) {
    let (s, c) = fmath::sincosd(deg);
    (centre + Vec3::new(radius * c, radius * s, 0.0), Z)
}

#[test]
fn a_bolt_circle_gives_its_diameter_and_angles() {
    // Six holes on an 80 pitch circle about (10, -5, 3), given out of order.
    let centre = p(10.0, -5.0, 3.0);
    let hole = |k: u32| on_circle(centre, 40.0, f64::from(k) * 60.0 + 15.0);
    let s = spacing(&[hole(0), hole(3), hole(1), hole(5), hole(2), hole(4)]).unwrap();
    assert_eq!(s.pattern, Pattern::Circle);
    // Round the axis from the first: holes 0, 1, 2, 3, 4, 5.
    assert_eq!(s.order, vec![0, 2, 4, 1, 5, 3]);
    let c = s.circle.unwrap();
    assert!(close(c.diameter, 80.0));
    assert!(c.centre.distance(centre) < 1e-9, "{:?}", c.centre);
    assert_eq!(c.angles.len(), 6);
    assert!(
        c.angles.iter().all(|a| close(*a, FRAC_PI_3)),
        "{:?}",
        c.angles
    );
    // The chord of a sixth of a turn on radius 40 is 40.
    assert_eq!(s.gaps.len(), 6);
    assert!(s.gaps.iter().all(|g| close(*g, 40.0)));
    assert!(s.even && close(s.pitch.unwrap(), 40.0));
    assert!(close(c.angle_pitch.unwrap(), FRAC_PI_3));
}

#[test]
fn part_of_a_bolt_circle_has_an_odd_closing_gap() {
    let hole = |deg: f64| on_circle(p(0.0, 0.0, 0.0), 40.0, deg);
    let s = spacing(&[hole(0.0), hole(60.0), hole(120.0), hole(180.0)]).unwrap();
    assert_eq!(s.pattern, Pattern::Circle);
    let c = s.circle.unwrap();
    assert!(close(c.angles[3], PI) && close(c.diameter, 80.0));
    assert!(!s.even && close(s.pitch.unwrap(), 40.0));
    // The closing gap is the diameter.
    assert_eq!(s.odd_gaps, vec![3]);
    assert!(close(s.gaps[3], 80.0));
    assert_eq!(c.angle_pitch, None);
}

#[test]
fn near_holes_on_a_long_row_are_not_one_centre() {
    // Holes 1 apart on a row 2 000 000 long: a zone that grew with the row's length as fast
    // as the length would take the first two for one hole.
    let s = spacing(&row(&[0.0, 1.0, 2.0e6])).unwrap();
    assert_eq!(s.pattern, Pattern::Line);
    assert!(close(s.gaps[0], 1.0) && close(s.gaps[1], 1_999_999.0) && close(s.span, 2.0e6));
    // The same centre twice is refused whatever the size.
    assert_eq!(
        spacing(&row(&[0.0, 2.0e6, 0.0])),
        Err(BodyqError::Refused(BodyqRefusal::SharedCentre {
            first: 0,
            second: 2
        }))
    );
}

#[test]
fn a_short_axis_has_a_direction_and_a_circle_may_pass_the_coordinate_limit() {
    let three = |axis: Vec3| {
        spacing(&[
            (p(0.0, 0.0, 0.0), axis),
            (p(5.0, 0.0, 0.0), Z),
            (p(10.0, 0.0, 0.0), Z),
        ])
        .unwrap()
    };
    assert_eq!(three(Vec3::new(0.0, 0.0, 5.0e-13)), three(Z));
    // Four centres at the limit: their circle's radius is sqrt(2) times it.
    let far = 1.0e9;
    let corners = [(far, far), (-far, far), (-far, -far), (far, -far)];
    let items: Vec<_> = corners.iter().map(|(x, y)| (p(*x, *y, 0.0), Z)).collect();
    let s = spacing(&items).unwrap();
    assert_eq!(s.pattern, Pattern::Circle);
    let c = s.circle.unwrap();
    assert!((c.diameter - 2.0 * far * SQRT_2).abs() < 1e-3);
    assert!(s.even);
    assert!(close(c.angle_pitch.unwrap(), FRAC_PI_2));
}

#[test]
fn centres_on_no_line_or_circle_keep_their_order() {
    // (3, 4) is off the line of the others and off their circle.
    let items = [
        (p(0.0, 0.0, 0.0), Z),
        (p(10.0, 0.0, 0.0), Z),
        (p(10.0, 10.0, 0.0), Z),
        (p(3.0, 4.0, 0.0), Z),
    ];
    let s = spacing(&items).unwrap();
    assert_eq!(s.pattern, Pattern::None);
    assert_eq!(s.order, vec![0, 1, 2, 3]);
    assert_eq!(s.gaps.len(), 3);
    assert!(close(s.span, 5.0) && s.circle.is_none());
}

#[test]
fn coincident_non_parallel_and_hostile_items_are_refused() {
    let refusal = |items: &[(Point3, Vec3)]| match spacing(items) {
        Err(BodyqError::Refused(r)) => r,
        other => panic!("expected a refusal, got {other:?}"),
    };
    let o = p(0.0, 0.0, 0.0);
    let x5 = p(5.0, 0.0, 0.0);
    // Two picks on one hole's axis, at different depths.
    let shared = [(o, Z), (x5, Z), (p(5.0, 0.0, 9.0), Z)];
    assert_eq!(
        refusal(&shared),
        BodyqRefusal::SharedCentre {
            first: 1,
            second: 2
        }
    );
    let skew = [
        (o, Z),
        (x5, Z),
        (p(9.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)),
    ];
    assert_eq!(refusal(&skew), BodyqRefusal::NotParallel { item: 2 });
    // Opposite axes are parallel.
    assert!(spacing(&[(o, Z), (x5, -Z)]).is_ok());
    assert_eq!(refusal(&[(o, Z)]), BodyqRefusal::Items { given: 1 });
    assert_eq!(
        refusal(&vec![(o, Z); MAX_ITEMS + 1]),
        BodyqRefusal::Items { given: 65 }
    );
    let nan = p(f64::NAN, 0.0, 0.0);
    assert_eq!(refusal(&[(nan, Z), (x5, Z)]), BodyqRefusal::NotFinite);
    let inf = p(f64::INFINITY, 0.0, 0.0);
    assert_eq!(refusal(&[(inf, Z), (x5, Z)]), BodyqRefusal::NotFinite);
    let beyond = p(2.0e9, 0.0, 0.0);
    assert_eq!(refusal(&[(beyond, Z), (x5, Z)]), BodyqRefusal::OutOfRange);
    let zero = Vec3::new(0.0, 0.0, 0.0);
    assert_eq!(refusal(&[(o, zero), (x5, Z)]), BodyqRefusal::NoDirection);
    let nan_axis = Vec3::new(f64::NAN, 0.0, 1.0);
    assert_eq!(refusal(&[(o, Z), (x5, nan_axis)]), BodyqRefusal::NotFinite);
}
