// Written for solidcorex. Apache-2.0.
//! A circle and its arcs against a plane, judged by the closed form (TP-ssi-b, 81 §24).
//!
//! The circle `(10 cos t, 10 sin t, 0)` meets the plane `y = c` where `sin t = c / 10`, at
//! `x = +-sqrt(100 - c^2)`; it touches at `c = +-10` and misses beyond. An arc is the circle's
//! extent `[a, b]`: it keeps the meetings whose `t` lies in it, and an arc that starts or ends
//! on the plane has that end as a meeting, to the rounding of radians.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_curve::{Circle, Curve};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Contact, CurveSurfaceHit, Plane, Surface, intersect_curve};

const R: f64 = 10.0;

fn circle() -> Curve {
    Circle::new(Frame::WORLD, Length::from_mm(R), Sense::Forward)
        .unwrap()
        .into()
}

/// The plane `y = c`, whose normal is the world y axis.
fn plane_y(c: f64) -> Surface {
    Plane::new(Frame::new(Point3::new(0.0, c, 0.0), Vec3::Y, Vec3::X).unwrap()).into()
}

/// The meetings of the arc `[a, b]` with the plane `y = c`, as `(t, x, y, contact)` by `t`.
fn meet(a: f64, b: f64, c: f64) -> Vec<(f64, f64, f64, Contact)> {
    let se = Extent2d::from_bounds(-1e3, -1e3, 1e3, 1e3).unwrap();
    let hits = intersect_curve(
        &circle(),
        &Extent1d::new(a, b).unwrap(),
        &plane_y(c),
        &se,
        Resolution::new(Length::from_mm(1e-6)).unwrap(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    hits.into_iter()
        .map(|h| match h {
            CurveSurfaceHit::Point {
                t, point, contact, ..
            } => (t, point.x, point.y, contact),
            other @ CurveSurfaceHit::Overlap { .. } => panic!("{other:?}"),
        })
        .collect()
}

/// Two crossings of a chord, tangency at the top and none past it, on the whole turn.
#[test]
fn a_chord_gives_two_crossings_the_top_one_touch_and_past_it_none() {
    let c = 6.0;
    let hits = meet(0.0, TAU, c);
    let w = fmath::asin(c / R);
    assert_eq!(hits.len(), 2, "{hits:?}");
    for (hit, (t, x)) in hits.iter().zip([(w, 8.0), (PI - w, -8.0)]) {
        assert!((hit.0 - t).abs() < 1e-9, "{hit:?}");
        assert!(
            (hit.1 - x).abs() < 1e-9 && (hit.2 - c).abs() < 1e-9,
            "{hit:?}"
        );
        assert_eq!(hit.3, Contact::Crossing, "{hit:?}");
    }
    let below = meet(0.0, TAU, -c);
    assert_eq!(below.len(), 2, "{below:?}");
    assert!((below[0].0 - (PI + w)).abs() < 1e-9 && (below[1].0 - (TAU - w)).abs() < 1e-9);

    let top = meet(0.0, TAU, R);
    assert_eq!(top.len(), 1, "{top:?}");
    assert!((top[0].0 - FRAC_PI_2).abs() < 1e-7 && top[0].1.abs() < 1e-7);
    assert_eq!(top[0].3, Contact::Tangent);
    assert!(meet(0.0, TAU, 11.0).is_empty());
    // An arc keeps the meetings in its extent: the chord's two lie in the upper half only.
    assert_eq!(meet(0.0, PI, c).len(), 2);
    assert!(meet(PI, TAU, c).is_empty());
    assert_eq!(meet(0.0, FRAC_PI_2, c).len(), 1);
}

/// A semicircle on the plane's own line ends on it at both ends, each end a meeting, in either
/// direction round and with the rounding of radians in its ends; an arc inside keeps none.
#[test]
fn a_semicircle_ending_on_the_plane_meets_it_at_both_ends() {
    for (a, b) in [(0.0, PI), (PI, TAU), (PI - 1e-15, TAU - 1e-15), (0.0, TAU)] {
        let hits = meet(a, b, 0.0);
        assert_eq!(hits.len(), 2, "[{a}, {b}]: {hits:?}");
        let mut xs: Vec<f64> = hits.iter().map(|h| h.1).collect();
        xs.sort_by(f64::total_cmp);
        assert!(
            (xs[0] + R).abs() < 1e-9 && (xs[1] - R).abs() < 1e-9,
            "[{a}, {b}]: {hits:?}"
        );
        assert!(hits.iter().all(|h| h.2.abs() < 1e-9), "{hits:?}");
    }
    assert!(meet(0.1, PI - 0.1, 0.0).is_empty());
    let quarter = meet(0.0, FRAC_PI_2, 0.0);
    assert_eq!(quarter.len(), 1, "{quarter:?}");
    assert!((quarter[0].1 - R).abs() < 1e-9);
}

/// An arc that starts a hair inside its circle on a plane crossing it there touches the
/// plane at its start, not at the crossing a little further on: the arc stays within the
/// tolerance between the two (the thin lens; case 20390-edge-notches, the pin's
/// `Ellipse::intersect_with_line`, PR1k).
#[test]
fn an_arc_starting_a_hair_inside_the_plane_meets_it_at_its_start() {
    // The plane y = c crosses the circle at t = w; the arc starts `dt` before, short of
    // the plane by about `R cos(w) dt`, 8e-8 mm, within the 1e-6 mm tolerance.
    let c = 6.0;
    let w = fmath::asin(c / R);
    let dt = 1e-8;
    let hits = meet(w - dt, PI / 2.0, c);
    assert_eq!(hits.len(), 1, "{hits:?}");
    assert_eq!(hits[0].0, w - dt, "{hits:?}");
    assert_eq!(hits[0].3, Contact::Crossing, "{hits:?}");
}

/// An arc that starts a hair before the top, against a plane a hair inside the top (a lens
/// thinner than the resolution), touches the plane at its start: there the arc stands nearer
/// the plane (1e-10) than at its top (4e-10). Against the top's own tangent plane the top is
/// the nearer, and the touch stays there.
#[test]
fn an_arc_starting_a_hair_before_the_top_touches_at_its_start() {
    let dt = 1e-5;
    let hits = meet(FRAC_PI_2 - dt, PI, R - 4e-10);
    assert_eq!(hits.len(), 1, "{hits:?}");
    assert_eq!(hits[0].0, FRAC_PI_2 - dt, "{hits:?}");
    assert_eq!(hits[0].3, Contact::Tangent, "{hits:?}");

    let hits = meet(FRAC_PI_2 - dt, PI, R);
    assert_eq!(hits.len(), 1, "{hits:?}");
    assert!((hits[0].0 - FRAC_PI_2).abs() < 1e-9, "{hits:?}");
    assert_eq!(hits[0].3, Contact::Tangent, "{hits:?}");
}
