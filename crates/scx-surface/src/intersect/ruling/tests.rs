// Written for solidcorex. Apache-2.0.
//! A line on an end ruling of a screwed line against the closed form: a generator square to
//! the axis over two turns, one along it over a quarter turn, and lines the route leaves to
//! the net (row PF1577).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, PI};
use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;

use super::*;
use crate::procedural::{Screw, Sweep};
use crate::surface::Surface;

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-5)).unwrap()
}

/// The screw sweep (axis z, pitch 6) of `o + d v` for `v` in 0..1 over `turn`, and its extent.
fn wall(o: Point3, d: Vec3, turn: Extent1d) -> (Surface, Extent2d) {
    let m = Screw::new(Point3::ORIGIN, Vec3::Z, 6.0, turn, None, res()).unwrap();
    let range = Extent1d::new(0.0, 1.0).unwrap();
    let sweep = Sweep::new(&Curve::Line(Line::new(o, d).unwrap()), range, m).unwrap();
    let s = Surface::Procedural(Arc::new(Procedural::new(sweep).unwrap()));
    (s, Extent2d::from_intervals(turn, range))
}

fn hits(c: &Curve, ce: &Extent1d, s: &Surface, se: &Extent2d) -> Vec<CurveSurfaceHit> {
    super::super::intersect_curve(c, ce, s, se, res(), &mut Budget::unlimited(), &Stop::new())
        .unwrap()
}

fn line(o: Point3, d: Vec3) -> Curve {
    Curve::Line(Line::new(o, d).unwrap())
}

fn overlap(lo: f64, hi: f64) -> Vec<CurveSurfaceHit> {
    vec![CurveSurfaceHit::Overlap {
        t: Extent1d::new(lo, hi).unwrap(),
    }]
}

#[test]
fn a_line_on_an_end_ruling_square_to_the_axis_lies_on_the_wall_there_only() {
    let turn = Extent1d::new(0.0, 4.0 * PI).unwrap();
    let (s, se) = wall(Point3::new(1.0, 0.0, 0.0), Vec3::X, turn);
    // The start ruling, and past both of its ends: the stretch over the generator.
    let c = line(Point3::new(1.0, 0.0, 0.0), Vec3::X);
    let ce = Extent1d::new(-0.5, 1.5).unwrap();
    assert!(crate::reads_exactly_along(&c, &ce, &s));
    assert_eq!(hits(&c, &ce, &s, &se), overlap(0.0, 1.0));
    // The end ruling two turns on, six up, run the other way.
    let c = line(Point3::new(2.0, 0.0, 12.0), -Vec3::X);
    let ce = Extent1d::new(0.0, 1.0).unwrap();
    assert!(crate::reads_exactly_along(&c, &ce, &s));
    assert_eq!(hits(&c, &ce, &s, &se), overlap(0.0, 1.0));
    // A face cut short of the end ruling: no contact.
    let short = Extent2d::from_intervals(
        Extent1d::new(0.0, 2.0 * PI).unwrap(),
        Extent1d::new(0.0, 1.0).unwrap(),
    );
    assert!(hits(&c, &ce, &s, &short).is_empty());
}

#[test]
fn a_line_on_an_end_ruling_along_the_axis_lies_on_the_wall_there_only() {
    let turn = Extent1d::new(0.0, FRAC_PI_2).unwrap();
    let (s, se) = wall(Point3::new(2.0, 0.0, 0.0), Vec3::Z, turn);
    // The end ruling a quarter turn on, lifted a pitch's quarter: the stretch of v in 0..1.
    let c = line(Point3::new(0.0, 2.0, 1.5 - 1.0), Vec3::Z);
    let ce = Extent1d::new(0.0, 3.0).unwrap();
    assert!(crate::reads_exactly_along(&c, &ce, &s));
    assert_eq!(hits(&c, &ce, &s, &se), overlap(1.0, 2.0));
    // Ending on the ruling's top corner: one place.
    let ce = Extent1d::new(-1.0, 1.0).unwrap();
    let h = hits(&c, &ce, &s, &se);
    assert!(
        matches!(h.as_slice(), [CurveSurfaceHit::Point { t, contact: Contact::Tangent, .. }] if *t == 1.0),
        "{h:?}"
    );
}

#[test]
fn other_lines_and_walls_take_the_net() {
    let turn = Extent1d::new(0.0, 4.0 * PI).unwrap();
    let (s, _) = wall(Point3::new(1.0, 0.0, 0.0), Vec3::X, turn);
    let ce = Extent1d::new(0.0, 1.0).unwrap();
    // A ruling between the ends, and a line a little off the start ruling.
    let mid = line(Point3::new(-1.0, 0.0, 3.0), -Vec3::X);
    assert!(!crate::reads_exactly_along(&mid, &ce, &s));
    let off = line(Point3::new(1.0, 1e-9, 0.0), Vec3::X);
    assert!(!crate::reads_exactly_along(&off, &ce, &s));
    // A generator along the axis over more than a whole turn, and a slanted one.
    let (s, _) = wall(Point3::new(2.0, 0.0, 0.0), Vec3::Z, turn);
    assert!(!crate::reads_exactly_along(
        &line(Point3::new(2.0, 0.0, 0.0), Vec3::Z),
        &ce,
        &s
    ));
    let slant = Vec3::new(0.0, 1.0, 1.0);
    let (s, _) = wall(
        Point3::new(2.0, 0.0, 0.0),
        slant,
        Extent1d::new(0.0, 1.0).unwrap(),
    );
    assert!(!crate::reads_exactly_along(
        &line(Point3::new(2.0, 0.0, 0.0), slant),
        &ce,
        &s
    ));
}

/// The bbench bar's tip edge (x = 4, z = -1) against the wall of the half tip it was cut
/// into: the edge runs past the generator's both ends, at a height off the axis's origin.
#[test]
fn an_edge_longer_than_the_generator_lies_on_the_wall_over_the_generator() {
    let turn = Extent1d::new(0.0, 4.0 * PI).unwrap();
    let (s, se) = wall(Point3::new(4.0, 8.0, -1.0), Vec3::new(0.0, -8.0, 0.0), turn);
    let c = line(Point3::new(4.0, -8.0, -1.0), Vec3::new(0.0, 16.0, 0.0));
    let ce = Extent1d::new(0.0, 1.0).unwrap();
    assert!(crate::reads_exactly_along(&c, &ce, &s));
    assert_eq!(hits(&c, &ce, &s, &se), overlap(0.5, 1.0));
}
