// Written for solidcorex. Apache-2.0.
//! A screw sweep's generator, at either end of the turn, against the closed form (row
//! PF2053): a NURBS generator, the whole curve on the rim; the slanted rod's elliptic rim, its
//! own half on the wall and its other half meeting it at the two vertices only; curves the
//! route leaves alone.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2};
use std::sync::Arc;

use scx_curve::Ellipse;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::{Length, Resolution};
use scx_nurbs::KnotVector;

use super::*;
use crate::procedural::{Screw, Sweep};
use crate::surface::Surface;

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-5)).unwrap()
}

/// A rational quarter ellipse beside the z axis, tilted out of the level plane: centre
/// `(3, 0, 1)`, semi-diameters `(0.5, 0, 0)` and `(0, 0.5, 0.13)`.
fn quarter() -> NurbsCurve<3> {
    let (o, a, b) = (
        Point3::new(3.0, 0.0, 1.0),
        Vec3::new(0.5, 0.0, 0.0),
        Vec3::new(0.0, 0.5, 0.13),
    );
    let points = [o + a, o + a + b, o + b].map(|p| [p.x, p.y, p.z]).to_vec();
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    NurbsCurve::new(knots, points, Some(vec![1.0, FRAC_1_SQRT_2, 1.0])).unwrap()
}

/// The screw (axis z, pitch 8) of the quarter over `turn`, and its extent.
fn wall(turn: Extent1d) -> (Surface, Extent2d) {
    let m = Screw::new(Point3::ORIGIN, Vec3::Z, 8.0, turn, None, res()).unwrap();
    let g = Curve::Nurbs(Arc::new(quarter()));
    let range = Extent1d::new(0.0, 1.0).unwrap();
    let sweep = Sweep::new(&g, range, m).unwrap();
    let s = Surface::Procedural(Arc::new(Procedural::new(sweep).unwrap()));
    (s, Extent2d::from_intervals(turn, range))
}

/// The quarter moved by the screw's motion at `theta` (a turn about z, then the rise).
fn moved(theta: f64) -> Curve {
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::Z, theta).unwrap();
    let rise = Affine::translation(Vec3::new(0.0, 0.0, 8.0 * theta / TAU));
    let at = rise * turn;
    let q = quarter();
    let points = q
        .points()
        .iter()
        .map(|p| {
            let p = at.apply(Point3::from_array(*p));
            [p.x, p.y, p.z]
        })
        .collect();
    let knots = KnotVector::new(2, q.knots().to_vec()).unwrap();
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(knots, points, q.weights().map(<[f64]>::to_vec)).unwrap(),
    ))
}

fn hits(c: &Curve, ce: &Extent1d, s: &Surface, se: &Extent2d) -> Vec<CurveSurfaceHit> {
    super::super::intersect_curve(c, ce, s, se, res(), &mut Budget::unlimited(), &Stop::new())
        .unwrap()
}

fn overlap(ce: Extent1d) -> Vec<CurveSurfaceHit> {
    vec![CurveSurfaceHit::Overlap { t: ce }]
}

fn procedural(s: &Surface) -> &Procedural {
    let Surface::Procedural(q) = s else {
        panic!("a procedural wall")
    };
    q
}

#[test]
fn the_generator_lies_on_its_screw_wall_at_the_turn_s_start() {
    let turn = Extent1d::new(0.0, FRAC_PI_2).unwrap();
    let (s, se) = wall(turn);
    let c = Curve::Nurbs(Arc::new(quarter()));
    for ce in [
        Extent1d::new(0.0, 1.0).unwrap(),
        Extent1d::new(0.25, 0.6).unwrap(),
    ] {
        assert!(crate::reads_exactly_along(&c, &ce, &s));
        assert_eq!(hits(&c, &ce, &s, &se), overlap(ce));
    }
}

#[test]
fn the_generator_moved_to_the_turn_s_end_lies_on_its_rim_there() {
    for end in [FRAC_PI_2, 2.5, -1.2] {
        let turn = Extent1d::new(end.min(0.0), end.max(0.0)).unwrap();
        let (s, se) = wall(turn);
        let c = moved(end);
        let ce = Extent1d::new(0.0, 1.0).unwrap();
        assert!(crate::reads_exactly_along(&c, &ce, &s), "{end}");
        assert_eq!(hits(&c, &ce, &s, &se), overlap(ce), "{end}");
    }
}

#[test]
fn a_rim_outside_the_face_or_cut_by_it_is_not_answered_as_on_it() {
    let turn = Extent1d::new(0.0, FRAC_PI_2).unwrap();
    let (s, _) = wall(turn);
    let c = Curve::Nurbs(Arc::new(quarter()));
    let ce = Extent1d::new(0.0, 1.0).unwrap();
    // a face of the wall away from the start: the rim is outside it
    let away = Extent2d::from_intervals(
        Extent1d::new(0.5, FRAC_PI_2).unwrap(),
        Extent1d::new(0.0, 1.0).unwrap(),
    );
    assert_eq!(hits(&c, &ce, &s, &away), Vec::new());
    // a face that holds part of the rim: the trim is the general arms' work, refused here
    let part = Extent2d::from_intervals(turn, Extent1d::new(0.0, 0.5).unwrap());
    let r = super::super::intersect_curve(
        &c,
        &ce,
        &s,
        &part,
        res(),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    assert!(matches!(r, Err(SurfaceError::NurbsIntersection)), "{r:?}");
}

#[test]
fn curves_that_are_not_the_rim_are_not_taken() {
    let turn = Extent1d::new(0.0, FRAC_PI_2).unwrap();
    let (s, _) = wall(turn);
    let q = procedural(&s);
    let whole = Extent1d::new(0.0, 1.0).unwrap();
    // the generator moved part way round: a row of the wall, not a rim
    assert!(OnGenerator::of(&moved(0.7), &whole, q).is_none());
    // the generator past its range
    let past = Extent1d::new(-0.5, 1.0).unwrap();
    assert!(OnGenerator::of(&Curve::Nurbs(Arc::new(quarter())), &past, q).is_none());
    // the generator moved off the rim by much more than the rounding
    let off = {
        let q = quarter();
        let points = q
            .points()
            .iter()
            .map(|p| [p[0], p[1], p[2] + 1e-9])
            .collect();
        let knots = KnotVector::new(2, q.knots().to_vec()).unwrap();
        Curve::Nurbs(Arc::new(
            NurbsCurve::new(knots, points, q.weights().map(<[f64]>::to_vec)).unwrap(),
        ))
    };
    assert!(OnGenerator::of(&off, &whole, q).is_none());
}

// ---------------------------------------------------------------- a conic generator

/// The slanted rod's rim: the ellipse about `(3, 0, 1)` in the plane leaning 15 degrees from
/// level toward `-y`, semi-diameters `0.5 / cos 15` along `(0, -cos, sin)` and `0.5` along
/// `-x`, run forward or back.
fn rim(sense: Sense) -> Curve {
    let (s, c) = fmath::sin_cos(15f64.to_radians());
    let f = Frame::new(
        Point3::new(3.0, 0.0, 1.0),
        Vec3::new(0.0, -s, -c),
        Vec3::new(0.0, -c, s),
    )
    .unwrap();
    Curve::Ellipse(Ellipse::new(f, Length::from_mm(0.5 / c), Length::from_mm(0.5), sense).unwrap())
}

/// The screw (axis z, `pitch`, a quarter turn) of the rim's half from `(2.5, 0, 1)` over
/// `y > 0` to `(3.5, 0, 1)` (angles `pi/2 .. 3 pi/2`), and its extent.
fn rim_wall(pitch: f64) -> (Surface, Extent2d) {
    let turn = Extent1d::new(0.0, FRAC_PI_2).unwrap();
    let m = Screw::new(Point3::ORIGIN, Vec3::Z, pitch, turn, None, res()).unwrap();
    let range = Extent1d::new(FRAC_PI_2, 3.0 * FRAC_PI_2).unwrap();
    let sweep = Sweep::new(&rim(Sense::Forward), range, m).unwrap();
    let q = Procedural::new(sweep).unwrap();
    let Definition::Sweep(w) = q.definition() else {
        panic!("a sweep")
    };
    let v = w.range();
    (
        Surface::Procedural(Arc::new(q)),
        Extent2d::from_intervals(turn, v),
    )
}

fn touch(h: &CurveSurfaceHit) -> (f64, Point2, Contact) {
    let CurveSurfaceHit::Point { t, uv, contact, .. } = *h else {
        panic!("{h:?}")
    };
    (t, uv, contact)
}

#[test]
fn the_rim_s_own_half_lies_on_its_wall() {
    let (s, se) = rim_wall(8.0);
    let c = rim(Sense::Forward);
    for k in [0.0, 1.0, -1.0] {
        let ce = Extent1d::new(FRAC_PI_2 + TAU * k, 3.0 * FRAC_PI_2 + TAU * k).unwrap();
        assert!(crate::reads_exactly_along(&c, &ce, &s));
        assert_eq!(hits(&c, &ce, &s, &se), overlap(ce), "{k}");
        // a part of it, and the half run back
        let part = Extent1d::new(2.0 + TAU * k, 4.0 + TAU * k).unwrap();
        assert_eq!(hits(&c, &part, &s, &se), overlap(part), "{k}");
    }
    let back = rim(Sense::Reversed);
    let ce = Extent1d::new(-3.0 * FRAC_PI_2, -FRAC_PI_2).unwrap();
    let h = hits(&back, &ce, &s, &se);
    let [CurveSurfaceHit::Overlap { t }] = h.as_slice() else {
        panic!("{h:?}")
    };
    assert!((t.min() - ce.min()).abs() <= 1e-12 && (t.max() - ce.max()).abs() <= 1e-12);
}

#[test]
fn the_rim_s_other_half_meets_its_wall_at_the_two_vertices_only() {
    // The y < 0 half, from (3.5, 0, 1) round to (2.5, 0, 1): the lead outruns the plane's
    // lean, so the wall leaves the rim's plane at once and meets the half at its ends only.
    let (s, se) = rim_wall(8.0);
    let c = rim(Sense::Forward);
    let ce = Extent1d::new(3.0 * FRAC_PI_2, 5.0 * FRAC_PI_2).unwrap();
    assert!(crate::reads_exactly_along(&c, &ce, &s));
    let h = hits(&c, &ce, &s, &se);
    assert_eq!(h.len(), 2, "{h:?}");
    let (t0, uv0, c0) = touch(&h[0]);
    let (t1, uv1, c1) = touch(&h[1]);
    let (v0, v1) = (se.y_interval().max(), se.y_interval().min());
    assert!((t0 - ce.min()).abs() <= 1e-12 && uv0.x == 0.0 && (uv0.y - v0).abs() <= 1e-12);
    assert!((t1 - ce.max()).abs() <= 1e-12 && uv1.x == 0.0 && (uv1.y - v1).abs() <= 1e-12);
    assert_eq!((c0, c1), (Contact::Tangent, Contact::Tangent));
    // the sliver past (3.5, 0, 1) the net read as lying on the wall: its start only
    let sliver = Extent1d::new(3.0 * FRAC_PI_2, 3.0 * FRAC_PI_2 + 7.2e-5).unwrap();
    let h = hits(&c, &sliver, &s, &se);
    assert_eq!(h.len(), 1, "{h:?}");
    assert!((touch(&h[0]).0 - sliver.min()).abs() <= 1e-12);
    // away from both ends: nothing
    let mid = Extent1d::new(5.0, 7.0).unwrap();
    assert_eq!(hits(&c, &mid, &s, &se), Vec::new());
}

#[test]
fn the_rim_moved_to_the_turn_s_end_lies_on_the_wall_there() {
    let (s, se) = rim_wall(8.0);
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::Z, FRAC_PI_2).unwrap();
    let rise = Affine::translation(Vec3::new(0.0, 0.0, 2.0));
    let Curve::Ellipse(e) = rim(Sense::Forward) else {
        panic!("an ellipse")
    };
    let at = rise * turn;
    let f = e.frame();
    let moved = Frame::new(
        at.apply(f.origin()),
        at.apply_vec(f.z().as_vec()),
        at.apply_vec(f.x().as_vec()),
    )
    .unwrap();
    let c = Curve::Ellipse(Ellipse::new(moved, e.semi_x(), e.semi_y(), e.sense()).unwrap());
    let ce = Extent1d::new(FRAC_PI_2, 3.0 * FRAC_PI_2).unwrap();
    assert_eq!(hits(&c, &ce, &s, &se), overlap(ce));
    let q = procedural(&s);
    let g = OnGenerator::of(&c, &ce, q).unwrap();
    assert!((g.u - FRAC_PI_2).abs() <= 1e-15);
}

#[test]
fn a_rim_whose_lean_the_lead_does_not_outrun_or_another_conic_is_not_taken() {
    // pitch 1: lead 0.154 against the lean 0.962 the rim's reach gives
    let (s, _) = rim_wall(1.0);
    let c = rim(Sense::Forward);
    let ce = Extent1d::new(FRAC_PI_2, 3.0 * FRAC_PI_2).unwrap();
    assert!(OnGenerator::of(&c, &ce, procedural(&s)).is_none());
    assert!(!screw_outruns_lean(
        &c,
        &ce,
        Point3::ORIGIN,
        Vec3::Z,
        1.0 / TAU
    ));
    assert!(screw_outruns_lean(
        &c,
        &ce,
        Point3::ORIGIN,
        Vec3::Z,
        8.0 / TAU
    ));
    // the same plane and centre, one semi-diameter longer by far more than the rounding
    let (s, _) = rim_wall(8.0);
    let Curve::Ellipse(e) = rim(Sense::Forward) else {
        panic!("an ellipse")
    };
    let other = Curve::Ellipse(
        Ellipse::new(
            *e.frame(),
            e.semi_x(),
            Length::from_mm(0.5 + 1e-9),
            e.sense(),
        )
        .unwrap(),
    );
    assert!(OnGenerator::of(&other, &ce, procedural(&s)).is_none());
    // a line is no conic
    let line = Curve::Line(scx_curve::Line::new(Point3::ORIGIN, Vec3::X).unwrap());
    assert!(!screw_outruns_lean(
        &line,
        &ce,
        Point3::ORIGIN,
        Vec3::Z,
        1.0
    ));
}
