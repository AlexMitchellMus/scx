// Written for solidcorex. Apache-2.0.
//! A line along a screw's axis against the screw's wall of an ellipse, against the closed
//! form (PF2053): the slanted rod's upright edge touching its rim's wall at their vertex, and
//! an upright line crossing the wall where the rim passes its distance from the axis.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::FRAC_PI_2;
use std::sync::Arc;

use scx_curve::Line;

use super::*;
use crate::intersect::Contact;
use crate::procedural::Sweep;

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-5)).unwrap()
}

/// The slanted rod's rim (about `(3, 0, 1)`, leaning 15 degrees toward `-y`): its half over
/// `y > 0` from `(2.5, 0, 1)` to `(3.5, 0, 1)`, screwed a quarter turn about z by `pitch`.
fn wall(pitch: f64) -> (Surface, Extent2d) {
    let (s, c) = fmath::sin_cos(15f64.to_radians());
    let f = Frame::new(
        Point3::new(3.0, 0.0, 1.0),
        Vec3::new(0.0, -s, -c),
        Vec3::new(0.0, -c, s),
    )
    .unwrap();
    let rim = Curve::Ellipse(
        Ellipse::new(
            f,
            Length::from_mm(0.5 / c),
            Length::from_mm(0.5),
            Sense::Forward,
        )
        .unwrap(),
    );
    let turn = Extent1d::new(0.0, FRAC_PI_2).unwrap();
    let m = Screw::new(Point3::ORIGIN, Vec3::Z, pitch, turn, None, res()).unwrap();
    let range = Extent1d::new(FRAC_PI_2, 3.0 * FRAC_PI_2).unwrap();
    let q = Procedural::new(Sweep::new(&rim, range, m).unwrap()).unwrap();
    let Definition::Sweep(w) = q.definition() else {
        panic!("a sweep")
    };
    let v = w.range();
    (
        Surface::Procedural(Arc::new(q)),
        Extent2d::from_intervals(turn, v),
    )
}

fn hits(c: &Curve, ce: &Extent1d, s: &Surface, se: &Extent2d) -> Vec<CurveSurfaceHit> {
    intersect_curve(c, ce, s, se, res(), &mut Budget::unlimited(), &Stop::new()).unwrap()
}

#[test]
fn the_rod_s_upright_edge_touches_its_rim_s_wall_at_their_vertex_only() {
    // The rod's edge up x = 3.5 to the rim's vertex (3.5, 0, 1): the rim is farthest from
    // the axis there, so the wall (screwed downward) touches the cylinder r = 3.5 along the
    // vertex's helix, which meets the edge at the vertex only.
    let (s, se) = wall(-8.0);
    let c = Curve::Line(Line::new(Point3::new(3.5, 0.0, 0.0), Vec3::Z).unwrap());
    let ce = Extent1d::new(0.0, 1.0).unwrap();
    assert!(crate::reads_exactly_along(&c, &ce, &s));
    let h = hits(&c, &ce, &s, &se);
    assert_eq!(h.len(), 1, "{h:?}");
    let CurveSurfaceHit::Point { t, uv, contact, .. } = h[0] else {
        panic!("{h:?}")
    };
    assert!((t - 1.0).abs() <= 1e-9, "{t}");
    assert_eq!(contact, Contact::Tangent);
    assert!(
        uv.x.abs() <= 1e-12 && (uv.y - se.y_interval().max()).abs() <= 1e-9,
        "{uv:?}"
    );
}

#[test]
fn an_upright_line_crosses_the_wall_where_the_rim_passes_its_distance() {
    // At x = 3.2, y = 0 the line's distance 3.2 is passed by the rim at one point of the half;
    // the wall holds it after the turn carrying that point onto the line's angle (here a
    // small negative turn, outside the quarter turn), or a whole turn on: none in a quarter.
    // On the line at the angle of the point itself, the turn is nought.
    let (s, se) = wall(8.0);
    let (sn, cs) = fmath::sin_cos(15f64.to_radians());
    // the rim's point at w with x(w) and y(w): o + a cos w + b sin w, a = (0, -0.5, 0.5 tan),
    // b = (-0.5, 0, 0) in the generator's own axes; pick w = 2.0 (y > 0) and stand the line
    // there.
    let (o, a, b) = (
        Point3::new(3.0, 0.0, 1.0),
        Vec3::new(0.0, -0.5, 0.5 * sn / cs),
        Vec3::new(-0.5, 0.0, 0.0),
    );
    let w = 2.4f64;
    let g = o + a * fmath::cos(w) + b * fmath::sin(w);
    let c = Curve::Line(Line::new(Point3::new(g.x, g.y, 0.0), Vec3::Z).unwrap());
    let ce = Extent1d::new(0.0, 2.0).unwrap();
    let h = hits(&c, &ce, &s, &se);
    assert!(!h.is_empty(), "{h:?}");
    let on = h.iter().any(|x| match *x {
        CurveSurfaceHit::Point { t, uv, .. } => (t - g.z).abs() <= 1e-9 && uv.x.abs() <= 1e-12,
        CurveSurfaceHit::Overlap { .. } => false,
    });
    assert!(on, "{h:?}");
    for x in &h {
        let CurveSurfaceHit::Point { uv, point, .. } = *x else {
            panic!("{h:?}")
        };
        let at = s.point(uv);
        assert!(
            (at - point).length() <= 1e-7,
            "{uv:?}: {at:?} against {point:?}"
        );
    }
}
