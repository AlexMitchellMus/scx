// Written for solidcorex. Apache-2.0.
//! #2401: a corner of three intersecting ellipses, cut into walls at their minor axes.
//! A radius of six touches both walls exactly where they run on smoothly. Moving one
//! division back keeps the same solid and leaves just one rail on a division.

#![allow(clippy::unwrap_used, clippy::panic, clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    f(&mut Cx::new(
        &doc,
        &settings,
        &mut Scratch::new(),
        &Stop::new(),
        &NoTrace,
    ))
}

/// Same twelve arcs in either storage order. The order is checked on the actual
/// incident faces after the extrusion, before the edge is rounded.
fn corner(one: bool, reversed: bool) -> (Brep, EdgeId, bool) {
    let polar = |deg: f64, r: f64| {
        let (s, c) = deg.to_radians().sin_cos();
        Point2::new(r * c, r * s)
    };
    let rho = |deg: f64| {
        let (s, c) = deg.to_radians().sin_cos();
        1.0 / (c * c / 36.0 + s * s / 144.0).sqrt()
    };
    let r = rho(30.0);
    let mut walls = Vec::new();
    for i in 0..6 {
        let angle = 60.0 * f64::from(i);
        let m = polar(angle + 90.0, 12.0);
        let split = if one && i == 4 { -5.0 } else { 0.0 };
        let p = polar(angle + split, rho(split));
        for (start, end) in [(polar(angle - 30.0, r), p), (p, polar(angle + 30.0, r))] {
            walls.push(Segment::Ellipse {
                centre: Point2::ORIGIN,
                major: Vec2::new(m.x, m.y),
                ratio: 0.5,
                start,
                end,
                sense: Sense::Forward,
            });
        }
    }
    if reversed {
        walls.rotate_right(1);
    }
    let base = Region::new(walls, vec![], Document::default().resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
    let body = under(Proofs::Prove, |cx| extrude(&base, &Frame::WORLD, span, cx))
        .unwrap()
        .body;
    let at = Point3::new(0.0, -r, 5.0);
    let edge = body
        .edges()
        .find(|e| {
            let p = e.start().point();
            let q = e.end().point();
            (p + (q - p) * 0.5).distance(at) < body.resolution().zone().mm()
        })
        .unwrap()
        .id();
    let first = body.edge(edge).unwrap().uses().next().unwrap().face();
    let left_first = first.uses().any(|u| u.start().point().x < -1.0);
    (body, edge, left_first)
}

/// Green's theorem in coordinates along the minor and major axes. At ellipse
/// parameter t the foot is (6 cos t, 12 sin t) and its normal makes angle d with
/// the minor axis. Subtract r times the normal to find the centre on the bisector.
/// The part replaced spans two ellipse sectors. The added circular arc contributes
/// its sector and the signed triangle from the origin to its two feet.
fn expected(r: f64) -> f64 {
    let a = PI / 6.0;
    let limit = (a.tan() / 2.0).atan();
    let mut lo = -limit;
    let mut hi = limit;
    let normal = |t: f64| t.sin().atan2(2.0 * t.cos());
    for _ in 0..60 {
        let t = (lo + hi) / 2.0;
        let d = normal(t);
        let x = 6.0 * t.cos() - r * d.cos();
        let y = 12.0 * t.sin() - r * d.sin();
        if y * a.cos() < x * a.sin() {
            lo = t;
        } else {
            hi = t;
        }
    }
    let t = (lo + hi) / 2.0;
    let d = normal(t);
    let centre = (6.0 * t.cos() - r * d.cos()) / a.cos();
    10.0 * (72.0 * (5.0 * limit + t) + r * r * (a - d) + r * centre * (a - d).sin())
}

fn check(body: &Brep, edge: EdgeId, one: bool, r: f64) {
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let what = format!("one division {one}, r {r}, {proofs:?}");
        let got = under(proofs, |cx| blend(body, std::slice::from_ref(&ask), cx))
            .unwrap_or_else(|e| panic!("{what}: {e}"))
            .done
            .body;
        let found = under(Proofs::Prove, |cx| scx_check::check(&got, cx, Scope::Full)).unwrap();
        assert_eq!(found.class, Class::Solid, "{what}");
        assert!(found.is_clean() && !found.ran_short(), "{what}: {found:?}");
        if proofs == Proofs::Prove {
            assert!(found.is_proved(), "{what}: {found:?}");
        } else {
            // A full check cannot replay the decisions made while building in Sample.
            // Only those recorded decisions may remain unchecked.
            assert_eq!(found.unchecked, scx_brep::op::decided(&got), "{what}");
        }
        if r == 6.0 {
            assert_eq!(got.faces().count(), if one { 14 } else { 13 }, "{what}");
        }
        let v = volume(
            &got,
            RelAccuracy::new(1e-10).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        let want = expected(r);
        assert!(
            (v - want).abs() < 2e-6,
            "{what}: {v:.10} against {want:.10}"
        );
    }
}

#[test]
fn one_or_both_rails_end_at_the_rims_in_either_wall_order() {
    assert!((expected(6.0) - 1200.2212046255167).abs() < 1e-9);
    for one in [false, true] {
        let (a, ea, left) = corner(one, false);
        let (b, eb, other) = corner(one, true);
        assert_ne!(left, other, "the incident walls must actually change order");
        check(&a, ea, one, 6.0);
        check(&b, eb, one, 6.0);
    }
}

#[test]
fn a_smooth_division_is_neither_a_crossing_nor_a_radius_limit() {
    let (b, e, _) = corner(false, false);
    // Both sides of the division, including the two radii that refute a 5.99 mm limit.
    for r in [5.9999, 5.99999, 5.999999, 6.000001, 6.00001, 6.0001, 6.5] {
        check(&b, e, false, r);
    }
}
