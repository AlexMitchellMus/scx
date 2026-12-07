// Written for solidcorex. Apache-2.0.
//! A sharp notch corner's round across a cylinder's tangent seam with a boss (the pin's
//! `notch_round_crosses_tangent_boss_seam`, #25320; its `rolled_cap_split`,
//! `cap_boundary_vertex_exists` and `split_rolled_cap`).
//!
//! The part: a cylinder of radius 20 about z from z = -20 to 0, joined to a boss swept 20 down
//! from z = 0. The boss's profile runs from x = +-3 at y = 24 down to two arcs of radius 4 about
//! (+-7, cy), cy = sqrt(24^2 - 7^2), and across the arc of radius 15 about the origin between
//! them. Each radius-4 arc's centre lies 24 = 20 + 4 from the axis, so the arc meets the
//! cylinder tangentially at the angle t = atan2(cy, 7): a G1 seam between the two. A notch, a
//! cylinder of radius 4 and depth 2 from the top, is cut where its near crossing with the big
//! cylinder lies at a = t - S / 20, a distance S along the cylinder from the seam. The notch's
//! sharp vertical edge there is rounded r. The round's end cap on the top crosses the seam,
//! from the cylinder onto the boss's arc.
//!
//! The expected volumes are the issue's independent Green's-theorem arc integrals times the
//! notch depth 2 (the section does not depend on z), not measurements of the construction.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

/// The edge whose curve passes nearest `p` at its middle.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let q = Point3::new(p[0], p[1], p[2]);
    let mut best = (f64::INFINITY, None);
    for e in b.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}: {}", best.0);
    best.1.unwrap()
}

/// The upright cylinder about `(x, y)` of `radius` from `z` up `height`.
fn upright(x: f64, y: f64, z: f64, radius: f64, height: f64) -> Brep {
    let axis = Frame::new(
        Point3::new(x, y, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    with_cx(|cx| scx_make::cylinder(&axis, mm(radius), mm(height), cx))
        .unwrap()
        .body
}

/// The cylinder and the boss joined (the pin's part before the notch), and the seam angle t.
fn cylinder_and_boss() -> (Brep, f64) {
    let doc = Document::default();
    let cy = (24.0_f64 * 24.0 - 7.0 * 7.0).sqrt();
    let t = fmath::atan2(cy, 7.0);
    let (tx, ty) = (20.0 * 7.0 / 24.0, 20.0 * cy / 24.0);
    let p = |x: f64, y: f64| Point2::new(x, y);
    let segs = vec![
        Segment::line(p(3.0, 24.0), p(3.0, cy)),
        Segment::arc(p(7.0, cy), p(3.0, cy), p(tx, ty), Sense::Forward),
        Segment::line(p(tx, ty), p(0.75 * tx, 0.75 * ty)),
        Segment::arc(
            p(0.0, 0.0),
            p(0.75 * tx, 0.75 * ty),
            p(-0.75 * tx, 0.75 * ty),
            Sense::Forward,
        ),
        Segment::line(p(-0.75 * tx, 0.75 * ty), p(-tx, ty)),
        Segment::arc(p(-7.0, cy), p(-tx, ty), p(-3.0, cy), Sense::Forward),
        Segment::line(p(-3.0, cy), p(-3.0, 24.0)),
        Segment::line(p(-3.0, 24.0), p(3.0, 24.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let boss = made::extrude(&region, &Frame::WORLD, Span::new(mm(-20.0), mm(0.0)), &doc)
        .unwrap()
        .body;
    let cylinder = upright(0.0, 0.0, -20.0, 20.0, 20.0);
    let body = with_cx(|cx| boolean(&cylinder, &boss, BooleanOp::Union, cx))
        .unwrap()
        .body;
    (body, t)
}

/// The notch's sharp edge at a = t - S / 20 rounded r, for each (S, r, expected volume), each
/// a sound solid at the issue's volume (the pin's absolute 1e-5). The notch's centre lies at
/// a - alpha, 21 from the axis, with cos alpha = (20^2 + 21^2 - 4^2) / (2 20 21) by the cosine
/// rule.
fn rounds_the_notch(cases: &[(f64, f64, f64)]) {
    let (body, t) = cylinder_and_boss();
    let alpha = fmath::acos(825.0 / 840.0);
    for &(separation, radius, expected) in cases {
        let case = format!("S {separation} r {radius}");
        let angle = t - separation / 20.0;
        let (s, c) = fmath::sin_cos(angle - alpha);
        let notch = upright(21.0 * c, 21.0 * s, -2.0, 4.0, 2.0);
        let notched = with_cx(|cx| boolean(&body, &notch, BooleanOp::Subtract, cx))
            .unwrap_or_else(|e| panic!("{case}: the notch: {e:?}"))
            .body;
        let before = vol(&notched);
        assert!(
            (before - 25_663.610_291_635).abs() < 1e-5,
            "{case}: unrounded volume {before}"
        );
        let (s, c) = fmath::sin_cos(angle);
        let e = edge_at(&notched, [20.0 * c, 20.0 * s, -1.0]);
        let ask = BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(radius)),
            section: Section::Circle,
        };
        let made = with_cx(|cx| blend(&notched, &[ask], cx))
            .unwrap_or_else(|err| panic!("{case}: {err:?}"))
            .done
            .body;
        assert_eq!(class(&made), Class::Solid, "{case}");
        let after = vol(&made);
        assert!(
            (after - expected).abs() < 1e-5,
            "{case}: rounded volume {after}, expected {expected}"
        );
    }
}

/// Pin `notch_round_crosses_tangent_boss_seam` (#25320), its case S = 1: the round's rail on
/// the cylinder stays short of the seam.
#[test]
fn a_notch_round_short_of_a_cylinders_tangent_seam_with_a_boss_builds() {
    rounds_the_notch(&[(1.0, 0.5, 25_663.545_616_668)]);
}

/// Pin `notch_round_crosses_tangent_boss_seam` (#25320), its cases whose rail crosses the
/// seam. scx refuses all three (`Unrolled`, `NotStrip` on the cylinder's face): its roll-over
/// takes a whole strip face only, where the pin splits the end cap's boundary at the seam
/// crossing (`rolled_cap_split`).
#[test]
#[ignore = "PF1871: a rail crossing a G1 seam part-way along a face that is not a strip is refused (pin rolled_cap_split, #25320)"]
fn a_notch_round_across_a_cylinders_tangent_seam_with_a_boss_builds() {
    rounds_the_notch(&[
        (0.2, 0.5, 25_663.549_470_859),
        (0.05, 0.5, 25_663.554_842_475),
        (0.2, 0.3, 25_663.585_996_346),
    ]);
}
