// Written for solidcorex. Apache-2.0.
//! Wedges of one turned body that close it, each made by its own `revolve`, joined (row `PF11801`).
//! Each turn starts its surfaces' angle at its own first side, so the pieces of one ball share no
//! uv. Where they covered the whole ball the joined face was left without a seam and refused,
//! `pcurve_loop_winds`.
//!
//! **Truth.** Pappus: a half section takes `r^2 / 2` over its height for each radian it is turned.
//! The joined body has the faces, edges and vertices of the one turned whole.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods
)]

use core::f64::consts::{PI, TAU};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::Scope;
use scx_make::{Turn, revolve};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

const BOTH: [Proofs; 2] = [Proofs::Sample, Proofs::Prove];

fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let settings = Settings::new().with_proofs(proofs);
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// A half section beside the axis, and what a radian of it holds.
struct Section(Vec<Segment>, f64);

fn p(r: f64, z: f64) -> Point2 {
    Point2::new(r, z)
}

fn arc(centre: f64, from: Point2, to: Point2) -> Segment {
    Segment::arc(p(0.0, centre), from, to, Sense::Forward)
}

/// The ball of radius 5.
fn ball() -> Section {
    let (low, high) = (p(0.0, -5.0), p(0.0, 5.0));
    Section(
        vec![arc(0.0, low, high), Segment::line(high, low)],
        250.0 / 3.0,
    )
}

/// The same ball, its round side in two at the height 1.
fn banded_ball() -> Section {
    let (low, high, band) = (p(0.0, -5.0), p(0.0, 5.0), p(24_f64.sqrt(), 1.0));
    let sides = vec![
        arc(0.0, low, band),
        arc(0.0, band, high),
        Segment::line(high, low),
    ];
    Section(sides, 250.0 / 3.0)
}

/// A rod of radius 3 and height 5 with half a ball on it.
fn domed_rod() -> Section {
    let at = [p(0.0, 0.0), p(3.0, 0.0), p(3.0, 5.0), p(0.0, 8.0)];
    let sides = vec![
        Segment::line(at[0], at[1]),
        Segment::line(at[1], at[2]),
        arc(5.0, at[2], at[3]),
        Segment::line(at[3], at[0]),
    ];
    Section(sides, 22.5 + 9.0)
}

/// A cone of radius 3 and height 6.
fn cone() -> Section {
    let at = [p(0.0, 0.0), p(3.0, 0.0), p(0.0, 6.0)];
    let sides = (0..3)
        .map(|i| Segment::line(at[i], at[(i + 1) % 3]))
        .collect();
    Section(sides, 9.0)
}

/// A ring of radius 6 and tube 2.
fn ring() -> Section {
    Section(
        vec![Segment::circle(p(6.0, 0.0), 2.0, Sense::Forward)],
        24.0 * PI,
    )
}

/// Where the axis stands and points, and the direction of the angle 0.
#[derive(Clone, Copy)]
struct Place(Point3, Vec3, Vec3);

const UPRIGHT: Place = Place(Point3::ORIGIN, Vec3::Z, Vec3::X);

/// `section` turned about the axis from the angle `from`, `wide` round, in degrees; its surfaces'
/// angle starts there too. `down`: turned the other way, about the axis reversed.
fn wedge(
    Section(sides, _): &Section,
    Place(at, z, x): Place,
    (from, wide): (f64, f64),
    down: bool,
) -> Brep {
    let (start, axis) = if down { (from + wide, -z) } else { (from, z) };
    let (sin, cos) = start.to_radians().sin_cos();
    let out = x * cos + z.cross(x) * sin;
    let frame = Frame::new(at, out.cross(axis), out).unwrap();
    let region = Region::new(sides.clone(), vec![], Document::default().resolution()).unwrap();
    let turn = if wide < 360.0 {
        Turn::Partial {
            from: 0.0,
            to: wide.to_radians(),
        }
    } else {
        Turn::Full
    };
    with(Proofs::Prove, |cx| revolve(&region, &frame, turn, cx))
        .unwrap()
        .body
}

fn op(what: &str, a: &Brep, b: &Brep, which: BooleanOp, proofs: Proofs) -> Brep {
    with(proofs, |cx| boolean(a, b, which, cx))
        .unwrap_or_else(|e| panic!("{what}, {which:?}, {proofs:?}: {e}"))
        .body
}

fn joined(what: &str, parts: &[&Brep], proofs: Proofs) -> Brep {
    let (first, rest) = parts.split_first().unwrap();
    rest.iter().fold((*first).clone(), |a, b| {
        op(what, &a, b, BooleanOp::Union, proofs)
    })
}

/// Solids, faces, edges that are curves (a pole is none), vertices.
fn counts(b: &Brep) -> [usize; 4] {
    let curves = b
        .edges()
        .filter(|e| !matches!(e.shape(), EdgeShape::Collapsed));
    [
        b.lumps().count(),
        b.faces().count(),
        curves.count(),
        b.vertices().count(),
    ]
}

fn assert_body(what: &str, body: &Brep, want: f64) {
    let report = with(Proofs::Prove, |cx| {
        scx_check::check(body, cx, Scope::Full).unwrap()
    });
    assert!(report.list.is_empty(), "{what}: {:?}", report.list);
    let got = mass(
        body,
        &MassSpec::new(RelAccuracy::new(1e-11).unwrap()),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume;
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "{what}: volume {got}, want {want}"
    );
}

/// The wedges at `places`, joined in their order and against it, are the body turned whole.
fn assert_closes(what: &str, section: &Section, on: Place, places: &[(f64, f64)], down: bool) {
    let parts: Vec<Brep> = places
        .iter()
        .enumerate()
        .map(|(i, &at)| wedge(section, on, at, down && i % 2 == 1))
        .collect();
    let whole = counts(&wedge(section, on, (0.0, 360.0), false));
    let mut order: Vec<&Brep> = parts.iter().collect();
    for way in ["in order", "reversed"] {
        for proofs in BOTH {
            let what = format!("{what} {places:?} {way} {proofs:?}");
            let body = joined(&what, &order, proofs);
            assert_body(&what, &body, TAU * section.1);
            assert_eq!(counts(&body), whole, "{what}");
        }
        order.reverse();
    }
}

#[test]
fn two_half_balls_joined_are_the_ball() {
    let [a, b] = [0.0, 180.0].map(|from| wedge(&ball(), UPRIGHT, (from, 180.0), false));
    for proofs in BOTH {
        let body = joined("half balls", &[&a, &b], proofs);
        assert_body("half balls", &body, 500.0 * PI / 3.0);
        // one face, its seam from pole to pole, and no other edge
        assert_eq!(counts(&body), [1, 1, 1, 2]);
    }
}

#[test]
fn wedges_of_a_ball_that_close_it_join_into_it() {
    for places in [
        [(0.0, 90.0), (90.0, 270.0)],
        [(-60.0, 120.0), (60.0, 240.0)],
        [(37.0, 350.0), (27.0, 10.0)],
        // lying over each other, on one side and on both; solidcore loses the last
        // (`bug:pin-wide-ball-wedges-united-hold-nothing`)
        [(0.0, 200.0), (170.0, 190.0)],
        [(0.0, 200.0), (180.0, 200.0)],
        [(-90.0, 350.0), (90.0, 350.0)],
    ] {
        assert_closes("two", &ball(), UPRIGHT, &places, false);
    }
}

/// The last wedge meets the others away from the seam line of the one whose surface the ball keeps.
#[test]
fn three_and_four_wedges_of_a_ball_join_into_it() {
    let turned = |n: u32, wide: f64| -> Vec<(f64, f64)> {
        (0..n).map(|i| (20.0 + f64::from(i) * wide, wide)).collect()
    };
    assert_closes("three", &ball(), UPRIGHT, &turned(3, 120.0), false);
    assert_closes("four", &ball(), UPRIGHT, &turned(4, 90.0), false);
}

#[test]
fn half_balls_turned_opposite_ways_leaning_and_far_out_join() {
    let halves = [(40.0, 180.0), (220.0, 180.0)];
    let leaning = Vec3::new(1.0, 2.0, 2.0) / 3.0;
    let across = Vec3::new(2.0, 1.0, -2.0) / 3.0;
    assert_closes("opposite", &ball(), UPRIGHT, &halves, true);
    for at in [Point3::ORIGIN, Point3::new(1000.0, 700.0, -300.0)] {
        let place = Place(at, leaning, across);
        assert_closes("leaning", &ball(), place, &halves, false);
    }
}

/// The joined ball's seam lies where the halves met; the ball is cut across it and beside it.
#[test]
fn a_ball_joined_from_halves_is_cut_and_joined_again() {
    let [a, b] = [0.0, 180.0].map(|from| wedge(&ball(), UPRIGHT, (from, 180.0), false));
    // a slab's half, from the axis outwards
    let half = |from| {
        let at = [p(0.0, -9.0), p(9.0, -9.0), p(9.0, 9.0), p(0.0, 9.0)];
        let sides = (0..4)
            .map(|i| Segment::line(at[i], at[(i + 1) % 4]))
            .collect();
        wedge(&Section(sides, 0.0), UPRIGHT, (from, 180.0), false)
    };
    for proofs in BOTH {
        let whole = joined("half balls", &[&a, &b], proofs);
        for from in [0.0, 31.0, 90.0] {
            let what = format!("cut at {from}");
            let tool = half(from);
            let parts = [BooleanOp::Intersect, BooleanOp::Subtract]
                .map(|which| op(&what, &whole, &tool, which, proofs));
            for part in &parts {
                assert_body(&what, part, 250.0 * PI / 3.0);
            }
            let again = joined(&what, &[&parts[0], &parts[1]], proofs);
            assert_body(&what, &again, 500.0 * PI / 3.0);
        }
    }
}

/// Bodies whose pieces do not cover a whole ball: right before, and still.
#[test]
fn halves_of_other_turned_bodies_join() {
    let halves = [(20.0, 180.0), (200.0, 180.0)];
    for (what, section) in [
        ("banded ball", banded_ball()),
        ("domed rod", domed_rod()),
        ("cone", cone()),
        ("ring", ring()),
    ] {
        assert_closes(what, &section, UPRIGHT, &halves, false);
    }
}
