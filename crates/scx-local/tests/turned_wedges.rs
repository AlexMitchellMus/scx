// Written for solidcorex. Apache-2.0.
//! Wedges of one turned body that close it, each made by its own `revolve`, joined (rows `PF11801`,
//! `PF11845`, `PF11846`).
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
use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::Scope;
use scx_make::{Turn, revolve};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::{Procedural, Surface};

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

/// A degree short of the whole the ball stays open, three faces; at the whole and a degree past it
/// it is the ball.
#[test]
fn two_wedges_a_degree_about_the_whole() {
    let first = wedge(&ball(), UPRIGHT, (13.0, 114.0), false);
    for (wide, faces) in [(245.0, 3), (246.0, 1), (247.0, 1)] {
        let second = wedge(&ball(), UPRIGHT, (127.0, wide), false);
        let covered = (114.0 + f64::min(wide, 246.0)).to_radians();
        for pair in [[&first, &second], [&second, &first]] {
            for proofs in BOTH {
                let what = format!("{wide} {proofs:?}");
                let body = joined(&what, &pair, proofs);
                assert_body(&what, &body, covered * 250.0 / 3.0);
                assert_eq!(counts(&body)[..2], [1, faces], "{what}");
            }
        }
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

/// The ball's upper and lower half, cut at the height 0, or those of the ball with a hollow of
/// radius 3.
fn half_balls(hollow: bool) -> [Section; 2] {
    let up = if hollow {
        vec![
            Segment::line(p(3.0, 0.0), p(5.0, 0.0)),
            arc(0.0, p(5.0, 0.0), p(0.0, 5.0)),
            Segment::line(p(0.0, 5.0), p(0.0, 3.0)),
            Segment::arc(p(0.0, 0.0), p(0.0, 3.0), p(3.0, 0.0), Sense::Reversed),
        ]
    } else {
        vec![
            Segment::line(p(0.0, 0.0), p(5.0, 0.0)),
            arc(0.0, p(5.0, 0.0), p(0.0, 5.0)),
            Segment::line(p(0.0, 5.0), p(0.0, 0.0)),
        ]
    };
    let low = if hollow {
        vec![
            arc(0.0, p(0.0, -5.0), p(5.0, 0.0)),
            Segment::line(p(5.0, 0.0), p(3.0, 0.0)),
            Segment::arc(p(0.0, 0.0), p(3.0, 0.0), p(0.0, -3.0), Sense::Reversed),
            Segment::line(p(0.0, -3.0), p(0.0, -5.0)),
        ]
    } else {
        vec![
            arc(0.0, p(0.0, -5.0), p(5.0, 0.0)),
            Segment::line(p(5.0, 0.0), p(0.0, 0.0)),
            Segment::line(p(0.0, 0.0), p(0.0, -5.0)),
        ]
    };
    let holds = if hollow { 98.0 / 3.0 } else { 125.0 / 3.0 };
    [Section(up, holds), Section(low, holds)]
}

/// Four quarters of a ball, the upper two from 0 and 180 degrees, the lower two `turn` on.
fn quarters(on: Place, turn: f64, hollow: bool) -> [Brep; 4] {
    let [up, low] = half_balls(hollow);
    [
        wedge(&up, on, (0.0, 180.0), false),
        wedge(&up, on, (180.0, 180.0), false),
        wedge(&low, on, (turn, 180.0), false),
        wedge(&low, on, (turn + 180.0, 180.0), false),
    ]
}

/// The orders that were refused: the upper half's seam ends where a lower quarter joins on under
/// it, and hung there (`the result's draft did not close`), or was carried on into the last join
/// (`a piece could not be placed`); and two that built.
const ORDERS: [[usize; 4]; 7] = [
    [0, 1, 2, 3],
    [0, 2, 1, 3],
    [1, 2, 3, 0],
    [2, 3, 1, 0],
    [2, 1, 3, 0],
    [3, 1, 0, 2],
    [0, 3, 1, 2],
];

/// PF11845: a ball from four quarters, the lower two turned against the upper two.
#[test]
fn four_quarters_of_a_ball_join_whatever_the_order() {
    let leaning = Vec3::new(1.0, 2.0, 2.0) / 3.0;
    let across = Vec3::new(2.0, 1.0, -2.0) / 3.0;
    let far = Place(Point3::new(1000.0, 700.0, -300.0), leaning, across);
    for (on, turn) in [(UPRIGHT, 90.0), (UPRIGHT, 37.0), (far, 90.0)] {
        let parts = quarters(on, turn, false);
        for order in ORDERS {
            for proofs in BOTH {
                let what = format!("turned {turn} {order:?} {proofs:?}");
                let body = joined(&what, &order.map(|i| &parts[i]), proofs);
                assert_body(&what, &body, 500.0 * PI / 3.0);
                let [solids, faces, ..] = counts(&body);
                assert_eq!([solids, faces], [1, 1], "{what}");
            }
        }
    }
}

/// The same with a hollow in the middle: two faces, each with a seam of its own.
#[test]
fn four_quarters_of_a_hollow_ball_join() {
    let parts = quarters(UPRIGHT, 90.0, true);
    for order in ORDERS {
        let what = format!("hollow {order:?}");
        let body = joined(&what, &order.map(|i| &parts[i]), Proofs::Sample);
        assert_body(&what, &body, 392.0 * PI / 3.0);
        assert_eq!(counts(&body)[..2], [1, 2], "{what}");
    }
}

/// Three of the quarters: the joined face holds the upper pole and passes the lower on its
/// boundary, its seam from the one to that boundary.
#[test]
fn three_quarters_of_a_ball_are_one_body() {
    let parts = quarters(UPRIGHT, 90.0, false);
    for order in [[0, 1, 2], [0, 2, 1], [2, 3, 1], [3, 1, 2]] {
        for proofs in BOTH {
            let what = format!("three {order:?} {proofs:?}");
            let body = joined(&what, &order.map(|i| &parts[i]), proofs);
            assert_body(&what, &body, 125.0 * PI);
        }
    }
}

/// Quarters that lie over each other by 20 and by 10 degrees: two pieces that do not meet there
/// share the pole's edge.
#[test]
fn quarters_of_a_ball_that_overlap_join() {
    let [up, low] = half_balls(false);
    let first = wedge(&up, UPRIGHT, (0.0, 200.0), false);
    for (above, below) in [(180.0, 180.0), (200.0, 190.0)] {
        let parts = [
            first.clone(),
            wedge(&up, UPRIGHT, (180.0, above), false),
            wedge(&low, UPRIGHT, (90.0, below), false),
            wedge(&low, UPRIGHT, (270.0, 180.0), false),
        ];
        for order in [[0, 1, 2, 3], [3, 2, 0, 1], [2, 3, 1, 0]] {
            for proofs in BOTH {
                let what = format!("overlapping {above} {below} {order:?} {proofs:?}");
                let body = joined(&what, &order.map(|i| &parts[i]), proofs);
                assert_body(&what, &body, 500.0 * PI / 3.0);
            }
        }
    }
}

/// The whole upper half, a lower quarter on it, and an upper quarter that lies in the first: its cut
/// parts the seam into edges between pieces, which are all in one frame then.
#[test]
fn a_quarter_that_lies_in_the_body_leaves_it_as_it_was() {
    let [up, low] = half_balls(false);
    let half = wedge(&up, UPRIGHT, (0.0, 360.0), false);
    let under = wedge(&low, UPRIGHT, (270.0, 180.0), false);
    let within = wedge(&up, UPRIGHT, (90.0, 180.0), false);
    for order in [[&half, &under, &within], [&half, &within, &under]] {
        for proofs in BOTH {
            let body = joined("a quarter within", &order, proofs);
            assert_body("a quarter within", &body, 125.0 * PI);
        }
    }
}

/// A blind hole in the side of one quarter: once the ball is closed its face holds both poles and
/// a boundary that has nothing to do with them.
#[test]
fn quarters_of_a_ball_with_a_hole_in_its_side_join() {
    let at = [p(0.0, 2.0), p(1.0, 2.0), p(1.0, 9.0), p(0.0, 9.0)];
    let sides = (0..4)
        .map(|i| Segment::line(at[i], at[(i + 1) % 4]))
        .collect();
    let slant = Vec3::new(0.0, 0.6, 0.8);
    let drill = wedge(
        &Section(sides, 0.0),
        Place(Point3::ORIGIN, slant, Vec3::X),
        (0.0, 360.0),
        false,
    );
    // The drill's length from 2 to the ball, over its disc.
    let hole = TAU / 3.0 * (125.0 - 24.0 * 24_f64.sqrt()) - TAU;
    let mut parts = quarters(UPRIGHT, 90.0, false);
    parts[0] = op(
        "drilled",
        &parts[0],
        &drill,
        BooleanOp::Subtract,
        Proofs::Prove,
    );
    assert_body("drilled", &parts[0], 125.0 * PI / 3.0 - hole);
    for order in ORDERS {
        for proofs in BOTH {
            let what = format!("a hole {order:?} {proofs:?}");
            let body = joined(&what, &order.map(|i| &parts[i]), proofs);
            assert_body(&what, &body, 500.0 * PI / 3.0 - hole);
            assert_eq!(counts(&body)[..2], [1, 3], "{what}");
        }
    }
}

/// The pieces a Boolean leaves of a wall with no closed form hold that wall's own surface, not a
/// copy: a merge of such pieces knows them by it (`scx-boolean`, `build::frame`).
#[test]
fn pieces_of_an_elliptic_ring_share_its_surface() {
    let (left, right) = (p(4.0, 0.0), p(8.0, 0.0));
    let half = |start, end| Segment::Ellipse {
        centre: p(6.0, 0.0),
        major: Vec2::new(2.0, 0.0),
        ratio: 0.5,
        start,
        end,
        sense: Sense::Forward,
    };
    let ring = Section(vec![half(right, left), half(left, right)], 0.0);
    let ring = wedge(&ring, UPRIGHT, (0.0, 360.0), false);
    let walls = |b: &Brep| -> Vec<Arc<Procedural>> {
        b.faces()
            .filter_map(|f| match f.surface() {
                Surface::Procedural(s) => Some(Arc::clone(s)),
                _ => None,
            })
            .collect()
    };
    let at = [p(0.0, -9.0), p(9.0, -9.0), p(9.0, 9.0), p(0.0, 9.0)];
    let sides = (0..4)
        .map(|i| Segment::line(at[i], at[(i + 1) % 4]))
        .collect();
    let slab = Section(sides, 0.0);
    let own = walls(&ring);
    assert!(!own.is_empty());
    let mut body = ring;
    for from in [30.0, 210.0] {
        let tool = wedge(&slab, UPRIGHT, (from, 20.0), false);
        body = op("ring", &body, &tool, BooleanOp::Subtract, Proofs::Sample);
        let left = walls(&body);
        assert!(left.len() >= own.len());
        for wall in left {
            assert!(own.iter().any(|o| Arc::ptr_eq(o, &wall)), "cut at {from}");
        }
    }
    assert_eq!(counts(&body)[0], 2);
}

/// The ball's seam turns along the quarters' equator; the ball is cut across it and joined again.
#[test]
fn a_ball_joined_from_quarters_is_cut_and_joined_again() {
    let parts = quarters(UPRIGHT, 90.0, false);
    let at = [p(0.0, -9.0), p(9.0, -9.0), p(9.0, 9.0), p(0.0, 9.0)];
    let sides: Vec<Segment> = (0..4)
        .map(|i| Segment::line(at[i], at[(i + 1) % 4]))
        .collect();
    let slab = Section(sides, 0.0);
    let whole = joined("quarters", &parts.each_ref(), Proofs::Sample);
    for from in [0.0, 45.0, 90.0, 200.0] {
        let what = format!("cut at {from}");
        let tool = wedge(&slab, UPRIGHT, (from, 180.0), false);
        let cut = [BooleanOp::Intersect, BooleanOp::Subtract]
            .map(|which| op(&what, &whole, &tool, which, Proofs::Sample));
        for part in &cut {
            assert_body(&what, part, 250.0 * PI / 3.0);
        }
        let again = joined(&what, &[&cut[0], &cut[1]], Proofs::Sample);
        assert_body(&what, &again, 500.0 * PI / 3.0);
    }
}

/// Five pieces, an upper half of three and a lower half of two: a face passes both poles on its
/// boundaries before the last pieces close it, or one of its seams ends inside it.
#[test]
fn five_pieces_of_a_ball_join() {
    let [up, low] = half_balls(false);
    for (above, below, orders) in [
        (
            [(0.0, 120.0), (120.0, 120.0), (240.0, 120.0)],
            [(60.0, 180.0), (240.0, 180.0)],
            [[2, 1, 0, 4, 3], [2, 3, 1, 4, 0], [4, 0, 1, 2, 3]],
        ),
        (
            [(0.0, 90.0), (90.0, 90.0), (180.0, 180.0)],
            [(45.0, 180.0), (225.0, 180.0)],
            [[0, 2, 3, 1, 4], [2, 3, 0, 1, 4], [3, 2, 0, 4, 1]],
        ),
    ] {
        let mut parts: Vec<Brep> = Vec::new();
        parts.extend(above.map(|at| wedge(&up, UPRIGHT, at, false)));
        parts.extend(below.map(|at| wedge(&low, UPRIGHT, at, false)));
        for order in orders {
            for proofs in BOTH {
                let what = format!("five {above:?} {order:?} {proofs:?}");
                let body = joined(&what, &order.map(|i| &parts[i]), proofs);
                assert_body(&what, &body, 500.0 * PI / 3.0);
                assert_eq!(counts(&body)[..2], [1, 1], "{what}");
            }
        }
    }
}

/// PF11846: a cone from four wedges, opposite ones first. They meet along the axis alone, and
/// their walls at the tip alone (`were not intersected`).
#[test]
fn opposite_wedges_of_a_cone_join_first() {
    let section = cone();
    let leaning = Vec3::new(1.0, 2.0, 2.0) / 3.0;
    let across = Vec3::new(2.0, 1.0, -2.0) / 3.0;
    let far = Place(Point3::new(1000.0, 700.0, -300.0), leaning, across);
    for on in [UPRIGHT, far] {
        let parts = [0.0, 90.0, 180.0, 270.0].map(|from| wedge(&section, on, (from, 90.0), false));
        for order in [[0, 2, 1, 3], [1, 3, 2, 0], [2, 0, 3, 1]] {
            for proofs in BOTH {
                let what = format!("cone {order:?} {proofs:?}");
                let body = joined(&what, &order.map(|i| &parts[i]), proofs);
                assert_body(&what, &body, 18.0 * PI);
                assert_eq!(counts(&body)[..2], [1, 2], "{what}");
            }
        }
    }
}
