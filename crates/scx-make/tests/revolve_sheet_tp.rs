// Written for solidcorex. Apache-2.0.
//! Truth tests for turned profiles (TP-sctests-b, research 81 §48; 83 §5): the pin's
//! `issue_1671_uncapped_revolve_owner`, `issue_1491_revolve_circle_seam_at_profile` and
//! `wr_407_swept_arc_walls_join_without_fold`. Each is judged against a closed form, never a
//! pin number:
//!
//! - the wall of an arc turned half a turn from a pole, and of a slanted line turned a
//!   quarter turn, as a sheet: `theta r^2` (a sphere's lune) and `theta * mean radius *
//!   length` (a cone strip, Pappus), and the sheet is valid;
//! - a whole circle turned a whole turn is the torus of volume `2 pi^2 R r^2`, its only
//!   vertices at the circle's start (the seam lies in the profile's own half-plane), and its
//!   union with a square ring turned the same way has the volume of the swept union of the
//!   two sections, `2 pi R` times (disc + square - overlap), the overlap integrated in
//!   closed form;
//! - two half-turn walls of a rectangle, a quarter turn apart, unite to
//!   `V_A + V_B - V_overlap`.
//!
//! The pin's owner-identity check (`SmBrep` test #61) and the sweep's B-spline frame fold have
//! no counterpart: a revolve is exact tori, cones and cylinders (81 §48).

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, PI};
use scx_brep::op::PlainCx;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Contacts, ContractError};
use scx_make::{Turn, Wall, revolve, revolve_sheet};
use scx_mass::{RelAccuracy, face_area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::check::{Tolerance, violations};

fn plain() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn tilted() -> Frame {
    Frame::new(
        Point3::new(1250.0, -2125.0, 600.0),
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::new(-3.0, 0.5, 1.0),
    )
    .unwrap()
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn region(loop_: Vec<Segment>) -> Region {
    Region::new(loop_, vec![], Document::default().resolution()).unwrap()
}

fn polygon(pts: &[[f64; 2]]) -> Region {
    region(
        (0..pts.len())
            .map(|i| {
                Segment::line(
                    p(pts[i][0], pts[i][1]),
                    p(pts[(i + 1) % pts.len()][0], pts[(i + 1) % pts.len()][1]),
                )
            })
            .collect(),
    )
}

fn area_of(b: &Brep, id: scx_brep::FaceId) -> f64 {
    face_area(
        b.face(id).unwrap(),
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn face_of(w: &Wall) -> scx_brep::FaceId {
    match w {
        Wall::Face(f) => *f,
        other => panic!("a whole face expected, not {other:?}"),
    }
}

/// A quarter disc of radius 10 turned half a turn as a sheet: the arc's wall is the quarter
/// sphere `theta r^2 = 100 pi` (a lune from the pole to the equator).
#[test]
fn an_arc_from_the_axis_turned_half_a_turn_is_a_lune() {
    let r = region(vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::arc(p(0.0, 0.0), p(10.0, 0.0), p(0.0, 10.0), Sense::Forward),
        Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
    ]);
    for frame in [plain(), tilted()] {
        let m = revolve_sheet(
            &r,
            &frame,
            Turn::Partial {
                from: 0.3,
                to: 0.3 + PI,
            },
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap();
        let a = area_of(&m.body, face_of(&m.faces.walls[0][1]));
        assert!((a - 100.0 * PI).abs() <= 1e-9 * 100.0 * PI, "area {a}");
        // the chord along the axis sweeps nothing, the base line a half disc
        assert_eq!(m.faces.walls[0][2], Wall::OnAxis);
        let base = area_of(&m.body, face_of(&m.faces.walls[0][0]));
        assert!((base - 50.0 * PI).abs() <= 1e-9 * 50.0 * PI, "base {base}");
        let bad = violations(&m.body.edit(), Tolerance::default());
        assert!(bad.is_empty(), "{bad:?}");
    }
}

/// A slanted line from radius 20 at height 0 to radius 30 at height 10 turned a quarter turn
/// sweeps a cone strip: `theta * mean radius * length = (pi / 2) 25 sqrt 200`.
#[test]
fn a_slanted_line_turned_a_quarter_is_a_cone_strip() {
    let r = polygon(&[[20.0, 0.0], [30.0, 0.0], [30.0, 10.0]]);
    for frame in [plain(), tilted()] {
        for from in [0.0, 1.0] {
            let m = revolve_sheet(
                &r,
                &frame,
                Turn::Partial {
                    from,
                    to: from + FRAC_PI_2,
                },
                &mut PlainCx::new().cx(&Document::default()),
            )
            .unwrap();
            // the hypotenuse is the third segment as given
            let a = area_of(&m.body, face_of(&m.faces.walls[0][2]));
            let want = FRAC_PI_2 * 25.0 * 200f64.sqrt();
            assert!((a - want).abs() <= 1e-9 * want, "area {a}, truth {want}");
            let bad = violations(&m.body.edit(), Tolerance::default());
            assert!(bad.is_empty(), "{bad:?}");
        }
    }
}

fn circle_region(c: [f64; 2], r: f64, sense: Sense) -> Region {
    region(vec![Segment::circle(p(c[0], c[1]), r, sense)])
}

/// A whole circle of radius 3 about (30, 0) turned a whole turn is a torus of volume
/// `2 pi^2 R r^2`, wound either way and in a tilted frame.
#[test]
fn a_whole_circle_turned_a_whole_turn_is_a_torus_with_its_seam_in_the_profile() {
    let want = 2.0 * PI * PI * 30.0 * 9.0;
    for (name, frame) in [("plain", plain()), ("tilted", tilted())] {
        for sense in [Sense::Forward, Sense::Reversed] {
            let r = circle_region([30.0, 0.0], 3.0, sense);
            let m = revolve(
                &r,
                &frame,
                Turn::Full,
                &mut PlainCx::new().cx(&Document::default()),
            )
            .unwrap();
            assert_eq!(m.body.faces().len(), 1, "{name} {sense:?}");
            let v = vol(&m.body);
            assert!(
                (v - want).abs() <= 1e-9 * want,
                "{name} {sense:?}: {v}, truth {want}"
            );
            // every vertex lies in the profile's own half-plane: local z = 0 and local x > 0
            for vx in m.body.vertices() {
                let d = vx.point() - frame.origin();
                let (lx, lz) = (d.dot(*frame.x()), d.dot(*frame.z()));
                assert!(lz.abs() <= 1e-9 && lx > 0.0, "{name}: vertex ({lx}, {lz})");
            }
            let bad = violations(&m.body.edit(), Tolerance::default());
            assert!(bad.is_empty(), "{bad:?}");
        }
    }
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).unwrap().body
}

fn proved(body: &Brep, what: &str) {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    match scx_check::contract(body, &mut cx, Contacts::Radial) {
        Ok(_) | Err(ContractError::Mass(_)) => {}
        Err(e) => panic!("{what}: {e:?}"),
    }
}

/// The area of the disc of radius `r` and the square of half side `h` about one centre, the
/// overlap in closed form: columns `|x| < c` (c = sqrt(r^2 - h^2)) hold the square's full
/// height, the rest the disc's chord.
fn disc_square_overlap(r: f64, h: f64) -> f64 {
    let c = (r * r - h * h).sqrt();
    let antiderivative = |x: f64| 0.5 * (x * (r * r - x * x).sqrt() + r * r * (x / r).asin());
    2.0 * c * 2.0 * h + 2.0 * 2.0 * (antiderivative(h) - antiderivative(c))
}

/// The round bar and a square ring of side 5 turned about the same axis: the union is the
/// sweep of the two sections' union, Pappus: `2 pi R` times `25 + 9 pi - overlap`.
#[test]
fn a_round_bar_united_with_a_square_ring_has_the_swept_union_volume() {
    let round = revolve(
        &circle_region([30.0, 0.0], 3.0, Sense::Forward),
        &plain(),
        Turn::Full,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let ring = revolve(
        &polygon(&[[27.5, -2.5], [32.5, -2.5], [32.5, 2.5], [27.5, 2.5]]),
        &plain(),
        Turn::Full,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let joined = run(&round, &ring, BooleanOp::Union);
    proved(&joined, "bar and ring");
    let want = 2.0 * PI * 30.0 * (25.0 + 9.0 * PI - disc_square_overlap(3.0, 2.5));
    let v = vol(&joined);
    assert!((v - want).abs() <= 1e-8 * want, "{v}, truth {want}");
}

/// Two walls 12 thick and 60 tall, half-turn arcs a quarter turn apart (radii 44 to 56 over
/// 0 to 180 degrees, 52 to 64 over 90 to 270), share the planes at heights 0 and 60 and
/// overlap over a quarter turn: their union is `V_A + V_B - V_overlap`.
#[test]
fn two_overlapping_walls_with_coplanar_ends_unite_to_the_closed_form() {
    let wall = |r0: f64, r1: f64, from: f64, to: f64| {
        revolve(
            &polygon(&[[r0, 0.0], [r1, 0.0], [r1, 60.0], [r0, 60.0]]),
            &plain(),
            Turn::Partial { from, to },
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body
    };
    let ring = |r0: f64, r1: f64| r1 * r1 - r0 * r0;
    let a = wall(44.0, 56.0, 0.0, PI);
    let b = wall(52.0, 64.0, FRAC_PI_2, 3.0 * FRAC_PI_2);
    let want = 60.0 * (PI / 2.0) * ring(44.0, 56.0) + 60.0 * (PI / 2.0) * ring(52.0, 64.0)
        - 60.0 * (PI / 4.0) * ring(52.0, 56.0);
    for (x, y) in [(&a, &b), (&b, &a)] {
        let joined = run(x, y, BooleanOp::Union);
        proved(&joined, "walls");
        let v = vol(&joined);
        assert!((v - want).abs() <= 1e-8 * want, "{v}, truth {want}");
    }
}

/// A torus (major 6, minor 2) off the origin, scaled by 2 and by 0.5 about the origin, loses a
/// ball of 1.5 times the scale lying inside its tube: the body keeps its volume's closed form
/// `s^3 (2 pi^2 R r^2 - 4/3 pi 1.5^3)` (the pin's `wr508_transform_matrix_sizes_a_lone_torus`
/// without its kernel-context size state, which scx does not have).
#[test]
fn a_scaled_torus_less_a_ball_in_its_tube_has_the_closed_form_volume() {
    use scx_num::math::Affine;
    use scx_num::units::Length;
    use scx_testkit::bodies::made::sphere;
    let frame = Frame::new(
        Point3::new(10.0, 5.0, 3.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    for s in [2.0, 0.5] {
        let torus = revolve(
            &circle_region([6.0, 0.0], 2.0, Sense::Forward),
            &frame,
            Turn::Full,
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body;
        let mut d = torus.edit();
        d.transform(
            &Affine::uniform_scaling(Point3::ORIGIN, s).unwrap(),
            &Document::default(),
        )
        .unwrap();
        let torus = d.finish(&Document::default()).unwrap().0;
        // the tube's centre circle meets the frame's x axis at (16, 5, 3) before the scale
        let ball_frame = Frame::new(
            Point3::new(16.0 * s, 5.0 * s, 3.0 * s),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let ball = sphere(&ball_frame, Length::from_mm(1.5 * s), &Document::default())
            .unwrap()
            .body;
        let cut = run(&torus, &ball, BooleanOp::Subtract);
        proved(&cut, "torus less ball");
        let want = s * s * s * (2.0 * PI * PI * 6.0 * 4.0 - 4.0 / 3.0 * PI * 1.5 * 1.5 * 1.5);
        let v = vol(&cut);
        assert!(
            (v - want).abs() <= 1e-8 * want,
            "scale {s}: {v}, truth {want}"
        );
    }
}
