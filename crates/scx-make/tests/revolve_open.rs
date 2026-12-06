// Written for solidcorex. Apache-2.0.
//! The open (uncapped) revolve, `scx_make::revolve_open`: the pin's `revolve` with `cap`
//! false (`create_rotational_sweep` with no caps, a face per curve). Each segment of the
//! polycurve turns to one wall; the sheet has no caps.
//!
//! - SolidCraft's rig cases: a line along the axis turned a whole turn
//!   (`surfaces/cov-revolve-line-full-turn-cylinder`), a slanted line (`sweeps/757-surface-
//!   revolve-line-cone-frustum-sheet`), a quarter arc turned half a turn
//!   (`surfaces/cov-revolve-quarter-arc-half-turn-sphere`) and a stepped profile
//!   (`sweeps/4250-surface-revolve-keeps-each-flat-ring-one-face`), judged by their
//!   closed-form areas and face counts.
//! - A partial turn of a closed polycurve: a band open at the turn's two ends.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{PI, TAU};

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_make::{MakeError, Refusal, RevolveSheetFaces, Turn, Wall, revolve_open};
use scx_mass::{RelAccuracy, face_area};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Polycurve, Segment};
use scx_surface::Surface;
use scx_testkit::bodies::check::{Tolerance, violations};

/// The axis is the frame's y.
fn plain() -> Frame {
    Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap()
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

fn chain(segments: Vec<Segment>) -> Polycurve {
    Polycurve::new(segments, Document::default().resolution()).unwrap()
}

fn sheet(c: &Polycurve, frame: &Frame, turn: Turn) -> scx_make::Made<RevolveSheetFaces> {
    revolve_open(
        c,
        &[],
        frame,
        turn,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
}

fn area(b: &Brep) -> f64 {
    b.faces()
        .map(|f| {
            face_area(
                f,
                RelAccuracy::new(1e-10).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        })
        .sum()
}

fn counts(b: &Brep) -> (usize, usize, usize) {
    (b.faces().len(), b.edges().len(), b.vertices().len())
}

fn valid(b: &Brep, what: &str) {
    let bad = violations(&b.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{what}: {bad:?}");
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

fn surface(b: &Brep, w: Wall) -> Surface {
    let Wall::Face(f) = w else { panic!("{w:?}") };
    b.face(f).unwrap().surface().clone()
}

const HALF: Turn = Turn::Partial { from: 0.0, to: PI };

/// A line parallel to the axis at radius 10, 20 long, a whole turn
/// (`cov-revolve-line-full-turn-cylinder`): one cylinder wall of area `2 pi 10 20`, its two
/// end circles free; the seam meridian is its only other edge.
#[test]
fn a_line_along_the_axis_turns_open_to_a_cylinder_wall() {
    let c = chain(vec![Segment::line(p(10.0, 0.0), p(10.0, 20.0))]);
    for frame in [plain(), tilted()] {
        let m = sheet(&c, &frame, Turn::Full);
        assert_eq!(counts(&m.body), (1, 3, 2));
        assert!(matches!(
            surface(&m.body, m.faces.walls[0][0]),
            Surface::Cylinder(_)
        ));
        let want = TAU * 10.0 * 20.0;
        assert!(rel(area(&m.body), want) < 1e-9, "{}", area(&m.body));
        valid(&m.body, "cylinder");
    }
}

/// A line from radius 5 at height 0 to radius 10 at 20, a whole turn
/// (`757-surface-revolve-line-cone-frustum-sheet`): one cone wall, the frustum's lateral
/// area `pi (5 + 10) sqrt(5^2 + 20^2)`.
#[test]
fn a_slanted_line_turns_open_to_a_frustum_wall() {
    let c = chain(vec![Segment::line(p(5.0, 0.0), p(10.0, 20.0))]);
    for frame in [plain(), tilted()] {
        let m = sheet(&c, &frame, Turn::Full);
        assert_eq!(counts(&m.body), (1, 3, 2));
        assert!(matches!(
            surface(&m.body, m.faces.walls[0][0]),
            Surface::Cone(_)
        ));
        let want = PI * 15.0 * (25.0_f64 + 400.0).sqrt();
        assert!(rel(area(&m.body), want) < 1e-9, "{}", area(&m.body));
        valid(&m.body, "frustum");
    }
}

/// A quarter arc of radius 10 about the origin, from the equator to the axis, half a turn
/// (`cov-revolve-quarter-arc-half-turn-sphere`): one sphere wall, a quarter of the sphere,
/// area `pi 10^2`; its free boundary the equator's half circle and the two meridians, meeting
/// at the pole.
#[test]
fn a_quarter_arc_to_the_axis_turns_half_a_turn_to_a_quarter_sphere() {
    let c = chain(vec![Segment::arc(
        p(0.0, 0.0),
        p(10.0, 0.0),
        p(0.0, 10.0),
        Sense::Forward,
    )]);
    for frame in [plain(), tilted()] {
        let m = sheet(&c, &frame, HALF);
        // the equator's arc, two meridians and the pole's collapsed edge; the pole and the
        // equator's two ends
        assert_eq!(counts(&m.body), (1, 4, 3));
        assert!(matches!(
            surface(&m.body, m.faces.walls[0][0]),
            Surface::Sphere(_)
        ));
        let want = PI * 100.0;
        assert!(rel(area(&m.body), want) < 1e-9, "{}", area(&m.body));
        valid(&m.body, "quarter sphere");
    }
}

/// A stepped profile whose lines run square to the axis and along it in turn, a whole turn
/// (`4250-surface-revolve-keeps-each-flat-ring-one-face`): two flat rings and two
/// cylinders, one face each, area `1800 pi`.
#[test]
fn a_stepped_profile_turns_open_to_a_face_per_line() {
    let c = chain(vec![
        Segment::line(p(10.0, 0.0), p(20.0, 0.0)),
        Segment::line(p(20.0, 0.0), p(20.0, 10.0)),
        Segment::line(p(20.0, 10.0), p(30.0, 10.0)),
        Segment::line(p(30.0, 10.0), p(30.0, 20.0)),
    ]);
    for frame in [plain(), tilted()] {
        let m = sheet(&c, &frame, Turn::Full);
        assert_eq!(m.body.faces().len(), 4);
        let kinds: Vec<bool> = m.faces.walls[0]
            .iter()
            .map(|&w| matches!(surface(&m.body, w), Surface::Plane(_)))
            .collect();
        assert_eq!(kinds, [true, false, true, false]);
        let want = 1800.0 * PI;
        assert!(rel(area(&m.body), want) < 1e-9, "{}", area(&m.body));
        valid(&m.body, "steps");
    }
}

/// A closed square, radii 10 to 20 and heights 0 to 10, a quarter turn: a band of four
/// walls (two cylinders, two flat quarter rings), open at the turn's two ends.
#[test]
fn a_closed_profile_turns_part_way_open_to_a_band() {
    let c = chain(vec![
        Segment::line(p(10.0, 0.0), p(20.0, 0.0)),
        Segment::line(p(20.0, 0.0), p(20.0, 10.0)),
        Segment::line(p(20.0, 10.0), p(10.0, 10.0)),
        Segment::line(p(10.0, 10.0), p(10.0, 0.0)),
    ]);
    assert!(c.closed());
    let quarter = Turn::Partial {
        from: 0.0,
        to: PI / 2.0,
    };
    for frame in [plain(), tilted()] {
        let m = sheet(&c, &frame, quarter);
        // 4 walls; 4 parallels and 8 meridians; 8 vertices
        assert_eq!(counts(&m.body), (4, 12, 8));
        let want = TAU * (10.0 + 20.0) * 10.0 / 4.0 + 2.0 * PI * (400.0 - 100.0) / 4.0;
        assert!(rel(area(&m.body), want) < 1e-9, "{}", area(&m.body));
        valid(&m.body, "band");
    }
}

/// A line that reaches across the axis is refused, as a region's would be.
#[test]
fn an_open_chain_across_the_axis_is_refused() {
    let c = chain(vec![Segment::line(p(-5.0, 0.0), p(10.0, 5.0))]);
    let r = revolve_open(
        &c,
        &[],
        &plain(),
        Turn::Full,
        &mut PlainCx::new().cx(&Document::default()),
    );
    assert!(
        matches!(r, Err(MakeError::Refused(Refusal::CrossesAxis { .. }))),
        "{r:?}"
    );
}

/// The pin's `wr_440_revolved_line_passes_the_body_check` (#530, #1954): three lines in the
/// half-plane, each turned a whole turn, a cylinder, a frustum narrowing upwards and one
/// widening upwards, are one face each and valid.
#[test]
fn wr_440_revolved_lines_are_one_valid_face_each() {
    for (a, b) in [
        (p(2.0, 0.0), p(2.0, 3.0)),
        (p(2.0, 0.0), p(1.0, 3.0)),
        (p(1.0, 0.0), p(2.0, 3.0)),
    ] {
        let m = sheet(&chain(vec![Segment::line(a, b)]), &plain(), Turn::Full);
        assert_eq!(m.body.faces().len(), 1, "{a:?} {b:?}");
        valid(&m.body, "wr 440");
    }
}

/// The pin's `uncapped_quarter_turn_of_a_slanted_line_checks_valid` (#1671): a slanted line
/// from radius 20 at height 0 to radius 30 at 10, a quarter turn, is a frustum strip of
/// area `(pi / 2) sqrt(200) 25`, valid. (Its `uncapped_half_turn_of_a_quarter_arc_checks_valid`
/// is `a_quarter_arc_to_the_axis_turns_half_a_turn_to_a_quarter_sphere`.)
#[test]
fn issue_1671_an_uncapped_quarter_turn_of_a_slanted_line_is_valid() {
    let c = chain(vec![Segment::line(p(20.0, 0.0), p(30.0, 10.0))]);
    let quarter = Turn::Partial {
        from: 0.0,
        to: PI / 2.0,
    };
    for frame in [plain(), tilted()] {
        let m = sheet(&c, &frame, quarter);
        assert_eq!(counts(&m.body), (1, 4, 4));
        let want = PI / 2.0 * 200.0_f64.sqrt() * 25.0;
        assert!(rel(area(&m.body), want) < 1e-9, "{}", area(&m.body));
        valid(&m.body, "slanted strip");
    }
}
