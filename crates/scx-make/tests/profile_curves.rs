// Written for solidcorex. Apache-2.0.
//! Sheets, extrusions and revolutions of profiles given as loose space curves (PF1634): the
//! pin's `kernel-api` `Profiles::{planar_faces, extrude_curves, revolve_curves}` over
//! `solidcore_ops::sweep::{planar_faces, extrude, revolve}`, as SolidCraft's weld bodies call
//! them. Here the curves become regions first (`scx_planar::region_of_curves` /
//! `regions_in_frame`), then the makers take the regions.
//!
//! Ported from the pin's `solidcore-ops/tests/sweep.rs` cases: `planar_faces_with_a_hole`,
//! `extrude_rectangle`, `extrude_circle`, `extrude_circle_in_two_halves`,
//! `extrude_circle_in_two_frames`, `extrude_half_disc_split_arc`, `revolve_rectangle_full`,
//! `revolve_rectangle_quarter`. Truths: the closed forms the pin's cases assert (area,
//! `A h`, Pappus), `scx_check::contract`, and the wall count (one per input curve, as the pin
//! makes one edge per curve).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_curve::{Circle, Curve, Line};
use scx_make::{Span, Turn, extrude_joined, revolve, sheet};
use scx_mass::{MassSpec, RelAccuracy, face_area, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{CurveRegions, region_of_curves, regions_in_frame};

type Piece = (Curve, Extent1d);

const Z: [f64; 3] = [0.0, 0.0, 1.0];

fn pt(a: [f64; 3]) -> Point3 {
    Point3::new(a[0], a[1], a[2])
}

fn v(a: [f64; 3]) -> Vec3 {
    Vec3::new(a[0], a[1], a[2])
}

fn line(a: [f64; 3], b: [f64; 3]) -> Piece {
    (
        Curve::Line(Line::through(pt(a), pt(b)).unwrap()),
        Extent1d::new(0.0, 1.0).unwrap(),
    )
}

/// The pin's `Curve::Arc`: counter-clockwise about `axis` from `start` to `end`, angle 0
/// along `reference`.
fn arc(
    center: [f64; 3],
    axis: [f64; 3],
    reference: [f64; 3],
    radius: f64,
    start: f64,
    end: f64,
) -> Piece {
    let frame = Frame::new(pt(center), v(axis), v(reference)).unwrap();
    (
        Curve::Circle(Circle::new(frame, Length::from_mm(radius), Sense::Forward).unwrap()),
        Extent1d::new(start, end).unwrap(),
    )
}

fn polygon(pts: &[[f64; 3]]) -> Vec<Piece> {
    (0..pts.len())
        .map(|i| line(pts[i], pts[(i + 1) % pts.len()]))
        .collect()
}

fn square(x: f64, y: f64, s: f64, z: f64) -> Vec<Piece> {
    polygon(&[[x, y, z], [x + s, y, z], [x + s, y + s, z], [x, y + s, z]])
}

fn circle(center: [f64; 3], axis: [f64; 3], reference: [f64; 3], radius: f64) -> Piece {
    arc(center, axis, reference, radius, 0.0, TAU)
}

fn arc5(reference: [f64; 3], start: f64, end: f64) -> Piece {
    arc([0.0; 3], Z, reference, 5.0, start, end)
}

fn halves() -> Vec<Piece> {
    vec![
        arc5([1.0, 0.0, 0.0], 0.0, PI),
        arc5([1.0, 0.0, 0.0], PI, TAU),
    ]
}

fn two_frames() -> Vec<Piece> {
    vec![
        arc5([1.0, 0.0, 0.0], 0.0, FRAC_PI_2),
        arc5([0.0, 1.0, 0.0], 0.0, 3.0 * FRAC_PI_2),
    ]
}

fn half_disc() -> Vec<Piece> {
    vec![
        arc5([1.0, 0.0, 0.0], 0.0, FRAC_PI_2),
        arc5([1.0, 0.0, 0.0], FRAC_PI_2, PI),
        line([-5.0, 0.0, 0.0], [5.0, 0.0, 0.0]),
    ]
}

/// The rectangle from x = 5 to 8 and z = 0 to 4 in the plane y = 0: area 12, centroid at
/// x 6.5.
fn ring_section() -> Vec<Piece> {
    polygon(&[
        [5.0, 0.0, 0.0],
        [8.0, 0.0, 0.0],
        [8.0, 0.0, 4.0],
        [5.0, 0.0, 4.0],
    ])
}

fn doc() -> Document {
    Document::default()
}

fn regions(pieces: &[Piece]) -> CurveRegions {
    region_of_curves(
        pieces,
        doc().resolution(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn contract(b: &Brep) {
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let doc = doc();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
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

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

/// The profile extruded `h` along `d` (square to its plane), capped: each region by
/// `extrude_joined`, one wall per input curve. Returns the body and its face count.
fn extruded(pieces: &[Piece], d: [f64; 3], h: f64) -> (Brep, usize) {
    let found = regions(pieces);
    // the extrusion's frame: the profile's plane, its z along the direction
    let frame = if found.frame.z().as_vec().dot(v(d)) > 0.0 {
        found.frame
    } else {
        found.frame.half_turn_about_x()
    };
    let rs = regions_in_frame(
        pieces,
        &frame,
        doc().resolution(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(rs.len(), 1, "one region");
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(h));
    let m = extrude_joined(
        &rs[0].region,
        &rs[0].joins,
        &frame,
        span,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    contract(&m.body);
    let n = m.body.faces().len();
    (m.body, n)
}

// A square of 10 with a hole of radius 2: 100 - 4 pi.
#[test]
fn planar_faces_with_a_hole() {
    let mut loops = square(0.0, 0.0, 10.0, 0.0);
    loops.push(circle([5.0, 5.0, 0.0], Z, [1.0, 0.0, 0.0], 2.0));
    let found = regions(&loops);
    assert_eq!(found.regions.len(), 1);
    assert_eq!(found.regions[0].region.holes().len(), 1);
    let rs: Vec<_> = found.regions.iter().map(|r| r.region.clone()).collect();
    let m = sheet(&rs, &found.frame, &mut PlainCx::new().cx(&doc())).unwrap();
    let want = 100.0 - 4.0 * PI;
    assert!(rel(area(&m.body), want) < 1e-9, "{}", area(&m.body));
    // the square runs counter-clockwise about +z: the sheet faces +z
    assert!(found.frame.z().as_vec().dot(v(Z)) > 0.0);
}

// V = A h.
#[test]
fn extrude_rectangle() {
    let rect = polygon(&[
        [0.0, 0.0, 0.0],
        [30.0, 0.0, 0.0],
        [30.0, 20.0, 0.0],
        [0.0, 20.0, 0.0],
    ]);
    let (b, faces) = extruded(&rect, Z, 10.0);
    assert!(rel(volume(&b), 6000.0) < 1e-9, "{}", volume(&b));
    assert_eq!(faces, 6);
}

// V = pi r^2 h.
#[test]
fn extrude_circle() {
    let (b, faces) = extruded(&[circle([0.0; 3], Z, [1.0, 0.0, 0.0], 5.0)], Z, 10.0);
    assert!(rel(volume(&b), 250.0 * PI) < 1e-9, "{}", volume(&b));
    assert_eq!(faces, 3);
}

// A circle drawn in two halves in its own frame: swept as given, a wall each.
#[test]
fn extrude_circle_in_two_halves() {
    let (b, faces) = extruded(&halves(), Z, 10.0);
    assert!(rel(volume(&b), 250.0 * PI) < 1e-9, "{}", volume(&b));
    assert_eq!(faces, 4);
}

// The same circle as a quarter and three quarters each in its own frame: two walls.
#[test]
fn extrude_circle_in_two_frames() {
    let (b, faces) = extruded(&two_frames(), Z, 10.0);
    assert!(rel(volume(&b), 250.0 * PI) < 1e-9, "{}", volume(&b));
    assert_eq!(faces, 4);
}

// A half disc whose arc is drawn in two quarters, closed by its diameter: pi r^2 h / 2.
#[test]
fn extrude_half_disc_split_arc() {
    let (b, faces) = extruded(&half_disc(), Z, 10.0);
    assert!(rel(volume(&b), 125.0 * PI) < 1e-9, "{}", volume(&b));
    assert_eq!(faces, 5);
}

// Down the other way: the frame turned over, the same volume.
#[test]
fn extrude_against_the_profiles_normal() {
    let (b, _) = extruded(&square(0.0, 0.0, 10.0, 0.0), [0.0, 0.0, -1.0], 3.0);
    assert!(rel(volume(&b), 300.0) < 1e-9, "{}", volume(&b));
}

/// The ring section turned `turn` about the z axis: the revolution's frame through the axis,
/// its y along it.
fn revolved(turn: Turn) -> Brep {
    let axis = v(Z);
    let normal = v([0.0, 1.0, 0.0]);
    let frame = Frame::new(Point3::ORIGIN, normal, axis.cross(normal)).unwrap();
    let rs = regions_in_frame(
        &ring_section(),
        &frame,
        doc().resolution(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(rs.len(), 1);
    let m = revolve(&rs[0].region, &frame, turn, &mut PlainCx::new().cx(&doc())).unwrap();
    contract(&m.body);
    m.body
}

// Pappus: A theta x-bar = 12 theta 6.5.
#[test]
fn revolve_rectangle_full() {
    let b = revolved(Turn::Full);
    assert!(rel(volume(&b), 12.0 * TAU * 6.5) < 1e-9, "{}", volume(&b));
}

#[test]
fn revolve_rectangle_quarter() {
    let b = revolved(Turn::Partial {
        from: 0.0,
        to: FRAC_PI_2,
    });
    assert!(
        rel(volume(&b), 12.0 * FRAC_PI_2 * 6.5) < 1e-9,
        "{}",
        volume(&b)
    );
}

/// The profile of the pin's #22184 placed by `p`: a cubic Bezier from (-30, -20) to (30, 15)
/// through the controls (-10, 20) and `leg`, then two lines back (the pin's `bezier_profile`).
fn bezier_profile(p: impl Fn(f64, f64) -> [f64; 3], leg: [f64; 2]) -> Vec<Piece> {
    let ctrl = [[-30.0, -20.0], [-10.0, 20.0], leg, [30.0, 15.0]];
    let knots =
        scx_nurbs::KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let points = ctrl.iter().map(|&[y, z]| p(y, z)).collect();
    let bezier = scx_nurbs::NurbsCurve::new(knots, points, None).unwrap();
    vec![
        (Curve::from(bezier), Extent1d::new(0.0, 1.0).unwrap()),
        line(p(30.0, 15.0), p(30.0, -20.0)),
        line(p(30.0, -20.0), p(-30.0, -20.0)),
    ]
}

/// The last control of #22184's Bezier: 0.05 mm from its end at 225 degrees, so its radius
/// of curvature falls to 1.2e-4 mm there.
fn sharp_leg() -> [f64; 2] {
    let ang = 225.0_f64.to_radians();
    [
        30.0 + 0.05 * scx_num::fmath::cos(ang),
        15.0 + 0.05 * scx_num::fmath::sin(ang),
    ]
}

// The pin's `a_profile_bezier_with_an_ordinary_end_extrudes_one_wall_per_curve`: a wall per
// curve and two caps.
#[test]
fn a_profile_bezier_with_an_ordinary_end_extrudes_one_wall_per_curve() {
    let profile = bezier_profile(|y, z| [2.0, y, z], [18.0, 12.0]);
    let (_, faces) = extruded(&profile, [1.0, 0.0, 0.0], 10.0);
    assert_eq!(faces, 5);
}

// The pin's `a_profile_bezier_that_turns_sharply_at_its_end_extrudes_to_a_solid`: the
// region's area (Green's theorem, the pin's 1559.6287689399) times 10. scx holds the Bezier
// whole, one wall (the pin cuts it at its sharp end).
#[test]
fn a_profile_bezier_that_turns_sharply_at_its_end_extrudes_to_a_solid() {
    let profile = bezier_profile(|y, z| [2.0, y, z], sharp_leg());
    let (b, faces) = extruded(&profile, [1.0, 0.0, 0.0], 10.0);
    let v = volume(&b);
    assert!((v - 15596.287689399).abs() <= 1e-6, "{v}");
    assert!(faces >= 5);
}

// The pin's `a_profile_bezier_that_turns_sharply_at_its_end_revolves_to_a_solid`: the
// profile 40 mm out along x in the xz plane, a whole turn about z; by Pappus
// 451050.978354522.
#[test]
fn a_profile_bezier_that_turns_sharply_at_its_end_revolves_to_a_solid() {
    let profile = bezier_profile(|y, z| [y + 40.0, 0.0, z], sharp_leg());
    let axis = v(Z);
    let normal = v([0.0, 1.0, 0.0]);
    let frame = Frame::new(Point3::ORIGIN, normal, axis.cross(normal)).unwrap();
    let rs = regions_in_frame(
        &profile,
        &frame,
        doc().resolution(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let m = revolve(
        &rs[0].region,
        &frame,
        Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    contract(&m.body);
    let v = volume(&m.body);
    assert!(rel(v, 451_050.978_354_522) <= 1e-9, "{v}");
}
