// Written for solidcorex. Apache-2.0.
//! The envelope route of `sweep_solid` (the pin's `swept_volume` envelope shell): a convex
//! body with curved faces on several quadrics slid, against the closed form of its
//! Minkowski sum with the motion segment.
//!
//! - A convex body moved by `v` fills its volume plus `|v|` times the area of its shadow
//!   along `v` (Cauchy-Cavalieri). For a plate of height `h` over a rounded rectangle `R`
//!   (the rectangle `a x b` grown by `r`, area `A = ab + 2r(a + b) + pi r^2`), slid by `v`,
//!   that is `A h + |v_z| A + h |v_xy| w`, `w` the width of `R` square to `v_xy`:
//!   `a |n_x| + b |n_y| + 2r` for the unit `n` square to `v_xy` (a rectangle's width plus a
//!   disc's).
//! - A capsule (the segment `s` grown by `r`) moved by `v` is the parallelogram `P` spanned
//!   by `s` and `v`, grown by `r`: by Steiner's formula for a flat convex set,
//!   `2 r area(P) + (pi / 2) perimeter(P) r^2 + 4/3 pi r^3`.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Motion, Route, Span, SweepSolidError, Swept, Turn, extrude, revolve, sweep_solid};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_planar::{Region, Segment};

fn doc() -> Document {
    Document::default()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn sweep(body: &Brep, v: Vec3) -> Result<Swept, SweepSolidError> {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    sweep_solid(body, &Motion::Translate(v), &mut cx)
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[track_caller]
fn is_solid(body: &Brep) {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let class = scx_check::check(body, &mut cx, Scope::Import)
        .unwrap()
        .class;
    assert_eq!(class, Class::Solid);
}

#[track_caller]
fn close(got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-7 * want.abs(),
        "volume {got}, closed form {want}, off by {:e}",
        (got - want) / want
    );
}

/// The plate of height `h` over the rectangle `a x b` about the origin grown by `r`.
fn rounded_plate(a: f64, b: f64, r: f64, h: f64) -> Brep {
    holed_plate(a, b, r, h, None)
}

/// [`rounded_plate`] with a round hole of radius `hole` through it about the origin.
fn holed_plate(a: f64, b: f64, r: f64, h: f64, hole: Option<f64>) -> Brep {
    let (x, y) = (a / 2.0, b / 2.0);
    let f = Sense::Forward;
    let segs = vec![
        Segment::line(p2(-x, -y - r), p2(x, -y - r)),
        Segment::arc(p2(x, -y), p2(x, -y - r), p2(x + r, -y), f),
        Segment::line(p2(x + r, -y), p2(x + r, y)),
        Segment::arc(p2(x, y), p2(x + r, y), p2(x, y + r), f),
        Segment::line(p2(x, y + r), p2(-x, y + r)),
        Segment::arc(p2(-x, y), p2(-x, y + r), p2(-x - r, y), f),
        Segment::line(p2(-x - r, y), p2(-x - r, -y)),
        Segment::arc(p2(-x, -y), p2(-x - r, -y), p2(-x, -y - r), f),
    ];
    let holes =
        hole.map_or_default(|rho| vec![vec![Segment::circle(p2(0.0, 0.0), rho, Sense::Reversed)]]);
    let region = Region::new(segs, holes, doc().resolution()).unwrap();
    extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(h)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// The closed form of [`rounded_plate`] slid by `v` (module docs).
fn plate_swept(a: f64, b: f64, r: f64, h: f64, v: Vec3) -> f64 {
    let area = a * b + 2.0 * r * (a + b) + PI * r * r;
    let across = scx_num::fmath::hypot(v.x, v.y);
    let width = if across > 0.0 {
        a * (v.y / across).abs() + b * (v.x / across).abs() + 2.0 * r
    } else {
        0.0
    };
    area * h + v.z.abs() * area + h * across * width
}

/// The capsule: the segment from `(0, -s/2, 0)` to `(0, s/2, 0)` grown by `r`, a cylinder
/// and two half balls about the y axis.
fn capsule(s: f64, r: f64) -> Brep {
    let y = s / 2.0;
    let f = Sense::Forward;
    let segs = vec![
        Segment::arc(p2(0.0, -y), p2(0.0, -y - r), p2(r, -y), f),
        Segment::line(p2(r, -y), p2(r, y)),
        Segment::arc(p2(0.0, y), p2(r, y), p2(0.0, y + r), f),
        Segment::line(p2(0.0, y + r), p2(0.0, -y - r)),
    ];
    let region = Region::new(segs, Vec::new(), doc().resolution()).unwrap();
    revolve(
        &region,
        &Frame::WORLD,
        Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// The closed form of [`capsule`] slid by `v` (module docs).
fn capsule_swept(s: f64, r: f64, v: Vec3) -> f64 {
    let axis = Vec3::new(0.0, s, 0.0);
    let area = axis.cross(v).length();
    let perimeter = 2.0 * (s + v.length());
    2.0 * r * area + PI / 2.0 * perimeter * r * r + 4.0 / 3.0 * PI * r * r * r
}

/// A plate over a rounded rectangle slid aslant: its four corner cylinders lie on four
/// quadrics, so the union routes refuse it, and its envelope is written face by face.
#[test]
fn a_rounded_plate_slid_aslant_is_its_envelope() {
    let (a, b, r, h) = (6.0, 4.0, 1.0, 2.0);
    let body = rounded_plate(a, b, r, h);
    for v in [
        Vec3::new(8.0, 5.0, 3.0),
        Vec3::new(-3.0, 7.0, -1.5),
        Vec3::new(5.0, -2.0, 0.0),
    ] {
        let s = sweep(&body, v).unwrap();
        assert_eq!(s.route, Route::Envelope, "{v:?}");
        is_solid(&s.body);
        close(volume(&s.body), plate_swept(a, b, r, h, v));
    }
}

/// A capsule (a cylinder and two half balls) slid aslant: its sphere's characteristic great
/// circles stand cylinder walls, its cylinder's rulings plane walls.
#[test]
fn a_capsule_slid_aslant_is_its_envelope() {
    let (len, r) = (5.0, 1.5);
    let body = capsule(len, r);
    for v in [Vec3::new(4.0, 3.0, 2.0), Vec3::new(-2.0, 1.0, 6.0)] {
        let s = sweep(&body, v).unwrap();
        assert_eq!(s.route, Route::Envelope, "{v:?}");
        is_solid(&s.body);
        close(volume(&s.body), capsule_swept(len, r, v));
    }
}

/// The closed form of [`holed_plate`] slid by `v` square to its axis: the plate's without the
/// hole (module docs) less the part of the hole no copy covers, times the height. A point of
/// the hole `D` is left open only if every copy's hole holds it, `D ∩ (D + v)` for a convex
/// `D` (a path from inside the hole to outside the plate crosses the material): the lens of
/// two discs of radius `rho` with centres `|v|` apart, empty past `2 rho`.
fn holed_swept(a: f64, b: f64, r: f64, h: f64, rho: f64, v: Vec3) -> f64 {
    let d = v.length();
    let lens = if d < 2.0 * rho {
        2.0 * rho * rho * scx_num::fmath::acos(d / (2.0 * rho))
            - 0.5 * d * (4.0 * rho * rho - d * d).sqrt()
    } else {
        0.0
    };
    plate_swept(a, b, r, h, v) - lens * h
}

/// A plate with a hole is not convex: slid square to its axis, its five cylinders' leading
/// pieces' prisms are united with it (the pin's prism route). A short slide leaves the lens
/// of the hole open; a long one fills it.
#[test]
fn a_holed_plate_slid_across_its_axis_is_its_prisms_union() {
    let (a, b, r, h, rho) = (6.0, 4.0, 1.0, 2.0, 0.8);
    let body = holed_plate(a, b, r, h, Some(rho));
    for v in [Vec3::new(0.6, 0.3, 0.0), Vec3::new(5.0, -2.0, 0.0)] {
        let s = sweep(&body, v).unwrap();
        assert_eq!(s.route, Route::SlideFaces, "{v:?}");
        is_solid(&s.body);
        close(volume(&s.body), holed_swept(a, b, r, h, rho, v));
    }
}
