// Written for solidcorex. Apache-2.0.
//! `sweep_solid` by a turn of a body with curved faces that is not one body of revolution
//! (the pin's `swept_volume` prism route with its curved characteristics,
//! `revolution_turned`): the body cut on its characteristics, united with what each front
//! face sweeps.
//!
//! Truth, independent of the build: the swept solid's section by each plane square to the
//! axis is the area the body's section sweeps in that plane, so the volume is the integral
//! over height of that area. Each section is a rectangle, less a strip where the bore or
//! groove passes; the area it sweeps is read in closed form from the arcs it meets on each
//! circle about the axis (each test's docs), and integrated over the height in closed form
//! or by quadrature. No kernel call.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{
    Motion, Route, Span, SweepSolidError, SweepSolidUnsupported, Swept, extrude, sweep_solid,
};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{atan, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

use crate::sweep_turn::integrate;

fn doc() -> Document {
    Document::default()
}

fn turn_z(body: &Brep, angle: f64) -> Result<Swept, SweepSolidError> {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    sweep_solid(
        body,
        &Motion::Turn {
            origin: Point3::ORIGIN,
            axis: Vec3::Z,
            angle,
        },
        &mut cx,
    )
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
        "volume {got}, truth {want}, off by {:e}",
        (got - want) / want
    );
}

/// The block `x` in `[x0, x0 + len]`, `y` in `[-half, half]`, `z` in `[0, h]`, with a bore of
/// radius `r` along `x` through `y = 0`, `z = zc`: its axis meets the `z` axis.
fn bored_block(x0: f64, len: f64, half: f64, h: f64, r: f64, zc: f64) -> Brep {
    let p = Point2::new;
    let outer = vec![
        Segment::line(p(-half, 0.0), p(half, 0.0)),
        Segment::line(p(half, 0.0), p(half, h)),
        Segment::line(p(half, h), p(-half, h)),
        Segment::line(p(-half, h), p(-half, 0.0)),
    ];
    let hole = vec![Segment::circle(p(0.0, zc), r, Sense::Reversed)];
    let region = Region::new(outer, vec![hole], doc().resolution()).unwrap();
    // the section's x is the world's y, its y the world's z, the extrusion along x
    let frame = Frame::new(Point3::new(x0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    extrude(
        &region,
        &frame,
        Span::new(Length::from_mm(0.0), Length::from_mm(len)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// The bored block's swept volume turned by `theta` about `z`, for `theta` at least twice the
/// widest angle the bore's strip spans about the axis, `atan(r / x0)`, and the far notch,
/// `atan(half / x1)` (so on every circle the arcs the section's parts sweep run together).
/// The section at height `z` is the rectangle `[x0, x1] x [-half, half]` less the strip
/// `|y| < w`, `w = sqrt(r^2 - (z - zc)^2)`. A circle of radius `rho` meets its upper part in
/// the angles `[a, b]` and its lower part in `[-b, -a]` (past `x1` the circle leaves the
/// rectangle by its far side, `a >= acos(x1 / rho)`); turned, they sweep `[a, b + theta]` and
/// `[-b, -a + theta]`, one arc `2 b + theta` long. Below `sqrt(x0^2 + w^2)` it meets only
/// the strip. So the section sweeps `int rho (2 b + theta)` over the radii it reaches: the
/// whole rectangle's area, plus `theta / 2` times `x1^2 + half^2 - x0^2 - w^2`, plus the far
/// notch `2 int rho acos(x1 / rho)` from `x1` to `sqrt(x1^2 + half^2)`, less the near one `2
/// int rho acos(x0 / rho)` from `x0` to `sqrt(x0^2 + w^2)`; `2 int rho acos(c / rho)` from
/// `c` to `sqrt(c^2 + y^2)` is `(c^2 + y^2) atan(y / c) - c y`. Through the bore `z = zc - r
/// cos s`.
fn bored_truth(x: [f64; 2], half: f64, h: f64, r: f64, theta: f64) -> f64 {
    let [x0, x1] = x;
    assert!(theta >= 2.0 * atan(r / x0) && theta >= 2.0 * atan(half / x1));
    let notch = |c: f64, y: f64| (c * c + y * y) * atan(y / c) - c * y;
    let whole =
        2.0 * half * (x1 - x0) + 0.5 * theta * (x1 * x1 + half * half - x0 * x0) + notch(x1, half);
    let lost = |w: f64| 0.5 * theta * w * w + notch(x0, w);
    let band = |s: f64| lost(r * sin(s)) * r * sin(s);
    whole * h - integrate(&band, 0.0, PI, 1e-13, 30, 2)
}

/// The block bored along `x` through the turn's axis, swung `0.8` about `z`: the bore's
/// cylinder is cut on the plane of both axes (`y = 0`; the level through their meeting point,
/// `x = 0`, misses it), so each half of it moves one way. The front faces' solids, united with
/// the block, are the truth's volume; the bore's rims sweep spheres about the axes' meeting
/// point.
#[test]
fn a_block_bored_across_the_axis_swung_is_the_slice_truth() {
    let (x0, len, half, h, r, zc) = (3.0, 5.0, 2.0, 4.0, 1.0, 2.0);
    let body = bored_block(x0, len, half, h, r, zc);
    let theta = 0.8;
    let s = turn_z(&body, theta).unwrap();
    assert_eq!(s.route, Route::TurnFaces);
    is_solid(&s.body);
    close(
        volume(&s.body),
        bored_truth([x0, x0 + len], half, h, r, theta),
    );
}

/// The block `x` in `[x0, x1]`, `y` in `[0, 2]`, `z` in `[0, h]`, with a half-round groove of
/// radius `r` along `x` in its `y = 0` face at `z = zc`.
fn grooved_block(x: [f64; 2], h: f64, r: f64, zc: f64) -> Brep {
    let p = Point2::new;
    let outer = vec![
        Segment::line(p(0.0, 0.0), p(2.0, 0.0)),
        Segment::line(p(2.0, 0.0), p(2.0, h)),
        Segment::line(p(2.0, h), p(0.0, h)),
        Segment::line(p(0.0, h), p(0.0, zc + r)),
        Segment::arc(p(0.0, zc), p(0.0, zc + r), p(0.0, zc - r), Sense::Reversed),
        Segment::line(p(0.0, zc - r), p(0.0, 0.0)),
    ];
    let region = Region::new(outer, Vec::new(), doc().resolution()).unwrap();
    let frame = Frame::new(Point3::new(x[0], 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    extrude(
        &region,
        &frame,
        Span::new(Length::from_mm(0.0), Length::from_mm(x[1] - x[0])),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// The grooved block swung about `z` (the groove's axis meets it): each section is the
/// rectangle `[x0, x1] x [w, 2]`, convex and clear of the axis, so a circle meets it in one
/// arc and it sweeps its area plus `theta / 2` times the difference of the squares of its
/// farthest and nearest radii, `x1^2 + 4` and `x0^2 + w^2`. Over the height, `int w = pi r^2
/// / 2` and `int w^2 = 4 r^3 / 3`. The front end face's half-round rim sweeps a sphere about
/// the axes' meeting point, tangent at its ends to its vertices' paths.
#[test]
fn a_grooved_block_swung_is_the_closed_form() {
    let (x, h, r, zc) = ([3.0, 8.0], 4.0, 1.0, 2.0);
    let body = grooved_block(x, h, r, zc);
    let theta = 0.6;
    let s = turn_z(&body, theta).unwrap();
    assert_eq!(s.route, Route::TurnFaces);
    is_solid(&s.body);
    let len = x[1] - x[0];
    let reach = x[1] * x[1] + 4.0 - x[0] * x[0];
    let want = h * (2.0 * len + 0.5 * theta * reach)
        - len * PI * r * r / 2.0
        - 0.5 * theta * 4.0 * r * r * r / 3.0;
    close(volume(&s.body), want);
}

/// A bore whose axis misses the turn's (skew to it) is refused by name before any piece is
/// built: its characteristic is no line or circle (the pin's `SkewAxes`).
#[test]
fn a_skew_bore_is_refused_by_name() {
    // the bore's axis along x at y = 1 misses the z axis: skew
    let (x0, len, half, h, r) = (3.0, 5.0, 2.0, 4.0, 0.5);
    let p = Point2::new;
    let outer = vec![
        Segment::line(p(-half, 0.0), p(half, 0.0)),
        Segment::line(p(half, 0.0), p(half, h)),
        Segment::line(p(half, h), p(-half, h)),
        Segment::line(p(-half, h), p(-half, 0.0)),
    ];
    let hole = vec![Segment::circle(p(1.0, 2.0), r, Sense::Reversed)];
    let region = Region::new(outer, vec![hole], doc().resolution()).unwrap();
    let frame = Frame::new(Point3::new(x0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let body = extrude(
        &region,
        &frame,
        Span::new(Length::from_mm(0.0), Length::from_mm(len)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let err = turn_z(&body, 0.6).unwrap_err();
    assert!(
        matches!(
            err,
            SweepSolidError::Unsupported(SweepSolidUnsupported::SkewAxes { .. })
        ),
        "{err:?}"
    );
}
