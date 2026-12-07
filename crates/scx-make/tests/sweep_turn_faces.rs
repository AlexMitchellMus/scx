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
    Motion, Route, Span, SweepSolidError, SweepSolidUnsupported, Swept, Turn, cone, extrude,
    revolve, sphere, sweep_solid, torus,
};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{acos, atan, cos, sin};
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

/// The area two discs of radius `a` share with their centres `c` apart.
fn lens(c: f64, a: f64) -> f64 {
    if c >= 2.0 * a {
        return 0.0;
    }
    2.0 * a * a * acos(c / (2.0 * a)) - 0.5 * c * (4.0 * a * a - c * c).sqrt()
}

/// The solid of revolution about the upright line through `(x, 0)` of the section with the
/// given `(radius, height)` corners.
fn upright(x: f64, corners: &[[f64; 2]]) -> Brep {
    let pts: Vec<Point2> = corners.iter().map(|&[r, h]| Point2::new(r, h)).collect();
    let segs = pts
        .iter()
        .zip(pts.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    let region = Region::new(segs, Vec::new(), doc().resolution()).unwrap();
    // the profile's x is the world's x, its y the world's z; revolved about its y
    let frame = Frame::new(Point3::new(x, 0.0, 0.0), -Vec3::Y, Vec3::X).unwrap();
    revolve(&region, &frame, Turn::Full, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// A ball and a frustum about upright axes at `d = 3`, turned so far (`theta = 330` degrees)
/// that their ends reach round to their starts: the revolved route declines them (`Wrap`)
/// and they are built face by face, as the pin builds them. At each height the section is a
/// disc of radius `a` at distance `d`; with `phi = 2 pi - theta` no less than `asin(a / d)`
/// each copy of the disc keeps within the gap wedge's own side, so the swept area is the
/// disc, Pappus's band `2 theta d a`, less the lens the start and end discs share (centres
/// `2 d sin(phi / 2)` apart), counted twice.
#[test]
fn bodies_of_revolution_turned_round_to_their_start_are_built_face_by_face() {
    let (d, theta) = (3.0, 330f64.to_radians());
    let c = 2.0 * d * sin(0.5 * (2.0 * PI - theta));
    let up = |z: f64| Frame::new(Point3::new(d, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    // the ball of radius 1: a = sqrt(1 - z^2); the lens is there while a > c / 2
    let ball = sphere(
        &up(0.0),
        Length::from_mm(1.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let s = turn_z(&ball, theta).unwrap();
    assert_eq!(s.route, Route::TurnFaces);
    is_solid(&s.body);
    let zl = (1.0 - 0.25 * c * c).sqrt();
    // z = zl sin t keeps the lens's root at its ends smooth
    let shared = integrate(
        &|t: f64| {
            let z = zl * sin(t);
            lens(c, (1.0 - z * z).sqrt()) * zl * cos(t)
        },
        -0.5 * PI,
        0.5 * PI,
        1e-13,
        30,
        2,
    );
    close(volume(&s.body), 4.0 / 3.0 * PI + theta * d * PI - shared);
    // the frustum from radius 1 at z = -1/2 to 1/2 at z = 1/2: a = 3/4 - z / 2
    let frustum = cone(
        &up(-0.5),
        [Length::from_mm(1.0), Length::from_mm(0.5)],
        Length::from_mm(1.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let s = turn_z(&frustum, theta).unwrap();
    assert_eq!(s.route, Route::TurnFaces);
    is_solid(&s.body);
    // the lens is there below z = 3/2 - c
    let top = 1.5 - c;
    let shared = integrate(
        &|t: f64| {
            let z = top - (top + 0.5) * t * t;
            lens(c, 0.75 - 0.5 * z) * 2.0 * (top + 0.5) * t
        },
        0.0,
        1.0,
        1e-13,
        30,
        2,
    );
    close(
        volume(&s.body),
        7.0 / 12.0 * PI + 2.0 * theta * d * 0.75 - shared,
    );
    // A torus still keeps the revolved route's refusal (the pin's cut finds no foot on it).
    let ring = torus(
        &Frame::new(Point3::new(8.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
        Length::from_mm(3.0),
        Length::from_mm(1.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let e = turn_z(&ring, 350f64.to_radians()).unwrap_err();
    assert_eq!(e, SweepSolidError::Unsupported(SweepSolidUnsupported::Wrap));
}

/// A v-wheel about a bore of radius 1 (cones from radius 1 at `z = -1/2` out to 2 at `z = 0`
/// and back) at `d = 8`, turned 5 degrees, less than its bore spans about the axis (`2 asin(1
/// / 8)`): the revolved route declines it (`Gap`) and it is built face by face. On a circle
/// about the axis the section's two arcs, turned, leave open what the bore and its turned
/// copy share, so the swept area at height `z` is the outer disc's (radius `b = 2 - 2|z|`)
/// Pappus area `pi b^2 + 2 theta d b`, less the lens of two unit discs `2 d sin(theta / 2)`
/// apart: in all `7 pi / 3 + 3 theta d - lens`.
#[test]
fn a_wheel_turned_short_of_its_bore_is_built_face_by_face() {
    let (d, theta) = (8.0, 5f64.to_radians());
    let wheel = upright(d, &[[1.0, -0.5], [2.0, 0.0], [1.0, 0.5]]);
    let s = turn_z(&wheel, theta).unwrap();
    assert_eq!(s.route, Route::TurnFaces);
    is_solid(&s.body);
    let want = 7.0 / 3.0 * PI + 3.0 * theta * d - lens(2.0 * d * sin(0.5 * theta), 1.0);
    close(volume(&s.body), want);
}

/// A stem of radius 1/2 under a head of radius 2 whose underside slopes down outwards (from
/// `(1/2, 1)` to `(2, 0.6)`): its meridian section is no rising chain, so the revolved route
/// declines it (`Profile`) and it is built face by face. At `d = 5` turned 60 degrees, more
/// than the groove under the head spans on any circle about the axis (at most `2 asin(2 /
/// 5)`), so it sweeps what its filled body (radius 1/2 to `z = 0.6`, then 2 to 1.5) does:
/// `V(T') + theta d A(M)` = `3.75 pi + 7 pi`. The whole turn is the pin's `WholeTurn`.
#[test]
fn an_overhanging_body_of_revolution_turned_is_built_face_by_face() {
    let corners = [
        [0.0, 0.0],
        [0.5, 0.0],
        [0.5, 1.0],
        [2.0, 0.6],
        [2.0, 1.5],
        [0.0, 1.5],
    ];
    let body = upright(5.0, &corners);
    let s = turn_z(&body, PI / 3.0).unwrap();
    assert_eq!(s.route, Route::TurnFaces);
    is_solid(&s.body);
    close(volume(&s.body), 10.75 * PI);
    let e = turn_z(&body, 2.0 * PI).unwrap_err();
    assert!(
        matches!(
            e,
            SweepSolidError::Unsupported(SweepSolidUnsupported::Turned { .. })
        ),
        "{e:?}"
    );
}

/// A rod of radius 1/2 about the line through the origin leaning 30 degrees from `z` towards
/// `x`, cut by the planes `z = 6` and `z = 9`: its caps are ellipses in planes square to the
/// axis, which turn in their own planes (the pin's `flat_wall`).
fn leaning_rod() -> Brep {
    let (s, c) = (sin(30f64.to_radians()), cos(30f64.to_radians()));
    let mm = Length::from_mm;
    let w = Vec3::new(s, 0.0, c);
    let at = Frame::new(Point3::ORIGIN + w * -20.0, w, Vec3::new(c, 0.0, -s)).unwrap();
    let rod = scx_make::cylinder(&at, mm(0.5), mm(40.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let at = Frame::new(Point3::new(-20.0, -20.0, 6.0), Vec3::Z, Vec3::X).unwrap();
    let slab = scx_make::block(
        &at,
        [mm(40.0), mm(40.0), mm(3.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    scx_boolean::boolean(
        &rod,
        &slab,
        scx_boolean::BooleanOp::Intersect,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

#[test]
fn a_leaning_rod_cut_square_to_the_axis_turns_its_caps_in_their_planes() {
    // The section at height `z` is an ellipse, semi-axes `a = 1/2 / cos 30` along `x` and
    // `b = 1/2`, centred at `x_c = z tan 30`, nearest the axis and farthest from it at its
    // vertices `x_c -+ a`. Each circle about the axis meets it in one arc, which the turn
    // stretches by `theta`, so the section sweeps its area plus `theta / 2 ((x_c + a)^2 -
    // (x_c - a)^2) = 2 theta a x_c`. Over `z` in `[6, 9]`, with `a tan 30 = 1/3`: the rod's
    // volume `3 pi a b` plus `15 theta`. The pin builds 18.428662314301 and 34.136625582250.
    let body = leaning_rod();
    let a = 0.5 / cos(30f64.to_radians());
    for deg in [60.0f64, 120.0] {
        let theta = deg.to_radians();
        let s = turn_z(&body, theta).unwrap();
        is_solid(&s.body);
        close(volume(&s.body), 3.0 * PI * a * 0.5 + 15.0 * theta);
    }
}
