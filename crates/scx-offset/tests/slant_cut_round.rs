// Written for solidcorex. Apache-2.0.
//! A cylinder of radius 3 cut at 45 degrees, grown by `d` with round joins (row `BL44`'s
//! truth; the bench's `offset/slant-cut-cylinder`). The round along the slanted rim is a
//! ball of radius `d` rolled round the rim's ellipse; once `d (2 + sqrt 2)` passes
//! `|C'|² / R'` at the extended edge's major ends (`d > 1.17` here) the edge's normal
//! planes fold, and the round must be built along its centres instead.
//!
//! Truth per face: the side `2 pi (R + d) H`, the base `pi R²`, the cut `pi R² / cos 45`,
//! the base's round a quarter torus `2 pi d (R pi / 2 + d)` (Pappus), and the whole body's
//! area `S + 2 M d + 4 pi d²` (Steiner, the cut cylinder's area `S` and mean-curvature
//! integral `M` by one trapezoid rule over the rim's turn); the slanted round is the rest.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, SQRT_2};
use scx_brep::op::PlainCx;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_mass::{RelAccuracy, face_area};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces};
use scx_surface::Surface;

const R: f64 = 3.0;
const H: f64 = 10.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The cylinder below the plane `z = H + y`.
fn cut() -> Brep {
    let d = Document::default();
    let up = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let body = scx_make::cylinder(&up, mm(R), mm(2.0 * H), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body;
    let (s, c) = fmath::sin_cos(FRAC_PI_4);
    let n = Vec3::new(0.0, -s, c);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let y = Vec3::new(0.0, c, s);
    let o = Point3::new(0.0, 0.0, H) - x * 20.0 - y * 20.0;
    let block = scx_make::block(
        &Frame::new(o, n, x).unwrap(),
        [mm(40.0); 3],
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    with_cx(|cx| {
        boolean(&body, &block, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    })
}

/// The cut cylinder's area and mean-curvature integral.
fn steiner() -> (f64, f64) {
    let n: u32 = 4096;
    let step = 2.0 * PI / f64::from(n);
    let (mut side, mut mean) = (0.0, 0.0);
    for i in 0..n {
        let (s, c) = fmath::sin_cos((f64::from(i) + 0.5) * step);
        let z = H + R * s;
        side += R * z * step;
        mean += (0.5 * z + 0.5 * fmath::acos(-s * fmath::sin(FRAC_PI_4)) * fmath::hypot(R, R * c))
            * step;
    }
    (
        PI * R * R * (1.0 + SQRT_2) + side,
        mean + PI * R * FRAC_PI_2,
    )
}

fn close(what: &str, got: f64, want: f64) {
    assert!((got - want).abs() <= 1e-7 * want, "{what}: {got} != {want}");
}

fn grown(d: f64) {
    let body = cut();
    let asks: Vec<(FaceId, Length)> = body.faces().map(|f| (f.id(), mm(d))).collect();
    let done = with_cx(|cx| offset_faces(&body, &asks, Join::Round, cx)).unwrap();
    let (s, m) = steiner();
    let total = s + 2.0 * m * d + 4.0 * PI * d * d;
    let side = 2.0 * PI * (R + d) * H;
    let base = PI * R * R;
    let top = base * SQRT_2;
    let torus = 2.0 * PI * d * (R * FRAC_PI_2 + d);
    let (mut planes, mut sides, mut tori, mut rest, mut sum) =
        (vec![], vec![], vec![], vec![], 0.0);
    for f in done.body.faces() {
        let a = face_area(
            f,
            RelAccuracy::new(1e-11).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        sum += a;
        match f.surface() {
            Surface::Plane(_) => planes.push(a),
            Surface::Cylinder(_) => sides.push(a),
            Surface::Torus(_) => tori.push(a),
            _ => rest.push(a),
        }
    }
    planes.sort_by(f64::total_cmp);
    assert_eq!(
        (planes.len(), sides.len(), tori.len(), rest.len()),
        (2, 1, 1, 1)
    );
    close("base", planes[0], base);
    close("cut", planes[1], top);
    close("side", sides[0], side);
    close("base round", tori[0], torus);
    close("slanted round", rest[0], total - side - base - top - torus);
    close("total", sum, total);
}

#[test]
fn a_slant_cut_cylinder_grown_short_of_the_fold_matches_its_closed_forms() {
    grown(1.0);
}

#[test]
fn a_slant_cut_cylinder_grown_past_the_fold_matches_its_closed_forms() {
    for d in [1.5, 2.0, 2.5] {
        grown(d);
    }
}
