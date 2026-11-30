// Written for solidcorex. Apache-2.0.
//! `offset_faces` with `Join::Round` on edges that are neither lines nor circles (research
//! 80 `OF4n`): a cylinder and a cone frustum, each cut by a tilted plane, whose top rim is
//! an ellipse. Every result passes the check as `Class::Solid` and repeats its bytes and work
//! on a second run.
//!
//! **Steiner** (convex bodies): the rounded offset by `d` is the Minkowski sum with a ball,
//! of volume `V + S d + M d^2 + (4/3) pi d^3`, `S` the area and `M` the integral of the mean
//! curvature over the faces plus, over the edges, length times exterior angle over 2. For a
//! frustum of radius `r0 - k z` (axis `z`, `0 <= z`) under the plane
//! `z = h + y tan(alpha)`, in the angle `phi` about the axis (`s = sin phi`, `t = tan alpha`,
//! `beta = atan k`):
//!
//! - the rim height is `z(phi) = (h + r0 s t) / (1 + k s t)`, its radius `rho = r0 - k z`;
//! - `S` is the base `pi r0^2`, the side `(1 / cos beta) ∫ (r0 z - k z^2 / 2)` and the top
//!   `(1 / (2 cos alpha)) ∫ rho^2`;
//! - `V = (1 / 3) ∫ p.n dA` over the boundary: 0 on the base, `h cos alpha` times the top's
//!   area, `r0 cos beta` times the side's;
//! - `M` is the side's `(1 / 2) ∫ z` (its mean curvature `cos beta / (2 rho)`), the base
//!   rim's `pi r0 acos(-sin beta)` and the top rim's `(1 / 2) ∫ acos(n_top . n_side) |P'|`.
//!
//! The integrands are smooth and periodic in `phi`, so the midpoint rule converges
//! geometrically: 4096 points hold every sum to rounding.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::expect_used
)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, Offset, OffsetError, offset_faces};
use scx_surface::Surface;

/// The cut plane's height on the axis.
const H: f64 = 10.0;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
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

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

fn round(b: &Brep, d: f64) -> Result<Done<Offset>, OffsetError> {
    let asks: Vec<(FaceId, Length)> = b.faces().map(|f| (f.id(), mm(d))).collect();
    with_cx(|cx| offset_faces(b, &asks, Join::Round, cx))
}

/// A frustum of radii `r0` (at `z = 0`) and `r0 - 20 k` (at `z = 20`) less everything over
/// the plane through `(0, 0, H)` tilted by `alpha` about `x`.
fn cut_frustum(r0: f64, k: f64, alpha: f64) -> Brep {
    let d = Document::default();
    let plain = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let body = if k == 0.0 {
        scx_make::cylinder(&plain, mm(r0), mm(20.0), &d)
            .unwrap()
            .body
    } else {
        scx_make::cone(&plain, [mm(r0), mm(r0 - 20.0 * k)], mm(20.0), &d)
            .unwrap()
            .body
    };
    let n = Vec3::new(0.0, -fmath::sin(alpha), fmath::cos(alpha));
    let x = Vec3::new(1.0, 0.0, 0.0);
    let y = Vec3::new(0.0, fmath::cos(alpha), fmath::sin(alpha));
    let o = Point3::new(0.0, 0.0, H) - x * 20.0 - y * 20.0;
    let block = scx_make::block(
        &Frame::new(o, n, x).unwrap(),
        [mm(40.0), mm(40.0), mm(40.0)],
        &d,
    )
    .unwrap()
    .body;
    with_cx(|cx| {
        scx_boolean::boolean(&body, &block, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body
    })
}

/// The cut frustum's volume, area and mean-curvature integral (module docs).
fn steiner_terms(r0: f64, k: f64, alpha: f64) -> [f64; 3] {
    let (t, cb) = (fmath::tan(alpha), 1.0 / fmath::hypot(k, 1.0));
    let sb = k * cb;
    let n = 4096;
    let dphi = 2.0 * PI / f64::from(n);
    let (mut side, mut top, mut mean) = (0.0, 0.0, 0.0);
    for i in 0..n {
        let phi = (f64::from(i) + 0.5) * dphi;
        let (s, c) = fmath::sin_cos(phi);
        let q = 1.0 + k * s * t;
        let z = (H + r0 * s * t) / q;
        let rho = r0 - k * z;
        let dz = t * c * (r0 - H * k) / (q * q);
        let drho = -k * dz;
        let tangent = Vec3::new(drho * c - rho * s, drho * s + rho * c, dz);
        let cos_angle = -fmath::sin(alpha) * cb * s + fmath::cos(alpha) * sb;
        side += (r0 * z - 0.5 * k * z * z) / cb * dphi;
        top += 0.5 * rho * rho / fmath::cos(alpha) * dphi;
        mean += (0.5 * z + 0.5 * fmath::acos(cos_angle) * tangent.length()) * dphi;
    }
    let base = PI * r0 * r0;
    let v = (H * fmath::cos(alpha) * top + r0 * cb * side) / 3.0;
    let m = mean + PI * r0 * fmath::acos(-sb);
    [v, base + side + top, m]
}

/// Rounds the cut frustum by `d` and holds it to Steiner's volume, the check, a blend face
/// along its rim and a second run's bytes and work.
fn rounds_to_steiner(r0: f64, k: f64, alpha: f64, d: f64) {
    let body = cut_frustum(r0, k, alpha);
    let ellipse = body.edges().any(|e| {
        matches!(
            &e.geometry().shape,
            EdgeShape::Curve {
                curve: Curve::Ellipse(_),
                ..
            }
        )
    });
    assert!(ellipse, "the cut rim is an ellipse");
    let [v, s, m] = steiner_terms(r0, k, alpha);
    close(vol(&body), v);
    let done = round(&body, d).unwrap();
    close(
        vol(&done.body),
        v + s * d + m * d * d + 4.0 / 3.0 * PI * d * d * d,
    );
    assert_eq!(
        with_cx(|cx| scx_check::check(&done.body, cx, Scope::Import)
            .unwrap()
            .class),
        Class::Solid
    );
    let blends = done
        .body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Procedural(_)))
        .count();
    assert_eq!(blends, 1, "one tube along the cut rim");
    let again = round(&body, d).unwrap();
    assert_eq!(
        scx_record::encode(&done.body).unwrap(),
        scx_record::encode(&again.body).unwrap()
    );
    assert_eq!(done.report.work, again.report.work);
}

#[test]
fn a_cut_cylinder_rounds_to_its_steiner_volume() {
    rounds_to_steiner(5.0, 0.0, 0.35, 1.0);
}

#[test]
fn a_steeply_cut_cylinder_rounds_to_its_steiner_volume() {
    rounds_to_steiner(5.0, 0.0, 0.8, 0.5);
}

/// The cone's top face has one closed rail for its loop; proving its region signed reads
/// the rail's derivative over a cut that lands a few ulps from a knot (the hull's tight
/// derivative there, research 80 "`OF4n` as built").
#[test]
fn a_cut_cone_rounds_to_its_steiner_volume() {
    rounds_to_steiner(6.0, 0.15, 0.4, 1.0);
}

/// A cylinder of radius 5 cut at 45 degrees grown by 2 makes a blend face whose `u`
/// reverses near the ellipse's major end (research 80 `OF14`): its area counts the fold
/// while the volume cancels it, so the body is refused by name. By 1 the same body is
/// sound and builds, and the refusal names the blend face.
#[test]
fn a_blend_face_that_folds_is_refused_by_name() {
    let body = cut_frustum(5.0, 0.0, PI / 4.0);
    let Err(OffsetError::Fold { face, at }) = round(&body, 2.0) else {
        panic!("the grown cylinder must refuse as a fold");
    };
    assert!(at.x.is_finite() && at.y.is_finite(), "{face:?} {at:?}");
    assert_eq!(OffsetError::Fold { face, at }.name(), "offset_blend_fold");
    rounds_to_steiner(5.0, 0.0, PI / 4.0, 1.0);
}
