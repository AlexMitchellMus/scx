// Written for solidcorex. Apache-2.0.
//! PM1-4-e1 (solidcore #23063, #23062): a notch of 0.1 mm through a thin round on a large half
//! torus is cut. The pin's curve check read a UV trim's speed in raw (u, v) and refused the
//! boolean's result; scx has no such test, and the cut builds, valid, removing the volume the
//! quadrature of the body's profile gives.
//!
//! The half torus (centre circle 1000 across, tube 1 across, both edges of its flat face
//! rounded 0.05) is turned from its profile: `blend` of the flat face's edges on a torus is
//! refused with a structure defect, which is its own row.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::disallowed_methods
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

const BIG: f64 = 500.0;
const TUBE: f64 = 0.5;
const R: f64 = 0.05;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// The half torus with its flat face's two edges rounded: the half-disc profile rounded at
/// both corners, turned about the world z axis.
fn rounded_half_torus() -> Brep {
    let run = ((TUBE - R) * (TUBE - R) - R * R).sqrt();
    let k = TUBE / (TUBE - R);
    let at = |x: f64, y: f64| Point2::new(x, y);
    let (p0, p1) = (at(BIG - run, 0.0), at(BIG + run, 0.0));
    let (t1, t2) = (at(BIG + run * k, R * k), at(BIG - run * k, R * k));
    let (c1, c2) = (at(BIG + run, R), at(BIG - run, R));
    let segs = vec![
        Segment::line(p0, p1),
        Segment::arc(c1, p1, t1, Sense::Forward),
        Segment::arc(at(BIG, 0.0), t1, t2, Sense::Forward),
        Segment::arc(c2, t2, p0, Sense::Forward),
    ];
    let doc = Document::default();
    let region = Region::new(segs, Vec::new(), doc.resolution()).unwrap();
    scx_make::revolve(
        &region,
        &frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
        scx_make::Turn::Full,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The height of the material at radius `rho`, outer half: between the fillet circle's lower
/// branch and the tube circle (up to its tangent point) or the fillet circle's upper branch.
fn height(rho: f64) -> f64 {
    let run = ((TUBE - R) * (TUBE - R) - R * R).sqrt();
    let (c1, tx) = (BIG + run, BIG + run * TUBE / (TUBE - R));
    let d = rho - c1;
    let low = if rho <= c1 {
        0.0
    } else if d <= R {
        R - (R * R - d * d).sqrt()
    } else {
        return 0.0;
    };
    let high = if rho <= tx {
        (TUBE * TUBE - (rho - BIG) * (rho - BIG)).sqrt()
    } else {
        R + (R * R - d * d).sqrt()
    };
    (high - low).max(0.0)
}

#[test]
fn the_rounded_half_torus_has_the_volume_of_its_profile() {
    let b = rounded_half_torus();
    assert_eq!(class(&b), Class::Solid);
    // Pappus over the profile, midpoint slices of the radius
    let run = ((TUBE - R) * (TUBE - R) - R * R).sqrt();
    let (lo, hi) = (BIG - run - R, BIG + run + R);
    let n = 2_000_000;
    let h = (hi - lo) / f64::from(n);
    let want: f64 = (0..n)
        .map(|i| {
            let rho = lo + (f64::from(i) + 0.5) * h;
            2.0 * core::f64::consts::PI * rho * height(BIG + (rho - BIG).abs()) * h
        })
        .sum();
    let got = vol(&b);
    assert!((got - want).abs() / want < 1e-9, "{got} against {want}");
}

/// A cylinder of 0.1 across, axis vertical on the flat face's outer rim, from 0.1 below the
/// face to 0.25 above it, taken out: the cut is built, valid, and removes what the profile
/// quadrature over the cylinder's disc gives.
#[test]
fn a_notch_through_a_thin_round_on_a_large_half_torus_is_cut() {
    let doc = Document::default();
    let body = rounded_half_torus();
    let pin = scx_make::cylinder(
        &frame([BIG + TUBE, 0.0, -0.1], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        mm(R),
        mm(0.35),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let cut = with_cx(|cx| boolean(&body, &pin, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    assert_eq!(class(&cut), Class::Solid);
    let (cx, n) = (BIG + TUBE, 3000);
    let dx = 2.0 * R / f64::from(n);
    let mut want = 0.0;
    for i in 0..n {
        let x = cx - R + (f64::from(i) + 0.5) * dx;
        for j in 0..n {
            let y = -R + (f64::from(j) + 0.5) * dx;
            if (x - cx) * (x - cx) + y * y <= R * R {
                want += height((x * x + y * y).sqrt()).min(0.25) * dx * dx;
            }
        }
    }
    let removed = vol(&body) - vol(&cut);
    assert!(
        (removed - want).abs() / want < 1e-4,
        "{removed} against {want}"
    );
}
