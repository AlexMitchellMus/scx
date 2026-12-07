// Written for solidcorex. Apache-2.0.
//! Row `PF970`: an M8 thread's crest on a shank, across where the shank runs out (the
//! conformance case `thread-runout-m8-on-the-shank`).
//!
//! `a` is the shank turned about the z axis: radius 4 up to `z = 7.5`, a cone down to the
//! runout radius `3.3234...` at `z = 10.625`, and that radius up to `z = 18.125`. `b` is a
//! trapezoid thread (root `3.1984...`, crest 4, pitch 1.25) screwed 9.5 turns about the same
//! axis, cut to the cylinder of radius 5 from `z = 6.25` to `15.625`. The thread's crest lies
//! on the shank's radius 4 for its first turn and stands clear of the runout above.
//!
//! The thread's walls go round about 7.7 turns inside one face, so the point-in-face test
//! lifts a point by more than eight periods (it refused past eight, `PointInFace`). Past
//! that, the flank's sections with the shank met at the cone's seam 7e-8 apart in the flank's
//! uv (one arc's end solved on the seam, its neighbour's not), so their pcurves would not
//! join and the flank's were fitted over 7.7 turns (over 20 minutes); and the crest's piece
//! merged with the shank's cylinder lost the cylinder's seam (`Winds`).
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::TAU;

use scx_boolean::{BooleanOp, boolean, boolean_with};
use scx_brep::Brep;
use scx_brep::Document;
use scx_brep::op::{PlainCx, Scratch};
use scx_make::{Screw, ScrewAxis, Turn, Walls, cylinder, revolve, screw};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

/// The radius the shank runs out to.
const RUNOUT: f64 = 3.323_417_653_293_407_4;
/// The thread's root radius.
const ROOT: f64 = 3.198_417_653_293_407_4;

/// The plane the profiles are drawn in: x the radius, y the height (the z axis).
fn meridian() -> Frame {
    Frame::new(Point3::ORIGIN, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap()
}

fn closed(points: &[(f64, f64)]) -> Region {
    let p: Vec<Point2> = points.iter().map(|&(x, y)| Point2::new(x, y)).collect();
    let segs = p
        .iter()
        .zip(p.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    Region::new(segs, vec![], Document::default().resolution()).unwrap()
}

fn shank() -> Brep {
    let region = closed(&[
        (0.0, 0.0),
        (4.0, 0.0),
        (4.0, 7.5),
        (RUNOUT, 10.625),
        (RUNOUT, 18.125),
        (0.0, 18.125),
    ]);
    let doc = Document::default();
    revolve(
        &region,
        &meridian(),
        Turn::Full,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

fn thread() -> Brep {
    let region = closed(&[
        (ROOT, 4.459_081_216_351_297),
        (4.0, 4.921_875),
        (4.0, 5.078_125),
        (ROOT, 5.540_918_783_648_703),
    ]);
    let rise = 0.198_943_678_864_869_2;
    let motion = Screw {
        pitch: rise * TAU,
        turns: 59.690_260_418_206_07 / TAU,
        law: vec![],
        walls: Walls::Joined,
    };
    let doc = Document::default();
    let plane = meridian();
    let made = screw(
        &region,
        &plane,
        ScrewAxis::of(&plane),
        &motion,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let f = Frame::new(Point3::new(0.0, 0.0, 6.25), Vec3::Z, Vec3::X).unwrap();
    let can = cylinder(
        &f,
        Length::from_mm(5.0),
        Length::from_mm(9.375),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    // The screw's own same-surface splits merge in this cut, both operands being made here
    // (`PF1686`); the screw makes none once `PF1713` lands.
    let doc = Document::default();
    let across = scx_brep::op::MergeFaces::AcrossOperandEdges;
    boolean_with(
        &made,
        &can,
        BooleanOp::Intersect,
        across,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap_or_else(|e| panic!("Intersect: {e:?}"))
    .body
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    boolean(a, b, op, &mut PlainCx::new().cx(&doc))
        .unwrap_or_else(|e| panic!("{op:?}: {e:?}"))
        .body
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("{e:?}"))
    .value
}

/// The thread's profile: its width along the axis at radius `r`, from the root's to the crest's.
fn width(r: f64) -> f64 {
    let (root, crest) = (
        5.540_918_783_648_703 - 4.459_081_216_351_297,
        5.078_125 - 4.921_875,
    );
    root + (crest - root) * (r - ROOT) / (4.0 - ROOT)
}

/// `\int_ROOT^r s w(s) ds`, exactly (`w` is linear in `s`).
fn moment(r: f64) -> f64 {
    let (w0, slope) = (width(ROOT), (width(4.0) - width(ROOT)) / (4.0 - ROOT));
    let at = |s: f64| (w0 - slope * ROOT) * s * s / 2.0 + slope * s * s * s / 3.0;
    at(r) - at(ROOT)
}

/// The volume of the cut thread inside the axisymmetric solid of radius `radius(z)` (the whole
/// thread where it is at least the crest), from `z = 6.25` to `15.625`. Every height there is
/// inside the thread's 9.5 turns, so at radius `r` the thread fills `w(r) / pitch` of each
/// circle, and the volume is `2 pi / pitch` times the integral over `z` of the moment up to
/// `radius(z)`, closed on each straight piece of the radius by four-point Gauss (exact for the
/// cubic moment of a linear radius).
fn thread_inside(radius: impl Fn(f64) -> f64) -> f64 {
    let gauss = [
        (0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
        (0.861_136_311_594_052_6, 0.347_854_845_137_453_9),
    ];
    let pieces = [(6.25, 7.5), (7.5, 10.625), (10.625, 15.625)];
    let integral: f64 = pieces
        .iter()
        .map(|&(z0, z1)| {
            let (mid, half) = (0.5 * (z0 + z1), 0.5 * (z1 - z0));
            gauss
                .iter()
                .map(|&(x, w)| {
                    let m = |z: f64| moment(radius(z).min(4.0));
                    half * w * (m(mid - half * x) + m(mid + half * x))
                })
                .sum::<f64>()
        })
        .sum();
    TAU / 1.25 * integral
}

/// The shank's radius at height `z`.
fn shank_radius(z: f64) -> f64 {
    if z <= 7.5 {
        4.0
    } else if z <= 10.625 {
        4.0 + (RUNOUT - 4.0) * (z - 7.5) / 3.125
    } else {
        RUNOUT
    }
}

/// The cut thread holds 7.5 turns of its profile: `2 pi / pitch` times the profile's moment
/// about the axis, times the can's height: 81.8268... (the pin's 81.82685118678928).
#[test]
fn the_thread_cut_to_its_can_holds_the_closed_form_volume() {
    let b = thread();
    let v = volume(&b);
    let truth = thread_inside(|_| 4.0);
    assert!((truth - TAU / 1.25 * moment(4.0) * 9.375).abs() <= 1e-12 * truth);
    assert!((v - truth).abs() <= 1e-9 * truth, "{v} against {truth}");
}

/// The shank with the thread on it. The common part is the thread inside the shank's radius
/// (the whole thread below the runout's cone, its root part above), and the union adds the
/// rest of the thread to the shank: both against their closed forms, the common 40.3236...
/// and the union 810.7468... (the pin's 40.32361209797782 and 810.7468447355989).
#[test]
fn the_shank_with_its_thread_adds_the_thread_outside_it() {
    let (a, b) = (shank(), thread());
    let union = run(&a, &b, BooleanOp::Union);
    let common = run(&a, &b, BooleanOp::Intersect);
    let pi = core::f64::consts::PI;
    let va = pi * 16.0 * 7.5
        + pi * 3.125 / 3.0 * (16.0 + 4.0 * RUNOUT + RUNOUT * RUNOUT)
        + pi * RUNOUT * RUNOUT * 7.5;
    let (vb, vc) = (thread_inside(|_| 4.0), thread_inside(shank_radius));
    let (u, c) = (volume(&union), volume(&common));
    assert!((volume(&a) - va).abs() <= 1e-9 * va);
    assert!((c - vc).abs() <= 1e-9 * vb, "common {c} against {vc}");
    let vu = va + vb - vc;
    assert!((u - vu).abs() <= 1e-9 * va, "union {u} against {vu}");
}

/// Each operand less the other: the shank less the thread is the shank less the common, and
/// the thread less the shank is the part standing out of the runout.
#[test]
fn the_shank_and_the_thread_less_each_other() {
    let (a, b) = (shank(), thread());
    let (vb, vc) = (thread_inside(|_| 4.0), thread_inside(shank_radius));
    let va = volume(&a);
    let a_less_b = volume(&run(&a, &b, BooleanOp::Subtract));
    let b_less_a = volume(&run(&b, &a, BooleanOp::Subtract));
    assert!(
        (a_less_b - (va - vc)).abs() <= 1e-9 * va,
        "{a_less_b} against {}",
        va - vc
    );
    assert!(
        (b_less_a - (vb - vc)).abs() <= 1e-9 * vb,
        "{b_less_a} against {}",
        vb - vc
    );
}
