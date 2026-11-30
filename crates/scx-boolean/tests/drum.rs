// Written for solidcorex. Apache-2.0.
//! A drum: a cylinder with a centre bore and eight radial holes at mid-height, cut by
//! successive subtraction (BO30, research 75), judged by its volume.
//!
//! With outer radius `R`, height `h`, bore `b` and holes of radius `a` (no two touching),
//! the drum is the annulus `pi (R^2 - b^2) h` less eight times a hole's share of it. A hole
//! along `x` meets the annulus over its disc `y^2 + z^2 <= a^2`, from `sqrt(b^2 - y^2)`
//! (through) or from its flat end at `s` (blind) out to `sqrt(R^2 - y^2)`. With
//! `y = a sin t` the share is `integral 2 a^2 cos^2 t (sqrt(R^2 - a^2 sin^2 t) - in) dt`
//! over a half turn: half the same integral over a whole turn of an analytic periodic
//! integrand, which the trapezoid rule gives to rounding.
//!
//! Each hole's seam is set at an angle about its axis and the holes at a phase from the
//! drum's seam. Before BO30 a section loop that crossed the drum's (or bore's) seam twice
//! and the hole's once, at three different points, was left open and refused as
//! `Defect(LooseSection)`: every seam angle but the one through the drum's seam point.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{PI, TAU};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::cylinder;

/// A drum's sizes and how its holes sit.
#[derive(Clone, Copy, Debug)]
struct Drum {
    /// Outer radius.
    r: f64,
    /// Height.
    h: f64,
    /// Bore radius.
    bore: f64,
    /// Hole radius.
    hole: f64,
    /// A blind hole's depth from the outside; `None` for holes through into the bore.
    depth: Option<f64>,
    /// The first hole's angle from the drum's seam, in degrees.
    phase: f64,
    /// Each hole's seam, in degrees about its axis from the drum's axis.
    seam: f64,
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn cyl(f: &Frame, r: f64, h: f64) -> Brep {
    let doc = Document::default();
    cylinder(f, Length::from_mm(r), Length::from_mm(h), &doc)
        .unwrap()
        .body
}

/// `a - b` under the README's budget; the last cut's body checked against the contract
/// (whose cost grows with the body, about a second a cut in release by the eighth hole).
fn subtract(a: &Brep, b: &Brep, what: &str, last: bool) -> Brep {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let settings = Settings::new().with_budget(1_000_000_000);
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, BooleanOp::Subtract, &mut cx)
        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
        .body;
    if last {
        scx_check::contract(&body, &mut cx, Contacts::Refused)
            .unwrap_or_else(|e| panic!("{what}: contract {e:?}"));
    }
    body
}

/// The drum, bore first, then the holes one at a time.
fn build(d: Drum) -> Brep {
    let up = [0.0, 0.0, 1.0];
    let outer = cyl(&frame([0.0; 3], up, [1.0, 0.0, 0.0]), d.r, d.h);
    let bore = cyl(
        &frame([0.0, 0.0, -1.0], up, [1.0, 0.0, 0.0]),
        d.bore,
        d.h + 2.0,
    );
    let mut body = subtract(&outer, &bore, &format!("{d:?} bore"), false);
    // A through hole starts inside the bore; every hole ends outside the drum.
    let start = d.depth.map_or(0.5 * d.bore, |k| d.r - k);
    let (ss, cs) = (sin(d.seam.to_radians()), cos(d.seam.to_radians()));
    for k in 0..8_u8 {
        let t = f64::from(k) * PI / 4.0 + d.phase.to_radians();
        let (s, c) = (sin(t), cos(t));
        let f = frame(
            [start * c, start * s, 0.5 * d.h],
            [c, s, 0.0],
            [-s * ss, c * ss, cs],
        );
        let hole = cyl(&f, d.hole, d.r + 5.0 - start);
        body = subtract(&body, &hole, &format!("{d:?} hole {k}"), k == 7);
    }
    body
}

/// The drum's volume by the integral in the module note (256 trapezoid nodes).
fn truth(d: Drum) -> f64 {
    let (r, b, a) = (d.r, d.bore, d.hole);
    let n = 256_u32;
    let share = (0..n)
        .map(|i| {
            let t = TAU * f64::from(i) / f64::from(n);
            let y = a * sin(t);
            let inner = d.depth.map_or_else(|| (b * b - y * y).sqrt(), |k| r - k);
            2.0 * a * a * cos(t) * cos(t) * ((r * r - y * y).sqrt() - inner)
        })
        .sum::<f64>()
        * PI
        / f64::from(n);
    PI * (r * r - b * b) * d.h - 8.0 * share
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn check(d: Drum) {
    let (got, want) = (volume(&build(d)), truth(d));
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "{d:?}: volume {got} against {want}"
    );
}

const DRUM: Drum = Drum {
    r: 30.0,
    h: 20.0,
    bore: 8.0,
    hole: 3.0,
    depth: None,
    phase: 0.0,
    seam: 0.0,
};

/// A smaller drum, its holes off the drum's seam.
const OTHER: Drum = Drum {
    r: 26.0,
    h: 17.0,
    bore: 7.0,
    hole: 2.5,
    depth: None,
    phase: 10.0,
    seam: 0.0,
};

/// Seam 0 puts the hole's seam on the drum's at the section and always built; 90 and 137
/// were refused on the outer wall, `OTHER`'s phase on the bore as well.
#[test]
fn a_drum_with_radial_through_holes_is_its_closed_form() {
    for d in [
        Drum { seam: 90.0, ..DRUM },
        Drum {
            seam: 137.0,
            ..OTHER
        },
    ] {
        check(d);
    }
}

#[test]
fn a_drum_with_blind_radial_holes_is_its_closed_form() {
    check(Drum {
        depth: Some(12.0),
        seam: 90.0,
        ..DRUM
    });
}
