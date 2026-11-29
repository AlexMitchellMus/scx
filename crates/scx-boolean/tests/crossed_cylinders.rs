// Written for solidcorex. Apache-2.0.
//! Two equal cylinders whose axes cross at right angles (the Steinmetz solid), judged by
//! closed forms; and the neighbours (unequal radii, offset axes), whose sections are no
//! conic and are refused as an unsupported pair.
//!
//! The common part of two cylinders of radius `r` with axes along `x` and `y` is the
//! points with `y^2 + z^2 <= r^2` and `x^2 + z^2 <= r^2`: its slice at height `z` is a
//! square of side `2 sqrt(r^2 - z^2)`, so its volume is `16 r^3 / 3`. Its boundary is the
//! two cylinders' pieces inside each other, `8 r^2` each (the piece of `x^2 + z^2 = r^2`
//! over `|y| <= sqrt(r^2 - z^2)`, `z = r sin t`: `4 r^2 integral cos t dt` over a half
//! turn, twice). The sections are two ellipses crossing at two points, where the surfaces
//! are tangent: each face gets a vertex of four edges there.
//!
//! With length `L` each: the union has volume `2 pi r^2 L - 16 r^3 / 3` and area
//! `2 (2 pi r L + 2 pi r^2) - 16 r^2`; `a - b` has volume `pi r^2 L - 16 r^3 / 3` and
//! the area of `a` (`a` loses `8 r^2` of its wall, `b` gives `8 r^2` back).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanError, BooleanOp, BooleanUnsupported, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::cylinder;

/// The cylinders' length.
const L: f64 = 6.0;

/// The ways to give each cylinder's frame its x direction (the seam's place): `a`'s, then
/// `b`'s. The seams then cross the sections, run through the tangent points, or miss them.
const HINTS: [([f64; 3], [f64; 3]); 4] = [
    ([0.0, 0.0, 1.0], [0.0, 0.0, 1.0]),
    ([0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
    ([0.0, 0.6, 0.8], [0.8, 0.0, 0.6]),
    ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
];

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// `a` of radius `ra` along `x` and `b` of radius `rb` along `y`, both centred at the
/// origin but `b` raised by `d` along `z`.
fn pair(ra: f64, rb: f64, d: f64, (xa, xb): ([f64; 3], [f64; 3])) -> (Brep, Brep) {
    let doc = Document::default();
    let half = L / 2.0;
    let a = frame([-half, 0.0, 0.0], [1.0, 0.0, 0.0], xa);
    let b = frame([0.0, -half, d], [0.0, 1.0, 0.0], xb);
    let mm = Length::from_mm;
    (
        cylinder(&a, mm(ra), mm(L), &doc).unwrap().body,
        cylinder(&b, mm(rb), mm(L), &doc).unwrap().body,
    )
}

fn try_run(a: &Brep, b: &Brep, op: BooleanOp) -> Result<Brep, BooleanError> {
    let doc = Document::default();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, op, &mut cx)?.body;
    scx_check::contract(&body, &cx, Contacts::Refused)
        .unwrap_or_else(|e| panic!("{op:?}: contract {e:?}"));
    Ok(body)
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    try_run(a, b, op).unwrap_or_else(|e| panic!("{op:?}: {e:?}"))
}

fn acc() -> RelAccuracy {
    RelAccuracy::new(1e-10).unwrap()
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        acc(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn area(b: &Brep) -> f64 {
    scx_mass::area(
        b,
        acc(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn near(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-7 * want,
        "{what}: {got} against {want}"
    );
}

/// The three Booleans of equal cylinders of radius `r` against the closed forms.
fn steinmetz(r: f64) {
    let common = 16.0 * r * r * r / 3.0;
    let can = (PI * r * r * L, 2.0 * PI * r * L + 2.0 * PI * r * r);
    for (k, hint) in HINTS.into_iter().enumerate() {
        let (a, b) = pair(r, r, 0.0, hint);
        let what = |op: &str| format!("r {r} hint {k} {op}");
        let i = run(&a, &b, BooleanOp::Intersect);
        near(volume(&i), common, &what("intersect volume"));
        near(area(&i), 16.0 * r * r, &what("intersect area"));
        assert_eq!(i.vertices().len(), 2, "{}", what("intersect vertices"));
        let u = run(&a, &b, BooleanOp::Union);
        near(volume(&u), 2.0 * can.0 - common, &what("union volume"));
        near(area(&u), 2.0 * can.1 - 16.0 * r * r, &what("union area"));
        let s = run(&a, &b, BooleanOp::Subtract);
        near(volume(&s), can.0 - common, &what("subtract volume"));
        near(area(&s), can.1, &what("subtract area"));
    }
}

#[test]
fn equal_cylinders_crossed_at_right_angles() {
    steinmetz(1.0);
}

#[test]
fn equal_cylinders_of_another_radius() {
    steinmetz(1.7);
}

/// The same Booleans twice give the same bodies: counts, volume and area to the bit.
#[test]
fn crossed_cylinders_are_deterministic() {
    let (a, b) = pair(1.0, 1.0, 0.0, HINTS[2]);
    for op in [BooleanOp::Union, BooleanOp::Subtract, BooleanOp::Intersect] {
        let (p, q) = (run(&a, &b, op), run(&a, &b, op));
        assert_eq!(
            (p.faces().len(), p.edges().len(), p.vertices().len()),
            (q.faces().len(), q.edges().len(), q.vertices().len())
        );
        assert_eq!(volume(&p).to_bits(), volume(&q).to_bits());
        assert_eq!(area(&p).to_bits(), area(&q).to_bits());
    }
}

/// Unequal radii, or axes that miss each other: the section is a quartic, no conic, and
/// the pair is refused as unsupported (it waits for a marched section), never a wrong body.
#[test]
fn the_neighbours_are_refused_as_unsupported() {
    for (ra, rb, d) in [(1.0, 0.7, 0.0), (1.0, 0.99, 0.0), (1.0, 0.5, 0.3), (1.0, 1.0, 0.3)] {
        let (a, b) = pair(ra, rb, d, HINTS[0]);
        for op in [BooleanOp::Union, BooleanOp::Subtract, BooleanOp::Intersect] {
            let e = try_run(&a, &b, op).map(|_| ()).unwrap_err();
            assert!(
                matches!(
                    e,
                    BooleanError::Unsupported(BooleanUnsupported::SsiPair { .. })
                ),
                "{ra}/{rb} d {d} {op:?}: {e:?}"
            );
        }
    }
}
