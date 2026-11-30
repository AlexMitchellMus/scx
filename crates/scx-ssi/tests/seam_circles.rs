// Written for solidcorex. Apache-2.0.
//! A plane cuts a sphere in a small circle whatever its place against the sphere's seam
//! (TP-surface-c, research 81 §21; 83 §5): across the seam twice, starting on it, or nowhere
//! near it. In every case the pieces together are one turn of a circle of the closed-form
//! radius, on the sphere and on the plane; the pcurve is continuous (a crossing of the seam is
//! not a jump), lifts back to the curve, and its `u` (a period is 1) comes back to where it
//! started when the circle crosses the seam and returns, runs exactly one period when the
//! circle encloses the axis, and stays between the seam and the opposite meridian (`0 < u <
//! 1/2`) when the circle is wholly on one side. Closed forms only; no pin number is read.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

mod common;

use core::f64::consts::{PI, TAU};

use common::*;
use scx_num::frame::Sense;
use scx_num::units::{Length, Resolution};
use scx_ssi::analytic::{self, Intersection};
use scx_surface::{Surface, pcurve_of};

const R: f64 = 5.0;

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-8)).unwrap()
}

/// The circle the plane with unit `normal` at `offset` from the sphere's centre cuts: its
/// pieces, with `(turn, lo, hi, net)` the parameter turn, the least and greatest `u` of its
/// pcurve and the net change of `u` along it (steps of one sign, checked).
fn circle_of(normal: [f64; 3], x: [f64; 3], offset: f64) -> (f64, f64, f64, f64) {
    let s = sphere(world(), R, Sense::Forward, TURN, [-PI / 2.0, PI / 2.0]);
    let n = v(normal[0], normal[1], normal[2]);
    let pl = plane_side(
        frame(p(0.0, 0.0, 0.0) + n * offset, n, v(x[0], x[1], x[2])),
        [-50.0, 50.0],
        [-50.0, 50.0],
    );
    let Surface::Plane(plane) = &pl.surface else {
        unreachable!()
    };
    let got = analytic::section_by_plane(&s.surface, &s.extent, plane, &pl.extent, res());
    let Some(Intersection::Pieces { curves, points }) = got.as_solved() else {
        panic!("not pieces: {got:?}")
    };
    assert!(points.is_empty(), "{points:?}");
    let radius = (R * R - offset * offset).sqrt();
    let mut turn = 0.0;
    let mut net = 0.0;
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for piece in curves {
        turn += piece.span.length();
        let pc = pcurve_of(&piece.curve, &s.surface, piece.span, res()).unwrap();
        let mut last = pc.point(piece.span.min());
        let first = last.x;
        for i in 0..=400 {
            let t = piece.span.min() + piece.span.length() * f64::from(i) / 400.0;
            let q = piece.curve.point(t);
            assert!(
                ((q - p(0.0, 0.0, 0.0)).length() - R).abs() < 1e-9,
                "on the sphere"
            );
            assert!(
                ((q - p(0.0, 0.0, 0.0)).dot(n) - offset).abs() < 1e-9,
                "on the plane"
            );
            let centre = p(0.0, 0.0, 0.0) + n * offset;
            assert!(
                ((q - centre).length() - radius).abs() < 1e-9,
                "radius {radius}"
            );
            let uv = pc.point(t);
            assert!(
                (uv.x - last.x).abs() < 0.2,
                "no jump of u at {t}: {last:?} {uv:?}"
            );
            assert!((s.surface.point(uv) - q).length() < 1e-8, "lifts at {t}");
            lo = lo.min(uv.x);
            hi = hi.max(uv.x);
            last = uv;
        }
        net += last.x - first;
    }
    (turn, lo, hi, net)
}

/// The plane `x = 1` cuts the sphere in a circle that crosses the seam (the half plane
/// `y = 0, x > 0`) twice, at `z = +-sqrt(R^2 - 1)`, and does not enclose the axis: `u` goes
/// either side of 0 and comes back, with no net turn.
#[test]
fn a_small_circle_across_the_seam_twice_is_one_turn_and_u_comes_back() {
    let (turn, lo, hi, net) = circle_of([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], 1.0);
    assert!((turn - TAU).abs() < 1e-9, "{turn}");
    assert!(lo < -0.1 && hi > 0.1, "u crosses 0 both ways: {lo} to {hi}");
    assert!(net.abs() < 1e-9, "net {net}");
}

/// The plane `z = 2` cuts the sphere in a circle about the axis that starts on the seam (at
/// `x = sqrt(21)`): it is one turn, given once, and `u` changes by exactly one period.
#[test]
fn a_small_circle_starting_on_the_seam_is_one_turn_given_once() {
    let (turn, _, _, net) = circle_of([0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 2.0);
    assert!((turn - TAU).abs() < 1e-9, "{turn}");
    assert!((net.abs() - 1.0).abs() < 1e-9, "net {net}");
}

/// The plane `y = 1` cuts the sphere in a circle on the side away from the seam: one turn, and
/// the whole circle lies between the seam and the opposite meridian, `0 < u < 1/2`.
#[test]
fn a_small_circle_away_from_the_seam_is_one_turn_between_the_meridians() {
    let (turn, lo, hi, net) = circle_of([0.0, 1.0, 0.0], [0.0, 0.0, 1.0], 1.0);
    assert!((turn - TAU).abs() < 1e-9, "{turn}");
    assert!(lo > 0.0 && hi < 0.5, "u stays in (0, 1/2): {lo} to {hi}");
    assert!(net.abs() < 1e-9, "net {net}");
}
