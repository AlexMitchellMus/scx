// Written for solidcorex. Apache-2.0.
//! Cuts of a body by a tool that meets only a ridge inside one of its faces, or is clear of it
//! (PF10912). The Boolean built them; the body's box ended below the ridge, so a caller that asks
//! the two boxes first took the tool as clear, and the cut was lost without an error. Each cut
//! that meets the ridge asks the box as such a caller does.
//!
//! Truth: the tent stands `h (1 - |s|)` high, `h = 1 - t^2`, at `(5 + 5 t, 5 + 5 s)`. What it holds
//! above the height `c` is `25 (h - c)^2 / h` for a unit of `t`, over `|t| < T = sqrt(1 - c)`:
//! `25 (2 T - 2 T^3 / 3 - 4 c T + 2 c^2 atanh T)`.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]
// The integral the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::{MassSpec, RelAccuracy};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_testkit::bodies::net_lid;

/// The solid under parabolas along `x`, each `z` of a pair `[v, z]` its middle control point, ruled
/// from one to the next, the net's lines evenly spaced over the 10 x 10 square.
fn ruled(lines: &[[f64; 2]]) -> Brep {
    let doc = Document::default();
    let smooth = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let mut knots = vec![0.0];
    knots.extend(lines.iter().map(|l| l[0]));
    knots.push(1.0);
    let creased = KnotVector::new(1, knots).unwrap();
    let step = 10.0 / (lines.len() - 1) as f64;
    let mut rows = Vec::new();
    for i in 0..3 {
        for (j, &[_, z]) in lines.iter().enumerate() {
            let z = if i == 1 { z } else { 0.0 };
            rows.push([5.0 * f64::from(i), step * j as f64, z]);
        }
    }
    let net = Net::new(3, lines.len(), rows).unwrap();
    let net = NurbsSurface::new(smooth, creased, net, None).unwrap();
    let whole = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let floor = Frame::new(Point3::ORIGIN, -Vec3::Z, Vec3::X).unwrap();
    let (draft, _) = net_lid(&net, &whole, Some(floor), &doc).unwrap();
    draft.finish(&doc).unwrap().0
}

/// The tent over the 10 x 10 square, 1 high, its ridge at the knot `at` of `v`.
fn tent(at: f64) -> Brep {
    ruled(&[[0.0, 0.0], [at, 2.0], [1.0, 0.0]])
}

/// The top of the body's box.
fn top(b: &Brep, proofs: Proofs) -> f64 {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let held = scx_bodyq::tight_body_box(b, &mut cx).unwrap();
    held.max().z
}

/// The box from `lo` to `hi`.
fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let size = [0, 1, 2].map(|k| Length::from_mm(hi[k] - lo[k]));
    let at = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    scx_testkit::bodies::made::block(&at, size, &Document::default())
        .unwrap()
        .body
}

fn cut(a: &Brep, b: &Brep, proofs: Proofs) -> Brep {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Subtract, &mut cx).unwrap().body
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-6).unwrap());
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    scx_mass::mass(b, &spec, &mut Scratch::new(), &mut budget, &stop)
        .unwrap()
        .volume
}

#[test]
fn a_cut_that_meets_only_the_ridge_takes_the_top_off() {
    let c: f64 = 0.9;
    let t = (1.0 - c).sqrt();
    let above = 25.0 * (2.0 * t - 2.0 * t.powi(3) / 3.0 - 4.0 * c * t + 2.0 * c * c * t.atanh());
    let tool = block([3.0, 4.0, c], [7.0, 6.0, 2.0]);
    for at in [0.25, 0.3, 0.5] {
        let body = tent(at);
        let whole = volume(&body);
        // `50 (1 - t^2) / 2` for a unit of `t`: `25 (2 - 2 / 3)`
        assert!((whole - 100.0 / 3.0).abs() < 1e-4, "ridge at {at}: {whole}");
        for proofs in [Proofs::Prove, Proofs::Sample] {
            assert!(top(&body, proofs) >= 1.0, "ridge at {at}");
            let left = cut(&body, &tool, proofs);
            let gone = whole - volume(&left);
            assert!(
                (gone - above).abs() < 1e-4,
                "ridge at {at}: {gone} for {above}"
            );
            assert_eq!(left.faces().count(), 3, "ridge at {at}");
        }
    }
}

#[test]
fn a_tool_clear_of_the_ridge_takes_nothing() {
    let tool = block([3.0, 4.0, 1.001], [7.0, 6.0, 2.0]);
    for at in [0.25, 0.3, 0.5] {
        let body = tent(at);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let left = cut(&body, &tool, proofs);
            assert_eq!(left.faces().count(), 2, "ridge at {at}");
            assert_eq!(left.edges().count(), 4, "ridge at {at}");
        }
    }
}

/// The lens the fault was reported on: parabolas over the square, their heights a sine in a hundred
/// chords, cut by a tool that meets only its middle.
#[test]
fn a_lens_ruled_through_a_hundred_parabolas_is_cut_at_its_top() {
    let n = 100;
    let heights: Vec<f64> = (0..=n)
        .map(|j| (2e6 * (core::f64::consts::PI * f64::from(j) / f64::from(n)).sin()).round() / 1e6)
        .collect();
    let lines: Vec<[f64; 2]> = (0..=n)
        .zip(&heights)
        .map(|(j, &z)| [f64::from(j) / f64::from(n), z])
        .collect();
    let body = ruled(&lines);
    // A parabola of middle control point `h` holds `10 h (x^2 - 2 x^3 / 3)` below `10 x`, and
    // between two lines 0.1 apart the heights are straight.
    let below = |x: f64| 10.0 * x * x * (1.0 - 2.0 * x / 3.0);
    let under = |x: [f64; 2], y: core::ops::Range<usize>| {
        let across: f64 = y.map(|j| (heights[j] + heights[j + 1]) / 20.0).sum();
        (below(x[1]) - below(x[0])) * across
    };
    let whole = under([0.0, 1.0], 0..100);
    // (the lens is above 0.8 over the whole of the tool's 2 x 2 foot: 0.96 times 0.95 at a corner)
    let above = under([0.4, 0.6], 40..60) - 4.0 * 0.8;
    let tool = block([4.0, 4.0, 0.8], [6.0, 6.0, 3.0]);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        assert!(top(&body, proofs) >= 1.0);
        let left = cut(&body, &tool, proofs);
        assert_eq!(left.faces().count(), 7);
        // (the sampled cut can't be measured yet: PF11304)
        if proofs == Proofs::Prove {
            let left = volume(&left);
            assert!((left - (whole - above)).abs() < 1e-6, "{left}");
            assert!((left - 41.756_081_138_667).abs() < 1e-6, "{left}");
        }
    }
}
