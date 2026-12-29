// Written for solidcorex. Apache-2.0.
//! A straight upright edge that goes up a step, rounded or chamfered below and above it (row `PF11986`):
//! flat faces only. Each piece loses what it loses asked alone, over its own height: a chamfer `d` of a
//! corner of angle `w` takes `d^2 sin(w) / 2` of its section, a round `r` takes
//! `r^2 (cot(w / 2) - (pi - w) / 2)`.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Blended, InsertError, PlanError, blend_step, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;

use crate::sc::b5::{chamfer_ask, round_ask};
use crate::sc::{edge_at, extrude_xy, polygon, sound, union, vol};

/// A layer about the upright line at the origin: its corner's two sides, in degrees, and its height.
type Layer = (f64, f64, f64);

/// The layers one on another.
fn stepped(layers: &[Layer]) -> Brep {
    let mut z = 0.0;
    let mut body: Option<Brep> = None;
    for (a, b, high) in layers {
        let on = |angle: f64, far: f64| {
            let t = angle.to_radians();
            [far * fmath::cos(t), far * fmath::sin(t)]
        };
        let outline = [
            [0.0; 2],
            on(*a, 40.0),
            on(0.5 * (a + b), 50.0),
            on(*b, 40.0),
        ];
        let layer = extrude_xy(polygon(&outline), vec![], z, z + high);
        body = Some(match body {
            Some(under) => union(&under, &layer),
            None => layer,
        });
        z += high;
    }
    body.unwrap()
}

/// What a blend takes of the corners of `layers`.
fn taken(layers: &[Layer], round: bool, size: f64) -> f64 {
    let of = |(a, b, high): &Layer| {
        let w = (b - a).to_radians();
        let section = if round {
            let half = 0.5 * w;
            fmath::cos(half) / fmath::sin(half) - 0.5 * (PI - w)
        } else {
            0.5 * fmath::sin(w)
        };
        high * size * size * section
    };
    layers.iter().map(of).sum()
}

fn asked(body: &Brep, asks: &[BlendAsk], proofs: Proofs) -> (Result<Blended, InsertError>, u64) {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = blend_with(body, asks, &BlendOptions::default(), &mut cx);
    (done, scratch.charged())
}

fn blended(body: &Brep, asks: &[BlendAsk], proofs: Proofs) -> Brep {
    let done = asked(body, asks, proofs).0;
    let done = done.unwrap_or_else(|e| panic!("{asks:?} {proofs:?}: {e:?}"));
    done.done.body
}

/// The edge's piece in each layer.
fn pieces(body: &Brep, layers: &[Layer]) -> Vec<EdgeId> {
    let mut z = 0.0;
    let mut out = Vec::new();
    for (.., high) in layers {
        out.push(edge_at(body, [0.0, 0.0, z + 0.45 * high]));
        z += high;
    }
    out
}

/// A narrower corner on a wider, on either side; a wider one over a narrower; one that turns about the
/// line, so that each layer stands over the other; unequal heights; and two steps.
#[test]
fn a_blend_up_a_stepped_edge_takes_each_pieces_own_corner() {
    let cases: [&[Layer]; 7] = [
        &[(0.0, 90.0, 12.0), (25.0, 90.0, 9.0)],
        &[(0.0, 90.0, 12.0), (0.0, 65.0, 9.0)],
        &[(25.0, 90.0, 12.0), (0.0, 90.0, 9.0)],
        &[(0.0, 120.0, 12.0), (30.0, 120.0, 9.0)],
        &[(0.0, 70.0, 12.0), (20.0, 90.0, 9.0)],
        &[(0.0, 90.0, 12.0), (20.0, 90.0, 7.0), (40.0, 90.0, 5.0)],
        &[(0.0, 90.0, 12.0), (20.0, 90.0, 3.0), (0.0, 90.0, 5.0)],
    ];
    for layers in cases {
        let body = stepped(layers);
        let edges = pieces(&body, layers);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for (round, size) in [(true, 1.5), (false, 1.5), (true, 4.0), (false, 5.0)] {
                let case = format!("{layers:?} round {round} {size} {proofs:?}");
                let ask = if round {
                    round_ask(edges.clone(), size)
                } else {
                    chamfer_ask(edges.clone(), size)
                };
                let done = blended(&body, &[ask], proofs);
                sound(&case, &done);
                let (took, truth) = (vol(&body) - vol(&done), taken(layers, round, size));
                assert!((took - truth).abs() < 1e-6, "{case}: {took}, not {truth}");
            }
        }
    }
}

/// The two pieces asked apart and in either order, each its own size: each takes its own corner.
#[test]
fn the_pieces_of_a_stepped_edge_may_be_asked_apart() {
    let layers = [(0.0, 90.0, 12.0), (25.0, 90.0, 9.0)];
    let body = stepped(&layers);
    let edges = pieces(&body, &layers);
    let below = round_ask(vec![edges[0]], 2.0);
    let above = chamfer_ask(vec![edges[1]], 3.0);
    let truth = taken(&layers[..1], true, 2.0) + taken(&layers[1..], false, 3.0);
    for asks in [[below.clone(), above.clone()], [above, below]] {
        let done = blended(&body, &asks, Proofs::Prove);
        sound("apart", &done);
        let took = vol(&body) - vol(&done);
        assert!((took - truth).abs() < 1e-6, "{took}, not {truth}");
    }
}

/// An ask that names no edge beside the two pieces is refused by its own place, wherever it stands.
#[test]
fn an_ask_with_no_edge_beside_a_stepped_edge_is_refused() {
    let layers = [(0.0, 90.0, 12.0), (25.0, 90.0, 9.0)];
    let body = stepped(&layers);
    let both = round_ask(pieces(&body, &layers), 2.0);
    let none = round_ask(vec![], 2.0);
    for (asks, place) in [([both.clone(), none.clone()], 1), ([none, both], 0)] {
        let refused = asked(&body, &asks, Proofs::Prove).0.unwrap_err();
        assert!(
            matches!(refused, InsertError::Plan(PlanError::NoEdges { ask }) if ask == place),
            "{refused:?}"
        );
    }
}

/// The orders of `n` places.
fn orders(n: usize) -> Vec<Vec<usize>> {
    if n == 0 {
        return vec![vec![]];
    }
    let mut out = Vec::new();
    for before in orders(n - 1) {
        for at in 0..n {
            let mut one = before.clone();
            one.insert(at, n - 1);
            out.push(one);
        }
    }
    out
}

/// The corner below and above a step and one more upright of the lower block, 10 off along a wall of its,
/// so that from 5 up the chamfers of those two cross on it: each layer keeps what all of its cuts leave,
/// in whatever order the three are picked.
#[test]
fn a_third_pick_beside_a_stepped_edge_is_cut_in_any_order() {
    let layer = |low: f64, z: f64| {
        let on = |angle: f64, far: f64| {
            let t = angle.to_radians();
            [far * fmath::cos(t), far * fmath::sin(t)]
        };
        let half = 0.5 * (90.0 - low);
        let mid = 10.0 / fmath::cos(half.to_radians()).max(0.75);
        let outline = [[0.0; 2], on(low, 10.0), on(low + half, mid), on(90.0, 10.0)];
        (extrude_xy(polygon(&outline), vec![], z, z + 10.0), outline)
    };
    let ((under, outline), (over, _)) = (layer(0.0, 0.0), layer(22.38, 10.0));
    let body = union(&under, &over);
    let picks = [[0.0, 0.0, 4.5], [0.0, 0.0, 14.5], [10.0, 0.0, 4.0]].map(|p| edge_at(&body, p));
    // the way from the third pick along its other wall
    let [x, y] = [outline[2][0] - 10.0, outline[2][1]];
    let [a, b] = [x, y].map(|v| v / (x * x + y * y).sqrt());
    for (d, known) in [(1.0, 14.614_221), (5.2, 394.756_419)] {
        let past = (2.0 * d - 10.0_f64).max(0.0);
        // the two triangles on one wall, less what they share, and the upper corner
        let sections = 0.5 * d * d * (1.0 + b + fmath::cos(22.38_f64.to_radians()))
            - past * past / (2.0 * (1.0 + (1.0 + a) / b));
        let truth = 10.0 * sections;
        assert!((truth - known).abs() < 1e-6, "{truth}");
        for order in orders(3) {
            let edges: Vec<EdgeId> = order.iter().map(|&i| picks[i]).collect();
            let apart = edges.iter().map(|&e| chamfer_ask(vec![e], d)).collect();
            for asks in [vec![chamfer_ask(edges, d)], apart] {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let case = format!("{d} {order:?} {} asks {proofs:?}", asks.len());
                    let done = blended(&body, &asks, proofs);
                    sound(&case, &done);
                    let took = vol(&body) - vol(&done);
                    assert!((took - truth).abs() < 1e-6, "{case}: {took}, not {truth}");
                }
            }
        }
    }
}

/// The report's work is all that was charged, the reading of the step and both pieces with it; a grant
/// that covers it gives the same work, and one short of it is spent, wherever that falls.
#[test]
fn a_stepped_blend_reports_what_it_charged() {
    let layers = [(0.0, 90.0, 12.0), (25.0, 90.0, 9.0)];
    let body = stepped(&layers);
    let edges = pieces(&body, &layers);
    let on = |picks: &[EdgeId], limit: u64| {
        let doc = Document::default();
        let settings = Settings::new().with_budget(limit);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let asks = [chamfer_ask(picks.to_vec(), 2.0)];
        let done = blend_step(&body, &asks, &BlendOptions::default(), &mut cx);
        (done.map(|d| d.done.report.work), scratch.charged())
    };
    let (made, charged) = on(&edges, u64::MAX);
    let work = made.unwrap();
    assert_eq!(work, charged);
    let alone: u64 = edges.iter().map(|&e| on(&[e], u64::MAX).0.unwrap()).sum();
    assert!(work > alone, "{work} for {alone} of the pieces");
    // a step of the blend is granted a share of what is left, so its own work alone is not enough
    assert_eq!(on(&edges, 1_000_000).0.unwrap(), work);
    for limit in 0..work {
        let refused = on(&edges, limit).0.unwrap_err();
        let spent = refused.kind() == ErrorKind::Exhausted;
        assert!(spent, "{limit} of {work}: {refused:?}");
    }
}
