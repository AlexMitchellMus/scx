// Written for solidcorex. Apache-2.0.
//! A straight upright edge that goes up a step, rounded or chamfered below and above it (row `PF11986`):
//! flat faces only. Each piece loses what it loses asked alone, over its own height: a chamfer `d` of a
//! corner of angle `w` takes `d^2 sin(w) / 2` of its section, a round `r` takes
//! `r^2 (cot(w / 2) - (pi - w) / 2)`.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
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

fn blended(body: &Brep, asks: &[BlendAsk], proofs: Proofs) -> Brep {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = blend_with(body, asks, &BlendOptions::default(), &mut cx);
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
