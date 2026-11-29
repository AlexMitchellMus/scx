// Written for solidcorex. Apache-2.0.
//! HL6 (research 74 §55): what one view of each named part costs.
//!
//! `cargo run --release -p scx-hlr --example drawing_perf`. For each part, the faces, the
//! drawn lines and spans, the mean time of a cold scene preparation, the mean time of one
//! view (a fresh scene: preparation included), and the work: the least budget with which the
//! drawing is complete, found by doubling and bisection on `Settings::with_budget` (the library
//! keeps no counter; the budget is its own measure, in deterministic units).

#![allow(
    clippy::disallowed_types,
    clippy::disallowed_methods,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::print_stdout,
    clippy::cast_precision_loss
)]

#[path = "../tests/common/mod.rs"]
mod common;

use std::time::Instant;

use common::{Named, Report, draw_with, face_count, settings_with, v, view};
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_hlr::{Drawing, prepare};
use scx_num::budget::Stop;

fn complete(d: &Result<Drawing, scx_hlr::HlrError>) -> bool {
    matches!(d, Ok(d) if d.exhausted.is_none() && !d.lines.iter().flat_map(|l| &l.spans).any(|s| s.visibility == scx_hlr::Visibility::Uncertain))
}

/// The least budget that draws the part completely.
fn work(part: &Named, w: &scx_hlr::View) -> u64 {
    let bodies = part.scene();
    let ok = |limit: u64| complete(&draw_with(&bodies, w, &settings_with(limit)));
    let mut hi = 1u64;
    while !ok(hi) {
        hi *= 2;
        assert!(hi < 1 << 40, "{}", part.name);
    }
    let mut lo = hi / 2;
    while hi - lo > 1 {
        let mid = lo + (hi - lo) / 2;
        if ok(mid) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    hi
}

fn main() {
    let w = view(v(1.0, -2.0, 0.5));
    println!(
        "| part | faces | lines | spans | hidden | pending | µs prepare | µs per view with prepare | work |"
    );
    println!("|---|---|---|---|---|---|---|---|---|");
    for part in common::primitives().into_iter().chain(common::booleans()) {
        let bodies = part.scene();
        let faces: usize = bodies.iter().map(|(b, _)| face_count(b)).sum();
        let d = draw_with(&bodies, &w, &Settings::new()).unwrap();
        let r = Report::of(&d);
        // Enough calls for about 50 ms, at least 5.
        let t0 = Instant::now();
        let mut n = 0u32;
        while n < 5 || t0.elapsed().as_millis() < 50 {
            std::hint::black_box(draw_with(&bodies, &w, &Settings::new()).unwrap());
            n += 1;
        }
        let us = t0.elapsed().as_secs_f64() * 1e6 / f64::from(n);
        // The scene's preparation (every body's tight box) on its own, cold as a view draws
        // it: a fresh scratch each call, so the tight boxes are found, not read back from the
        // memo.
        let doc = Document::default();
        let (settings, stop) = (Settings::new(), Stop::new());
        let t1 = Instant::now();
        let mut m = 0u32;
        while m < 5 || t1.elapsed().as_millis() < 50 {
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            std::hint::black_box(prepare(&bodies, &mut cx).unwrap());
            m += 1;
        }
        let prep = t1.elapsed().as_secs_f64() * 1e6 / f64::from(m);
        println!(
            "| {} | {faces} | {} | {} | {} | {} | {prep:.1} | {us:.1} | {} |",
            part.name,
            r.lines,
            r.spans,
            r.hidden,
            r.pending_total(),
            work(&part, &w)
        );
    }
}
