// Written for solidcorex. Apache-2.0.
//! Records the pin's answers for `scx-difftest` (80 QK10; see the crate docs):
//! `cargo run -p scx-pin-record --example record -- [--all] [name ...]`.

#![allow(
    dead_code,
    unused_imports,
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::needless_range_loop,
    clippy::unwrap_used
)]

/// The difftest's sources, built with their pin drivers.
#[path = "../../scx-difftest/tests/diff"]
mod diff {
    pub mod harness;
    pub mod pin_cache;
    pub mod pin_got;
    pub mod pin_record;
    pub mod sampled;
    pub mod t_bodies;
    pub mod t_booleans;
    pub mod t_fillets;
    pub mod t_gsolve;
    pub mod t_local;
    pub mod t_mass;
    pub mod t_offset_replay;
    pub mod t_p21;
    pub mod t_seam;
    pub mod t_sheet;
    pub mod t_slice;
    pub mod t_slice7;
    pub mod t_ssi;
    pub mod t_surface;
    pub mod t_taper;
}
pub use diff::*;

/// Every recorder, by the name the record files' messages give.
const RECORDERS: &[(&str, fn())] = &[
    ("bodies", t_bodies::record),
    ("booleans", t_booleans::record),
    ("fillets", t_fillets::record),
    ("gsolve", t_gsolve::record),
    ("local", t_local::record),
    ("mass", t_mass::record),
    ("offset", t_offset_replay::record),
    ("p21", t_p21::record),
    ("seam", t_seam::record),
    ("sheet", t_sheet::record),
    ("slice", t_slice::record),
    ("slice7", t_slice7::record),
    ("ssi", t_ssi::record),
    ("taper", t_taper::record),
];

fn main() {
    let mut names = Vec::new();
    for a in std::env::args().skip(1) {
        if a == "--all" {
            pin_cache::set_all();
        } else if RECORDERS.iter().any(|(n, _)| *n == a) {
            names.push(a);
        } else {
            let known: Vec<_> = RECORDERS.iter().map(|(n, _)| *n).collect();
            eprintln!("record: unknown recorder `{a}`; known: {}", known.join(" "));
            std::process::exit(2);
        }
    }
    for (name, run) in RECORDERS {
        if names.is_empty() || names.iter().any(|n| n == name) {
            // Only reported, never part of a record.
            #[allow(clippy::disallowed_types)]
            let t = std::time::Instant::now();
            run();
            println!("record {name}: {:.1} s", t.elapsed().as_secs_f64());
        }
    }
}
