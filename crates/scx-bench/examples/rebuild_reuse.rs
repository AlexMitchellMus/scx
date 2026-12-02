// Written for solidcorex. Apache-2.0.
//! RB9 (research 84 §2, §5): what a scratch kept across rebuilds saves, pass by pass.
//!
//! `cargo run --release --manifest-path crates/scx-bench/Cargo.toml --example rebuild_reuse [-- --work]`. The history and the
//! measurements are `benches/common/rebuild_history.rs`'. One scratch is kept over the five
//! passes (A cold, B unchanged, C/D/E an edit at step 1, 7 and 0); each changed pass is then
//! rerun on a fresh scratch for its cold time. `--work` adds the tight box's and the
//! contract's work, found by search (slower). Nothing here is a counter in a library.

// A timing harness over fixed inputs: wall clocks and unwraps are the point.
#![allow(
    clippy::disallowed_types,
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::print_stdout
)]

#[path = "../benches/common/rebuild_history.rs"]
mod history;

use history::{Pass, Work, passes, rebuild};
use scx_brep::op::Scratch;

fn row(name: &str, p: &Pass, kept: usize) {
    println!(
        "| {name} | {} | {} | {} | {} | {} | {} | {} | {} | {:.2} | {:.3} | {:.3} | {:.2} |",
        p.faces,
        p.mass.new,
        p.tight.new,
        p.contract.new,
        kept,
        p.bytes,
        p.mass.work,
        if p.contract.work == 0 {
            "-".to_owned()
        } else {
            format!("{} / {}", p.tight.work, p.contract.work)
        },
        p.boolean.secs * 1e3,
        p.mass.secs * 1e3,
        p.tight.secs * 1e3,
        p.contract.secs * 1e3,
    );
}

fn main() {
    let work = if std::env::args().any(|a| a == "--work") {
        Work::Kept
    } else {
        Work::Skip
    };
    // Warm the code paths once on a throwaway scratch, so pass A is not first-touch.
    rebuild(history::BASE, &mut Scratch::new(), Work::Skip);
    println!(
        "| Pass | Faces | Mass new | Tight new | Contract new | Kept | Kept bytes | Mass work | Tight / contract work | Boolean ms | Mass ms | Tight ms | Contract ms |"
    );
    println!("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|");
    let mut scratch = Scratch::new();
    for (name, p) in passes() {
        let pass = rebuild(p, &mut scratch, work);
        row(name, &pass, pass.len);
        scratch.end_pass();
    }
    for (name, p) in passes().into_iter().skip(2) {
        let mut fresh = Scratch::new();
        let pass = rebuild(
            p,
            &mut fresh,
            if work == Work::Skip {
                work
            } else {
                Work::Fresh
            },
        );
        row(&format!("{} cold", &name[..1]), &pass, pass.len);
    }
}
