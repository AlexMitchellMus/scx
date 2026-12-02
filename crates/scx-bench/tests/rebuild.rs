// Written for solidcorex. Apache-2.0.
//! RB9: a scratch kept across rebuilds changes speed only. Over the five passes of
//! `benches/common/rebuild_history.rs`, every step's answers (mass to the bit, the tight box,
//! the contract's verdict) and every module's work equal a cold rebuild's, and an unchanged
//! pass keeps no new entry. The cold work is searched on a fresh scratch per probe, so it is
//! what a cold call does; the warm work on the kept scratch, so it is what a hit charges. RB3:
//! the same holds under every byte cap, from none kept between passes to all. RB4: the
//! contract keeps its shell signs, and its verdicts and work are the cold ones.
//!
//! Ignored by default (it searches budgets for the work, a few seconds in release):
//! `cargo test --release --manifest-path crates/scx-bench/Cargo.toml --test rebuild -- --ignored`.

#![allow(
    clippy::unwrap_used,
    clippy::disallowed_types,
    clippy::disallowed_methods
)]

#[path = "../benches/common/rebuild_history.rs"]
mod history;

use history::{Pass, Work, passes, rebuild};
use scx_brep::op::{Limits, Scratch};

fn same(name: &str, warm: &Pass, cold: &Pass) {
    assert_eq!(warm.faces, cold.faces, "{name}: faces");
    assert_eq!(warm.answers, cold.answers, "{name}: answers");
    assert_eq!(warm.mass.work, cold.mass.work, "{name}: mass work");
    assert_eq!(warm.tight.work, cold.tight.work, "{name}: tight work");
    assert_eq!(
        warm.contract.work, cold.contract.work,
        "{name}: contract work"
    );
}

#[test]
#[ignore = "a few seconds in release; run with --ignored"]
fn a_kept_scratch_changes_speed_only() {
    let mut kept = Scratch::new();
    for (i, (name, p)) in passes().into_iter().enumerate() {
        let warm = rebuild(p, &mut kept, Work::Kept);
        let cold = rebuild(p, &mut Scratch::new(), Work::Fresh);
        same(name, &warm, &cold);
        assert!(warm.answers.iter().all(|a| a.contract.is_ok()), "{name}");
        if i == 1 {
            // The unchanged history hits every lookup.
            assert_eq!(
                (warm.mass.new, warm.tight.new, warm.contract.new),
                (0, 0, 0),
                "{name}"
            );
        }
    }
}

#[test]
#[ignore = "tens of seconds in release; run with --ignored"]
fn every_byte_cap_changes_speed_only() {
    let cold: Vec<Pass> = passes()
        .into_iter()
        .map(|(_, p)| rebuild(p, &mut Scratch::new(), Work::Fresh))
        .collect();
    let full = cold.first().unwrap().bytes;
    for cap in [0, full / 8, full / 2, usize::MAX] {
        let mut kept = Scratch::with_limits(Limits {
            idle_passes: u64::MAX,
            byte_cap: cap,
        });
        for ((name, p), cold) in passes().into_iter().zip(&cold) {
            let warm = rebuild(p, &mut kept, Work::Kept);
            same(&format!("{name}, cap {cap}"), &warm, cold);
            kept.end_pass();
            assert!(kept.bytes() <= cap, "{name}, cap {cap}");
        }
    }
}
