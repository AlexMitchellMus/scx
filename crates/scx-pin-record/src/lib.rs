// Written for solidcorex. Apache-2.0.
//! The recorder of the pin's answers for `scx-difftest` (80 QK10). It has no library API:
//! `examples/record.rs` builds the difftest's sources with `cfg(scx_pin_recorder)`, runs the
//! pinned solidcore on every recorded case and writes the record files the tests read.
//!
//! `cargo run --manifest-path crates/scx-pin-record/Cargo.toml --example record -- [--all] [name ...]` records the named
//! suites (every suite when none is named). By default only the cases a record lacks, or
//! whose inputs changed, run; a record made against another pin commit or driver source, or
//! `--all`, is rewritten in full.
