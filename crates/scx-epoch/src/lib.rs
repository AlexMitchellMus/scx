// Written for solidcorex. Apache-2.0.
//! The key a client's cache of scx bodies is held to (SC-CACHE, the 12-06 rulings MODEL CACHE
//! STORES SCX RECORDS and RESULTS EPOCH).
//!
//! A client that keeps bodies between runs (SolidCraft's model cache) stores each as its
//! [`scx_record::encode`] bytes and keys the store by [`KEY`]:
//!
//! - [`CacheKey::format`], the record's [`scx_record::FORMAT_VERSION`]: the bytes' layout;
//! - [`CacheKey::epoch`], the results epoch: a digest of the source that computes the bodies,
//!   worked out when this crate is built. It changes whenever scx's results may change for the
//!   same input.
//!
//! A stored key that differs from [`KEY`] in either part means the cache is not this build's
//! results: the client evaluates the design again (replays it), as when it has no cache. A
//! body whose record does not write (`NoRecord`) is not stored at all; its state is replayed
//! too, never stored lossily.
//!
//! The epoch says only "the same sources": two builds with the same epoch compute the same
//! bodies, bit for bit (scx is deterministic across platforms, docs/01 §8.3). It says nothing
//! about compatibility otherwise: a different epoch may well compute the same bodies, and there
//! is no order between epochs.
//!
//! **What it digests** (`source.rs`): the workspace's `Cargo.lock`, `Cargo.toml`,
//! `.cargo/config.toml` and `rust-toolchain.toml`, and, for every crate a client body can be
//! computed with (`KERNEL_CRATES`: every member under `crates/` but the test ones), its
//! manifest, every file under `src/` and its build script. Each file adds its path, its length
//! and its content, in path order; a Rust file adds its code without comments or spacing (the
//! pin's `rust_code`), so an edit to comments alone keeps the epoch. Nothing depends on the
//! host, the target, the time or the files' dates. A file the list names that is missing stops
//! the build.
//!
//! The pin keys SolidCraft's model cache the same way (`crates/io/build.rs`,
//! `SOLIDCRAFT_EVALUATION_SOURCE`); with scx, that source is this crate's epoch.
//!
//! **In the package from crates.io** those sources are not there. The build script takes the epoch
//! from `RESULTS_EPOCH`, which `cargo xtask release` writes in the release commit and the release
//! check compares with the digest of that commit. The file is not part of the digest. Between
//! releases it is out of date on purpose, and in this repository nothing reads it.
//!
//! No kernel crate depends on this one, so the digest, which follows every kernel crate's
//! source, rebuilds only this crate and its own dependents when one changes.

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

#[cfg(test)]
#[path = "source.rs"]
#[allow(dead_code)] // the build script's half (`watched`) is not tested here
mod source;
#[cfg(test)]
mod tests;

use std::fmt;

/// The results epoch of this build: 32 lowercase hex digits (see the crate notes).
pub const EPOCH: &str = env!("SCX_RESULTS_EPOCH");

/// What a cache of scx bodies is keyed by. Equal keys: the stored bytes are this build's
/// results. Any difference: replay.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct CacheKey {
    /// The record format the bytes are written in, [`scx_record::FORMAT_VERSION`].
    pub format: u16,
    /// The results epoch, [`EPOCH`].
    pub epoch: &'static str,
}

/// This build's key.
pub const KEY: CacheKey = CacheKey {
    format: scx_record::FORMAT_VERSION,
    epoch: EPOCH,
};

/// `scx-record <format> epoch <epoch>`: one word list a client can store and compare as text.
impl fmt::Display for CacheKey {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "scx-record {} epoch {}", self.format, self.epoch)
    }
}
