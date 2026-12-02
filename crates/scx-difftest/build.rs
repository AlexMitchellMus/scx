// Written for solidcorex. Apache-2.0.
//! Names the pin for the record of its answers (`SCX_PIN_COMMIT`, read by
//! `tests/diff/pin_cache.rs`) and declares `cfg(scx_pin_recorder)`, under which the recorder
//! package (`scx-pin-record`) builds these sources with their pin drivers. The difftest links
//! no solidcore crate and reads no pin file (80 QK14): the two pin sources its tests build as
//! oracles are derived copies in `tests/diff/` (`pin_integrator.rs`,
//! `pin_bernstein_roots.rs`), so it builds without the pin checkout. The recorder's build
//! script checks the checkout and writes the pin's `geom/krawczyk.rs` items.

/// The pinned solidcore commit.
pub const PIN: &str = "03e16c9ee766de5b9b1ced845e5149d62ff493b8";

/// Prints the cfg's declaration and the pin commit (also run by `scx-pin-record`).
pub fn main() {
    // The recorder package (`scx-pin-record`) builds these sources with this cfg.
    println!("cargo:rustc-check-cfg=cfg(scx_pin_recorder)");
    // The pin commit, for the record of the pin's answers (`tests/diff/pin_cache.rs`).
    println!("cargo:rustc-env=SCX_PIN_COMMIT={PIN}");
}
