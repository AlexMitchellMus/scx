// Written for solidcorex. Apache-2.0.
//! Works out the results epoch ([`source`]) and hands it to the crate as `SCX_RESULTS_EPOCH`.
//! A source file the epoch names that is missing stops the build: there is no default epoch.

#[path = "src/source.rs"]
#[allow(dead_code)] // the tests' half (`OUTSIDE`) is not used here
mod source;

use std::path::Path;

fn main() -> Result<(), String> {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
    let files = source::collect(&root).map_err(|w| format!("scx-epoch: {w}"))?;
    for w in source::watched(&root) {
        println!("cargo:rerun-if-changed={}", w.display());
    }
    println!(
        "cargo:rustc-env=SCX_RESULTS_EPOCH={}",
        source::digest(&files)
    );
    Ok(())
}
