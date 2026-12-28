// Written for solidcorex. Apache-2.0.
//! Works out the results epoch ([`source`]) and hands it to the crate as `SCX_RESULTS_EPOCH`.
//! In the repository it is the digest of the sources, and a file it names that is missing stops
//! the build. In the published package the sources are not there: it is the digest the release
//! wrote to `RESULTS_EPOCH`. There is no default epoch.

#[path = "src/source.rs"]
#[allow(dead_code)] // the tests' half (`OUTSIDE`) is not used here
mod source;

use std::path::Path;

fn main() -> Result<(), String> {
    let here = Path::new(env!("CARGO_MANIFEST_DIR"));
    let root = here.join("../..");
    // `layers.txt` stands at the root of the repository and in no package.
    let epoch = if root.join("layers.txt").is_file() {
        let files = source::collect(&root).map_err(|w| format!("scx-epoch: {w}"))?;
        for w in source::watched(&root) {
            println!("cargo:rerun-if-changed={}", w.display());
        }
        source::digest(&files)
    } else {
        let file = here.join("RESULTS_EPOCH");
        println!("cargo:rerun-if-changed={}", file.display());
        let text = std::fs::read_to_string(&file)
            .map_err(|e| format!("scx-epoch: cannot read {}: {e}", file.display()))?;
        let text = text.trim_end();
        if text.len() != 32 || !text.bytes().all(|b| matches!(b, b'0'..=b'9' | b'a'..=b'f')) {
            return Err(format!("scx-epoch: {} holds no epoch", file.display()));
        }
        text.to_owned()
    };
    println!("cargo:rustc-env=SCX_RESULTS_EPOCH={epoch}");
    Ok(())
}
