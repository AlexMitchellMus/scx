// Written for solidcorex. Apache-2.0.
//! Refuses to build the differential tests against anything but the pin: the solidcore
//! checkout this crate links (`../../../sc-wt/scx-pin`, its path dependency) must be at commit
//! 03e16c9ee766de5b9b1ced845e5149d62ff493b8 (or have the same `solidcore/` tree) with no change to a tracked or untracked file.
//! Reruns when the checkout's HEAD or index changes or a file under solidcore's crate
//! directory does (cargo scans a directory named by `rerun-if-changed` recursively).
//! Also writes the pin's `geom/krawczyk.rs` items, made public, for the difftest
//! ([`pin_krawczyk`]), the pin's `mass/integrator.rs` with the deterministic `powf`
//! ([`pin_integrator`]), and the pin's `bernstein_roots` with its two helpers
//! ([`pin_bernstein_roots`]), and the pin's `topology/brep/validation/spatial.rs`, made public,
//! for the box tree's comparison ([`pin_spatial`]).

use std::path::{Path, PathBuf};
use std::process::Command;

const PIN: &str = "03e16c9ee766de5b9b1ced845e5149d62ff493b8";
/// The tree of `solidcore/` at [`PIN`]. A checkout rebuilt from the public mirror (CI) has a
/// different commit hash and this same tree, which is the same content.
const PIN_TREE: &str = "c5c43059c99ed6b4d36e5ddf2c76dcb1992848ab";

fn git(dir: &Path, args: &[&str]) -> Result<String, String> {
    let out = Command::new("git")
        .arg("-C")
        .arg(dir)
        .args(args)
        .output()
        .map_err(|e| format!("git {}: {e}", args.join(" ")))?;
    if !out.status.success() {
        return Err(format!(
            "git {} in {}: {}",
            args.join(" "),
            dir.display(),
            String::from_utf8_lossy(&out.stderr).trim()
        ));
    }
    String::from_utf8(out.stdout).map_err(|e| e.to_string())
}

fn check() -> Result<(), String> {
    let manifest = PathBuf::from(std::env::var("CARGO_MANIFEST_DIR").map_err(|e| e.to_string())?);
    let pin = manifest.join("../../../sc-wt/scx-pin");
    // Rerun when the checkout moves or its index changes.
    for what in ["HEAD", "index"] {
        let path = git(&pin, &["rev-parse", "--git-path", what])?;
        let path = PathBuf::from(path.trim());
        let path = if path.is_absolute() {
            path
        } else {
            pin.join(path)
        };
        println!("cargo:rerun-if-changed={}", path.display());
    }
    println!(
        "cargo:rerun-if-changed={}",
        pin.join("solidcore/crates/solidcore").display()
    );
    let head = git(&pin, &["rev-parse", "HEAD"])?;
    if head.trim() != PIN {
        let tree = git(&pin, &["rev-parse", "HEAD:solidcore"])?;
        if tree.trim() != PIN_TREE {
            return Err(format!(
                "{} is at {}, not the pin {PIN} (nor the same solidcore/ tree {PIN_TREE})",
                pin.display(),
                head.trim()
            ));
        }
    }
    let dirty = git(&pin, &["status", "--porcelain"])?;
    if !dirty.trim().is_empty() {
        return Err(format!(
            "{} has changes; the pin must be clean:\n{dirty}",
            pin.display()
        ));
    }
    Ok(())
}

/// The pin's `geom/krawczyk.rs` with its items made public, for the difftest to call (they
/// are `pub(crate)` at the pin): written to `OUT_DIR/pin_krawczyk.rs` without its module
/// docs, its `use` lines (the facade supplies the same names from the pin) and its tests.
/// Every other line is the pin's, unchanged.
fn pin_krawczyk() -> Result<(), String> {
    let manifest = PathBuf::from(std::env::var("CARGO_MANIFEST_DIR").map_err(|e| e.to_string())?);
    let src =
        manifest.join("../../../sc-wt/scx-pin/solidcore/crates/solidcore/src/geom/krawczyk.rs");
    let text = std::fs::read_to_string(&src).map_err(|e| format!("{}: {e}", src.display()))?;
    let body = text.split("#[cfg(test)]").next().unwrap_or("");
    let out: Vec<String> = body
        .lines()
        .filter(|l| !l.starts_with("//!") && !l.starts_with("use "))
        .map(|l| l.replace("pub(crate) ", "pub "))
        .collect();
    let dir = PathBuf::from(std::env::var("OUT_DIR").map_err(|e| e.to_string())?);
    std::fs::write(dir.join("pin_krawczyk.rs"), out.join("\n")).map_err(|e| e.to_string())
}

/// The pin's `mass/integrator.rs` with `fmath::powf` for the platform's `powf` in its two
/// step factors, the oracle for the inputs on which the platform's last bit moves the pin's
/// steps (`odes::pinf`): written to `OUT_DIR/pin_integrator.rs` without its module docs,
/// its `use` lines, its submodule (`properties`) and its tests, and with its two
/// `pub(crate)` error constructors renamed to the difftest's copies (`odes::pinf`). Every
/// other line is the pin's, unchanged; a replacement not found fails the build.
fn pin_integrator() -> Result<(), String> {
    let manifest = PathBuf::from(std::env::var("CARGO_MANIFEST_DIR").map_err(|e| e.to_string())?);
    let src =
        manifest.join("../../../sc-wt/scx-pin/solidcore/crates/solidcore/src/mass/integrator.rs");
    let text = std::fs::read_to_string(&src).map_err(|e| format!("{}: {e}", src.display()))?;
    let mut body: String = text
        .split("#[cfg(test)]")
        .next()
        .unwrap_or("")
        .lines()
        .filter(|l| !l.starts_with("//!") && !l.starts_with("use ") && !l.starts_with("pub mod "))
        .collect::<Vec<_>>()
        .join("\n");
    for (from, to, count) in [
        ("errmax.powf(-0.2)", "scx_num::fmath::powf(errmax, -0.2)", 1),
        (
            "errmax.powf(-0.25)",
            "scx_num::fmath::powf(errmax, -0.25)",
            1,
        ),
        ("SolidError::mass(", "pin_mass(", 2),
        ("SolidError::nurbs_routine(", "pin_nurbs_routine(", 1),
    ] {
        let found = body.matches(from).count();
        if found != count {
            return Err(format!(
                "{}: `{from}` occurs {found} times, not {count}",
                src.display()
            ));
        }
        body = body.replace(from, to);
    }
    if body.contains(".powf(") {
        return Err(format!("{}: a `powf` left unreplaced", src.display()));
    }
    let dir = PathBuf::from(std::env::var("OUT_DIR").map_err(|e| e.to_string())?);
    std::fs::write(dir.join("pin_integrator.rs"), body).map_err(|e| e.to_string())
}

/// The pin's `bernstein_value`, `bernstein_halves` and `bernstein_roots` (the last
/// `pub(crate)`, the helpers private, in `query/tangent_edge.rs`), made public, written to
/// `OUT_DIR/pin_bernstein_roots.rs`: the lines from the first one's doc to the item after
/// the last, unchanged but for the visibility. A marker not found once fails the build.
fn pin_bernstein_roots() -> Result<(), String> {
    let manifest = PathBuf::from(std::env::var("CARGO_MANIFEST_DIR").map_err(|e| e.to_string())?);
    let src = manifest
        .join("../../../sc-wt/scx-pin/solidcore/crates/solidcore/src/query/tangent_edge.rs");
    let text = std::fs::read_to_string(&src).map_err(|e| format!("{}: {e}", src.display()))?;
    let (start, end) = (
        "/// The value at `s` of the polynomial with Bernstein coefficients",
        "/// The two uses' values at one point",
    );
    for marker in [start, end] {
        let found = text.matches(marker).count();
        if found != 1 {
            return Err(format!(
                "{}: `{marker}` occurs {found} times, not once",
                src.display()
            ));
        }
    }
    let body = text
        .split_once(start)
        .and_then(|(_, rest)| rest.split_once(end))
        .map_or("", |(body, _)| body);
    let body = format!("{start}{body}")
        .replace("pub(crate) fn ", "pub fn ")
        .replace("\nfn bernstein_", "\npub fn bernstein_");
    for name in ["bernstein_value", "bernstein_halves", "bernstein_roots"] {
        if !body.contains(&format!("pub fn {name}(")) {
            return Err(format!("{}: `{name}` not found", src.display()));
        }
    }
    let dir = PathBuf::from(std::env::var("OUT_DIR").map_err(|e| e.to_string())?);
    std::fs::write(dir.join("pin_bernstein_roots.rs"), body).map_err(|e| e.to_string())
}

/// The pin's `topology/brep/validation/spatial.rs` (its `SpatialIndex`, `pub(crate)` at the
/// pin), made public, for the box tree's comparison (`t_btree`): written to
/// `OUT_DIR/pin_spatial.rs` without its module docs, its `use` lines (the test supplies the
/// same names from the pin) and its tests. Every other line is the pin's, unchanged.
fn pin_spatial() -> Result<(), String> {
    let manifest = PathBuf::from(std::env::var("CARGO_MANIFEST_DIR").map_err(|e| e.to_string())?);
    let src = manifest.join(
        "../../../sc-wt/scx-pin/solidcore/crates/solidcore/src/topology/brep/validation/spatial.rs",
    );
    let text = std::fs::read_to_string(&src).map_err(|e| format!("{}: {e}", src.display()))?;
    let body = text.split("#[cfg(test)]").next().unwrap_or("");
    let out: Vec<String> = body
        .lines()
        .filter(|l| !l.starts_with("//!") && !l.starts_with("use "))
        .map(|l| l.replace("pub(crate) ", "pub "))
        .collect();
    let out = out.join("\n");
    if !out.contains("pub struct SpatialIndex") {
        return Err(format!("{}: `SpatialIndex` not found", src.display()));
    }
    let dir = PathBuf::from(std::env::var("OUT_DIR").map_err(|e| e.to_string())?);
    std::fs::write(dir.join("pin_spatial.rs"), out).map_err(|e| e.to_string())
}

/// Checks the pin's commit and writes the generated tables (also run by `scx-pin-record`).
pub fn main() -> std::process::ExitCode {
    // The recorder package (`scx-pin-record`) builds these sources with this cfg.
    println!("cargo:rustc-check-cfg=cfg(scx_pin_recorder)");
    // The pin is linked: its side of the facade and the live comparisons build.
    println!("cargo:rustc-check-cfg=cfg(scx_pin)");
    println!("cargo:rustc-cfg=scx_pin");
    // The pin commit, for the record of the pin's answers (`tests/diff/pin_cache.rs`).
    println!("cargo:rustc-env=SCX_PIN_COMMIT={PIN}");
    match check()
        .and_then(|()| pin_krawczyk())
        .and_then(|()| pin_integrator())
        .and_then(|()| pin_bernstein_roots())
        .and_then(|()| pin_spatial())
    {
        Ok(()) => std::process::ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("scx-difftest build: {e}");
            std::process::ExitCode::FAILURE
        }
    }
}
