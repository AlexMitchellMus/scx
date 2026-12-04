// Written for solidcorex. Apache-2.0.
//! One test program per big crate (TB1, 12-04). A crate with `tests/all.rs` builds all its
//! integration tests as that one program: `autotests = false` and a single `[[test]]` in its
//! manifest, and `all.rs` holding a sorted `mod <file>;` for every file of `tests/`.
//!
//! The trap is a test file left out of `all.rs`: it is never compiled or run. `lint` fails on
//! any `tests/*.rs`, `tests/*/main.rs` or helper `tests/*/mod.rs` that `all.rs` does not list, on a listed file that is
//! gone, and on a manifest that still auto-discovers the files. `cargo xtask test-list
//! [crate ...]` rewrites `all.rs` from the directory (every crate that has one by default).

use std::fmt::Write as _;
use std::fs;
use std::path::Path;

/// The header and doc line of a written `all.rs`.
const HEAD: &str = "// Written for solidcorex. Apache-2.0.\n//! All of this crate's integration tests as one test program: each file of `tests/` is a module\n//! here. `cargo xtask test-list` rewrites this list; `cargo xtask lint` fails on a file missing.\n\n";

/// The test files of a `tests/` directory as module names, sorted: `x.rs` and `x/main.rs`.
fn on_disk(tests: &Path) -> Vec<String> {
    let mut v = Vec::new();
    for e in fs::read_dir(tests).into_iter().flatten().flatten() {
        let path = e.path();
        let name = e.file_name().to_string_lossy().to_string();
        if path.is_dir() {
            // `x/main.rs` is a test of its own; `x/mod.rs` alone is a helper module the tests share.
            if path.join("main.rs").exists() || path.join("mod.rs").exists() {
                v.push(name);
            }
        } else if let Some(stem) = name.strip_suffix(".rs")
            && stem != "all"
        {
            v.push(stem.to_string());
        }
    }
    v.sort();
    v
}

/// The module names an `all.rs` declares, in order.
fn listed(text: &str) -> Vec<String> {
    text.lines()
        .filter_map(|l| l.trim().strip_prefix("mod ")?.strip_suffix(';'))
        .map(|n| n.trim().to_string())
        .collect()
}

/// An `all.rs` for `names`; a directory with a `main.rs` points at it, one with a `mod.rs` is a
/// helper module the test files reach as `crate::<name>`.
fn render(tests: &Path, names: &[String]) -> String {
    let mut s = HEAD.to_string();
    for n in names {
        if tests.join(n).join("main.rs").exists() {
            let _ = writeln!(s, "#[path = \"{n}/main.rs\"]");
        }
        let _ = writeln!(s, "mod {n};");
    }
    s
}

/// What is wrong between the files and the list, one line each.
fn problems(on_disk: &[String], listed: &[String]) -> Vec<String> {
    let mut v = Vec::new();
    for n in on_disk {
        if !listed.contains(n) {
            v.push(format!(
                "tests/{n} is not listed in tests/all.rs (it would never run)"
            ));
        }
    }
    for n in listed {
        if !on_disk.contains(n) {
            v.push(format!("tests/all.rs lists {n}, which is gone"));
        }
    }
    let mut seen = listed.to_vec();
    seen.sort();
    if let Some([a, _]) = seen.windows(2).find(|w| matches!(w, [a, b] if a == b)) {
        v.push(format!("tests/all.rs lists {a} twice"));
    }
    v
}

/// The crates with a `tests/all.rs`.
fn crates(root: &Path) -> Vec<String> {
    let mut v: Vec<String> = fs::read_dir(root.join("crates"))
        .into_iter()
        .flatten()
        .flatten()
        .filter(|e| e.path().join("tests/all.rs").is_file())
        .map(|e| e.file_name().to_string_lossy().to_string())
        .collect();
    v.sort();
    v
}

/// `lint`'s check.
pub fn check(root: &Path) -> Result<String, String> {
    let names = crates(root);
    let mut bad = String::new();
    for c in &names {
        let dir = root.join("crates").join(c);
        let tests = dir.join("tests");
        let text = fs::read_to_string(tests.join("all.rs")).map_err(|e| format!("{c}: {e}"))?;
        for p in problems(&on_disk(&tests), &listed(&text)) {
            let _ = writeln!(bad, "{c}: {p}");
        }
        let manifest = fs::read_to_string(dir.join("Cargo.toml")).unwrap_or_default();
        if !manifest.contains("autotests = false") {
            let _ = writeln!(bad, "{c}: Cargo.toml lacks `autotests = false`");
        }
    }
    if bad.is_empty() {
        Ok(format!(
            "test programs: {} crates, every test file listed",
            names.len()
        ))
    } else {
        Err(format!(
            "test programs (run `cargo xtask test-list`):\n{bad}"
        ))
    }
}

/// `cargo xtask test-list [crate ...]`: rewrite `tests/all.rs` of the crates named (default
/// every crate that has one).
pub fn run(root: &Path, args: &[String]) -> Result<String, String> {
    let names = if args.is_empty() {
        crates(root)
    } else {
        args.to_vec()
    };
    for c in &names {
        let tests = root.join("crates").join(c).join("tests");
        let text = render(&tests, &on_disk(&tests));
        fs::write(tests.join("all.rs"), text).map_err(|e| format!("{c}: {e}"))?;
    }
    Ok(format!("test-list: wrote {} crates", names.len()))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_test_file_missing_from_all_rs_or_gone_is_reported() {
        let s = |v: &[&str]| v.iter().map(ToString::to_string).collect::<Vec<_>>();
        assert!(problems(&s(&["a", "b"]), &s(&["a", "b"])).is_empty());
        let p = problems(&s(&["a", "b", "c"]), &s(&["a", "b"]));
        assert_eq!(p.len(), 1);
        assert!(p[0].contains("tests/c") && p[0].contains("never run"));
        let p = problems(&s(&["a"]), &s(&["a", "z"]));
        assert_eq!(p.len(), 1);
        assert!(p[0].contains("lists z") && p[0].contains("gone"));
        assert_eq!(problems(&s(&["a"]), &s(&["a", "a"])).len(), 1);
    }

    #[test]
    fn all_rs_is_written_sorted_and_read_back() {
        let dir = std::env::temp_dir().join(format!("xtask-tb1-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(dir.join("big")).unwrap();
        fs::create_dir_all(dir.join("help")).unwrap();
        fs::create_dir_all(dir.join("empty")).unwrap();
        for f in [
            "zeta.rs",
            "alpha.rs",
            "all.rs",
            "big/main.rs",
            "help/mod.rs",
            "notes.txt",
        ] {
            fs::write(dir.join(f), "").unwrap();
        }
        let names = on_disk(&dir);
        assert_eq!(names, ["alpha", "big", "help", "zeta"]);
        let text = render(&dir, &names);
        assert!(text.contains("#[path = \"big/main.rs\"]\nmod big;"));
        assert!(text.contains("\nmod help;") && !text.contains("help/mod.rs"));
        assert_eq!(listed(&text), names);
        fs::remove_dir_all(&dir).unwrap();
    }
}
