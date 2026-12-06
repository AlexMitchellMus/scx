// Written for solidcorex. Apache-2.0.
//! The check of the solidcore bug catalogue (`docs/12-solidcore-bugs.md`), run by hand:
//! `cargo xtask solidcore-bugs`.
//!
//! An entry is a heading of the form ``### `slug` ``. Code and documents name one as `bug:slug`,
//! or by a link to the catalogue's `#slug`. The command lists each slug used that has no entry,
//! each entry nothing names, and each slug with two entries. No gate runs it (04's docs-drift
//! rule).

use std::collections::{BTreeMap, BTreeSet};
use std::ffi::OsStr;
use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};

use crate::read;

const CATALOGUE: &str = "docs/12-solidcore-bugs.md";
/// This file, whose tests name slugs that do not exist.
const SELF: &str = "xtask/src/bugs.rs";
const DIRS: &[&str] = &["crates", "docs", "xtask"];
const MARKS: &[&str] = &["bug:", "12-solidcore-bugs.md#"];

/// Runs `solidcore-bugs`: a summary, or every mismatch as the error.
pub fn run(root: &Path) -> Result<String, String> {
    let entries = entries(&read(&root.join(CATALOGUE))?);
    let mut files = Vec::new();
    for dir in DIRS {
        walk(&root.join(dir), &mut files)?;
    }
    files.sort();
    let mut used: BTreeMap<String, String> = BTreeMap::new();
    for file in &files {
        let name = file
            .strip_prefix(root)
            .unwrap_or(file)
            .display()
            .to_string();
        if name == CATALOGUE || name == SELF {
            continue;
        }
        for (line, text) in read(file)?.lines().enumerate() {
            for slug in slugs(text) {
                used.entry(slug.to_owned())
                    .or_insert_with(|| format!("{name}:{}", line + 1));
            }
        }
    }
    let wrong = mismatches(&entries, &used);
    if wrong.is_empty() {
        Ok(format!(
            "solidcore-bugs: {} entries, all named",
            entries.len()
        ))
    } else {
        Err(format!("solidcore-bugs:\n{wrong}"))
    }
}

/// The slug of every entry of the catalogue, in its order.
pub(crate) fn entries(text: &str) -> Vec<String> {
    text.lines()
        .filter_map(|l| l.strip_prefix("### `")?.strip_suffix('`'))
        .map(str::to_owned)
        .collect()
}

/// The slugs a line names. A slug has at least one hyphen, so `bug: text` is not one.
pub(crate) fn slugs(line: &str) -> Vec<&str> {
    let mut out = Vec::new();
    for mark in MARKS {
        for rest in line.split(mark).skip(1) {
            let end = rest
                .find(|c: char| !(c.is_ascii_lowercase() || c.is_ascii_digit() || c == '-'))
                .unwrap_or(rest.len());
            let slug = rest.get(..end).unwrap_or("").trim_end_matches('-');
            if slug.contains('-') {
                out.push(slug);
            }
        }
    }
    out
}

/// One line for each mismatch between the entries and the slugs used (with where each is first
/// used).
fn mismatches(entries: &[String], used: &BTreeMap<String, String>) -> String {
    let mut out = String::new();
    let mut seen = BTreeSet::new();
    for e in entries {
        if !seen.insert(e.as_str()) {
            let _ = writeln!(out, "two entries: {e}");
        }
    }
    for (slug, at) in used {
        if !seen.contains(slug.as_str()) {
            let _ = writeln!(out, "no entry: {slug} ({at})");
        }
    }
    for e in seen {
        if !used.contains_key(e) {
            let _ = writeln!(out, "nothing names: {e}");
        }
    }
    out
}

/// The Rust, Markdown and text files under `dir`.
fn walk(dir: &Path, out: &mut Vec<PathBuf>) -> Result<(), String> {
    let read_dir = fs::read_dir(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    for entry in read_dir {
        let path = entry.map_err(|e| format!("{}: {e}", dir.display()))?.path();
        if path.is_dir() {
            if path.file_name() != Some(OsStr::new("target")) {
                walk(&path, out)?;
            }
        } else if matches!(
            path.extension().and_then(OsStr::to_str),
            Some("rs" | "md" | "txt")
        ) {
            out.push(path);
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::{BTreeMap, entries, mismatches, slugs};

    #[test]
    fn a_line_names_its_slugs_and_nothing_else() {
        assert_eq!(
            slugs("/// `bug:lost-hole`, `bug:a-2d-arc`. See 12-solidcore-bugs.md#bad-box."),
            ["lost-hole", "a-2d-arc", "bad-box"]
        );
        assert!(slugs("a bug: the well-known one; `bug:`, bug:word").is_empty());
    }

    #[test]
    fn each_kind_of_mismatch_is_listed() {
        let e = entries("## Bugs\n### `a-b`\n### `c-d`\n### `c-d`\n### Not one\n");
        let used = BTreeMap::from([
            ("a-b".to_owned(), "x.rs:1".to_owned()),
            ("e-f".to_owned(), "y.md:2".to_owned()),
        ]);
        assert_eq!(
            mismatches(&e, &used),
            "two entries: c-d\nno entry: e-f (y.md:2)\nnothing names: c-d\n"
        );
    }
}
