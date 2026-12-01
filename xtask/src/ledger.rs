// Written for solidcorex. Apache-2.0.
//! `cargo xtask sampled-ledger [--check]`: the ledger of the Sampled tier (04 §1, 12-01;
//! research 80 `UK1`), written into `docs/05-status.md` between
//! `<!-- sampled-ledger:begin -->` and `<!-- sampled-ledger:end -->`.
//!
//! - A **site** is a line under `crates/*/src/` that builds a Sampled basis, written as
//!   `owed: Owed::<Kind>` (the field of `Basis::Sampled { owed: Owed::<Kind> }`), outside
//!   the test module of its file (the text after its first `#[cfg(test)]`) and outside
//!   `scx-num`'s `cert.rs`, which defines the kinds. A port marks its result there, by that
//!   literal, so the grep finds it.
//! - A **case** is a count-file line (`crates/scx-difftest/tests/diff/*_count.txt`) holding
//!   `built sampled` and `owed=<Kind>`.
//!
//! The ledger lists each owed kind with its sites and cases. A case whose kind has no site is
//! an error in both modes (a count row the code cannot produce). With `--check` nothing is
//! written and the command fails when the block differs from what it would write; it is a
//! lint, never part of the gate (docs may lag, 04's docs-drift rule).

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};

const BEGIN: &str = "<!-- sampled-ledger:begin -->";
const END: &str = "<!-- sampled-ledger:end -->";
const SITE: &str = "owed: Owed::";

fn rs_files(dir: &Path, out: &mut Vec<PathBuf>) -> Result<(), String> {
    let mut entries: Vec<PathBuf> = fs::read_dir(dir)
        .map_err(|e| format!("{}: {e}", dir.display()))?
        .filter_map(|e| e.ok().map(|e| e.path()))
        .collect();
    entries.sort();
    for p in entries {
        if p.is_dir() {
            rs_files(&p, out)?;
        } else if p.extension().is_some_and(|x| x == "rs") {
            out.push(p);
        }
    }
    Ok(())
}

/// The kind named at the start of `rest` (an identifier).
fn ident(rest: &str) -> &str {
    let end = rest
        .find(|c: char| !(c.is_ascii_alphanumeric() || c == '_'))
        .unwrap_or(rest.len());
    rest.get(..end).unwrap_or("")
}

/// Every site, by kind: `crate/src/path.rs:line`.
pub(crate) fn sites(root: &Path) -> Result<BTreeMap<String, Vec<String>>, String> {
    let crates = root.join("crates");
    let mut dirs: Vec<PathBuf> = fs::read_dir(&crates)
        .map_err(|e| format!("crates: {e}"))?
        .filter_map(|e| e.ok().map(|e| e.path().join("src")))
        .filter(|p| p.is_dir())
        .collect();
    dirs.sort();
    let mut out: BTreeMap<String, Vec<String>> = BTreeMap::new();
    for d in dirs {
        let mut files = Vec::new();
        rs_files(&d, &mut files)?;
        for f in files {
            let rel = f
                .strip_prefix(&crates)
                .map_err(|e| e.to_string())?
                .to_string_lossy()
                .replace('\\', "/");
            if rel == "scx-num/src/cert.rs" {
                continue;
            }
            let text = fs::read_to_string(&f).map_err(|e| format!("{rel}: {e}"))?;
            for (n, line) in text.lines().enumerate() {
                if line.trim_start().starts_with("#[cfg(test)]") {
                    break;
                }
                if line.trim_start().starts_with("//") {
                    continue;
                }
                let mut rest = line;
                while let Some(i) = rest.find(SITE) {
                    let after = rest.get(i + SITE.len()..).unwrap_or("");
                    let kind = ident(after);
                    if !kind.is_empty() {
                        out.entry(kind.to_string())
                            .or_default()
                            .push(format!("{rel}:{}", n + 1));
                    }
                    rest = after;
                }
            }
        }
    }
    Ok(out)
}

/// Every case, by kind: `count file: key`.
pub(crate) fn cases(root: &Path) -> Result<BTreeMap<String, Vec<String>>, String> {
    let dir = root.join("crates/scx-difftest/tests/diff");
    let mut files: Vec<PathBuf> = fs::read_dir(&dir)
        .map_err(|e| format!("{}: {e}", dir.display()))?
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| {
            p.file_name()
                .and_then(|n| n.to_str())
                .is_some_and(|n| n.ends_with("_count.txt"))
        })
        .collect();
    files.sort();
    let mut out: BTreeMap<String, Vec<String>> = BTreeMap::new();
    for f in files {
        let name = f
            .file_stem()
            .and_then(|n| n.to_str())
            .unwrap_or("")
            .to_string();
        let text = fs::read_to_string(&f).map_err(|e| format!("{name}: {e}"))?;
        for line in text.lines() {
            if !line.contains(" built sampled ") {
                continue;
            }
            let key = line.split(' ').next().unwrap_or("");
            let kind = line
                .split(' ')
                .find_map(|w| w.strip_prefix("owed="))
                .ok_or_else(|| format!("{name}: `built sampled` without owed=: {line}"))?;
            out.entry(kind.to_string())
                .or_default()
                .push(format!("{name}: {key}"));
        }
    }
    Ok(out)
}

/// The block between the markers, markers included.
pub(crate) fn render(
    sites: &BTreeMap<String, Vec<String>>,
    cases: &BTreeMap<String, Vec<String>>,
) -> String {
    let mut b = format!(
        "{BEGIN}\n<!-- Generated by `cargo xtask sampled-ledger`; edit outside the markers. -->\n\n"
    );
    if sites.is_empty() && cases.is_empty() {
        b.push_str("No Sampled sites and no `built sampled` count rows: every built result is certified or carries a recorded bound.\n");
    } else {
        b.push_str("| Owed | Sites | Cases |\n|---|---|---|\n");
        let mut kinds: Vec<&String> = sites.keys().chain(cases.keys()).collect();
        kinds.sort();
        kinds.dedup();
        for k in kinds {
            let s = sites.get(k).map_or_else(Vec::new, Clone::clone);
            let c = cases.get(k).map_or_else(Vec::new, Clone::clone);
            let _ = writeln!(
                b,
                "| `{k}` | {} | {} |",
                if s.is_empty() {
                    "none".to_string()
                } else {
                    s.iter()
                        .map(|x| format!("`{x}`"))
                        .collect::<Vec<_>>()
                        .join(", ")
                },
                if c.is_empty() {
                    "none".to_string()
                } else {
                    format!("{}: {}", c.len(), c.join(", "))
                }
            );
        }
    }
    b.push_str(END);
    b
}

/// Replace the text between `BEGIN` and `END` (inclusive) with `block`.
fn splice(text: &str, block: &str) -> Option<String> {
    let a = text.find(BEGIN)?;
    let e = text.get(a..)?.find(END)? + a + END.len();
    Some(format!("{}{block}{}", text.get(..a)?, text.get(e..)?))
}

pub(crate) fn run(root: &Path, args: &[String]) -> Result<String, String> {
    let check = match args {
        [] => false,
        [a] if a == "--check" => true,
        _ => return Err("usage: cargo xtask sampled-ledger [--check]".to_string()),
    };
    let (sites, cases) = (sites(root)?, cases(root)?);
    let orphan: Vec<&String> = cases.keys().filter(|k| !sites.contains_key(*k)).collect();
    if !orphan.is_empty() {
        return Err(format!(
            "sampled-ledger: count rows owe {orphan:?}, which no site produces"
        ));
    }
    let block = render(&sites, &cases);
    let path = root.join("docs/05-status.md");
    let text = fs::read_to_string(&path).map_err(|e| format!("05-status.md: {e}"))?;
    let new = splice(&text, &block).ok_or("05-status.md: no sampled-ledger markers")?;
    let n = sites.values().map(Vec::len).sum::<usize>();
    let m = cases.values().map(Vec::len).sum::<usize>();
    if check {
        if new != text {
            return Err(
                "sampled-ledger: 05's block is stale; run `cargo xtask sampled-ledger`".into(),
            );
        }
        return Ok(format!("sampled-ledger: current ({n} sites, {m} cases)"));
    }
    if new != text {
        fs::write(&path, new).map_err(|e| format!("05-status.md: {e}"))?;
    }
    Ok(format!("sampled-ledger: {n} sites, {m} cases"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_site_and_its_cases_render_one_row() {
        let mut sites = BTreeMap::new();
        sites.insert(
            "RibTrace".to_string(),
            vec!["scx-blend/src/a.rs:3".to_string()],
        );
        let mut cases = BTreeMap::new();
        cases.insert(
            "RibTrace".to_string(),
            vec!["fillets_count: k#3".to_string()],
        );
        let b = render(&sites, &cases);
        assert!(b.contains("| `RibTrace` | `scx-blend/src/a.rs:3` | 1: fillets_count: k#3 |"));
        assert!(b.starts_with(BEGIN) && b.ends_with(END));
        let empty = render(&BTreeMap::new(), &BTreeMap::new());
        assert!(empty.contains("No Sampled sites"));
        let doc = format!("a\n{BEGIN}\nold\n{END}\nb\n");
        assert_eq!(splice(&doc, &empty), Some(format!("a\n{empty}\nb\n")));
    }

    #[test]
    fn ident_stops_at_the_kind() {
        assert_eq!(ident("RibTrace },"), "RibTrace");
        assert_eq!(ident("RailsCross"), "RailsCross");
    }
}
