// Written for solidcorex. Apache-2.0.
//! `cargo xtask lint` rule: no `Display` impl formats with Debug (PF519, research 90 N5).
//!
//! An error's `Display` text is worded at the level of the operation. Entity ids stay as typed
//! fields on the error and are never formatted in; the app words what its user sees. So the
//! body of an `impl Display for ...` holds no `{:?}`, `{x:?}`, `{x:#?}` or other Debug
//! placeholder, and no `Debug::fmt` call. The scan is textual: it covers the impl body itself,
//! not a helper it calls.

use std::fmt::Write as _;
use std::path::Path;

/// The 1-based lines of `text`, inside an `impl ... Display for ...` body, that format with
/// Debug, each with its trimmed text.
pub fn debug_in_display(text: &str) -> Vec<(usize, String)> {
    let mut out = Vec::new();
    // Inside a Display impl: its brace depth, and whether its first `{` has come.
    let mut inside: Option<(i32, bool)> = None;
    for (n, raw) in text.lines().enumerate() {
        let line = raw.split("//").next().unwrap_or("");
        let (mut depth, mut opened) = match inside {
            Some(state) => state,
            None if is_display_head(raw.trim_start()) => (0, false),
            None => continue,
        };
        if opened && has_debug_placeholder(line) {
            out.push((n + 1, raw.trim().to_string()));
        }
        for c in line.chars() {
            match c {
                '{' => {
                    depth += 1;
                    opened = true;
                }
                '}' => depth -= 1,
                _ => {}
            }
        }
        inside = if opened && depth <= 0 {
            None
        } else {
            Some((depth, opened))
        };
    }
    out
}

/// `impl Display for`, `impl<T> fmt::Display for`, `impl std::fmt::Display for` and the like.
fn is_display_head(head: &str) -> bool {
    head.starts_with("impl")
        && head
            .find("Display for ")
            .is_some_and(|at| head[..at].trim_end().ends_with(['>', ':', 'l']))
}

/// A `{...}` placeholder whose spec ends in `?`, or a `Debug::fmt` call.
fn has_debug_placeholder(line: &str) -> bool {
    if line.contains("Debug::fmt") {
        return true;
    }
    let mut rest = line;
    while let Some(open) = rest.find('{') {
        rest = &rest[open + 1..];
        if let Some(after) = rest.strip_prefix('{') {
            rest = after;
            continue;
        }
        let Some(close) = rest.find('}') else {
            break;
        };
        let inner = &rest[..close];
        if inner
            .split_once(':')
            .is_some_and(|(_, spec)| spec.ends_with('?'))
        {
            return true;
        }
        rest = &rest[close..];
    }
    false
}

/// Scan every `.rs` file under `crates/` and `xtask/`.
pub fn check(root: &Path) -> Result<String, String> {
    let mut files = Vec::new();
    for dir in ["crates", "xtask"] {
        let d = root.join(dir);
        if d.is_dir() {
            super::rust_files(&d, &mut files)?;
        }
    }
    let mut bad = String::new();
    for f in &files {
        let text = super::read(f)?;
        let shown = f.strip_prefix(root).unwrap_or(f).display().to_string();
        // This file's test fixtures hold Display impls with Debug, as text.
        if f.ends_with("xtask/src/display_lint.rs") {
            continue;
        }
        for (line, src) in debug_in_display(&text) {
            let _ = writeln!(bad, "{shown}:{line}: {src}");
        }
    }
    if bad.is_empty() {
        Ok(format!(
            "display: {} files, no Debug in a Display impl",
            files.len()
        ))
    } else {
        Err(format!(
            "display: Debug output in a Display impl (PF519: word it at the operation level; ids stay fields):\n{bad}"
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::debug_in_display;

    #[test]
    fn flags_debug_placeholders_in_display_only() {
        let src = "\
impl fmt::Display for E {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, \"edge {edge:?} is gone\")
    }
}
impl fmt::Debug for E {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, \"{self:?}\")
    }
}
";
        let hits = debug_in_display(src);
        assert_eq!(hits.len(), 1);
        assert_eq!(hits[0].0, 3);
    }

    #[test]
    fn plain_and_spec_placeholders_pass() {
        let src = "\
impl std::fmt::Display for E<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, \"{{?}} {x} {y:.3} {z:e} {w:>4}\")
    }
}
";
        assert!(debug_in_display(src).is_empty());
    }

    #[test]
    fn catches_alternate_width_and_debug_fmt() {
        let src = "\
impl<T: X> Display for E<T> {
    fn fmt(&self, f: &mut Formatter<'_>) -> Result {
        write!(f, \"{a:#?} {:>6?}\", 1)?;
        fmt::Debug::fmt(self, f)
    }
}
";
        assert_eq!(debug_in_display(src).len(), 2);
    }
}
