// Written for solidcorex. Apache-2.0.
//! What the manifests of the crates that may go to crates.io say, kept by a program because
//! there are many of them: `cargo xtask publish-manifests` writes it, and `lint` fails where a
//! manifest says something else (a new dependency without its version, a new crate).
//!
//! - `[workspace.package]` says `publish = false`, and so does every crate under `crates/` that
//!   [`KERNEL`] and [`OWN_VERSION`] do not name.
//! - Each named crate says `publish = ["crates-io"]` and holds copies of the root's `LICENSE` and
//!   `NOTICE`, so that its package has them.
//! - A [`KERNEL`] crate has the workspace's version. All of them are published together, and
//!   each requires the others at exactly that version. A crate of [`OWN_VERSION`] is required at
//!   exactly its version too: a release of the kernel always means the same model.
//! - A development dependency has no version: cargo leaves it out of the package. The kernel
//!   packages leave out `tests/`, `examples/` and `benches/` ([`INCLUDE`]). The unit tests under
//!   `src/` are in them, but many need the test kit: all tests run in this repository.
//! - Only scx's own libraries are published: nothing that serves tests, benchmarks, the case lab or
//!   the comparison with the pinned solidcore, and no published crate depends on such a one.
//!
//! The text of a manifest is checked against what the program writes, and then what cargo makes of
//! every workspace member ([`external::Package::publishing`]), so no spelling gets past.
//!
//! `cargo xtask release VERSION` prepares a release commit: the version, the manifests and every
//! lock file. It commits and publishes nothing.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

use super::{Role, external, layer_roles, own_workspaces, read, strip_comment};

/// The crates released together, at the workspace's version: what SolidCraft builds with, and
/// everything that needs. Not `scx-import-sc`: it reads solidcore's saved bodies, which is
/// SolidCraft's concern, and moves there. Nor `scx-epoch`: a released version names its sources by
/// itself, and SolidCraft keys its cache by its lock file.
const KERNEL: [&str; 46] = [
    "scx-base",
    "scx-num",
    "scx-profile",
    "scx-nurbs",
    "scx-p21",
    "scx-algo",
    "scx-interchange",
    "scx-nurbs-surface",
    "scx-curve",
    "scx-surface",
    "scx-tess-model",
    "scx-forms-model",
    "scx-planar",
    "scx-sketch",
    "scx-teeth",
    "scx-dxf",
    "scx-forms",
    "scx-ssi",
    "scx-brep",
    "scx-record",
    "scx-mass",
    "scx-tess",
    "scx-bodyq",
    "scx-check",
    "scx-stitch",
    "scx-boolean",
    "scx-hlr",
    "scx-make",
    "scx-deform",
    "scx-repair",
    "scx-local",
    "scx-mesh",
    "scx-taper",
    "scx-blend",
    "scx-offset",
    "scx-step",
    "scx-iges",
    "scx-frames",
    "scx-sheetmetal",
    "scx-cadir",
    "scx-prismatic",
    "scx-threads",
    "scx-surfacing",
    "scx-paths",
    "scx-weld",
    "scx-drawing",
];

/// The published crates that have a version of their own.
const OWN_VERSION: [&str; 1] = ["scx-cadir-model"];

/// The files of the root each package holds a copy of.
const LICENCES: [&str; 2] = ["LICENSE", "NOTICE"];

const PUBLISH: &str = "publish = [\"crates-io\"]";
const REPOSITORY: &str = "repository = \"https://github.com/tangency-labs/scx\"";
const INCLUDE: &str = "include = [\"/src\", \"/README.md\", \"/LICENSE\", \"/NOTICE\"]";

fn is_published(name: &str) -> bool {
    KERNEL.contains(&name) || OWN_VERSION.contains(&name)
}

/// The value of `key = "..."` in `table`.
fn string_in(manifest: &str, table: &str, key: &str) -> Option<String> {
    let mut here = false;
    for line in manifest.lines().map(|l| strip_comment(l).trim()) {
        if line.starts_with('[') {
            here = line == table;
        } else if here
            && let Some((k, v)) = line.split_once('=')
            && k.trim() == key
        {
            return Some(v.trim().trim_matches('"').to_owned());
        }
    }
    None
}

/// The version of each published crate.
fn versions(root: &Path) -> Result<BTreeMap<String, String>, String> {
    let version = string_in(
        &read(&root.join("Cargo.toml"))?,
        "[workspace.package]",
        "version",
    )
    .ok_or("Cargo.toml: `[workspace.package]` has no version")?;
    let mut out = BTreeMap::new();
    for name in KERNEL {
        out.insert(name.to_owned(), version.clone());
    }
    for name in OWN_VERSION {
        let manifest = root.join("crates").join(name).join("Cargo.toml");
        let own = string_in(&read(&manifest)?, "[package]", "version")
            .ok_or_else(|| format!("crates/{name}/Cargo.toml: no version of its own"))?;
        out.insert(name.to_owned(), own);
    }
    Ok(out)
}

/// The line of a dependency on the workspace crate `name`, at exactly `version`, right after its
/// path in place of any it had, or at none.
fn dependency_line(line: &str, name: &str, version: Option<&str>) -> Result<String, String> {
    let odd = || format!("not `{name} = {{ path = \"../{name}\" ... }}`: {line}");
    let path = format!("path = \"../{name}\"");
    let (before, after) = line.split_once(&path).ok_or_else(odd)?;
    let after = match after.strip_prefix(", version = \"") {
        Some(rest) => rest.split_once('"').ok_or_else(odd)?.1,
        None => after,
    };
    if strip_comment(before).contains("version") || strip_comment(after).contains("version =") {
        return Err(odd());
    }
    let version = version.map_or_else(String::new, |v| format!(", version = \"={v}\""));
    Ok(format!("{before}{path}{version}{after}"))
}

/// `text`, the manifest of the published crate `name`, as it has to be.
fn rewritten(
    name: &str,
    text: &str,
    versions: &BTreeMap<String, String>,
) -> Result<String, String> {
    let kernel = KERNEL.contains(&name);
    let mut table = String::new();
    let mut out = String::new();
    let mut said = false;
    for line in text.lines() {
        let bare = strip_comment(line).trim();
        if bare.starts_with('[') {
            bare.clone_into(&mut table);
            if bare.contains("dependencies.scx-") {
                return Err(format!("write {bare} as a line of its dependency table"));
            }
        }
        let key = bare.split_once('=').map_or("", |(k, _)| k.trim());
        if kernel && table == "[package]" {
            match key {
                "publish" | "publish.workspace" => {
                    said = true;
                    let _ = writeln!(out, "{PUBLISH}\n{REPOSITORY}\n{INCLUDE}");
                    continue;
                }
                "repository" | "include" | "exclude" => continue,
                "version" => return Err("it must take the workspace's version".to_owned()),
                _ => {}
            }
        }
        if table.ends_with("dependencies]") && key.starts_with("scx-") {
            let version = if table.contains("dev-dependencies") {
                None
            } else {
                Some(versions.get(key).ok_or_else(|| {
                    format!("it depends on {key}, which is not published (xtask/src/publish.rs)")
                })?)
            };
            out.push_str(&dependency_line(line, key, version.map(String::as_str))?);
            out.push('\n');
            continue;
        }
        out.push_str(line);
        out.push('\n');
    }
    if kernel && !said {
        return Err("`[package]` does not say `publish`".to_owned());
    }
    Ok(out)
}

/// What a manifest says of `publish` in `table`, without spaces.
fn says(manifest: &str, table: &str) -> Vec<String> {
    let mut here = false;
    let mut out = Vec::new();
    for line in manifest.lines().map(|l| strip_comment(l).trim()) {
        if line.starts_with('[') {
            here = line == table;
        } else if here && line.starts_with("publish") {
            out.push(line.split_whitespace().collect());
        }
    }
    out
}

/// `lint`'s check: see the notes at the top.
pub(crate) fn check(root: &Path) -> Result<String, String> {
    let mut bad = String::new();
    if says(&read(&root.join("Cargo.toml"))?, "[workspace.package]") != ["publish=false"] {
        bad.push_str("Cargo.toml: `[workspace.package]` does not say `publish = false`\n");
    }
    let versions = versions(root)?;
    for package in external::packages(root)? {
        for e in package.publishing(&versions) {
            let _ = writeln!(bad, "{}: {e}", package.name());
        }
    }
    // The workspaces of their own, which cargo does not list here.
    for dir in apart(root)? {
        let manifest = dir.join("Cargo.toml");
        if says(&read(&manifest)?, "[package]") != ["publish=false"] {
            let _ = writeln!(
                bad,
                "{}: does not say `publish = false`",
                manifest.display()
            );
        }
    }
    let mut found = 0_usize;
    let dirs = fs::read_dir(root.join("crates")).map_err(|e| format!("crates: {e}"))?;
    for dir in dirs {
        let dir = dir.map_err(|e| format!("crates: {e}"))?.path();
        let manifest = dir.join("Cargo.toml");
        if !manifest.is_file() {
            continue;
        }
        let name = dir
            .file_name()
            .map_or_default(|n| n.to_string_lossy().into_owned());
        let text = read(&manifest)?;
        if !is_published(&name) {
            continue;
        }
        found += 1;
        match rewritten(&name, &text, &versions) {
            Ok(right) if right == text => {}
            Ok(_) => {
                let _ = writeln!(
                    bad,
                    "crates/{name}/Cargo.toml: run `cargo xtask publish-manifests`"
                );
            }
            Err(e) => {
                let _ = writeln!(bad, "crates/{name}/Cargo.toml: {e}");
            }
        }
        for file in LICENCES {
            if read(&dir.join(file))? != read(&root.join(file))? {
                let _ = writeln!(bad, "crates/{name}/{file} is not the root's");
            }
        }
    }
    if found != KERNEL.len() + OWN_VERSION.len() {
        let _ = writeln!(
            bad,
            "xtask/src/publish.rs names a crate that is not in crates/"
        );
    }
    // Only scx's own libraries: nothing for tests, benchmarks, the case lab or the pin.
    let layers = layer_roles(root)?;
    for name in KERNEL.iter().chain(&OWN_VERSION) {
        let role = layers.roles.iter().find(|(n, _)| n == name).map(|r| r.1);
        if !matches!(role, Some(Role::Library(_))) {
            let _ = writeln!(
                bad,
                "{name} is not a library in layers.txt: it can't be published"
            );
        }
    }
    if bad.is_empty() {
        Ok(format!("published crates: {found} as they should be"))
    } else {
        Err(format!("published crates:\n{bad}"))
    }
}

/// `publish-manifests`: writes the manifests and the licence copies.
pub(crate) fn write(root: &Path) -> Result<String, String> {
    let versions = versions(root)?;
    let mut changed = 0_usize;
    for name in KERNEL.iter().chain(&OWN_VERSION) {
        let dir = root.join("crates").join(name);
        let manifest = dir.join("Cargo.toml");
        let text = read(&manifest)?;
        let right = rewritten(name, &text, &versions)
            .map_err(|e| format!("crates/{name}/Cargo.toml: {e}"))?;
        if right != text {
            fs::write(&manifest, right).map_err(|e| format!("{}: {e}", manifest.display()))?;
            changed += 1;
        }
        for file in LICENCES {
            fs::copy(root.join(file), dir.join(file))
                .map_err(|e| format!("crates/{name}/{file}: {e}"))?;
        }
    }
    Ok(format!("publish-manifests: {changed} manifests changed"))
}

/// The text of a lock file with the entries of this workspace's crates `names` moved from version
/// `old` to `new`. Nothing else changes: an entry with a source is somebody else's crate.
fn relocked(lock: &str, names: &[String], old: &str, new: &str) -> String {
    let from = format!("version = \"{old}\"");
    let to = format!("version = \"{new}\"");
    let entries: Vec<String> = lock
        .split("\n\n")
        .map(|entry| {
            let has = |line: &str| entry.lines().any(|l| l == line);
            let ours = names.iter().any(|n| has(&format!("name = \"{n}\"")))
                && !entry.lines().any(|l| l.starts_with("source = "));
            if ours && has(&from) {
                entry.replacen(&from, &to, 1)
            } else {
                entry.to_owned()
            }
        })
        .collect();
    entries.join("\n\n")
}

/// The crates that are workspaces of their own: those the root manifest excludes, and the
/// prototypes. They take this workspace's crates by path.
fn apart(root: &Path) -> Result<Vec<PathBuf>, String> {
    let mut out: Vec<_> = own_workspaces(root)?.iter().map(|d| root.join(d)).collect();
    for dir in fs::read_dir(root.join("prototypes")).map_err(|e| format!("prototypes: {e}"))? {
        let dir = dir.map_err(|e| format!("prototypes: {e}"))?.path();
        if dir.join("Cargo.toml").is_file() {
            out.push(dir);
        }
    }
    out.sort();
    Ok(out)
}

/// Every lock file with crates of this workspace in it: the root's, and those of [`apart`].
fn locks(root: &Path) -> Result<Vec<PathBuf>, String> {
    let mut out = vec![root.join("Cargo.lock")];
    out.extend(apart(root)?.iter().map(|d| d.join("Cargo.lock")));
    out.retain(|p| p.is_file());
    Ok(out)
}

/// Whether cargo takes the lock file beside `manifest` as it is.
fn locked(manifest: &Path) -> Result<(), String> {
    let out = Command::new("cargo")
        .args(["metadata", "--locked", "--format-version", "1"])
        .arg("--manifest-path")
        .arg(manifest)
        .output()
        .map_err(|e| format!("cargo: {e}"))?;
    if out.status.success() {
        Ok(())
    } else {
        Err(String::from_utf8_lossy(&out.stderr).into_owned())
    }
}

/// The three numbers of a version like `0.2.0`.
fn numbers(version: &str) -> Result<[u32; 3], String> {
    let number = |n: &str| {
        let plain = n.bytes().all(|b| b.is_ascii_digit()) && (n == "0" || !n.starts_with('0'));
        n.parse().ok().filter(|_| plain)
    };
    let all: Option<Vec<u32>> = version.split('.').map(number).collect();
    all.and_then(|v| v.try_into().ok())
        .ok_or_else(|| format!("{version} is not a version like 0.2.0"))
}

/// `release VERSION`: see the notes at the top.
pub(crate) fn release(root: &Path, args: &[String]) -> Result<String, String> {
    let [version] = args else {
        return Err("usage: cargo xtask release <version>".to_owned());
    };
    let path = root.join("Cargo.toml");
    let text = read(&path)?;
    let old = string_in(&text, "[workspace.package]", "version")
        .ok_or("Cargo.toml: `[workspace.package]` has no version")?;
    // The same version again is for the first release, which the workspace's version names already.
    if numbers(version)? < numbers(&old)? {
        return Err(format!("{version} is below the present version, {old}"));
    }
    let (head, tail) = text
        .split_once("[workspace.package]")
        .ok_or("Cargo.toml: no `[workspace.package]`")?;
    let tail = tail.replacen(
        &format!("\nversion = \"{old}\""),
        &format!("\nversion = \"{version}\""),
        1,
    );
    fs::write(&path, format!("{head}[workspace.package]{tail}"))
        .map_err(|e| format!("Cargo.toml: {e}"))?;
    println!("{}", write(root)?);
    let now = string_in(&read(&path)?, "[workspace.package]", "version");
    if now.as_deref() != Some(version) {
        return Err(format!("Cargo.toml: could not set the version {version}"));
    }
    // Members that take the workspace's version: the crates whose entries move in every lock file.
    let members: Vec<_> = external::packages(root)?
        .iter()
        .filter(|p| p.version() == version && !OWN_VERSION.contains(&p.name()))
        .map(|p| p.name().to_owned())
        .collect();
    for lock in locks(root)? {
        let text = read(&lock)?;
        fs::write(&lock, relocked(&text, &members, &old, version))
            .map_err(|e| format!("{}: {e}", lock.display()))?;
    }
    // What links the pin can't be read without it; its entries are of the same kind.
    let pinned = root.join(".scx-pin").exists();
    for lock in locks(root)? {
        let manifest = lock.with_file_name("Cargo.toml");
        let own = manifest != path; // the root only names the link, to keep it out
        if own && !pinned && read(&manifest)?.contains(".scx-pin") {
            println!("{}: not checked, no pin checkout", lock.display());
            continue;
        }
        locked(&manifest).map_err(|e| format!("{}: {e}", lock.display()))?;
    }
    Ok(format!(
        "release: {old} to {version}. Commit this, and publish that commit once it is on main."
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn versions() -> BTreeMap<String, String> {
        [("scx-num", "0.2.0"), ("scx-cadir-model", "0.1.0")]
            .map(|(n, r)| (n.to_owned(), r.to_owned()))
            .into()
    }

    #[test]
    fn a_manifest_is_rewritten_once() {
        let text = "[package]\nname = \"scx-algo\"\nversion.workspace = true\npublish.workspace = true\n\n\
            [dependencies]\n# why\nscx-num = { path = \"../scx-num\", features = [\"x\"] }\n\
            scx-cadir-model = { path = \"../scx-cadir-model\", version = \"0.0.9\" } # note\n\n\
            [dev-dependencies]\nscx-testkit = { path = \"../scx-testkit\" }\n\
            scx-num = { path = \"../scx-num\", version = \"=0.1.0\" }\n";
        let once = rewritten("scx-algo", text, &versions()).unwrap();
        assert_eq!(
            once,
            format!(
                "[package]\nname = \"scx-algo\"\nversion.workspace = true\n{PUBLISH}\n{REPOSITORY}\n{INCLUDE}\n\n\
                [dependencies]\n# why\nscx-num = {{ path = \"../scx-num\", version = \"=0.2.0\", features = [\"x\"] }}\n\
                scx-cadir-model = {{ path = \"../scx-cadir-model\", version = \"=0.1.0\" }} # note\n\n\
                [dev-dependencies]\nscx-testkit = {{ path = \"../scx-testkit\" }}\n\
                scx-num = {{ path = \"../scx-num\" }}\n"
            )
        );
        assert_eq!(rewritten("scx-algo", &once, &versions()).unwrap(), once);
    }

    #[test]
    fn a_lock_moves_only_this_workspaces_entries() {
        let entry = |n: &str, v: &str, rest: &str| {
            format!("[[package]]\nname = \"{n}\"\nversion = \"{v}\"\n{rest}")
        };
        let registry = "source = \"registry+https://github.com/rust-lang/crates.io-index\"\n";
        let lock = |ours: &str| {
            [
                "# made by cargo\nversion = 4\n".to_owned(),
                entry("other", "0.1.0", registry),
                entry("scx-cadir-model", "0.1.0", ""),
                entry("scx-lab", "0.1.0", "dependencies = [\n \"scx-num\",\n]\n"),
                entry("scx-num", "0.1.0", registry),
                entry("scx-num", ours, ""),
            ]
            .join("\n")
        };
        let names = ["scx-num".to_owned()];
        assert_eq!(
            relocked(&lock("0.1.0"), &names, "0.1.0", "0.1.1"),
            lock("0.1.1")
        );
    }

    #[test]
    fn versions_are_three_plain_numbers_in_order() {
        assert_eq!(numbers("0.10.2"), Ok([0, 10, 2]));
        assert!(numbers("0.10.0") > numbers("0.9.9"));
        for bad in ["0.1", "0.1.0.0", "0.1.x", "0.+1.0", "0.01.0", "", "0..1"] {
            assert!(numbers(bad).is_err(), "{bad}");
        }
    }

    #[test]
    fn what_cannot_be_published_is_refused() {
        let head = "[package]\nname = \"scx-algo\"\npublish.workspace = true\n";
        let unpublished = format!("{head}[dependencies]\nscx-qif = {{ path = \"../scx-qif\" }}\n");
        let e = rewritten("scx-algo", &unpublished, &versions()).unwrap_err();
        assert!(e.contains("scx-qif, which is not published"), "{e}");
        let odd = format!(
            "{head}[dependencies]\nscx-num = {{ version = \"1\", path = \"../scx-num\" }}\n"
        );
        assert!(rewritten("scx-algo", &odd, &versions()).is_err());
        assert!(rewritten("scx-algo", "[package]\n", &versions()).is_err());
        let table = format!("{head}[dependencies.scx-num]\npath = \"../scx-num\"\n");
        assert!(rewritten("scx-algo", &table, &versions()).is_err());
        let own = format!("{head}version = \"0.3.0\"\n");
        assert!(rewritten("scx-algo", &own, &versions()).is_err());
    }

    #[test]
    fn what_a_manifest_says_of_being_published_is_read_from_its_table() {
        let of = |text: &str| says(text, "[package]");
        assert_eq!(
            of("[package]\npublish = false # never\n"),
            ["publish=false"]
        );
        assert_eq!(
            of("[package]\npublish.workspace = true\n[lints]\npublish = false\n"),
            ["publish.workspace=true"]
        );
        assert_eq!(
            of("[package]\npublish = [\"crates-io\"]\n"),
            ["publish=[\"crates-io\"]"]
        );
        assert!(of("[package]\n# publish = false\n").is_empty());
    }
}
