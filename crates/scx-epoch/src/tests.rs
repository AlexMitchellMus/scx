// Written for solidcorex. Apache-2.0.
use super::source::{self, KERNEL_CRATES, OUTSIDE};

#[test]
fn the_key_is_the_format_and_the_epoch() {
    assert_eq!(super::KEY.format, scx_record::FORMAT_VERSION);
    assert_eq!(super::EPOCH.len(), 32);
    assert!(
        super::EPOCH
            .bytes()
            .all(|c| c.is_ascii_hexdigit() && !c.is_ascii_uppercase())
    );
    assert_eq!(
        super::KEY.to_string(),
        format!(
            "scx-record {} epoch {}",
            scx_record::FORMAT_VERSION,
            super::EPOCH
        )
    );
}

/// The digest of a fixed set of files, pinned: the same on every host the build script can run
/// on (`x86_64`, `aarch64`; the xplat job runs this test there and on `wasm32`).
#[test]
fn the_digest_of_fixed_files_is_pinned() {
    let files = vec![
        (
            "a/Cargo.toml".to_owned(),
            b"[package]\nname = \"a\"\n".to_vec(),
        ),
        (
            "a/src/lib.rs".to_owned(),
            b"//! doc\npub fn f() -> u8 { 1 } // one\n".to_vec(),
        ),
        (
            "a/src/b.rs".to_owned(),
            b"const S: &str = \"// kept\";\n".to_vec(),
        ),
    ];
    assert_eq!(source::digest(&files), "ac501e3a68c4fa57329f9819fc533639");
}

#[test]
fn comments_and_spacing_alone_keep_the_digest() {
    let one = vec![(
        "x/src/lib.rs".to_owned(),
        b"/// f\npub fn f() -> u8 {\n    1 // one\n}\n".to_vec(),
    )];
    let two = vec![(
        "x/src/lib.rs".to_owned(),
        b"/* a /* nested */ note */ pub fn f() -> u8 { 1 }".to_vec(),
    )];
    assert_eq!(source::digest(&one), source::digest(&two));
    // code, a string's `//` and a non-Rust file's comment all count
    let code = vec![(
        "x/src/lib.rs".to_owned(),
        b"pub fn f() -> u8 { 2 }".to_vec(),
    )];
    assert_ne!(source::digest(&one), source::digest(&code));
    assert_eq!(
        source::rust_code("let s = \"a // b\"; // c"),
        "let s = \"a // b\";"
    );
    assert_eq!(
        source::rust_code("let r = r#\"/* x */\"#;"),
        "let r = r#\"/* x */\"#;"
    );
    assert_eq!(
        source::rust_code("fn f<'a>(c: char) { '/' }"),
        "fn f<'a>(c: char) { '/' }"
    );
    let toml = |t: &[u8]| vec![("x/Cargo.toml".to_owned(), t.to_vec())];
    assert_ne!(
        source::digest(&toml(b"a = 1\n")),
        source::digest(&toml(b"a = 1 # note\n"))
    );
}

/// A file's path and length are hashed with its content: moving bytes between files moves
/// the digest.
#[test]
fn paths_and_lengths_are_part_of_the_digest() {
    let f = |a: &str, b: &str| {
        vec![
            ("p/a.toml".to_owned(), a.as_bytes().to_vec()),
            ("p/b.toml".to_owned(), b.as_bytes().to_vec()),
        ]
    };
    assert_ne!(source::digest(&f("xy", "")), source::digest(&f("x", "y")));
    let renamed = vec![
        ("p/c.toml".to_owned(), b"xy".to_vec()),
        ("p/b.toml".to_owned(), Vec::new()),
    ];
    assert_ne!(source::digest(&f("xy", "")), source::digest(&renamed));
}

#[cfg(not(target_family = "wasm"))]
fn root() -> std::path::PathBuf {
    std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

/// The epoch built in is the digest of the source on the disk now.
#[cfg(not(target_family = "wasm"))]
#[test]
fn the_epoch_is_the_digest_of_the_source() {
    let files = source::collect(&root()).unwrap();
    assert_eq!(source::digest(&files), super::EPOCH);
    assert!(
        files
            .iter()
            .any(|(p, _)| p == "crates/scx-boolean/src/lib.rs")
    );
    // a crate's own tests/ is left out (a test module under src/ is kept: it is source)
    let outside = |p: &str| {
        p.starts_with("crates/scx-testkit/") || p.split('/').nth(2).is_some_and(|d| d == "tests")
    };
    assert!(!files.iter().any(|(p, _)| outside(p)));
}

/// Every workspace member is either a kernel crate or named as outside, and every crate named
/// is a member: a new kernel crate cannot be left out of the epoch.
#[cfg(not(target_family = "wasm"))]
#[test]
fn every_workspace_member_is_listed() {
    let manifest = std::fs::read_to_string(root().join("Cargo.toml")).unwrap();
    let members_at = manifest.find("members = [").unwrap();
    let members: Vec<&str> = manifest[members_at..]
        .split(']')
        .next()
        .unwrap()
        .lines()
        .filter_map(|l| l.trim().strip_prefix('"')?.split('"').next())
        .map(|m| m.rsplit('/').next().unwrap())
        .collect();
    assert!(members.len() > 40, "{members:?}");
    for m in &members {
        assert!(
            KERNEL_CRATES.contains(m) || OUTSIDE.contains(m),
            "workspace member {m} is in neither source::KERNEL_CRATES nor source::OUTSIDE"
        );
    }
    for c in KERNEL_CRATES.iter().chain(OUTSIDE) {
        assert!(
            members.contains(c),
            "{c} is listed but not a workspace member"
        );
    }
}

/// A source the list names that is missing is an error, never skipped.
#[cfg(not(target_family = "wasm"))]
#[test]
fn a_missing_source_is_an_error() {
    let empty = std::env::temp_dir().join("scx-epoch-no-workspace-here");
    let w = source::collect(&empty).unwrap_err();
    assert!(w.contains("cannot read Cargo.lock"), "{w}");
}
