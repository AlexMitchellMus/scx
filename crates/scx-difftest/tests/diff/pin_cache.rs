// Written for solidcorex. Apache-2.0.
//! The pin's recorded answers (87 QK5; 80 QK10).
//!
//! The pin is a fixed commit, so its answer to a case is a function of that commit, the
//! case's inputs and the code that asks the pin and reads its answer back (the driver). The
//! tests read those answers from checked-in files and never call the pin; the recorder
//! package `scx-pin-record` is the one place that runs the pin and writes the files. This
//! module is compiled into both: the recorder builds the test sources with
//! `cfg(scx_pin_recorder)`, which turns on [`Pins::record`] and the tests' pin drivers.
//!
//! **File.** The first line is `# pin <commit> driver <hash>`; every other line is
//! `<case name> <input hash> <answer tokens>`, sorted by name. Tokens are separated by one
//! space; a float is its 16 hex digits of bits (exact), an integer is decimal, a string is
//! percent-escaped (empty is a lone `%`). Line order and content are deterministic, so a
//! re-record that changes nothing changes no byte. Each case name must occur once, even
//! when the answers agree. Only an explicit full recording ignores the old active file.
//!
//! **The driver hash** is FNV-1a over the driver sources a test names: the regions of each
//! source between `// pin driver: begin` and `// pin driver: end` lines, or the whole file
//! when it marks none. A change there (what the pin is asked, how its answer is read back
//! and encoded) changes the header.
//!
//! **When a test fails.** A file whose header names another pin commit or driver hash, a
//! case the file lacks, or a case whose input hash differs fails with the command that
//! regenerates it ([`regen`]). The recorder adds only the missing or changed cases by
//! default, and rewrites every row when the header changed or with `--all`.
//!
//! **Retired records.** The restructure (#25327) moved some of the pin's code out of
//! solidcore into the app (the cell-grid planner, sheet-metal development). Its answers were
//! last recorded at [`RETIRED_AT`]; those records are kept as they are and read with
//! [`Pins::retired`]. They are never recorded again: the driver went with the code.

#![allow(clippy::panic, clippy::expect_used)]

use std::collections::BTreeMap;

// `PIN`, the pin commit the records must come from: `build.rs` writes it (an included file, so
// a build cache keys the binary by it), and the recorder's build script checks the checkout.
include!(concat!(env!("OUT_DIR"), "/pin.rs"));

/// The last pin commit that had the code a retired record answers for ([`Pins::retired`]).
pub const RETIRED_AT: &str = "ca720fa791dbd50fbadcda6916574ae11872b529";

/// The directory of the test sources and record files, from either package.
pub const DIR: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../scx-difftest/tests/diff/");

const BEGIN: &str = "// pin driver: begin";
const END: &str = "// pin driver: end";

/// FNV-1a of `text`: the hash of a case's inputs.
pub fn hash(text: &str) -> u64 {
    feed(0xcbf2_9ce4_8422_2325, text)
}

fn feed(h: u64, text: &str) -> u64 {
    text.bytes()
        .fold(h, |h, b| (h ^ u64::from(b)).wrapping_mul(0x0100_0000_01b3))
}

/// The hash of the driver sources `files` (names under [`DIR`]): each file's name and its
/// marked regions, or its whole text when it marks none.
pub fn driver_hash(files: &[&str]) -> u64 {
    let mut h = hash("pin driver");
    for f in files {
        let text = std::fs::read_to_string(format!("{DIR}{f}"))
            .unwrap_or_else(|e| panic!("pin driver source {f}: {e}"));
        h = feed(h, f);
        if text.lines().any(|l| l.trim() == BEGIN) {
            let mut inside = false;
            for l in text.lines() {
                match l.trim() {
                    BEGIN => inside = true,
                    END => inside = false,
                    _ if inside => {
                        h = feed(h, l);
                        h = feed(h, "\n");
                    }
                    _ => {}
                }
            }
        } else {
            h = feed(h, &text);
        }
    }
    h
}

/// The command that regenerates the record of recorder `name` (`--all` rewrites every row).
pub fn regen(name: &str) -> String {
    format!("cargo run --manifest-path crates/scx-pin-record/Cargo.toml --example record -- {name}")
}

/// One record file.
pub struct Pins {
    /// The recorder's name for this file (what [`regen`] takes).
    name: String,
    path: String,
    header: String,
    /// Whether it is a retired record ([`Pins::retired`]), which cannot be regenerated.
    retired: bool,
    /// The file's rows; when recording in full, none.
    rows: BTreeMap<String, String>,
    /// The answers recorded by this run.
    #[cfg(any(scx_pin_recorder, test))]
    added: std::sync::Mutex<BTreeMap<String, String>>,
}

enum Mode {
    Check,
    Incremental,
    All,
}

fn parse<'a>(path: &str, text: &'a str) -> (Option<&'a str>, BTreeMap<String, String>) {
    let mut lines = text.lines().enumerate();
    let head = lines.next().map(|(_, line)| line);
    let mut seen = BTreeMap::new();
    for (i, line) in lines {
        let Some((name, row)) = line.split_once(' ') else {
            continue;
        };
        let number = i + 1;
        if let Some((first, previous)) = seen.insert(name, (number, row)) {
            // The input hash precedes the answer and is not one of its tokens.
            fn answer(r: &str) -> Option<&str> {
                r.split_once(' ').map(|(_, tokens)| tokens)
            }
            let kind = if answer(previous) == answer(row) {
                "identical"
            } else {
                "conflicting"
            };
            panic!(
                "pin record {path}: duplicate case {name} on lines {first} and {number} with {kind} answers"
            );
        }
    }
    let rows = seen
        .into_iter()
        .map(|(name, (_, row))| (name.to_owned(), row.to_owned()))
        .collect();
    (head, rows)
}

impl Pins {
    /// Opens the record `file` (a name under [`DIR`]) of recorder `name`, whose pin driver
    /// lives in `drivers` (see [`driver_hash`]).
    pub fn open(name: &str, file: &str, drivers: &[&str]) -> Self {
        let path = format!("{DIR}{file}");
        let header = format!("# pin {PIN} driver {:016x}", driver_hash(drivers));
        #[cfg(scx_pin_recorder)]
        let mode = if all() { Mode::All } else { Mode::Incremental };
        #[cfg(not(scx_pin_recorder))]
        let mode = Mode::Check;
        Self::active(name, path, header, mode)
    }

    fn active(name: &str, path: String, header: String, mode: Mode) -> Self {
        let mut rows = BTreeMap::new();
        if !matches!(mode, Mode::All) {
            let text = std::fs::read_to_string(&path).ok();
            // Even a stale header must not let an incremental refresh erase a conflict.
            let (head, parsed) = text.as_deref().map(|t| parse(&path, t)).unwrap_or_default();
            let head = head.unwrap_or("(none)");
            if head == header {
                rows = parsed;
            } else if matches!(mode, Mode::Check) {
                let why = if head.starts_with(&format!("# pin {PIN} ")) {
                    "the code that drives the pin changed since it was made"
                } else {
                    "it is missing or was made against another pin"
                };
                panic!(
                    "the pin record {path}: {why} (`{head}`, now `{header}`): regenerate it with `{}`",
                    regen(name)
                );
            }
        }
        Self {
            name: name.to_owned(),
            path,
            header,
            retired: false,
            rows,
            #[cfg(any(scx_pin_recorder, test))]
            added: std::sync::Mutex::new(BTreeMap::new()),
        }
    }

    /// Opens the retired record `file` of the former recorder `name`: answers of code the pin
    /// no longer has, recorded at [`RETIRED_AT`]. Fails unless the file names that commit.
    pub fn retired(name: &str, file: &str) -> Self {
        Self::retired_at(name, format!("{DIR}{file}"))
    }

    fn retired_at(name: &str, path: String) -> Self {
        let text = std::fs::read_to_string(&path)
            .unwrap_or_else(|e| panic!("the retired pin record {path}: {e}"));
        let (head, rows) = parse(&path, &text);
        let head = head.unwrap_or("(none)").to_owned();
        assert!(
            head.starts_with(&format!("# pin {RETIRED_AT} ")),
            "the retired pin record {path} must come from {RETIRED_AT} (`{head}`)"
        );
        Self {
            name: name.to_owned(),
            path,
            header: head,
            retired: true,
            rows,
            #[cfg(any(scx_pin_recorder, test))]
            added: std::sync::Mutex::new(BTreeMap::new()),
        }
    }

    /// Whether the record holds case `name` (with any inputs).
    pub fn has(&self, name: &str) -> bool {
        self.rows.contains_key(&esc(name))
    }

    /// The recorded answer to case `name` whose inputs hash to `inputs`, decoded by `dec`.
    /// Fails, naming the command that regenerates it, when the record lacks the case or its
    /// inputs changed.
    pub fn answer<T>(
        &self,
        name: &str,
        inputs: u64,
        dec: impl FnOnce(&mut Dec<'_>) -> Result<T, String>,
    ) -> T {
        let path = &self.path;
        let redo = if self.retired {
            format!(
                "it is retired at {RETIRED_AT} and cannot be regenerated; keep the case's inputs"
            )
        } else {
            format!("regenerate it with `{}`", regen(&self.name))
        };
        let Some(row) = self.rows.get(&esc(name)) else {
            panic!("case {name} is not in the pin record {path}: {redo}");
        };
        let (h, rest) = row.split_once(' ').unwrap_or((row, ""));
        if h != format!("{inputs:016x}") {
            panic!("case {name}: its inputs changed since the pin record {path} was made: {redo}");
        }
        let mut d = Dec(rest.split(' '));
        match dec(&mut d) {
            Ok(t) if d.0.next().is_none() => t,
            Ok(_) => panic!("case {name}: the record {path} has trailing tokens: {redo}"),
            Err(e) => panic!("case {name}: the record {path} is unreadable ({e}): {redo}"),
        }
    }
}

#[cfg(scx_pin_recorder)]
static ALL: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

/// The recorder rewrites every row (`--all`).
#[cfg(scx_pin_recorder)]
pub fn set_all() {
    ALL.store(true, std::sync::atomic::Ordering::Relaxed);
}

#[cfg(scx_pin_recorder)]
fn all() -> bool {
    ALL.load(std::sync::atomic::Ordering::Relaxed)
}

#[cfg(any(scx_pin_recorder, test))]
impl Pins {
    /// Records case `name` (inputs hashing to `inputs`): runs `live` and encodes its answer
    /// with `enc`, unless the record already holds the case with these inputs.
    pub fn record<T>(
        &self,
        name: &str,
        inputs: u64,
        live: impl FnOnce() -> T,
        enc: impl FnOnce(&T) -> String,
    ) {
        let key = esc(name);
        let h = format!("{inputs:016x}");
        if self
            .rows
            .get(&key)
            .is_some_and(|r| r.split(' ').next() == Some(h.as_str()))
        {
            return;
        }
        let row = format!("{h} {}", enc(&live()));
        self.added.lock().expect("rows").insert(key, row);
    }

    /// Writes the file: the rows kept, then the ones recorded. Unchanged rows keep their bytes.
    pub fn finish(self) {
        let added = self.added.into_inner().expect("rows");
        let n = added.len();
        let mut rows = self.rows;
        rows.extend(added);
        let mut out = format!("{}\n", self.header);
        for (k, v) in &rows {
            out.push_str(k);
            out.push(' ');
            out.push_str(v);
            out.push('\n');
        }
        if std::fs::read_to_string(&self.path).ok().as_deref() != Some(out.as_str()) {
            std::fs::write(&self.path, out).expect("write the pin record");
        }
        println!(
            "{}: {n} answers recorded, {} rows in {}",
            self.name,
            rows.len(),
            self.path
        );
    }
}

/// Runs `f` on every case on all cores (each worker first runs `init`), in case order.
#[cfg(scx_pin_recorder)]
pub fn par<C: Sync>(cases: &[C], init: impl Fn() + Sync, f: impl Fn(&C) + Sync) {
    use std::sync::atomic::{AtomicUsize, Ordering};
    let next = AtomicUsize::new(0);
    let workers = std::thread::available_parallelism().map_or(4, |n| n.get());
    std::thread::scope(|s| {
        for _ in 0..workers.min(cases.len()) {
            std::thread::Builder::new()
                .stack_size(256 << 20)
                .spawn_scoped(s, || {
                    init();
                    while let Some(c) = cases.get(next.fetch_add(1, Ordering::Relaxed)) {
                        f(c);
                    }
                })
                .expect("spawn");
        }
    });
}

/// Percent-escapes everything but `[A-Za-z0-9_.:-]`; the empty string is `%`.
pub fn esc(s: &str) -> String {
    if s.is_empty() {
        return "%".to_owned();
    }
    let mut out = String::new();
    for b in s.bytes() {
        if b.is_ascii_alphanumeric() || matches!(b, b'_' | b'.' | b':' | b'-') {
            out.push(char::from(b));
        } else {
            out.push_str(&format!("%{b:02x}"));
        }
    }
    out
}

#[cfg(scx_pin_recorder)]
/// The tokens of an answer, written.
#[derive(Default)]
pub struct Enc(pub String);

#[cfg(scx_pin_recorder)]
impl Enc {
    fn tok(&mut self, t: &str) {
        if !self.0.is_empty() {
            self.0.push(' ');
        }
        self.0.push_str(t);
    }
    /// A word the reader matches exactly.
    pub fn w(&mut self, t: &str) {
        self.tok(t);
    }
    /// An integer.
    pub fn u(&mut self, n: u64) {
        self.tok(&n.to_string());
    }
    /// A float, as its bits.
    pub fn f(&mut self, x: f64) {
        self.tok(&format!("{:016x}", x.to_bits()));
    }
    /// A string.
    pub fn s(&mut self, s: &str) {
        self.tok(&esc(s));
    }
}

/// The tokens of an answer, read.
pub struct Dec<'a>(pub std::str::Split<'a, char>);

impl Dec<'_> {
    fn tok(&mut self) -> Result<&str, String> {
        self.0
            .next()
            .ok_or_else(|| "the answer ends early".to_owned())
    }
    /// A word.
    pub fn w(&mut self) -> Result<String, String> {
        self.tok().map(str::to_owned)
    }
    /// An integer.
    pub fn u(&mut self) -> Result<u64, String> {
        let t = self.tok()?;
        t.parse().map_err(|_| format!("`{t}` is not an integer"))
    }
    /// A float.
    pub fn f(&mut self) -> Result<f64, String> {
        let t = self.tok()?;
        u64::from_str_radix(t, 16)
            .map(f64::from_bits)
            .map_err(|_| format!("`{t}` is not float bits"))
    }
    /// A string.
    pub fn s(&mut self) -> Result<String, String> {
        let t = self.tok()?;
        if t == "%" {
            return Ok(String::new());
        }
        let b = t.as_bytes();
        let mut out = Vec::new();
        let mut i = 0;
        while i < b.len() {
            if b[i] == b'%' {
                let hex = t.get(i + 1..i + 3).ok_or("a cut escape")?;
                out.push(u8::from_str_radix(hex, 16).map_err(|_| "a bad escape")?);
                i += 3;
            } else {
                out.push(b[i]);
                i += 1;
            }
        }
        String::from_utf8(out).map_err(|e| e.to_string())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::{fs, panic::catch_unwind};

    fn mass() -> (&'static str, &'static str) {
        let mut lines = include_str!("mass_pin.txt").lines();
        (lines.next().unwrap(), lines.next().unwrap())
    }

    fn refused(f: impl FnOnce() + std::panic::UnwindSafe, path: &str, kind: &str) {
        let error = catch_unwind(f).expect_err("duplicate case accepted");
        let message = error.downcast_ref::<String>().expect("record diagnostic");
        let (_, row) = mass();
        let (case, _) = row.split_once(' ').unwrap();
        assert_eq!(
            message,
            &format!(
                "pin record {path}: duplicate case {case} on lines 2 and 4 with {kind} answers"
            )
        );
    }

    #[test]
    fn duplicate_names_compare_answers_separately_from_inputs() {
        let (head, row) = mass();
        let (case, rest) = row.split_once(' ').unwrap();
        let (hash, _) = rest.split_once(' ').unwrap();
        let changed = row.replacen("3ff0000000000000", "4000000000000000", 1);
        assert_ne!(row, changed);
        let other_inputs = row.replacen(hash, "0000000000000000", 1);
        for (a, b, kind) in [
            (row, changed.as_str(), "conflicting"),
            (changed.as_str(), row, "conflicting"),
            (row, row, "identical"),
            (row, other_inputs.as_str(), "identical"),
        ] {
            let text = format!("{head}\n{a}\n\n{b}\n");
            refused(
                || {
                    parse("mass_pin.txt", &text);
                },
                "mass_pin.txt",
                kind,
            );
        }
        let text = format!("{head}\n{row}\n");
        let (header, rows) = parse("mass_pin.txt", &text);
        assert_eq!(header, Some(head));
        assert_eq!(rows.len(), 1);
        assert_eq!(rows[case], rest);
    }

    #[test]
    fn duplicate_records_are_never_rewritten_by_an_incremental_refresh() {
        let (head, row) = mass();
        let changed = row.replacen("3ff0000000000000", "4000000000000000", 1);
        let retired = format!("# pin {RETIRED_AT} driver 0000000000000000");
        let file = std::env::temp_dir().join(format!("scx-mass-pin-{}.txt", std::process::id()));
        fs::File::create_new(&file).unwrap();
        let path = file.to_str().unwrap();
        let active = |mode| Pins::active("mass", path.to_owned(), head.to_owned(), mode);
        for (a, b, kind) in [
            (row, changed.as_str(), "conflicting"),
            (changed.as_str(), row, "conflicting"),
            (row, row, "identical"),
        ] {
            for header in [head, &retired] {
                let text = format!("{header}\n{a}\n\n{b}\n");
                fs::write(path, &text).unwrap();
                refused(|| active(Mode::Incremental).finish(), path, kind);
                assert_eq!(fs::read(path).unwrap(), text.as_bytes());
                if header == head {
                    refused(
                        || {
                            active(Mode::Check);
                        },
                        path,
                        kind,
                    );
                    assert!(active(Mode::All).rows.is_empty());
                } else {
                    refused(
                        || {
                            Pins::retired_at("mass", path.to_owned());
                        },
                        path,
                        kind,
                    );
                }
                assert_eq!(fs::read(path).unwrap(), text.as_bytes());
            }
        }
        let text = format!("{head}\n{row}\n");
        fs::write(path, &text).unwrap();
        let pins = active(Mode::Incremental);
        let (case, rest) = row.split_once(' ').unwrap();
        let (hash, _) = rest.split_once(' ').unwrap();
        pins.record(
            case,
            u64::from_str_radix(hash, 16).unwrap(),
            || panic!("unchanged case"),
            |_: &()| String::new(),
        );
        pins.finish();
        assert_eq!(fs::read(path).unwrap(), text.as_bytes());
        fs::remove_file(file).unwrap();
    }
}
