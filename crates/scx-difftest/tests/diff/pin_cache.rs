// Written for solidcorex. Apache-2.0.
//! The pin's recorded answers (87 QK5).
//!
//! The pin is a fixed commit, so its answer to a case is a function of that commit and the
//! case's inputs. `t_slice` and `t_offset_replay` spent about 90% of their time re-deriving
//! those answers. Each now reads them from a checked-in file next to its count file, and the
//! comparison against them is the one the live answers had.
//!
//! **File.** The first line is `# pin <commit>`; every other line is
//! `<case name> <input hash> <answer tokens>`, sorted by name. Tokens are separated by one
//! space; a float is its 16 hex digits of bits (exact), an integer is decimal, a string is
//! percent-escaped (empty is a lone `%`). Line order and content are deterministic, so a
//! re-record that changes nothing changes no byte.
//!
//! **When it fails.** A record whose commit differs from the pin this build links, a case
//! the file lacks, or a case whose input hash differs (the recipe or its points changed) fails
//! with a "re-record" message naming the command. `SCX_RECORD_PIN=1` runs the pin live on
//! every case instead, rewrites the file, and the test judges the live answers as before.
//! The hash covers the inputs the pin is given; a change to the code that drives the pin
//! (what is asked of it and how it is read back) is not seen, so such a change re-records.

#![allow(clippy::panic, clippy::expect_used)]

use std::collections::BTreeMap;
use std::sync::Mutex;

/// The pin commit this build links (`build.rs` checks the checkout is at it).
pub const PIN: &str = env!("SCX_PIN_COMMIT");
/// Set to run the pin live and rewrite the record.
pub const RECORD: &str = "SCX_RECORD_PIN";

/// FNV-1a of `text`: the hash of a case's inputs.
pub fn hash(text: &str) -> u64 {
    text.bytes().fold(0xcbf2_9ce4_8422_2325, |h, b| {
        (h ^ u64::from(b)).wrapping_mul(0x0100_0000_01b3)
    })
}

enum Mode {
    Replay(BTreeMap<String, String>),
    Record(Mutex<BTreeMap<String, String>>),
}

/// One test's recorded answers.
pub struct Pins {
    test: &'static str,
    path: &'static str,
    mode: Mode,
}

fn parse(text: &str) -> Option<BTreeMap<String, String>> {
    let mut lines = text.lines();
    if lines.next()? != format!("# pin {PIN}") {
        return None;
    }
    Some(
        lines
            .filter_map(|l| l.split_once(' '))
            .map(|(k, v)| (k.to_owned(), v.to_owned()))
            .collect(),
    )
}

impl Pins {
    /// Opens `path` for `test`. Recording starts from the file's rows when `keep` (a partial
    /// run adds to the record) and from nothing otherwise.
    pub fn open(test: &'static str, path: &'static str, keep: bool) -> Self {
        let file = std::fs::read_to_string(path).ok();
        if std::env::var_os(RECORD).is_some() {
            let rows = file.as_deref().and_then(parse).filter(|_| keep);
            return Self {
                test,
                path,
                mode: Mode::Record(Mutex::new(rows.unwrap_or_default())),
            };
        }
        let rows = match file.as_deref() {
            None => None,
            Some(t) => parse(t),
        };
        let Some(rows) = rows else {
            panic!(
                "{test}: the pin record {path} is missing or was made against another pin than \
                 {PIN}: re-record it with `{RECORD}=1 cargo nextest run -p scx-difftest --test diff {test}`"
            );
        };
        Self {
            test,
            path,
            mode: Mode::Replay(rows),
        }
    }

    /// The pin's answer to case `name` whose inputs hash to `inputs`: the recorded one (decoded
    /// by `dec`), or, when recording, `live()` (encoded by `enc` into the file).
    pub fn answer<T>(
        &self,
        name: &str,
        inputs: u64,
        live: impl FnOnce() -> T,
        enc: impl FnOnce(&T) -> String,
        dec: impl FnOnce(&mut Dec<'_>) -> Result<T, String>,
    ) -> T {
        match &self.mode {
            Mode::Record(rows) => {
                let t = live();
                let row = format!("{inputs:016x} {}", enc(&t));
                rows.lock().expect("rows").insert(esc(name), row);
                t
            }
            Mode::Replay(rows) => {
                let (test, path) = (self.test, self.path);
                let redo = format!(
                    "re-record with `{RECORD}=1 cargo nextest run -p scx-difftest --test diff {test}`"
                );
                let Some(row) = rows.get(&esc(name)) else {
                    panic!("{test}: case {name} is not in the pin record {path}: {redo}");
                };
                let (h, rest) = row.split_once(' ').unwrap_or((row, ""));
                if h != format!("{inputs:016x}") {
                    panic!(
                        "{test}: case {name}: its inputs changed since the pin record {path} \
                         was made: {redo}"
                    );
                }
                let mut d = Dec(rest.split(' '));
                match dec(&mut d) {
                    Ok(t) if d.0.next().is_none() => t,
                    Ok(_) => panic!("{test}: case {name}: the record has trailing tokens: {redo}"),
                    Err(e) => panic!("{test}: case {name}: the record is unreadable ({e}): {redo}"),
                }
            }
        }
    }

    /// Writes the record when recording; does nothing on replay.
    pub fn finish(&self) {
        if let Mode::Record(rows) = &self.mode {
            let mut text = format!("# pin {PIN}\n");
            for (k, v) in rows.lock().expect("rows").iter() {
                text.push_str(k);
                text.push(' ');
                text.push_str(v);
                text.push('\n');
            }
            std::fs::write(self.path, text).expect("write the pin record");
        }
    }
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

/// The tokens of an answer, written.
#[derive(Default)]
pub struct Enc(pub String);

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
