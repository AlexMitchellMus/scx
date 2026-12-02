// Written for solidcorex. Apache-2.0.
//! CO1 (research 74 §7, §8): the corpus runner. It scores every file of the STEP corpus the
//! manifest names, in the categories of §7.3, and writes one TSV row per file.
//!
//! ```text
//! cargo run --release --manifest-path crates/scx-bench/Cargo.toml --example corpus -- [options] [prefix ...]
//!
//!   --cache DIR          the directory the files are under (default: $SCX_CORPUS_CACHE)
//!   --fetch              run `cargo xtask corpus fetch` for the selected rows first
//!   --manifest FILE      default: corpus/manifest.tsv of this repository
//!   --references FILE    default: corpus/references.tsv of this repository
//!   --out FILE           write the TSV here (the summary goes to stdout)
//!   --limit N            only the first N selected files
//!   --timeout SECS       wall limit per file before the stop flag is set (default 120)
//!   --no-determinism     skip the second read
//!   --no-round-trip      skip write and read-back
//!   --no-pin             skip the pin's reader (the smoke column)
//!   --full               also check each body at Scope::Full
//!   --perf               also time Scope::Import on each body alone (check_ms; --full times full_ms;
//!                        parse_ms is the parse; use with --no-determinism --no-round-trip --no-pin)
//!   --gate               exit 1 unless "step 6 done" (§7.3) holds on the rows run
//! ```
//!
//! A prefix selects the manifest rows whose name starts with it (`mfcad`, `nist-pmi`, ...);
//! none selects every file. The files are fetched by `cargo xtask corpus fetch` and never
//! committed. Each is hashed against the manifest before it is read, so a cache that has
//! drifted is an error naming the file, not a score. The cache directory is configurable and
//! no path of this machine is in the repository.

// A command-line tool over fixed inputs: printing is its output, and the integer-to-float
// conversions are statistics over file counts.
#![allow(
    clippy::print_stdout,
    clippy::print_stderr,
    clippy::disallowed_types,
    clippy::disallowed_methods,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::cast_precision_loss,
    clippy::struct_excessive_bools,
    clippy::trivially_copy_pass_by_ref,
    clippy::missing_docs_in_private_items,
    missing_docs
)]

mod classify;
mod pin;
mod run;

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::process::{Command, ExitCode};
use std::time::Duration;

use scx_testkit::corpus::{Part, Row as ManifestRow, parse_manifest};
use sha2::{Digest, Sha256};

use classify::Category;
use run::{Input, Options, Row, measure};

const MANIFEST: &str = include_str!("../../../../corpus/manifest.tsv");
const REFERENCES: &str = include_str!("../../../../corpus/references.tsv");

#[derive(Debug, Default)]
struct Args {
    cache: Option<PathBuf>,
    fetch: bool,
    manifest: Option<PathBuf>,
    references: Option<PathBuf>,
    out: Option<PathBuf>,
    limit: Option<usize>,
    timeout: Option<u64>,
    no_determinism: bool,
    no_round_trip: bool,
    no_pin: bool,
    full: bool,
    perf: bool,
    gate: bool,
    prefixes: Vec<String>,
}

fn parse_args(args: impl IntoIterator<Item = String>) -> Result<Args, String> {
    let mut a = Args::default();
    let mut it = args.into_iter();
    while let Some(arg) = it.next() {
        let mut value = |what: &str| it.next().ok_or_else(|| format!("{what} needs a value"));
        match arg.as_str() {
            "--cache" => a.cache = Some(value("--cache")?.into()),
            "--fetch" => a.fetch = true,
            "--manifest" => a.manifest = Some(value("--manifest")?.into()),
            "--references" => a.references = Some(value("--references")?.into()),
            "--out" => a.out = Some(value("--out")?.into()),
            "--limit" => {
                a.limit = Some(
                    value("--limit")?
                        .parse()
                        .map_err(|_| "--limit: not a number")?,
                );
            }
            "--timeout" => {
                a.timeout = Some(
                    value("--timeout")?
                        .parse()
                        .map_err(|_| "--timeout: not a number")?,
                );
            }
            "--no-determinism" => a.no_determinism = true,
            "--no-round-trip" => a.no_round_trip = true,
            "--no-pin" => a.no_pin = true,
            "--full" => a.full = true,
            "--perf" => a.perf = true,
            "--gate" => a.gate = true,
            s if s.starts_with("--") => return Err(format!("unknown option {s}")),
            _ => a.prefixes.push(arg),
        }
    }
    Ok(a)
}

/// The lower-case hex SHA-256 of `bytes`.
fn sha256_hex(bytes: &[u8]) -> String {
    Sha256::digest(bytes)
        .iter()
        .fold(String::new(), |mut s, b| {
            let _ = write!(s, "{b:02x}");
            s
        })
}

/// The volumes of `references.tsv` by file hash: `sha256 TAB volume_mm3 TAB where from`.
fn parse_references(text: &str) -> BTreeMap<String, f64> {
    text.lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .filter_map(|l| {
            let mut f = l.split('\t');
            let (sha, v) = (f.next()?, f.next()?);
            Some((sha.to_owned(), v.parse().ok()?))
        })
        .collect()
}

/// Whether a manifest name is a STEP file (`.stp`, `.step`, `.p21`): the manifest also lists
/// licences and the conformance set's truth files, which are not scored.
fn is_step(name: &str) -> bool {
    let lower = name.to_ascii_lowercase();
    [".stp", ".step", ".p21"].iter().any(|e| lower.ends_with(e))
}

/// The corpus files of a manifest that the prefixes select, in manifest order: archives and
/// non-STEP rows are not files to score.
fn selected<'a>(rows: &'a [ManifestRow], prefixes: &[String]) -> Vec<&'a ManifestRow> {
    rows.iter()
        .filter(|r| r.part != Part::Archive && is_step(&r.name))
        .filter(|r| prefixes.is_empty() || prefixes.iter().any(|p| r.name.starts_with(p.as_str())))
        .collect()
}

/// The text of one cached file, checked against its manifest row.
fn load(cache: &Path, row: &ManifestRow) -> Result<String, String> {
    let path = cache.join(&row.name);
    let bytes = std::fs::read(&path).map_err(|e| {
        format!(
            "{}: {e} (run `cargo xtask corpus fetch`, or pass --fetch)",
            row.name
        )
    })?;
    let sha = sha256_hex(&bytes);
    if sha != row.sha256 || bytes.len() as u64 != row.size {
        return Err(format!(
            "{}: sha256 {sha}, {} bytes; the manifest has {}, {}",
            row.name,
            bytes.len(),
            row.sha256,
            row.size
        ));
    }
    Ok(String::from_utf8_lossy(&bytes).into_owned())
}

/// The first path component of a manifest name.
fn source_of(name: &str) -> &str {
    name.split('/').next().unwrap_or(name)
}

/// Scores every selected file, in manifest order.
fn run_all(
    cache: &Path,
    rows: &[&ManifestRow],
    refs: &BTreeMap<String, f64>,
    opts: &Options,
) -> Result<Vec<Row>, String> {
    let mut out = Vec::new();
    for r in rows {
        let text = load(cache, r)?;
        let input = Input {
            name: &r.name,
            source: source_of(&r.name),
            sha256: &r.sha256,
            text: &text,
            truth: refs.get(&r.sha256).copied(),
        };
        out.push(measure(&input, opts));
    }
    Ok(out)
}

/// What "step 6 done" (§7.3) still lacks on `rows`; empty when it holds.
fn gate(rows: &[Row]) -> Vec<String> {
    let mut why = Vec::new();
    for r in rows {
        let c = r.outcome.category;
        let cause = &r.outcome.cause;
        if r.source == "mfcad" {
            if !c.imported() {
                why.push(format!(
                    "{}: {} ({cause}) on the MFCAD gate sample",
                    r.name,
                    c.name()
                ));
            }
        } else {
            match c {
                Category::Failed | Category::Refused | Category::SkippedUndecided => {
                    why.push(format!("{}: {} ({cause})", r.name, c.name()));
                }
                _ => {}
            }
        }
        if !r.passes() {
            why.push(format!("{}: an imported body does not pass", r.name));
        }
    }
    why
}

fn percentile(sorted: &[f64], p: f64) -> f64 {
    if sorted.is_empty() {
        return 0.0;
    }
    sorted[((sorted.len() - 1) as f64 * p).round() as usize]
}

/// The summary: the totals by category (which add up to the files), by source, the measures,
/// the smoke list and the time.
fn summary(rows: &[Row]) -> String {
    let mut s = String::new();
    let _ = writeln!(s, "files: {}", rows.len());
    let mut sources: BTreeMap<&str, Vec<&Row>> = BTreeMap::new();
    for r in rows {
        sources.entry(r.source.as_str()).or_default().push(r);
    }
    let _ = write!(s, "{:<28}{:>7}", "source", "files");
    for c in Category::ALL {
        let _ = write!(s, "{:>22}", c.name());
    }
    s.push('\n');
    for (name, rs) in &sources {
        let _ = write!(s, "{name:<28}{:>7}", rs.len());
        for c in Category::ALL {
            let _ = write!(
                s,
                "{:>22}",
                rs.iter().filter(|r| r.outcome.category == c).count()
            );
        }
        s.push('\n');
    }
    let _ = write!(s, "{:<28}{:>7}", "total", rows.len());
    for c in Category::ALL {
        let _ = write!(
            s,
            "{:>22}",
            rows.iter().filter(|r| r.outcome.category == c).count()
        );
    }
    s.push('\n');
    let imported: Vec<&Row> = rows.iter().filter(|r| r.built > 0).collect();
    let _ = writeln!(s, "files with an imported body: {}", imported.len());
    let _ = writeln!(
        s,
        "  every measure passed: {}",
        imported.iter().filter(|r| r.passes()).count()
    );
    let _ = writeln!(
        s,
        "  check failed: {}",
        imported.iter().filter(|r| !r.check.all()).count()
    );
    let _ = writeln!(
        s,
        "  contract not proved: {}",
        imported.iter().filter(|r| !r.contract.all()).count()
    );
    let _ = writeln!(
        s,
        "  volume off its truth: {}",
        rows.iter()
            .filter(|r| r.volume_check == run::VolumeCheck::Off)
            .count()
    );
    let _ = writeln!(
        s,
        "  not deterministic: {}",
        rows.iter()
            .filter(|r| r.deterministic == Some(false))
            .count()
    );
    let _ = writeln!(
        s,
        "  round trip failed: {}",
        rows.iter()
            .filter(|r| matches!(r.round_trip, Some(Err(_))))
            .count()
    );
    let _ = writeln!(
        s,
        "  raises: {} (largest ratio {:.3})",
        rows.iter().map(|r| r.raises).sum::<usize>(),
        rows.iter().map(|r| r.max_ratio).fold(0.0, f64::max)
    );
    let mut causes: BTreeMap<(&str, &str), usize> = BTreeMap::new();
    for r in rows.iter().filter(|r| !r.outcome.category.imported()) {
        *causes
            .entry((r.outcome.category.name(), r.outcome.cause.as_str()))
            .or_default() += 1;
    }
    for ((c, why), n) in &causes {
        let _ = writeln!(s, "  {c}: {why}: {n}");
    }
    let pin_only: Vec<&str> = rows
        .iter()
        .filter(|r| r.smoke() == "pin_only")
        .map(|r| r.name.as_str())
        .collect();
    if rows.iter().any(|r| r.pin.is_some()) {
        let _ = writeln!(
            s,
            "pin smoke: both {}, pin only {}, ours only {}, neither {}",
            rows.iter().filter(|r| r.smoke() == "both").count(),
            pin_only.len(),
            rows.iter().filter(|r| r.smoke() == "ours_only").count(),
            rows.iter().filter(|r| r.smoke() == "neither").count()
        );
        for n in pin_only.iter().take(20) {
            let _ = writeln!(s, "  pin reads, we do not: {n}");
        }
    }
    let mut t: Vec<f64> = rows.iter().map(|r| r.import_ms).collect();
    t.sort_by(f64::total_cmp);
    let _ = writeln!(
        s,
        "import ms: median {:.2}, p90 {:.2}, slowest {:.2}, total {:.0}",
        percentile(&t, 0.5),
        percentile(&t, 0.9),
        percentile(&t, 1.0),
        t.iter().sum::<f64>()
    );
    for (label, pick) in [
        ("parse", (|r: &Row| r.parse_ms) as fn(&Row) -> f64),
        ("check (import scope)", |r: &Row| r.check_ms),
        ("check (full scope)", |r: &Row| r.full_ms),
    ] {
        let mut t: Vec<f64> = rows.iter().map(pick).filter(|v| *v > 0.0).collect();
        if t.is_empty() {
            continue;
        }
        t.sort_by(f64::total_cmp);
        let _ = writeln!(
            s,
            "{label} ms: median {:.2}, p90 {:.2}, slowest {:.2}, total {:.0}",
            percentile(&t, 0.5),
            percentile(&t, 0.9),
            percentile(&t, 1.0),
            t.iter().sum::<f64>()
        );
    }
    s
}

fn tsv(rows: &[Row]) -> String {
    let mut s = String::from(Row::HEADER);
    s.push('\n');
    for r in rows {
        s.push_str(&r.tsv());
        s.push('\n');
    }
    s
}

fn real_main() -> Result<bool, String> {
    let a = parse_args(std::env::args().skip(1))?;
    let manifest_text = match &a.manifest {
        Some(p) => std::fs::read_to_string(p).map_err(|e| format!("{}: {e}", p.display()))?,
        None => MANIFEST.to_owned(),
    };
    let refs_text = match &a.references {
        Some(p) => std::fs::read_to_string(p).map_err(|e| format!("{}: {e}", p.display()))?,
        None => REFERENCES.to_owned(),
    };
    let manifest = parse_manifest(&manifest_text).map_err(|e| e.to_string())?;
    let refs = parse_references(&refs_text);
    let cache = a
        .cache
        .clone()
        .or_else(|| std::env::var_os("SCX_CORPUS_CACHE").map(PathBuf::from))
        .ok_or("no cache directory: pass --cache or set SCX_CORPUS_CACHE")?;
    let mut chosen = selected(&manifest, &a.prefixes);
    if chosen.is_empty() {
        return Err("no manifest row matches".to_owned());
    }
    if let Some(n) = a.limit {
        chosen.truncate(n);
    }
    if a.fetch {
        let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
        let status = Command::new("cargo")
            .args(["run", "-q", "-p", "xtask", "--", "corpus", "fetch"])
            .args(&a.prefixes)
            .env("SCX_CORPUS_CACHE", &cache)
            .current_dir(root)
            .status()
            .map_err(|e| format!("cargo xtask corpus fetch: {e}"))?;
        if !status.success() {
            return Err("cargo xtask corpus fetch failed".to_owned());
        }
    }
    let opts = Options {
        determinism: !a.no_determinism,
        round_trip: !a.no_round_trip,
        full: a.full,
        perf: a.perf,
        pin: !a.no_pin,
        timeout: Duration::from_secs(a.timeout.unwrap_or(120)),
    };
    let rows = run_all(&cache, &chosen, &refs, &opts)?;
    if let Some(out) = &a.out {
        std::fs::write(out, tsv(&rows)).map_err(|e| format!("{}: {e}", out.display()))?;
    }
    print!("{}", summary(&rows));
    if a.gate {
        let why = gate(&rows);
        for w in &why {
            println!("gate: {w}");
        }
        println!("gate: {}", if why.is_empty() { "met" } else { "NOT met" });
        return Ok(why.is_empty());
    }
    Ok(true)
}

fn main() -> ExitCode {
    match real_main() {
        Ok(true) => ExitCode::SUCCESS,
        Ok(false) => ExitCode::from(1),
        Err(e) => {
            eprintln!("corpus: {e}");
            ExitCode::from(2)
        }
    }
}

#[cfg(test)]
mod tests;
