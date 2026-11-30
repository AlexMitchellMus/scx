// Written for solidcorex. Apache-2.0.
//! One file, scored (research 74 §7.3): import, the checks, the certified volume against its
//! truth, determinism, the round trip and the pin's smoke column.

use std::panic::{AssertUnwindSafe, catch_unwind};
use std::sync::mpsc::{self, RecvTimeoutError};
use std::time::{Duration, Instant};

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_check::{Contacts, Scope, check, contract};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::Stop;
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{Built, Import, ReadOptions, SolidOrSheet, import};

use crate::classify::{self, Outcome};
use crate::pin::{self, Pin};

/// What the run does beyond the import.
#[derive(Clone, Copy, Debug)]
pub struct Options {
    /// Import a second time and compare the bodies to the bit.
    pub determinism: bool,
    /// Write each imported file's bodies and read them back.
    pub round_trip: bool,
    /// Also check every imported body at `Scope::Full`.
    pub full: bool,
    /// Time `Scope::Import` on every imported body again, on its own (the `check_ms`
    /// column; research 74 CO3). The import already ran it once, with the build.
    pub perf: bool,
    /// Read the file with the pin too, for the smoke column.
    pub pin: bool,
    /// The wall time after which the stop flag is set.
    pub timeout: Duration,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            determinism: true,
            round_trip: true,
            full: false,
            perf: false,
            pin: true,
            timeout: Duration::from_secs(120),
        }
    }
}

/// A file to score.
pub struct Input<'a> {
    /// The manifest name.
    pub name: &'a str,
    /// The source (the first path component of the name).
    pub source: &'a str,
    /// The file's SHA-256.
    pub sha256: &'a str,
    /// Its text.
    pub text: &'a str,
    /// Its volume from a closed form or its own validation properties (`references.tsv`), mm^3.
    pub truth: Option<f64>,
}

/// Counts of a measure over the bodies it applies to: passed of total.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Tally {
    /// Passed.
    pub pass: usize,
    /// Tried.
    pub of: usize,
}

impl Tally {
    fn add(&mut self, ok: bool) {
        self.of += 1;
        self.pass += usize::from(ok);
    }

    /// Whether every body tried passed (vacuously true for none).
    pub const fn all(self) -> bool {
        self.pass == self.of
    }
}

/// How the volume compared with the truth.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum VolumeCheck {
    /// The file has no truth, or no solid.
    NoTruth,
    /// Within the certified error of the truth.
    Within,
    /// Outside it.
    Off,
    /// The integral did not finish.
    Unfinished,
}

/// One scored file (a row of the TSV).
#[derive(Clone, Debug)]
pub struct Row {
    pub name: String,
    pub source: String,
    pub sha256: String,
    pub outcome: Outcome,
    pub bodies: usize,
    pub built: usize,
    pub raises: usize,
    pub max_ratio: f64,
    pub findings: usize,
    pub undecided: usize,
    pub check: Tally,
    pub contract: Tally,
    pub full: Option<Tally>,
    pub volume: Option<f64>,
    pub volume_error: Option<f64>,
    pub truth: Option<f64>,
    pub volume_check: VolumeCheck,
    pub deterministic: Option<bool>,
    pub round_trip: Option<Result<(), String>>,
    pub import_ms: f64,
    /// The Part 21 parse alone, ms (`import_ms` less this is the read and build).
    pub parse_ms: f64,
    /// `Scope::Import` over the imported bodies, ms; zero unless [`Options::perf`].
    pub check_ms: f64,
    /// `Scope::Full` over the imported bodies, ms; zero unless [`Options::full`].
    pub full_ms: f64,
    pub timeout: bool,
    pub pin: Option<Pin>,
}

impl Row {
    pub fn new(i: &Input<'_>) -> Self {
        Self {
            name: i.name.to_owned(),
            source: i.source.to_owned(),
            sha256: i.sha256.to_owned(),
            outcome: Outcome::no_bodies(),
            bodies: 0,
            built: 0,
            raises: 0,
            max_ratio: 0.0,
            findings: 0,
            undecided: 0,
            check: Tally::default(),
            contract: Tally::default(),
            full: None,
            volume: None,
            volume_error: None,
            truth: i.truth,
            volume_check: VolumeCheck::NoTruth,
            deterministic: None,
            round_trip: None,
            import_ms: 0.0,
            parse_ms: 0.0,
            check_ms: 0.0,
            full_ms: 0.0,
            timeout: false,
            pin: None,
        }
    }

    /// Whether every measure of the imported bodies passed (the "passes" of 74 §7.3).
    pub fn passes(&self) -> bool {
        self.check.all()
            && self.contract.all()
            && self.full.is_none_or(Tally::all)
            && matches!(
                self.volume_check,
                VolumeCheck::NoTruth | VolumeCheck::Within
            )
            && self.deterministic != Some(false)
            && self.round_trip.as_ref().is_none_or(Result::is_ok)
    }
}

fn ms(t: Instant) -> f64 {
    t.elapsed().as_secs_f64() * 1e3
}

/// Scores one file. A panic in the importer is a [`Category::Failed`] row, and the wall limit
/// sets the stop flag (a stopped run is `timeout`, whatever it had reached).
pub fn measure(inp: &Input<'_>, opts: &Options) -> Row {
    let mut row = Row::new(inp);
    let stop = Stop::new();
    let (done, wait) = mpsc::channel::<()>();
    std::thread::scope(|s| {
        let (stop, limit) = (&stop, opts.timeout);
        s.spawn(move || {
            if wait.recv_timeout(limit) == Err(RecvTimeoutError::Timeout) {
                stop.set();
            }
        });
        let ran = catch_unwind(AssertUnwindSafe(|| ours(&mut row, inp, opts, stop)));
        if ran.is_err() {
            row.outcome = Outcome::panic();
        }
        let _ = done.send(());
    });
    if stop.is_set() {
        // A stopped run proves nothing about the file: no comparison is claimed.
        row.timeout = true;
        row.outcome = Outcome::timeout();
        row.deterministic = None;
        row.round_trip = None;
    }
    if opts.pin {
        row.pin = Some(pin::read(inp.text));
    }
    row
}

fn imports(
    ex: &scx_p21::Exchange,
    doc: &Document,
    settings: &Settings,
    stop: &Stop,
) -> Result<Import, scx_step::StepError> {
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(doc, settings, &mut scratch, stop, &NoTrace);
    import(ex, &ReadOptions::default(), &mut cx)
}

fn ours(row: &mut Row, inp: &Input<'_>, opts: &Options, stop: &Stop) {
    let (doc, settings) = (Document::default(), Settings::new());
    let t = Instant::now();
    let ex = match scx_p21::parse(inp.text) {
        Ok(p) => p.exchange,
        Err(e) => {
            row.outcome = classify::of_parse_error(&e);
            row.import_ms = ms(t);
            row.parse_ms = row.import_ms;
            return;
        }
    };
    row.parse_ms = ms(t);
    let first = match imports(&ex, &doc, &settings, stop) {
        Ok(i) => i,
        Err(e) => {
            row.outcome = classify::of_read_error(&e);
            row.import_ms = ms(t);
            return;
        }
    };
    row.import_ms = ms(t);
    let mut outcomes = Vec::new();
    outcomes.extend(
        first
            .built
            .iter()
            .map(|b| Outcome::imported(b.raised.len())),
    );
    outcomes.extend(
        first
            .unbuilt
            .iter()
            .map(|u| classify::of_build_error(&u.why)),
    );
    outcomes.extend(first.read.skipped.iter().map(|s| classify::of_skip(&s.why)));
    row.bodies = outcomes.len();
    row.built = first.built.len();
    row.outcome = classify::worst(&outcomes);

    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
    measure_bodies(row, &first, opts, &mut cx);
    if opts.determinism {
        row.deterministic = Some(match imports(&ex, &doc, &settings, stop) {
            Ok(second) => same_import(&first, &second),
            Err(_) => false,
        });
    }
    if opts.round_trip && !first.built.is_empty() {
        row.round_trip = Some(round_trip(&first, &doc, &settings, stop));
    }
}

/// The checks and the volume of every built body.
fn measure_bodies(row: &mut Row, first: &Import, opts: &Options, cx: &mut Cx<'_>) {
    let (mut vol, mut err, mut solids) = (0.0, 0.0, 0usize);
    let mut unfinished = false;
    for b in &first.built {
        row.raises += b.raised.len();
        let zone = b.body.resolution().zone().mm();
        for r in &b.raised {
            row.max_ratio = row.max_ratio.max(r.after / zone);
        }
        row.findings += b.findings.list.len();
        row.undecided += b.findings.undecided.len();
        row.check.add(classify::check_passes(&b.findings));
        if opts.perf {
            let t = Instant::now();
            let _ = check(&b.body, cx, Scope::Import);
            row.check_ms += ms(t);
        }
        if opts.full {
            let t = Instant::now();
            let ok = check(&b.body, cx, Scope::Full).is_ok_and(|f| classify::check_passes(&f));
            row.full_ms += ms(t);
            row.full.get_or_insert_with(Tally::default).add(ok);
        }
        if b.kind != SolidOrSheet::Solid {
            continue;
        }
        row.contract
            .add(contract(&b.body, cx, Contacts::Refused).is_ok());
        solids += 1;
        let acc = RelAccuracy::new(1e-9);
        let est = acc.and_then(|a| volume(&b.body, a, cx.scratch, &mut cx.budget(), cx.stop));
        match est {
            Ok(e) => {
                let w = placements(first, b.entity);
                vol += w * e.value;
                err += w * e.error;
            }
            Err(_) => unfinished = true,
        }
    }
    if solids == 0 {
        return;
    }
    if unfinished {
        row.volume_check = VolumeCheck::Unfinished;
        return;
    }
    row.volume = Some(vol);
    row.volume_error = Some(err);
    if let Some(t) = row.truth {
        // The truth is a closed form rounded once; the certified error is the integral's.
        let slack = err.max(1e-12 * t.abs());
        row.volume_check = if (vol - t).abs() <= slack {
            VolumeCheck::Within
        } else {
            VolumeCheck::Off
        };
    }
}

/// How many bodies' worth of volume the file holds of body `entity`: the sum of the volume
/// scale (`|det|`) of each of its placements in the product tree, so a part used twice counts
/// twice and a placement in other units scales the cube of its ratio. A body the product
/// structure does not list, or lists unplaced, counts once.
fn placements(first: &Import, entity: u64) -> f64 {
    let mut w = 0.0;
    for p in first
        .read
        .products
        .placed
        .iter()
        .filter(|p| p.body == entity)
    {
        w += p
            .world
            .placed()
            .map_or(1.0, |a| a.x_axis().dot(a.y_axis().cross(a.z_axis())).abs());
    }
    if w == 0.0 { 1.0 } else { w }
}

/// Whether two imports of one file are the same to the bit: every body, raise, finding and
/// refusal.
fn same_import(a: &Import, b: &Import) -> bool {
    a.built.len() == b.built.len()
        && a.unbuilt == b.unbuilt
        && a.read.skipped == b.read.skipped
        && a.read.report.raised == b.read.report.raised
        && a.built.iter().zip(&b.built).all(|(x, y)| {
            x.entity == y.entity
                && x.body.same_content(&y.body)
                && x.raised == y.raised
                && x.notes == y.notes
                && x.findings == y.findings
        })
}

fn counts(b: &Built) -> [usize; 4] {
    [
        b.body.shells().len(),
        b.body.faces().len(),
        b.body.edges().len(),
        b.body.vertices().len(),
    ]
}

/// The solid volume of a built body and its error estimate, or `None` for a sheet.
fn solid_volume(b: &Built, doc: &Document, settings: &Settings, stop: &Stop) -> Option<(f64, f64)> {
    if b.kind != SolidOrSheet::Solid {
        return None;
    }
    let mut scratch = Scratch::default();
    let cx = Cx::new(doc, settings, &mut scratch, stop, &NoTrace);
    let acc = RelAccuracy::new(1e-9).ok()?;
    let e = volume(&b.body, acc, cx.scratch, &mut cx.budget(), cx.stop).ok()?;
    Some((e.value, e.error))
}

/// Read, write, read: the same bodies by topology counts, each solid's volume within the two
/// certified errors, the check clean, and no raise the first read did not make.
fn round_trip(
    first: &Import,
    doc: &Document,
    settings: &Settings,
    stop: &Stop,
) -> Result<(), String> {
    let bodies: Vec<Body<'_>> = first
        .built
        .iter()
        .map(|b| Body {
            name: &b.name,
            body: &b.body,
        })
        .collect();
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(doc, settings, &mut scratch, stop, &NoTrace);
    let written = write_bodies("corpus", &bodies, &WriteOptions::default(), &mut cx)
        .map_err(|e| format!("write_{}", e.name()))?;
    let ex = scx_p21::parse(&written.text)
        .map_err(|e| format!("reparse_{}", e.name()))?
        .exchange;
    let second = imports(&ex, doc, settings, stop).map_err(|e| format!("reread_{}", e.name()))?;
    if let Some(u) = second.unbuilt.first() {
        return Err(format!("rebuild_{}", u.why.name()));
    }
    if second.built.len() != first.built.len() {
        return Err("body_count".to_owned());
    }
    for (a, b) in first.built.iter().zip(&second.built) {
        if counts(a) != counts(b) {
            return Err("topology".to_owned());
        }
        if !classify::check_passes(&b.findings) {
            return Err("check".to_owned());
        }
        if b.raised.len() > a.raised.len() {
            return Err("raised".to_owned());
        }
        if let (Some((v, e)), Some((w, f))) = (
            solid_volume(a, doc, settings, stop),
            solid_volume(b, doc, settings, stop),
        ) && (v - w).abs() > e + f + 1e-12 * v.abs()
        {
            return Err("volume".to_owned());
        }
    }
    Ok(())
}

impl Row {
    /// The TSV header.
    pub const HEADER: &'static str = "file\tsource\tsha256\tcategory\tcause\tbodies\tbuilt\traises\tmax_ratio\tfindings\tundecided\tcheck\tcontract\tfull\tvolume\tvolume_error\ttruth\tvolume_vs_truth\tdeterministic\tround_trip\timport_ms\ttimeout\tpin_status\tpin_solids\tpin_failures\tpin_volume\tpin_ms\tsmoke\tparse_ms\tcheck_ms\tfull_ms";

    /// The row as a TSV line.
    pub fn tsv(&self) -> String {
        let t = |t: Tally| format!("{}/{}", t.pass, t.of);
        let num = |x: Option<f64>| x.map_or_else(|| "-".to_owned(), |x| format!("{x:.9e}"));
        let vs = match self.volume_check {
            VolumeCheck::NoTruth => "-",
            VolumeCheck::Within => "within",
            VolumeCheck::Off => "off",
            VolumeCheck::Unfinished => "unfinished",
        };
        let flag = |b: Option<bool>| b.map_or("-", |b| if b { "yes" } else { "no" });
        let rt = match &self.round_trip {
            None => "-".to_owned(),
            Some(Ok(())) => "ok".to_owned(),
            Some(Err(e)) => e.clone(),
        };
        let (status, solids, failures, pvol, pms) = match &self.pin {
            None => (
                "-".to_owned(),
                "-".to_owned(),
                "-".to_owned(),
                "-".to_owned(),
                "-".to_owned(),
            ),
            Some(p) => (
                p.status.to_owned(),
                p.solids.to_string(),
                p.failures.to_string(),
                num(p.volume),
                format!("{:.3}", p.ms),
            ),
        };
        let cells = [
            self.name.clone(),
            self.source.clone(),
            self.sha256.clone(),
            self.outcome.category.name().to_owned(),
            self.outcome.cause.clone(),
            self.bodies.to_string(),
            self.built.to_string(),
            self.raises.to_string(),
            format!("{:.3}", self.max_ratio),
            self.findings.to_string(),
            self.undecided.to_string(),
            t(self.check),
            t(self.contract),
            self.full.map_or_else(|| "-".to_owned(), t),
            num(self.volume),
            num(self.volume_error),
            num(self.truth),
            vs.to_owned(),
            flag(self.deterministic).to_owned(),
            rt,
            format!("{:.3}", self.import_ms),
            flag(Some(self.timeout)).to_owned(),
            status,
            solids,
            failures,
            pvol,
            pms,
            self.smoke().to_owned(),
            format!("{:.3}", self.parse_ms),
            format!("{:.3}", self.check_ms),
            format!("{:.3}", self.full_ms),
        ];
        cells.map(|c| c.replace(['\t', '\n'], " ")).join("\t")
    }

    /// The pin smoke column: who opened the file. A file the pin reads and we do not is the
    /// one to look at; the pin's volume is never a truth.
    pub fn smoke(&self) -> &'static str {
        let Some(p) = &self.pin else { return "-" };
        let (ours, pin) = (self.outcome.category.imported(), p.status == "opened");
        match (ours, pin) {
            (true, true) => "both",
            (true, false) => "ours_only",
            (false, true) => "pin_only",
            (false, false) => "neither",
        }
    }
}
