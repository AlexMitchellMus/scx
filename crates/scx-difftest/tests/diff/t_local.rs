// Written for solidcorex. Apache-2.0.
//! The local-operation outcome difftest (research 78 LO10): `scx-local`'s `move_faces`,
//! `remove_faces`, `delete_faces`, `untrim` and `dome` on the same parts as the pin's
//! `offset_faces`, `remove_faces` and `untrim_face`, each judged against closed forms. The
//! pin's `dome` (and `delete_face`) is the app's, so those cases have no pin side.
//!
//! **Truth, not the other side.** Every case states its truths (`Want`):
//! - volumes and areas of boxes, and a box with a face moved, a face removed or a boss deleted
//!   (`abc`, `ab (c + d)`, the five faces left, `(2/3) A h` for a dome over a star-shaped
//!   outline);
//! - the faces kept: the input's faces less those `changes` says are gone (one count, from
//!   `changes.faces.removed`);
//! - the area of an untrimmed face with its holes gone (the square, 400).
//!
//! No answer is read from either side. scx's `Done` is held to the result contract by this
//! test (the operations themselves do not run it, research 78 R11): a solid goes through
//! `scx_check::contract`, a sheet through the check as class `Sheet`.
//!
//! **Where the pin has no entry.** `delete_faces` is the pin's app-layer `A/delete_face.rs`,
//! not in `solidcore-ops`; its case runs scx alone and says so. `extend_sheet`, the draft
//! cases of `O/offset/tests.rs:2606-3181` (LO11) and LO5's refusal count against the pin's
//! heals need a corpus or an operation not built: they are the plan's Open rows.
//!
//! **Findings.** A pin answer that contradicts truth must be covered by a
//! `pin_defects::local` entry naming the case and the quantity, with its reason; an entry that
//! covers nothing fails the run. Every scx check must pass.
//!
//! **Run twice.** scx's operation runs twice per case; every measure's bits, the result's
//! encoding (`scx_record::encode`) and `Report::work` must agree. Work is kept as `lo-<case>`
//! rows of `slice_work.txt`; a rise over 10% fails; `SCX_BLESS_WORK=1` rewrites this test's rows.

#![allow(clippy::disallowed_methods, clippy::expect_used)]

use scx_brep::op::PlainCx;
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Contacts, Scope};
use scx_local::{
    DomeShape, Holes, Motion, Profile, Untrim, delete_faces, dome, move_faces, remove_faces, untrim,
};
use scx_make::Span;
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

#[cfg(scx_pin_recorder)]
use crate::pin_cache;
#[cfg(scx_pin_recorder)]
use crate::pin_cache::Enc;
use crate::pin_cache::Pins;
#[cfg(not(scx_pin_recorder))]
use crate::pin_defects;
use crate::pin_got::{Got, PinCall, dec_got, pin_call};

/// A closed-form truth for one quantity: `|got - value| <= abs + rel |value|`; `pin` says
/// whether the pin is asked it too.
#[derive(Clone, Copy, Debug)]
struct Want {
    what: &'static str,
    value: f64,
    rel: f64,
    abs: f64,
    pin: bool,
}

impl Want {
    fn holds(&self, got: f64) -> bool {
        (got - self.value).abs() <= self.abs + self.rel * self.value.abs()
    }
}

/// A measure both sides are asked, to 1e-6 relative.
fn both(what: &'static str, value: f64) -> Want {
    Want {
        what,
        value,
        rel: 1e-6,
        abs: 1e-9,
        pin: true,
    }
}

fn scx_only(what: &'static str, value: f64) -> Want {
    Want {
        pin: false,
        ..both(what, value)
    }
}

/// A count, exact, asked of scx.
fn count(what: &'static str, value: usize) -> Want {
    Want {
        what,
        value: value as f64,
        rel: 0.0,
        abs: 0.0,
        pin: false,
    }
}

/// What scx's run of a case answers.
struct Run {
    body: Option<Brep>,
    work: u64,
    got: Got,
    error: Option<String>,
}

impl Run {
    fn failed(e: impl core::fmt::Debug) -> Run {
        Run {
            body: None,
            work: 0,
            got: Vec::new(),
            error: Some(format!("{e:?}")),
        }
    }
}

/// What the body is held to: the contract of a solid, the class of a sheet.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Kind {
    Solid,
    Sheet,
}

struct Case {
    name: &'static str,
    entry: &'static str,
    wants: Vec<Want>,
    kind: Kind,
    scx: fn() -> Run,
    pin: Result<PinCall, &'static str>,
}

// ---------------------------------------------------------------------------------------
// scx's side

fn doc() -> Document {
    Document::default()
}

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn up(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .expect("a frame")
}

fn cuboid(lo: [f64; 3], size: [f64; 3]) -> scx_make::Made<scx_make::BlockFaces> {
    scx_make::block(&up(lo), size.map(mm), &mut PlainCx::new().cx(&doc())).expect("a block")
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

const ACCURACY: f64 = 1e-10;

fn measure(
    b: &Brep,
    f: fn(
        &Brep,
        scx_mass::RelAccuracy,
        &mut Scratch,
        &mut Budget,
        &Stop,
    ) -> Result<scx_mass::Estimate, scx_mass::MassError>,
) -> Result<f64, String> {
    f(
        b,
        scx_mass::RelAccuracy::new(ACCURACY).map_err(|e| e.to_string())?,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map(|e| e.value)
    .map_err(|e| e.to_string())
}

/// Which quantities to read off a body.
#[derive(Clone, Copy)]
struct M {
    volume: bool,
    area: bool,
}

const VA: M = M {
    volume: true,
    area: true,
};
const AREA: M = M {
    volume: false,
    area: true,
};

fn read(b: &Brep, m: M) -> Got {
    let mut out: Got = Vec::new();
    if m.volume {
        out.push(("volume", measure(b, scx_mass::volume)));
    }
    if m.area {
        out.push(("area", measure(b, scx_mass::area)));
    }
    out.push(("faces", Ok(b.faces().len() as f64)));
    out
}

/// A finished operation's run: the body read, the work charged, the faces kept read off
/// `changes` (the input's faces less those it removed).
fn finish(input: &Brep, done: scx_brep::op::Done<impl Sized>, m: M) -> Run {
    let mut got = read(&done.body, m);
    let kept = input.faces().len() - done.changes.faces.removed.len();
    got.push(("kept faces", Ok(kept as f64)));
    Run {
        work: done.report.work,
        got,
        error: None,
        body: Some(done.body),
    }
}

fn top_of(m: &scx_make::Made<scx_make::BlockFaces>) -> FaceId {
    m.faces.top
}

// The part: a block 30 x 20 x 10.
const BLOCK: ([f64; 3], [f64; 3]) = ([0.0; 3], [30.0, 20.0, 10.0]);

fn scx_move(which: fn(&scx_make::BlockFaces) -> FaceId, d: f64) -> Run {
    let m = cuboid(BLOCK.0, BLOCK.1);
    let f = which(&m.faces);
    match with_cx(|cx| move_faces(&m.body, &[f], Motion::Offset(mm(d)), cx)) {
        Ok(done) => finish(&m.body, done, VA),
        Err(e) => Run::failed(e),
    }
}

fn scx_remove_top() -> Run {
    let m = cuboid(BLOCK.0, BLOCK.1);
    let f = top_of(&m);
    match with_cx(|cx| remove_faces(&m.body, &[f], cx)) {
        Ok(r) => {
            let mut run = finish(&m.body, r.done, AREA);
            run.got.push(("open edges", Ok(r.open.len() as f64)));
            run
        }
        Err(e) => Run::failed(e),
    }
}

fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect()
}

/// A 20 x 20 x 10 block with a round hole r 4 through it, made by extrusion.
fn holed_block() -> scx_make::Made<scx_make::ExtrudeFaces> {
    let hole = vec![Segment::circle(
        Point2::new(10.0, 10.0),
        4.0,
        Sense::Reversed,
    )];
    let region = Region::new(
        polygon(&[[0.0, 0.0], [20.0, 0.0], [20.0, 20.0], [0.0, 20.0]]),
        vec![hole],
        doc().resolution(),
    )
    .expect("a region");
    scx_make::extrude(
        &region,
        &up([0.0; 3]),
        Span::new(mm(0.0), mm(10.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .expect("an extrusion")
}

fn scx_untrim_top() -> Run {
    let m = holed_block();
    let what = Untrim::Holes(Holes::All);
    match with_cx(|cx| untrim(&m.body, m.faces.end, what, cx)) {
        Ok(u) => {
            let mut run = finish(&m.body, u.done, AREA);
            run.got.push(("holes removed", Ok(u.removed.len() as f64)));
            run
        }
        Err(e) => Run::failed(e),
    }
}

fn scx_dome_top() -> Run {
    let m = cuboid(BLOCK.0, BLOCK.1);
    let shape = DomeShape::Outward(Profile::Elliptical);
    match with_cx(|cx| dome(&m.body, top_of(&m), mm(4.0), shape, cx)) {
        Ok(done) => finish(&m.body, done, VA),
        Err(e) => Run::failed(e),
    }
}

/// A 10 cube with a boss 4 x 4 x 3 standing on its top, made by a Boolean union.
fn bossed() -> (Brep, Vec<FaceId>) {
    let block = cuboid([0.0; 3], [10.0; 3]).body;
    let boss = cuboid([3.0, 3.0, 5.0], [4.0, 4.0, 8.0]).body;
    let body = with_cx(|cx| boolean(&block, &boss, BooleanOp::Union, cx))
        .expect("a union")
        .body;
    // the faces of the boss above the block's top
    let within =
        Extent3d::hull([Point3::new(3.0, 3.0, 10.0), Point3::new(7.0, 7.0, 13.0)]).expect("a box");
    let gone = body
        .faces()
        .filter(|f| {
            f.bounding_box()
                .is_some_and(|b| b.is_contained_by(&within, 1e-3))
        })
        .map(scx_brep::Face::id)
        .collect();
    (body, gone)
}

fn scx_delete_boss() -> Run {
    let (body, gone) = bossed();
    match with_cx(|cx| delete_faces(&body, &gone, cx)) {
        Ok(done) => finish(&body, done, VA),
        Err(e) => Run::failed(e),
    }
}

// ---------------------------------------------------------------------------------------
// The pin's side: built by the recorder only (`cfg(scx_pin_recorder)`, 80 QK10, QK13)

// pin driver: begin
#[cfg(scx_pin_recorder)]
mod pin_side {
    use super::{AREA, BLOCK, Got, M, VA};
    use solidcore_ops as ops;

    pub fn fixes() {
        ops::session::set_thread_fixes(solidcore::kernel::UpstreamFixes::NAMES.iter().copied())
            .expect("fixes");
    }

    fn pin_err(e: impl core::fmt::Debug) -> String {
        format!("{e:?}")
    }

    fn pin_read(b: &ops::Body, m: M) -> Got {
        let mut out: Got = Vec::new();
        if m.volume {
            out.push(("volume", b.volume(1e-8).map_err(pin_err)));
        }
        if m.area {
            out.push(("area", b.area(1e-8).map_err(pin_err)));
        }
        out.push(("faces", b.counts().map(|c| c[0] as f64).map_err(pin_err)));
        out
    }

    fn pin_block() -> ops::Body {
        fixes();
        ops::make_box(BLOCK.0, BLOCK.1).expect("a box")
    }

    /// The record index of the face `p` lies on.
    fn pin_face(b: &ops::Body, o: &ops::order::Order, p: [f64; 3]) -> usize {
        b.face_at(o, p, 1e-6)
            .expect("classified")
            .expect("a point on a face")
    }

    pub fn pin_move(at: [f64; 3], d: f64) -> Got {
        let b = pin_block();
        let o = b.to_record().expect("a record").1;
        let f = pin_face(&b, &o, at);
        match ops::offset::offset_faces(&b, &o, &[f], d) {
            Ok(()) => pin_read(&b, VA),
            Err(e) => vec![("error", Err(pin_err(e)))],
        }
    }

    pub fn pin_remove_top() -> Got {
        let b = pin_block();
        let o = b.to_record().expect("a record").1;
        let f = pin_face(&b, &o, [15.0, 10.0, 10.0]);
        match ops::trim::remove_faces(&b, &o, &[f]) {
            Ok(s) => pin_read(&s, AREA),
            Err(e) => vec![("error", Err(pin_err(e)))],
        }
    }

    fn pin_holed_block() -> ops::Body {
        fixes();
        let b = ops::make_box([0.0; 3], [20.0, 20.0, 10.0]).expect("a box");
        let c = ops::make_cylinder([10.0, 10.0, -1.0], 4.0, 12.0).expect("a cylinder");
        ops::boolean::boolean(b, c, ops::BooleanOp::Subtract)
            .expect("a subtraction")
            .expect("a body")
    }

    pub fn pin_untrim_top() -> Got {
        let b = pin_holed_block();
        let o = b.to_record().expect("a record").1;
        let f = pin_face(&b, &o, [2.0, 2.0, 10.0]);
        match ops::untrim::untrim_face(&b, &o, f, ops::untrim::Holes::All, false, false) {
            Ok(s) => pin_read(&s, AREA),
            Err(e) => vec![("error", Err(pin_err(e)))],
        }
    }
}
#[cfg(scx_pin_recorder)]
use pin_side::*;

/// The record file, beside the count files, and the sources of its driver.
const PIN_RECORD: &str = "local_pin.txt";
const PIN_DRIVERS: [&str; 2] = ["t_local.rs", "pin_got.rs"];

/// Records the pin's answer to every case that has one (the recorder's `local`).
#[cfg(scx_pin_recorder)]
pub fn record() {
    let pins = Pins::open("local", PIN_RECORD, &PIN_DRIVERS);
    pin_cache::par(
        &cases(),
        || {},
        |c| {
            if let Ok(call) = &c.pin {
                pins.record(c.name, call.inputs(c.name), call.run, |g| {
                    let mut e = Enc::default();
                    crate::pin_got::enc_got(&mut e, g);
                    e.0
                });
            }
        },
    );
    pins.finish();
}
// pin driver: end

/// The record, opened once per process.
fn pins() -> &'static Pins {
    static PINS: std::sync::OnceLock<Pins> = std::sync::OnceLock::new();
    PINS.get_or_init(|| Pins::open("local", PIN_RECORD, &PIN_DRIVERS))
}

// ---------------------------------------------------------------------------------------
// The cases

fn cases() -> Vec<Case> {
    let (a, b, c) = (30.0, 20.0, 10.0);
    let area = |a: f64, b: f64, c: f64| 2.0 * (a * b + b * c + a * c);
    vec![
        Case {
            name: "move-top-out",
            entry: "move_faces",
            wants: vec![
                both("volume", a * b * (c + 3.0)),
                both("area", area(a, b, c + 3.0)),
                count("faces", 6),
                count("kept faces", 6),
            ],
            kind: Kind::Solid,
            scx: || scx_move(|f| f.top, 3.0),
            pin: Ok(pin_call!(pin_move([15.0, 10.0, 10.0], 3.0))),
        },
        Case {
            name: "move-top-in",
            entry: "move_faces",
            wants: vec![
                both("volume", a * b * (c - 4.0)),
                both("area", area(a, b, c - 4.0)),
                count("kept faces", 6),
            ],
            kind: Kind::Solid,
            scx: || scx_move(|f| f.top, -4.0),
            pin: Ok(pin_call!(pin_move([15.0, 10.0, 10.0], -4.0))),
        },
        Case {
            name: "move-wall-out",
            entry: "move_faces",
            wants: vec![
                both("volume", (a + 5.0) * b * c),
                both("area", area(a + 5.0, b, c)),
                count("kept faces", 6),
            ],
            kind: Kind::Solid,
            scx: || scx_move(|f| f.sides[1], 5.0),
            pin: Ok(pin_call!(pin_move([30.0, 10.0, 5.0], 5.0))),
        },
        Case {
            name: "remove-top",
            entry: "remove_faces",
            wants: vec![
                both("area", area(a, b, c) - a * b),
                count("faces", 5),
                count("kept faces", 5),
                scx_only("open edges", 4.0),
            ],
            kind: Kind::Sheet,
            scx: scx_remove_top,
            pin: Ok(pin_call!(pin_remove_top())),
        },
        Case {
            name: "untrim-top-hole",
            entry: "untrim",
            wants: vec![
                both("area", 400.0),
                count("faces", 1),
                scx_only("holes removed", 1.0),
            ],
            kind: Kind::Sheet,
            scx: scx_untrim_top,
            pin: Ok(pin_call!(pin_untrim_top())),
        },
        Case {
            name: "dome-box-top",
            entry: "dome",
            // (2/3) A h over the star-shaped rectangle: 6000 + (2/3) 600 4
            wants: vec![both("volume", a * b * c + 2.0 / 3.0 * a * b * 4.0)],
            kind: Kind::Solid,
            scx: scx_dome_top,
            pin: Err(
                "the pin's dome is the app's since the restructure (#25327), not in solidcore-ops",
            ),
        },
        Case {
            name: "delete-boss",
            entry: "delete_faces",
            wants: vec![
                scx_only("volume", 1000.0),
                scx_only("area", 600.0),
                count("faces", 6),
                count("kept faces", 6),
            ],
            kind: Kind::Solid,
            scx: scx_delete_boss,
            pin: Err("the pin's delete_face is the app's (A/delete_face.rs), not in solidcore-ops"),
        },
    ]
}

// ---------------------------------------------------------------------------------------
// Judging

const WORK_FILE: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/diff/slice_work.txt");
const WORK_BASELINE: &str = include_str!("slice_work.txt");
const WORK_RISE: f64 = 0.10;

fn work_baseline(name: &str) -> Option<u64> {
    WORK_BASELINE
        .lines()
        .filter(|l| !l.starts_with('#'))
        .find_map(|l| {
            let (n, w) = l.split_once(' ')?;
            (n == name).then(|| w.trim().parse().ok())?
        })
}

fn bits(g: &Got) -> Vec<(&'static str, Result<u64, String>)> {
    g.iter()
        .map(|(k, r)| (*k, r.clone().map(f64::to_bits)))
        .collect()
}

fn judge_scx(c: &Case, a: &Run, b: &Run) -> Vec<String> {
    let mut f = Vec::new();
    if let Some(e) = &a.error {
        f.push(format!("scx fails: {e}"));
        return f;
    }
    for w in &c.wants {
        match a.got.iter().find(|(k, _)| *k == w.what) {
            Some((_, Ok(v))) if w.holds(*v) => {}
            Some((_, Ok(v))) => f.push(format!(
                "{}: truth {}, scx {v} (difference {:.2e})",
                w.what,
                w.value,
                v - w.value
            )),
            Some((_, Err(e))) => f.push(format!("{}: scx fails: {e}", w.what)),
            None => f.push(format!("{}: scx gives no answer", w.what)),
        }
    }
    // the result contract, applied here
    match &a.body {
        Some(body) => {
            let d = Document::with_resolution(body.resolution());
            let settings = Settings::new();
            let mut scratch = Scratch::default();
            let stop = Stop::new();
            let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
            match c.kind {
                Kind::Solid => {
                    if let Err(e) = scx_check::contract(body, &mut cx, Contacts::Refused) {
                        f.push(format!("contract: {e} ({e:?})"));
                    }
                }
                Kind::Sheet => match scx_check::check(body, &mut cx, Scope::Import) {
                    Ok(r) if r.class == Class::Sheet => {}
                    Ok(r) => f.push(format!("check: class {:?}, not Sheet", r.class)),
                    Err(e) => f.push(format!("check: {e:?}")),
                },
            }
        }
        None => f.push("contract: no body".into()),
    }
    // run twice, by bits
    if bits(&a.got) != bits(&b.got) || a.error != b.error {
        f.push("two runs answer differently".into());
    }
    if a.work != b.work {
        f.push(format!("work: two runs differ ({} and {})", a.work, b.work));
    }
    if let (Some(x), Some(y)) = (&a.body, &b.body) {
        match (scx_record::encode(x), scx_record::encode(y)) {
            (Ok(ex), Ok(ey)) if ex == ey => {}
            (Ok(_), Ok(_)) => f.push("two runs encode differently".into()),
            (Err(e), _) | (_, Err(e)) => f.push(format!("encode: {e}")),
        }
    }
    // work against its baseline
    let name = format!("lo-{}", c.name);
    match work_baseline(&name) {
        None => f.push(format!(
            "work {name} {}: no baseline (SCX_BLESS_WORK=1 writes slice_work.txt)",
            a.work
        )),
        Some(base) if a.work as f64 > base as f64 * (1.0 + WORK_RISE) => f.push(format!(
            "work {name} {} against baseline {base}: a rise of {:.0}%",
            a.work,
            100.0 * (a.work as f64 / base as f64 - 1.0)
        )),
        Some(_) => {}
    }
    f
}

/// A pin answer that contradicts a truth.
#[derive(Debug, Clone)]
pub struct Finding {
    pub case: &'static str,
    pub what: &'static str,
    pub text: String,
}

struct Out {
    scx: Vec<String>,
    work: u64,
    pin: Option<Got>,
    findings: Vec<Finding>,
}

fn run_case(c: &Case) -> Out {
    let a = (c.scx)();
    let b = (c.scx)();
    let scx = judge_scx(c, &a, &b);
    let mut findings = Vec::new();
    let pin = c.pin.as_ref().ok().map(|call| {
        let got = pins().answer(c.name, call.inputs(c.name), dec_got);
        for w in c.wants.iter().filter(|w| w.pin) {
            let text = match got.iter().find(|(k, _)| *k == w.what) {
                Some((_, Ok(v))) if w.holds(*v) => continue,
                Some((_, Ok(v))) => {
                    format!(
                        "truth {}, pin {v} (difference {:.2e})",
                        w.value,
                        v - w.value
                    )
                }
                Some((_, Err(e))) => format!("pin fails: {e}"),
                None => format!(
                    "pin fails: {}",
                    got.iter()
                        .find(|(k, _)| *k == "error")
                        .and_then(|(_, r)| r.as_ref().err().cloned())
                        .unwrap_or_else(|| "no answer".into())
                ),
            };
            findings.push(Finding {
                case: c.name,
                what: w.what,
                text,
            });
        }
        got
    });
    Out {
        scx,
        work: a.work,
        pin,
        findings,
    }
}

#[cfg(not(scx_pin_recorder))]
fn covers(d: &pin_defects::PinDefect7, f: &Finding) -> bool {
    d.case == f.case && d.what == f.what
}

fn bless(outs: &[(&Case, Out)]) {
    // Read, changed and written under one lock: `t_slice`, `t_slice7` and `t_local` share
    // the file (PF2288).
    super::bless::update(WORK_FILE, |old| {
        let mut text: String = old
            .lines()
            .filter(|l| !l.starts_with("lo-"))
            .map(|l| format!("{l}\n"))
            .collect();
        let rows: BTreeMap<String, u64> = outs
            .iter()
            .map(|(c, o)| (format!("lo-{}", c.name), o.work))
            .collect();
        for (n, w) in rows {
            let _ = writeln!(text, "{n} {w}");
        }
        text.into_bytes()
    });
}

#[cfg(not(scx_pin_recorder))]
#[test]
fn t_local() {
    let cs = cases();
    let outs: Vec<Out> = std::thread::scope(|s| {
        let handles: Vec<_> = cs.iter().map(|c| s.spawn(|| run_case(c))).collect();
        handles
            .into_iter()
            .map(|h| h.join().expect("a case panicked"))
            .collect()
    });
    let pairs: Vec<(&Case, Out)> = cs.iter().zip(outs).collect();
    if std::env::var_os("SCX_BLESS_WORK").is_some() {
        bless(&pairs);
        return;
    }
    let defects = pin_defects::local();
    let mut used: BTreeSet<usize> = BTreeSet::new();
    let mut failures: Vec<String> = Vec::new();
    let (mut scx_pass, mut agree, mut recorded, mut no_pin) = (0, 0, 0, 0);
    for (c, o) in &pairs {
        if o.scx.is_empty() {
            scx_pass += 1;
        }
        for t in &o.scx {
            failures.push(format!("scx {} [{}]: {t}", c.name, c.entry));
        }
        match &o.pin {
            None => no_pin += 1,
            Some(_) => {
                if o.findings.is_empty() {
                    agree += 1;
                }
                for f in &o.findings {
                    match defects.iter().position(|d| covers(d, f)) {
                        Some(i) => {
                            used.insert(i);
                            recorded += 1;
                        }
                        None => failures.push(format!(
                            "pin {} {}: {} (no pin_defects::local entry)",
                            f.case, f.what, f.text
                        )),
                    }
                }
            }
        }
    }
    for (i, d) in defects.iter().enumerate() {
        if !used.contains(&i) {
            failures.push(format!(
                "pin defect {} {} covers no finding (stale): {}",
                d.case, d.what, d.reason
            ));
        }
    }
    println!(
        "difftest t_local: {} cases, scx {scx_pass} pass, pin {agree} agree with truth, {recorded} findings recorded, {no_pin} with no pin entry, {} failures",
        pairs.len(),
        failures.len()
    );
    for (c, _) in &pairs {
        if let Err(why) = c.pin {
            println!(
                "difftest t_local no pin entry: {} [{}]: {why}",
                c.name, c.entry
            );
        }
    }
    assert!(
        failures.is_empty(),
        "t_local: {} failures:\n{}",
        failures.len(),
        failures.join("\n")
    );
}

/// The harness catches what it exists to catch: a wrong answer, a differing second run, and a
/// pin entry that covers nothing.
#[cfg(not(scx_pin_recorder))]
#[test]
fn t_local_controls() {
    let w = both("volume", 8.0);
    assert!(w.holds(8.0 + 1e-8));
    assert!(!w.holds(8.0 * (1.0 + 1e-4)));
    assert!(count("faces", 6).holds(6.0));
    assert!(!count("faces", 6).holds(5.0));
    let d = pin_defects::PinDefect7 {
        case: "none",
        what: "volume",
        reason: "control",
    };
    let f = Finding {
        case: "a",
        what: "volume",
        text: String::new(),
    };
    assert!(!covers(&d, &f));
    let case = Case {
        name: "control",
        entry: "control",
        wants: vec![both("volume", 8.0)],
        kind: Kind::Sheet,
        scx: || Run {
            body: None,
            work: 1,
            got: vec![("volume", Ok(9.0))],
            error: None,
        },
        pin: Err("control"),
    };
    let wrong = || Run {
        body: None,
        work: 1,
        got: vec![("volume", Ok(9.0))],
        error: None,
    };
    let judged = judge_scx(&case, &wrong(), &wrong());
    assert!(
        judged.iter().any(|t| t.starts_with("volume: truth 8")),
        "{judged:?}"
    );
    let mut other = wrong();
    other.got[0].1 = Ok(9.0 + 1e-12);
    let judged = judge_scx(&case, &wrong(), &other);
    assert!(
        judged
            .iter()
            .any(|t| t.contains("two runs answer differently")),
        "{judged:?}"
    );
}
