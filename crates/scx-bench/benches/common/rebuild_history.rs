// Written for solidcorex. Apache-2.0.
//! The rebuild-reuse history (research 84 §2, RB9), shared by `examples/rebuild_reuse.rs` and
//! `tests/rebuild.rs`.
//!
//! A seven-step history on a block: four corner holes, a boss, a pocket and a bore through the
//! boss (seven Booleans). After each step a pass runs `scx_mass::mass` at relative accuracy
//! 1e-9, `scx_bodyq::tight_body_box` and `scx_check::contract`, all on one caller-kept
//! [`Scratch`], the way an app keeps one between rebuilds. Five passes: A cold, B the same
//! history, C an edit at step 1 (hole 1's radius), D at step 7 (the bore's radius), E at
//! step 0 (the block's length).
//!
//! Everything is read from outside the libraries: `Scratch::len` and `Scratch::bytes` before
//! and after each call (a miss keeps an entry, a hit keeps none), the mass budget's `used`,
//! wall clocks, and for the calls that charge a budget of their own (`tight_body_box`,
//! `contract`) the smallest budget limit under which the call still succeeds, found by
//! search: that limit is the call's work.

use scx_brep::op::PlainCx;
use std::time::Instant;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

/// The edited dimensions of the history.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Params {
    /// The block's length (step 0).
    pub len: f64,
    /// Hole 1's radius (step 1).
    pub hole1: f64,
    /// The bore's radius (step 7).
    pub bore: f64,
}

/// The base history.
pub const BASE: Params = Params {
    len: 120.0,
    hole1: 4.0,
    bore: 6.0,
};

/// The five passes: a name and the history it rebuilds.
pub fn passes() -> [(&'static str, Params); 5] {
    [
        ("A cold", BASE),
        ("B same history", BASE),
        (
            "C hole 1 radius 4 to 5 (step 1)",
            Params { hole1: 5.0, ..BASE },
        ),
        (
            "D bore radius 6 to 7 (step 7)",
            Params { bore: 7.0, ..BASE },
        ),
        (
            "E block length 120 to 125 (step 0)",
            Params { len: 125.0, ..BASE },
        ),
    ]
}

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn frame(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// What one module did over a pass: entries kept (misses), work, seconds.
#[derive(Debug, Default, Clone, Copy, PartialEq)]
pub struct Part {
    /// Entries the module's calls added to the scratch.
    pub new: usize,
    /// The module's work, in its own units.
    pub work: u64,
    /// Wall time, seconds.
    pub secs: f64,
}

/// One step's answers, compared warm against cold.
#[derive(Debug, Clone, PartialEq)]
pub struct Answers {
    /// The mass properties, to the bit (`Debug` of an `f64` round-trips).
    pub mass: String,
    /// The tight box.
    pub tight: Extent3d,
    /// The contract's verdict.
    pub contract: Result<(), String>,
}

/// A pass over the history.
#[derive(Debug, Default, Clone)]
pub struct Pass {
    /// Faces over the seven step results.
    pub faces: usize,
    /// The Booleans (time only; their work is not compared).
    pub boolean: Part,
    /// `mass` per step.
    pub mass: Part,
    /// `tight_body_box` per step.
    pub tight: Part,
    /// `contract` per step.
    pub contract: Part,
    /// Each step's answers.
    pub answers: Vec<Answers>,
    /// The scratch's entries after the pass (before `end_pass`).
    pub len: usize,
    /// The scratch's bytes after the pass (before `end_pass`).
    pub bytes: usize,
}

/// The smallest budget limit under which `run` succeeds: the call's work. `run` must succeed
/// with an unlimited budget.
pub fn work_of(mut run: impl FnMut(u64) -> bool) -> u64 {
    assert!(run(u64::MAX), "the call fails with an unlimited budget");
    let mut hi = 1u64;
    while !run(hi) {
        hi = hi.saturating_mul(2);
    }
    let mut lo = hi / 2; // fails (or 0)
    while hi - lo > 1 {
        let mid = lo + (hi - lo) / 2;
        if run(mid) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    hi
}

/// The seven steps' tools of history `p`, on `doc`.
fn steps(p: Params, doc: Document) -> (Brep, Vec<(Brep, BooleanOp)>) {
    let doc = &doc;
    let body = scx_make::block(
        &frame([0.0; 3]),
        [mm(p.len), mm(80.0), mm(20.0)],
        &mut PlainCx::new().cx(doc),
    )
    .unwrap()
    .body;
    let holes = [
        ([15.0, 15.0], p.hole1),
        ([p.len - 15.0, 15.0], 4.0),
        ([15.0, 65.0], 4.0),
        ([p.len - 15.0, 65.0], 4.0),
    ];
    let cyl = |o: [f64; 3], r: f64, h: f64| {
        scx_make::cylinder(&frame(o), mm(r), mm(h), &mut PlainCx::new().cx(doc))
            .unwrap()
            .body
    };
    let mut out = Vec::new();
    for (xy, r) in holes {
        out.push((cyl([xy[0], xy[1], -5.0], r, 30.0), BooleanOp::Subtract));
    }
    out.push((cyl([60.0, 40.0, 10.0], 15.0, 25.0), BooleanOp::Union));
    let pocket = scx_make::block(
        &frame([8.0, 28.0, 12.0]),
        [mm(20.0), mm(24.0), mm(10.0)],
        &mut PlainCx::new().cx(doc),
    )
    .unwrap()
    .body;
    out.push((pocket, BooleanOp::Subtract));
    out.push((cyl([60.0, 40.0, -5.0], p.bore, 50.0), BooleanOp::Subtract));
    (body, out)
}

/// Whether [`rebuild`] finds the tight box's and the contract's work, and on which scratch.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Work {
    /// Time and entries only.
    Skip,
    /// Each probe is a whole call on the pass's scratch, after the timed call, so it hits
    /// what the timed call kept: the work a hit charges.
    Kept,
    /// Each probe is a whole call on a fresh scratch: the work a cold call does.
    Fresh,
}

/// Rebuilds history `p` on `scratch`, measuring each module, and the tight box's and the
/// contract's work by search as `work` says.
pub fn rebuild(p: Params, scratch: &mut Scratch, work: Work) -> Pass {
    let doc = Document::default();
    let settings = Settings::new();
    let stop = Stop::new();
    let spec = scx_mass::MassSpec::new(scx_mass::RelAccuracy::new(1e-9).unwrap());
    let mut pass = Pass::default();
    let (mut body, tools) = steps(p, doc);
    for (tool, op) in tools {
        let n0 = scratch.len();
        let s = Instant::now();
        body = {
            let mut cx = Cx::new(&doc, &settings, scratch, &stop, &NoTrace);
            boolean(&body, &tool, op, &mut cx).unwrap().body
        };
        pass.boolean.secs += s.elapsed().as_secs_f64();
        pass.boolean.new += scratch.len() - n0;
        pass.faces += body.faces().len();

        let n0 = scratch.len();
        let s = Instant::now();
        let mut budget = settings.budget();
        let m = scx_mass::mass(&body, &spec, scratch, &mut budget, &stop).unwrap();
        pass.mass.secs += s.elapsed().as_secs_f64();
        pass.mass.work += budget.used();
        pass.mass.new += scratch.len() - n0;

        let n0 = scratch.len();
        let s = Instant::now();
        let tight = {
            let mut cx = Cx::new(&doc, &settings, scratch, &stop, &NoTrace);
            scx_bodyq::tight_body_box(&body, &mut cx).unwrap()
        };
        pass.tight.secs += s.elapsed().as_secs_f64();
        pass.tight.new += scratch.len() - n0;

        let n0 = scratch.len();
        let s = Instant::now();
        let verdict = contract(&body, doc, &settings, scratch, &stop);
        pass.contract.secs += s.elapsed().as_secs_f64();
        pass.contract.new += scratch.len() - n0;

        if work != Work::Skip {
            pass.tight.work += work_of(|limit| {
                let mut cold = Scratch::new();
                let s = if work == Work::Fresh {
                    &mut cold
                } else {
                    &mut *scratch
                };
                let st = settings.with_budget(limit);
                let mut cx = Cx::new(&doc, &st, s, &stop, &NoTrace);
                scx_bodyq::tight_body_box(&body, &mut cx).is_ok()
            });
            pass.contract.work += work_of(|limit| {
                let mut cold = Scratch::new();
                let s = if work == Work::Fresh {
                    &mut cold
                } else {
                    &mut *scratch
                };
                contract(&body, doc, &settings.with_budget(limit), s, &stop).is_ok()
            });
        }
        pass.answers.push(Answers {
            mass: format!("{m:?}"),
            tight,
            contract: verdict,
        });
    }
    pass.len = scratch.len();
    pass.bytes = scratch.bytes();
    pass
}

/// The contract on `body`, its verdict as text.
fn contract(
    body: &Brep,
    doc: Document,
    settings: &Settings,
    scratch: &mut Scratch,
    stop: &Stop,
) -> Result<(), String> {
    let mut cx = Cx::new(&doc, settings, scratch, stop, &NoTrace);
    scx_check::contract(body, &mut cx, scx_check::Contacts::Refused)
        .map(|_| ())
        .map_err(|e| format!("{e:?}"))
}
