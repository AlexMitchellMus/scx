// Written for solidcorex. Apache-2.0.
//! The step-7 outcome difftest (research 75 §7 task DT4, §8.3): `t_slice` widened to the
//! step-7 entries and constructors that are built: `boolean`, `boolean_all`, `imprint`,
//! `imprint_curves`, `intersect`, `section`, `planar`, `combine`, `boolean_given`, and
//! `scx-make`'s `prism`, `sheet`, `revolve`, `revolve_sheet`, `radial`, `face`, `torus`,
//! `frames`, `section_blend`, `blend_edges` and `fillet_sheets`.
//!
//! **Truth, not the other side.** Every case states its truths (`Want`): closed forms
//! (volumes and areas by Pappus, cone and torus formulas and inclusion-exclusion; lengths of
//! circles; the frames and the surfaces of `scx-make`'s own tests' closed forms), never an
//! answer read from either side. scx's run and the pin's run are each judged against them.
//! The pin's side is `solidcore-ops`, the layer applications call (`boolean`, `union_all`,
//! `imprint`, `boolean2d`, `extrude_planar_regions`, `revolve`, `blend`, the primitives and
//! the `.smb` records); where the pin has no matching entry the case says so and runs scx
//! alone.
//!
//! **Findings.** A pin answer that contradicts truth (past `Want`'s tolerance, or an error
//! where truth has an answer) is a finding and must be covered by a `pin_defects::slice7`
//! entry naming the case and the quantity, with its reason; an entry that covers nothing
//! fails the run. A difference that is the pin's own contract (a quantity truth does not ask
//! of the pin, which gives another answer on purpose) is `pin_defects::slice7_by_design`,
//! with the value the pin gives; it is checked the same way and is never a defect. Every
//! check scx runs must pass.
//!
//! **Work.** Each scx `Done` is charged by its own `Report::work`, summed over the case's
//! steps, and kept as `s7-<case>` rows of `slice_work.txt` for the bench task to compare
//! with later; a rise over 10% fails. `SCX_BLESS_WORK=1` rewrites this test's rows. Nothing
//! is counted in the crates: the pin's work has no counter to read and is not compared.
//!
//! **The #20408 records.** The pin's two `.smb` records (the hoop and the back of
//! solidcraft#20408) are read by the pin (`Body::from_smb`) and its union is judged against
//! `V(A) + V(B) - pi r^2 l` with r = 1.3 and l = 2. scx has no reader for the SMLib record
//! format and no map from the pin's record to a `Brep`, so scx's side is `unreadable` (not
//! a failure); the same geometry runs through scx in
//! `scx-boolean/tests/algebra.rs` (`cases_issue_20408_collars_union`).

// Closed-form truths: libm's platform spread is far below the 1e-6 these are judged at.
#![allow(clippy::disallowed_methods, clippy::expect_used)]

use core::f64::consts::{FRAC_PI_2, PI, SQRT_2, TAU};
use scx_brep::op::PlainCx;
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;

use scx_boolean::{BooleanOp, Cut, Fact, Imprint, Incidences, Rule};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::{Plane, Surface};

#[cfg(scx_pin_recorder)]
use crate::pin_cache;
#[cfg(scx_pin_recorder)]
use crate::pin_cache::Enc;
use crate::pin_cache::Pins;
#[cfg(not(scx_pin_recorder))]
use crate::pin_defects;
use crate::pin_got::{Got, PinCall, dec_got, pin_call};
#[cfg(scx_pin_recorder)]
use solidcore_ops as ops;

// ---------------------------------------------------------------------------------------
// The case

/// Which side a truth is asked of.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Who {
    Both,
    Scx,
    Pin,
}

/// A closed-form truth for one quantity: `|got - value| <= abs + rel |value|`.
#[derive(Clone, Copy, Debug)]
pub struct Want {
    pub what: &'static str,
    pub value: f64,
    pub rel: f64,
    pub abs: f64,
    pub who: Who,
}

impl Want {
    fn holds(&self, got: f64) -> bool {
        (got - self.value).abs() <= self.abs + self.rel * self.value.abs()
    }
}

/// A quantity both sides are asked: relative 1e-7 (volume and area are measured at 1e-8 or
/// better on both sides; the pin's own claim is 1e-6).
fn both(what: &'static str, value: f64) -> Want {
    Want {
        what,
        value,
        rel: 1e-6,
        abs: 1e-9,
        who: Who::Both,
    }
}

fn scx_only(what: &'static str, value: f64) -> Want {
    Want {
        who: Who::Scx,
        ..both(what, value)
    }
}

/// A count: exact.
fn count(what: &'static str, value: usize, who: Who) -> Want {
    Want {
        what,
        value: value as f64,
        rel: 0.0,
        abs: 0.0,
        who,
    }
}

/// A deviation from a closed form, to be zero within `abs`.
fn zero(what: &'static str, abs: f64, who: Who) -> Want {
    Want {
        what,
        value: 0.0,
        rel: 0.0,
        abs,
        who,
    }
}

/// What scx's run of a case answers.
struct Run7 {
    /// The body, when there is one to check against the contract and to encode.
    body: Option<Brep>,
    /// `Report::work` of each `Done`, by row name.
    work: Vec<(String, u64)>,
    got: Got,
    /// The run stopped with this.
    error: Option<String>,
    /// scx cannot read the case's input.
    unreadable: Option<&'static str>,
}

impl Run7 {
    fn new() -> Run7 {
        Run7 {
            body: None,
            work: Vec::new(),
            got: Vec::new(),
            error: None,
            unreadable: None,
        }
    }

    fn failed(e: impl core::fmt::Display) -> Run7 {
        Run7 {
            error: Some(e.to_string()),
            ..Run7::new()
        }
    }

    fn with(mut self, got: Got) -> Run7 {
        self.got.extend(got);
        self
    }
}

pub struct Case7 {
    pub name: &'static str,
    /// The step-7 entry the case runs.
    pub entry: &'static str,
    pub wants: Vec<Want>,
    /// The body is a solid and must pass `scx_check::contract`.
    pub solid: bool,
    scx: fn() -> Run7,
    /// The pin's run, or why it has none.
    pin: Result<PinCall, &'static str>,
}

// ---------------------------------------------------------------------------------------
// scx's side: helpers

fn doc() -> Document {
    Document::default()
}

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn frame(o: [f64; 3], z: [f64; 3]) -> Frame {
    let x = if z[2].abs() > 0.5 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 0.0, 1.0]
    };
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn up(o: [f64; 3]) -> Frame {
    frame(o, [0.0, 0.0, 1.0])
}

fn cuboid(lo: [f64; 3], hi: [f64; 3]) -> scx_make::Made<scx_make::BlockFaces> {
    let size = [0, 1, 2].map(|i| mm(hi[i] - lo[i]));
    scx_make::block(&up(lo), size, &mut PlainCx::new().cx(&doc())).unwrap()
}

fn cube(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    cuboid(lo, hi).body
}

fn ball(o: [f64; 3], r: f64) -> Brep {
    scx_make::sphere(&up(o), mm(r), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn can(o: [f64; 3], z: [f64; 3], r: f64, h: f64) -> Brep {
    scx_make::cylinder(&frame(o, z), mm(r), mm(h), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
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

/// What to read off a body.
#[derive(Clone, Copy, Default)]
struct M {
    volume: bool,
    area: bool,
    faces: bool,
    solids: bool,
}

const VA: M = M {
    volume: true,
    area: true,
    faces: false,
    solids: false,
};
const VAF: M = M { faces: true, ..VA };
const VF: M = M {
    faces: true,
    area: false,
    ..VA
};
const AREA: M = M {
    volume: false,
    area: true,
    faces: false,
    solids: false,
};
const AREA_FACES: M = M {
    faces: true,
    ..AREA
};

fn read(b: &Brep, m: M) -> Got {
    let mut out: Got = Vec::new();
    if m.volume {
        out.push(("volume", measure(b, scx_mass::volume)));
    }
    if m.area {
        out.push(("area", measure(b, scx_mass::area)));
    }
    if m.faces {
        out.push(("faces", Ok(b.faces().len() as f64)));
    }
    if m.solids {
        out.push((
            "solids",
            Ok(b.regions().filter(|r| r.is_solid()).count() as f64),
        ));
    }
    out
}

/// One scx operation under a fresh context: the body, and the work charged.
fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn done(
    name: &str,
    r: Result<scx_brep::op::Done<scx_boolean::NoItems>, scx_boolean::BooleanError>,
    m: M,
) -> Run7 {
    match r {
        Ok(d) => {
            let got = read(&d.body, m);
            let mut run = Run7::new().with(got);
            run.work.push((format!("s7-{name}"), d.report.work));
            run.body = Some(d.body);
            run
        }
        Err(e) => Run7::failed(format!("{e:?}")),
    }
}

fn made(r: Result<Brep, scx_make::MakeError>, m: M) -> Run7 {
    match r {
        Ok(b) => {
            let got = read(&b, m);
            let mut run = Run7::new().with(got);
            run.body = Some(b);
            run
        }
        Err(e) => Run7::failed(e),
    }
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Region {
    let p = |x, y| Point2::new(x, y);
    let l = |a: Point2, b: Point2| Segment::line(a, b);
    Region::new(
        vec![
            l(p(x0, y0), p(x1, y0)),
            l(p(x1, y0), p(x1, y1)),
            l(p(x1, y1), p(x0, y1)),
            l(p(x0, y1), p(x0, y0)),
        ],
        vec![],
        doc().resolution(),
    )
    .unwrap()
}

fn disc(c: [f64; 2], r: f64) -> Region {
    Region::new(
        vec![Segment::circle(Point2::new(c[0], c[1]), r, Sense::Forward)],
        vec![],
        doc().resolution(),
    )
    .unwrap()
}

fn annulus(c: [f64; 2], outer: f64, inner: f64) -> Region {
    let o = Point2::new(c[0], c[1]);
    Region::new(
        vec![Segment::circle(o, outer, Sense::Forward)],
        vec![vec![Segment::circle(o, inner, Sense::Reversed)]],
        doc().resolution(),
    )
    .unwrap()
}

// ---------------------------------------------------------------------------------------
// The pin's side: helpers

#[cfg(scx_pin_recorder)]
fn fixes() {
    ops::session::set_thread_fixes(solidcore::kernel::UpstreamFixes::NAMES.iter().copied())
        .unwrap();
}

#[cfg(scx_pin_recorder)]
fn pin_err(e: impl core::fmt::Debug) -> String {
    format!("{e:?}")
}

#[cfg(scx_pin_recorder)]
fn pin_read(b: &ops::Body, m: M) -> Got {
    let mut out: Got = Vec::new();
    if m.volume {
        out.push(("volume", b.volume(1e-8).map_err(pin_err)));
    }
    if m.area {
        out.push(("area", b.area(1e-8).map_err(pin_err)));
    }
    if m.faces {
        out.push(("faces", b.counts().map(|c| c[0] as f64).map_err(pin_err)));
    }
    if m.solids {
        out.push(("solids", b.solid_count().map(|c| c as f64).map_err(pin_err)));
    }
    out
}

#[cfg(scx_pin_recorder)]
fn pin_body(r: Result<ops::Body, ops::Error>, m: M) -> Got {
    fixes();
    match r {
        Ok(b) => pin_read(&b, m),
        Err(e) => vec![("error", Err(pin_err(e)))],
    }
}

#[cfg(scx_pin_recorder)]
fn pin_box(lo: [f64; 3], hi: [f64; 3]) -> ops::Body {
    ops::make_box(lo, [0, 1, 2].map(|i| hi[i] - lo[i])).unwrap()
}

#[cfg(scx_pin_recorder)]
fn pin_boolean(a: ops::Body, b: ops::Body, op: ops::BooleanOp) -> Result<ops::Body, ops::Error> {
    ops::boolean::boolean(a, b, op).and_then(|o| o.ok_or(ops::Error::Empty))
}

#[cfg(scx_pin_recorder)]
fn pin_fold(
    first: ops::Body,
    rest: Vec<ops::Body>,
    op: ops::BooleanOp,
) -> Result<ops::Body, ops::Error> {
    let mut acc = first;
    for b in rest {
        acc = pin_boolean(acc, b, op)?;
    }
    Ok(acc)
}

#[cfg(scx_pin_recorder)]
fn v2(x: f64, y: f64) -> cad_values::Vec2 {
    cad_values::Vec2::new(x, y)
}

#[cfg(scx_pin_recorder)]
fn pin_rect(x0: f64, y0: f64, x1: f64, y1: f64) -> cad_values::Region2 {
    cad_values::Region2 {
        outer: cad_values::Loop2::polygon(&[v2(x0, y0), v2(x1, y0), v2(x1, y1), v2(x0, y1)]),
        holes: vec![],
    }
}

#[cfg(scx_pin_recorder)]
fn pin_disc(c: [f64; 2], r: f64) -> cad_values::Region2 {
    cad_values::Region2 {
        outer: cad_values::Loop2::circle(v2(c[0], c[1]), r),
        holes: vec![],
    }
}

#[cfg(scx_pin_recorder)]
fn pin_annulus(c: [f64; 2], outer: f64, inner: f64) -> cad_values::Region2 {
    cad_values::Region2 {
        outer: cad_values::Loop2::circle(v2(c[0], c[1]), outer),
        holes: vec![cad_values::Loop2 {
            segs: vec![cad_values::Seg2::Arc {
                center: v2(c[0], c[1]),
                radius: inner,
                start: 0.0,
                sweep: -TAU,
            }],
        }],
    }
}

#[cfg(scx_pin_recorder)]
fn line3(a: [f64; 3], b: [f64; 3]) -> ops::sweep::Curve {
    ops::sweep::Curve::Line { start: a, end: b }
}

/// The profile `(x, y)` of a revolve in scx (the axis is the frame's y axis) as the pin's
/// curve in the xz plane about z.
#[cfg(scx_pin_recorder)]
fn xz(p: [f64; 2]) -> [f64; 3] {
    [p[0], 0.0, p[1]]
}

#[cfg(scx_pin_recorder)]
fn arc3(c: [f64; 2], r: f64, start: f64, end: f64) -> ops::sweep::Curve {
    // counter-clockwise in the profile's (x, y) is counter-clockwise about -y in (x, z)
    ops::sweep::Curve::Arc {
        center: xz(c),
        axis: [0.0, -1.0, 0.0],
        reference: [1.0, 0.0, 0.0],
        radius: r,
        start,
        end,
    }
}

#[cfg(scx_pin_recorder)]
fn pin_revolve(
    profile: &[ops::sweep::Curve],
    angle: f64,
    cap: bool,
) -> Result<ops::Body, ops::Error> {
    ops::sweep::revolve(profile, [0.0; 3], [0.0, 0.0, 1.0], angle, cap)
}

// ---------------------------------------------------------------------------------------
// Closed forms

/// The volume of the lens two spheres of radius `r` make at centre distance `d`.
fn lens(r: f64, d: f64) -> f64 {
    PI * (4.0 * r + d) * (2.0 * r - d) * (2.0 * r - d) / 12.0
}

/// The area of the intersection of two discs of radius `r` at centre distance `d`.
fn disc_lens(r: f64, d: f64) -> f64 {
    2.0 * r * r * (d / (2.0 * r)).acos() - 0.5 * d * (4.0 * r * r - d * d).sqrt()
}

/// The length of the ellipse of semi-axes `a >= b`, by Simpson on its parametrisation (no
/// code shared with either side).
fn ellipse_length(a: f64, b: f64) -> f64 {
    let n = 20_000;
    let f = |t: f64| (a * a * t.sin().powi(2) + b * b * t.cos().powi(2)).sqrt();
    let h = FRAC_PI_2 / f64::from(n);
    let mut s = f(0.0) + f(FRAC_PI_2);
    for i in 1..n {
        s += f(f64::from(i) * h) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    4.0 * s * h / 3.0
}

// ---------------------------------------------------------------------------------------
// Boolean entries

fn chain_boxes() -> Vec<([f64; 3], [f64; 3])> {
    (0..5)
        .map(|i| ([f64::from(i), 0.0, 0.0], [f64::from(i) + 1.5, 1.0, 1.0]))
        .collect()
}

/// Three cubes of edge 2 in an L: `A`, `B` shifted 1 in x, `C` shifted 1 in y.
fn three_cubes() -> [([f64; 3], [f64; 3]); 3] {
    [
        ([0.0; 3], [2.0; 3]),
        ([1.0, 0.0, 0.0], [3.0, 2.0, 2.0]),
        ([0.0, 1.0, 0.0], [2.0, 3.0, 2.0]),
    ]
}

fn scx_all(name: &str, boxes: &[([f64; 3], [f64; 3])], op: BooleanOp, m: M) -> Run7 {
    let bodies: Vec<Brep> = boxes.iter().map(|&(lo, hi)| cube(lo, hi)).collect();
    let rest: Vec<&Brep> = bodies[1..].iter().collect();
    done(
        name,
        with_cx(|cx| scx_boolean::boolean_all(&bodies[0], &rest, op, cx)),
        m,
    )
}

#[cfg(scx_pin_recorder)]
fn pin_all(boxes: &[([f64; 3], [f64; 3])], op: ops::BooleanOp, m: M) -> Got {
    fixes();
    let bodies: Vec<ops::Body> = boxes.iter().map(|&(lo, hi)| pin_box(lo, hi)).collect();
    let mut it = bodies.into_iter();
    let first = it.next().unwrap();
    pin_body(pin_fold(first, it.collect(), op), m)
}

fn three_spheres() -> [([f64; 3], f64); 3] {
    [
        ([0.0; 3], 1.0),
        ([1.5, 0.0, 0.0], 1.0),
        ([3.0, 0.0, 0.0], 1.0),
    ]
}

fn cases_boolean() -> Vec<Case7> {
    let l_volume = 16.0;
    // the L's footprint is [0,3]x[0,2] and [0,2]x[2,3]: area 8, perimeter 12, height 2
    let l_area = 2.0 * 8.0 + 12.0 * 2.0;
    let sph_v = 3.0 * 4.0 * PI / 3.0 - 2.0 * lens(1.0, 1.5);
    let sph_a = 10.0 * PI;
    vec![
        Case7 {
            name: "all-union-chain-5-boxes",
            entry: "boolean_all",
            wants: vec![
                both("volume", 5.5),
                both("area", 2.0 * (5.5 + 5.5 + 1.0)),
                count("faces", 6, Who::Scx),
            ],
            solid: true,
            scx: || {
                scx_all(
                    "all-union-chain-5-boxes",
                    &chain_boxes(),
                    BooleanOp::Union,
                    VAF,
                )
            },
            pin: Ok(pin_call!(pin_all(
                &chain_boxes(),
                ops::BooleanOp::Union,
                VA
            ))),
        },
        Case7 {
            name: "all-union-3-cubes",
            entry: "boolean_all",
            wants: vec![both("volume", l_volume), both("area", l_area)],
            solid: true,
            scx: || scx_all("all-union-3-cubes", &three_cubes(), BooleanOp::Union, VA),
            pin: Ok(pin_call!(pin_all(
                &three_cubes(),
                ops::BooleanOp::Union,
                VA
            ))),
        },
        Case7 {
            name: "all-intersect-3-cubes",
            entry: "boolean_all",
            wants: vec![both("volume", 2.0), both("area", 10.0)],
            solid: true,
            scx: || {
                scx_all(
                    "all-intersect-3-cubes",
                    &three_cubes(),
                    BooleanOp::Intersect,
                    VA,
                )
            },
            pin: Ok(pin_call!(pin_all(
                &three_cubes(),
                ops::BooleanOp::Intersect,
                VA
            ))),
        },
        Case7 {
            name: "all-subtract-2-cubes",
            entry: "boolean_all",
            wants: vec![both("volume", 2.0), both("area", 10.0)],
            solid: true,
            scx: || {
                scx_all(
                    "all-subtract-2-cubes",
                    &three_cubes(),
                    BooleanOp::Subtract,
                    VA,
                )
            },
            pin: Ok(pin_call!(pin_all(
                &three_cubes(),
                ops::BooleanOp::Subtract,
                VA
            ))),
        },
        Case7 {
            name: "all-union-chain-3-spheres",
            entry: "boolean_all",
            wants: vec![both("volume", sph_v), both("area", sph_a)],
            solid: true,
            scx: || {
                let s = three_spheres();
                let bodies: Vec<Brep> = s.iter().map(|&(o, r)| ball(o, r)).collect();
                let rest: Vec<&Brep> = bodies[1..].iter().collect();
                done(
                    "all-union-chain-3-spheres",
                    with_cx(|cx| scx_boolean::boolean_all(&bodies[0], &rest, BooleanOp::Union, cx)),
                    VA,
                )
            },
            pin: Ok(pin_call!({
                fixes();
                let s = three_spheres();
                let mut it = s.iter().map(|&(o, r)| ops::make_sphere(o, r).unwrap());
                let first = it.next().unwrap();
                pin_body(
                    ops::boolean::union_all(std::iter::once(first).chain(it).collect()),
                    VA,
                )
            })),
        },
        Case7 {
            name: "boolean-union-3-spheres-folded",
            entry: "boolean",
            wants: vec![both("volume", sph_v), both("area", sph_a)],
            solid: true,
            scx: || {
                let s = three_spheres();
                let bodies: Vec<Brep> = s.iter().map(|&(o, r)| ball(o, r)).collect();
                let mut acc = bodies[0].clone();
                let mut work = 0;
                for b in &bodies[1..] {
                    match with_cx(|cx| scx_boolean::boolean(&acc, b, BooleanOp::Union, cx)) {
                        Ok(d) => {
                            work += d.report.work;
                            acc = d.body;
                        }
                        Err(e) => return Run7::failed(format!("{e:?}")),
                    }
                }
                let mut run = Run7::new().with(read(&acc, VA));
                run.work
                    .push(("s7-boolean-union-3-spheres-folded".into(), work));
                run.body = Some(acc);
                run
            },
            pin: Ok(pin_call!({
                fixes();
                let s = three_spheres();
                let mut it = s.iter().map(|&(o, r)| ops::make_sphere(o, r).unwrap());
                let first = it.next().unwrap();
                pin_body(pin_fold(first, it.collect(), ops::BooleanOp::Union), VA)
            })),
        },
    ]
}

fn cases_combine_given() -> Vec<Case7> {
    vec![
        Case7 {
            name: "combine-symmetric-difference",
            entry: "combine",
            // A xor B of A = [0,2]^3 and B = [1,3]^3: 8 + 8 - 2 |A n B|, A n B = 1
            wants: vec![both("volume", 14.0)],
            // two solids that meet along edges only: the default contract refuses such a
            // contact by design (CK3), so the body is not run through it
            solid: false,
            scx: || {
                let a = cube([0.0; 3], [2.0; 3]);
                let b = cube([1.0; 3], [3.0; 3]);
                let rule = Rule {
                    solid: &|m| m == scx_boolean::Membership::A || m == scx_boolean::Membership::B,
                    faces: scx_boolean::Faces::Boundary,
                };
                done(
                    "combine-symmetric-difference",
                    with_cx(|cx| scx_boolean::combine(&a, &b, &rule, cx)),
                    M {
                        volume: true,
                        ..M::default()
                    },
                )
            },
            pin: Err(
                "the pin's `boolean` is union, subtract or intersect: it has no rule over membership",
            ),
        },
        Case7 {
            name: "given-flush-union",
            entry: "boolean_given",
            // A = [0,2]^3 and B = [2,4]x[0,2]^2 share the face x = 2: one box of 16 in 6 faces
            wants: vec![
                both("volume", 16.0),
                both("area", 2.0 * (4.0 + 8.0 + 8.0)),
                count("faces", 6, Who::Scx),
            ],
            solid: true,
            scx: || {
                let (a, b) = (
                    cuboid([0.0; 3], [2.0; 3]),
                    cuboid([2.0, 0.0, 0.0], [4.0, 2.0, 2.0]),
                );
                // block sides are ordered -y, +x, -x, +y or the like: the stated pair is the +x
                // side of A on the -x side of B, read from the block's own geometry
                let side = |m: &scx_make::Made<scx_make::BlockFaces>, x: f64| {
                    m.faces
                        .sides
                        .iter()
                        .copied()
                        .find(|&f| {
                            m.body.face(f).is_some_and(|v| {
                                matches!(v.surface(), Surface::Plane(p)
                                    if (p.frame().origin().x - x).abs() < 1e-12
                                        && p.frame().z().x.abs() > 0.5)
                            })
                        })
                        .unwrap()
                };
                let facts: Incidences = [Fact::FaceOnFace {
                    a: side(&a, 2.0),
                    b: side(&b, 2.0),
                }]
                .into_iter()
                .collect();
                let given = done(
                    "given-flush-union",
                    with_cx(|cx| {
                        scx_boolean::boolean_given(&a.body, &b.body, BooleanOp::Union, &facts, cx)
                    }),
                    VAF,
                );
                let plain = done(
                    "given-flush-union.plain",
                    with_cx(|cx| scx_boolean::boolean(&a.body, &b.body, BooleanOp::Union, cx)),
                    VAF,
                );
                let mut run = given;
                if let Some(w) = plain.work.into_iter().next() {
                    run.work.push(w);
                }
                run
            },
            pin: Err(
                "the pin has no stated incidences: its `boolean` finds every face pair itself",
            ),
        },
    ]
}

// ---------------------------------------------------------------------------------------
// Imprint, imprint_curves, intersect, section, planar

fn resting() -> (Brep, Brep) {
    (
        cube([0.0; 3], [2.0, 2.0, 1.0]),
        cube([0.5, 0.5, 1.0], [1.5, 1.5, 2.0]),
    )
}

fn crossing() -> (Brep, Brep) {
    (
        cube([0.0; 3], [2.0; 3]),
        cube([1.0, 1.0, 0.5], [3.0, 3.0, 1.5]),
    )
}

#[cfg(scx_pin_recorder)]
fn pin_imprint(a: ops::Body, b: ops::Body, m: M) -> Got {
    fixes();
    match ops::boolean::imprint(a, b) {
        Ok((body, _)) => pin_read(&body, m),
        Err(e) => vec![("error", Err(pin_err(e)))],
    }
}

fn cases_imprint() -> Vec<Case7> {
    vec![
        Case7 {
            name: "imprint-crossing-boxes",
            entry: "imprint",
            // the tool's z = 0.5 and z = 1.5 faces and y = 1 face cross A's x = 2 and y = 2
            // faces in three-sided cuts: each of the two splits in two; volume and area are A's
            wants: vec![
                both("volume", 8.0),
                both("area", 24.0),
                count("faces", 8, Who::Both),
            ],
            solid: true,
            scx: || {
                let (a, b) = crossing();
                done(
                    "imprint-crossing-boxes",
                    with_cx(|cx| scx_boolean::imprint(&a, &b, Imprint::Edges, cx)),
                    VAF,
                )
            },
            pin: Ok(pin_call!({
                let (lo, hi) = ([0.0; 3], [2.0; 3]);
                pin_imprint(
                    pin_box(lo, hi),
                    pin_box([1.0, 1.0, 0.5], [3.0, 3.0, 1.5]),
                    VAF,
                )
            })),
        },
        Case7 {
            name: "imprint-resting-box-faces",
            entry: "imprint",
            // the box on top: its outline splits A's top into the square under it and the frame; the
            // body stays A, [0,2]^2 x [0,1]
            wants: vec![
                both("volume", 4.0),
                both("area", 16.0),
                count("faces", 7, Who::Both),
            ],
            solid: true,
            scx: || {
                let (a, b) = resting();
                done(
                    "imprint-resting-box-faces",
                    with_cx(|cx| scx_boolean::imprint(&a, &b, Imprint::EdgesAndFaces, cx)),
                    VAF,
                )
            },
            pin: Ok(pin_call!({
                pin_imprint(
                    pin_box([0.0; 3], [2.0, 2.0, 1.0]),
                    pin_box([0.5, 0.5, 1.0], [1.5, 1.5, 2.0]),
                    VAF,
                )
            })),
        },
        Case7 {
            name: "imprint-resting-box-edges",
            entry: "imprint",
            // `Edges` alone leaves a face the tool lies on whole: nothing crosses
            wants: vec![
                both("volume", 4.0),
                both("area", 16.0),
                scx_only("faces", 6.0),
            ],
            solid: true,
            scx: || {
                let (a, b) = resting();
                done(
                    "imprint-resting-box-edges",
                    with_cx(|cx| scx_boolean::imprint(&a, &b, Imprint::Edges, cx)),
                    VAF,
                )
            },
            pin: Err(
                "the pin's imprint has one behaviour (the faces' outlines too), which is the case above",
            ),
        },
    ]
}

fn scx_line(a: [f64; 3], b: [f64; 3]) -> Cut {
    Cut::whole(scx_curve::Curve::Line(
        scx_curve::Line::through(Point3::new(a[0], a[1], a[2]), Point3::new(b[0], b[1], b[2]))
            .unwrap(),
    ))
}

fn scx_circle(c: [f64; 3], r: f64) -> Cut {
    Cut::whole(scx_curve::Curve::Circle(
        scx_curve::Circle::new(up(c), mm(r), Sense::Forward).unwrap(),
    ))
}

fn region_areas(r: &scx_boolean::Imprinted) -> Result<Vec<f64>, String> {
    let mut v = Vec::new();
    for g in &r.regions {
        let face = r
            .done
            .body
            .face(g.face)
            .ok_or("a region's face is not in the body")?;
        v.push(
            scx_mass::face_area(
                face,
                scx_mass::RelAccuracy::new(ACCURACY).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .map_err(|e| e.to_string())?
            .value,
        );
    }
    v.sort_by(f64::total_cmp);
    Ok(v)
}

fn cut_run(name: &str, cuts: &[Cut]) -> Run7 {
    let made = cuboid([0.0; 3], [2.0, 2.0, 1.0]);
    let r = with_cx(|cx| scx_boolean::imprint_curves(&made.body, made.faces.top, cuts, cx));
    match r {
        Ok(i) => {
            let areas = region_areas(&i);
            let mut run = Run7::new().with(read(&i.done.body, VAF));
            run.got.push(("regions", Ok(i.regions.len() as f64)));
            match areas {
                Ok(a) => {
                    run.got.push(("smallest-region", Ok(a[0])));
                    run.got.push(("largest-region", Ok(a[a.len() - 1])));
                }
                Err(e) => run.got.push(("smallest-region", Err(e))),
            }
            run.work.push((format!("s7-{name}"), i.done.report.work));
            run.body = Some(i.done.body);
            run
        }
        Err(e) => Run7::failed(format!("{e:?}")),
    }
}

fn cases_imprint_curves() -> Vec<Case7> {
    vec![
        Case7 {
            name: "cut-circle-in-top-face",
            entry: "imprint_curves",
            // the top of the 2 x 2 x 1 block cut by a circle of radius 1/2 about its centre: a
            // disc and the face less the disc, one more face
            wants: vec![
                both("volume", 4.0),
                both("area", 8.0 + 8.0),
                count("faces", 7, Who::Scx),
                count("regions", 2, Who::Scx),
                scx_only("smallest-region", PI / 4.0),
                scx_only("largest-region", 4.0 - PI / 4.0),
            ],
            solid: true,
            scx: || {
                cut_run(
                    "cut-circle-in-top-face",
                    &[scx_circle([1.0, 1.0, 1.0], 0.5)],
                )
            },
            pin: Err(
                "the pin's `split_face_by_curves` takes a face of a body by its position in the record's order; the ops layer's face split (`split`) is the next entry's task",
            ),
        },
        Case7 {
            name: "cut-line-across-top-face",
            entry: "imprint_curves",
            // x = 1/2 across the top: strips of 1 and 3
            wants: vec![
                both("volume", 4.0),
                both("area", 16.0),
                count("faces", 7, Who::Scx),
                count("regions", 2, Who::Scx),
                scx_only("smallest-region", 1.0),
                scx_only("largest-region", 3.0),
            ],
            solid: true,
            scx: || {
                cut_run(
                    "cut-line-across-top-face",
                    &[scx_line([0.5, 0.0, 1.0], [0.5, 1.0, 1.0])],
                )
            },
            pin: Err("as the circle case"),
        },
    ]
}

fn edge_lengths(b: &Brep) -> Result<Vec<f64>, String> {
    let mut v = Vec::new();
    for e in b.edges() {
        v.push(
            scx_mass::edge_length(
                e,
                scx_mass::RelAccuracy::new(1e-10).unwrap(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .map_err(|e| e.to_string())?
            .value,
        );
    }
    Ok(v)
}

fn meet(name: &str, a: &Brep, b: &Brep) -> Run7 {
    match with_cx(|cx| scx_boolean::intersect(a, b, cx)) {
        Ok(d) => {
            let mut run = Run7::new();
            run.got.push(("faces", Ok(d.body.faces().len() as f64)));
            run.got.push(("edges", Ok(d.body.edges().len() as f64)));
            run.got
                .push(("vertices", Ok(d.body.vertices().len() as f64)));
            run.got.push(("shells", Ok(d.body.shells().len() as f64)));
            run.got.push((
                "length",
                edge_lengths(&d.body).map(|v| v.iter().sum::<f64>()),
            ));
            run.work.push((format!("s7-{name}"), d.report.work));
            run.body = Some(d.body);
            run
        }
        Err(e) => Run7::failed(format!("{e:?}")),
    }
}

fn cases_intersect() -> Vec<Case7> {
    let pin = "the pin has no operation returning where two bodies meet as a wire body";
    vec![
        Case7 {
            name: "meet-overlapping-cubes",
            entry: "intersect",
            // two cubes of edge 1 offset by 1/2 on the diagonal: six half-unit lines, six
            // vertices, one connected shell
            wants: vec![
                scx_only("length", 3.0),
                count("edges", 6, Who::Scx),
                count("vertices", 6, Who::Scx),
                count("faces", 0, Who::Scx),
            ],
            solid: false,
            scx: || {
                meet(
                    "meet-overlapping-cubes",
                    &cube([0.0; 3], [1.0; 3]),
                    &cube([0.5; 3], [1.5; 3]),
                )
            },
            pin: Err(pin),
        },
        Case7 {
            name: "meet-cylinder-through-plate",
            entry: "intersect",
            // r = 1 through a plate: two circles of 2 pi, apart (two shells)
            wants: vec![scx_only("length", 2.0 * TAU), count("shells", 2, Who::Scx)],
            solid: false,
            scx: || {
                meet(
                    "meet-cylinder-through-plate",
                    &cube([-2.0, -2.0, 0.0], [2.0, 2.0, 1.0]),
                    &can([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], 1.0, 3.0),
                )
            },
            pin: Err(pin),
        },
        Case7 {
            name: "meet-equal-crossed-cylinders",
            entry: "intersect",
            // r = 1 axes x and y through the origin: two ellipses of semi-axes sqrt 2 and 1
            wants: vec![scx_only("length", 2.0 * ellipse_length(SQRT_2, 1.0))],
            solid: false,
            scx: || {
                meet(
                    "meet-equal-crossed-cylinders",
                    &can([-3.0, 0.0, 0.0], [1.0, 0.0, 0.0], 1.0, 6.0),
                    &can([0.0, -3.0, 0.0], [0.0, 1.0, 0.0], 1.0, 6.0),
                )
            },
            pin: Err(pin),
        },
    ]
}

fn plane_at(o: [f64; 3], n: [f64; 3]) -> Surface {
    Surface::Plane(Plane::new(frame(o, n)))
}

fn cut_by(name: &str, body: &Brep, by: &Surface) -> Run7 {
    match with_cx(|cx| scx_boolean::section(body, by, cx)) {
        Ok(d) => {
            let mut run = Run7::new().with(read(&d.body, AREA_FACES));
            run.work.push((format!("s7-{name}"), d.report.work));
            run.body = Some(d.body);
            run
        }
        Err(e) => Run7::failed(format!("{e:?}")),
    }
}

fn cases_section() -> Vec<Case7> {
    let pin = "the pin's ops `prism_section` reads prisms only and `face_section` a face of an `Order`; neither is the plane section of a body";
    let tilt = 30f64.to_radians();
    vec![
        Case7 {
            name: "section-cube-by-plane",
            entry: "section",
            wants: vec![scx_only("area", 4.0), count("faces", 1, Who::Scx)],
            solid: false,
            scx: || {
                cut_by(
                    "section-cube-by-plane",
                    &cube([0.0; 3], [2.0; 3]),
                    &plane_at([0.0, 0.0, 1.0], [0.0, 0.0, 1.0]),
                )
            },
            pin: Err(pin),
        },
        Case7 {
            name: "section-sphere-by-plane",
            entry: "section",
            // the disc of radius sqrt(1 - 1/4) at height 1/2
            wants: vec![scx_only("area", 0.75 * PI), count("faces", 1, Who::Scx)],
            solid: false,
            scx: || {
                cut_by(
                    "section-sphere-by-plane",
                    &ball([0.0; 3], 1.0),
                    &plane_at([0.0, 0.0, 0.5], [0.0, 0.0, 1.0]),
                )
            },
            pin: Err(pin),
        },
        Case7 {
            name: "section-cylinder-oblique",
            entry: "section",
            // the plane tilted by 30 degrees through the axis' middle: an ellipse of area
            // pi r^2 / cos 30
            wants: vec![
                scx_only("area", PI / tilt.cos()),
                count("faces", 1, Who::Scx),
            ],
            solid: false,
            scx: || {
                let t = 30f64.to_radians();
                cut_by(
                    "section-cylinder-oblique",
                    &can([0.0; 3], [0.0, 0.0, 1.0], 1.0, 4.0),
                    &plane_at([0.0, 0.0, 2.0], [t.sin(), 0.0, t.cos()]),
                )
            },
            pin: Err(pin),
        },
    ]
}

fn sheet_of(regions: &[Region]) -> Brep {
    scx_make::sheet(regions, &Frame::WORLD, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn planar_run(name: &str, a: &Brep, b: &Brep, op: BooleanOp) -> Run7 {
    done(name, with_cx(|cx| scx_boolean::planar(a, b, op, cx)), AREA)
}

#[cfg(scx_pin_recorder)]
fn pin_planar(a: cad_values::Region2, b: cad_values::Region2, op: ops::BooleanOp) -> Got {
    fixes();
    let sheet = |r: cad_values::Region2| {
        let loops: Vec<ops::sweep::Curve> = r
            .loops()
            .flat_map(|l| l.segs.iter())
            .map(|g| ops::sweep::Curve::from_seg2(g, &cad_values::Plane::XY).unwrap())
            .collect();
        ops::sweep::planar_faces(&loops)
    };
    let (a, b) = (sheet(a), sheet(b));
    match (a, b) {
        (Ok(a), Ok(b)) => match ops::boolean::boolean2d(a, b, op) {
            Ok(Some(body)) => pin_read(&body, AREA),
            Ok(None) => vec![("error", Err("empty".into()))],
            Err(e) => vec![("error", Err(pin_err(e)))],
        },
        (Err(e), _) | (_, Err(e)) => vec![("error", Err(pin_err(e)))],
    }
}

fn cases_planar() -> Vec<Case7> {
    let lens_1 = disc_lens(1.0, 1.0);
    vec![
        Case7 {
            name: "planar-rects-union",
            entry: "planar",
            // [0,2]x[0,1] and [1,3]x[0,1] overlap over 1
            wants: vec![both("area", 3.0)],
            solid: false,
            scx: || {
                planar_run(
                    "planar-rects-union",
                    &sheet_of(&[rect(0.0, 0.0, 2.0, 1.0)]),
                    &sheet_of(&[rect(1.0, 0.0, 3.0, 1.0)]),
                    BooleanOp::Union,
                )
            },
            pin: Ok(pin_call!({
                pin_planar(
                    pin_rect(0.0, 0.0, 2.0, 1.0),
                    pin_rect(1.0, 0.0, 3.0, 1.0),
                    ops::BooleanOp::Union,
                )
            })),
        },
        Case7 {
            name: "planar-rects-intersect",
            entry: "planar",
            wants: vec![both("area", 1.0)],
            solid: false,
            scx: || {
                planar_run(
                    "planar-rects-intersect",
                    &sheet_of(&[rect(0.0, 0.0, 2.0, 1.0)]),
                    &sheet_of(&[rect(1.0, 0.0, 3.0, 1.0)]),
                    BooleanOp::Intersect,
                )
            },
            pin: Ok(pin_call!({
                pin_planar(
                    pin_rect(0.0, 0.0, 2.0, 1.0),
                    pin_rect(1.0, 0.0, 3.0, 1.0),
                    ops::BooleanOp::Intersect,
                )
            })),
        },
        Case7 {
            name: "planar-discs-union",
            entry: "planar",
            // radius 1 at distance 1: 2 pi less the lens
            wants: vec![both("area", 2.0 * PI - lens_1)],
            solid: false,
            scx: || {
                planar_run(
                    "planar-discs-union",
                    &sheet_of(&[disc([0.0, 0.0], 1.0)]),
                    &sheet_of(&[disc([1.0, 0.0], 1.0)]),
                    BooleanOp::Union,
                )
            },
            pin: Ok(pin_call!({
                pin_planar(
                    pin_disc([0.0, 0.0], 1.0),
                    pin_disc([1.0, 0.0], 1.0),
                    ops::BooleanOp::Union,
                )
            })),
        },
        Case7 {
            name: "planar-discs-subtract",
            entry: "planar",
            wants: vec![both("area", PI - lens_1)],
            solid: false,
            scx: || {
                planar_run(
                    "planar-discs-subtract",
                    &sheet_of(&[disc([0.0, 0.0], 1.0)]),
                    &sheet_of(&[disc([1.0, 0.0], 1.0)]),
                    BooleanOp::Subtract,
                )
            },
            pin: Ok(pin_call!({
                pin_planar(
                    pin_disc([0.0, 0.0], 1.0),
                    pin_disc([1.0, 0.0], 1.0),
                    ops::BooleanOp::Subtract,
                )
            })),
        },
    ]
}

// ---------------------------------------------------------------------------------------
// Constructors

fn cases_prism_sheet() -> Vec<Case7> {
    // a rectangle 2 x 1 and a disc of radius 1/2 apart, height 3
    let a = 2.0 + PI / 4.0;
    let p = 6.0 + PI;
    vec![
        Case7 {
            name: "prism-two-regions",
            entry: "prism",
            wants: vec![
                both("volume", 3.0 * a),
                both("area", 2.0 * a + 3.0 * p),
                count("faces", 9, Who::Scx),
            ],
            solid: true,
            scx: || {
                made(
                    scx_make::prism(
                        &[rect(0.0, 0.0, 2.0, 1.0), disc([4.0, 0.0], 0.5)],
                        &Frame::WORLD,
                        scx_make::Span::new(mm(0.0), mm(3.0)),
                        &mut PlainCx::new().cx(&doc()),
                    )
                    .map(|m| m.body),
                    VAF,
                )
            },
            pin: Ok(pin_call!({
                pin_body(
                    ops::prism::extrude_planar_regions(
                        &cad_values::Plane::XY,
                        &[pin_rect(0.0, 0.0, 2.0, 1.0), pin_disc([4.0, 0.0], 0.5)],
                        0.0,
                        3.0,
                    ),
                    VA,
                )
            })),
        },
        Case7 {
            name: "prism-annulus",
            entry: "prism",
            // radii 2 and 1, height 1: 3 pi; walls 2 pi (2 + 1) and the two rings 6 pi
            wants: vec![
                both("volume", 3.0 * PI),
                both("area", 12.0 * PI),
                count("faces", 4, Who::Scx),
            ],
            solid: true,
            scx: || {
                made(
                    scx_make::prism(
                        &[annulus([0.0, 0.0], 2.0, 1.0)],
                        &Frame::WORLD,
                        scx_make::Span::new(mm(0.0), mm(1.0)),
                        &mut PlainCx::new().cx(&doc()),
                    )
                    .map(|m| m.body),
                    VAF,
                )
            },
            pin: Ok(pin_call!({
                pin_body(
                    ops::prism::extrude_planar_regions(
                        &cad_values::Plane::XY,
                        &[pin_annulus([0.0, 0.0], 2.0, 1.0)],
                        0.0,
                        1.0,
                    ),
                    VA,
                )
            })),
        },
        Case7 {
            name: "sheet-two-regions",
            entry: "sheet",
            wants: vec![scx_only("area", a), count("faces", 2, Who::Scx)],
            solid: false,
            scx: || {
                made(
                    scx_make::sheet(
                        &[rect(0.0, 0.0, 2.0, 1.0), disc([4.0, 0.0], 0.5)],
                        &Frame::WORLD,
                        &mut PlainCx::new().cx(&doc()),
                    )
                    .map(|m| m.body),
                    AREA_FACES,
                )
            },
            pin: Err(
                "the pin's `planar_faces` makes one face of its loops; two regions are two calls",
            ),
        },
        Case7 {
            name: "sheet-annulus",
            entry: "sheet",
            wants: vec![both("area", 3.0 * PI), count("faces", 1, Who::Scx)],
            solid: false,
            scx: || {
                made(
                    scx_make::sheet(
                        &[annulus([0.0, 0.0], 2.0, 1.0)],
                        &Frame::WORLD,
                        &mut PlainCx::new().cx(&doc()),
                    )
                    .map(|m| m.body),
                    AREA_FACES,
                )
            },
            pin: Ok(pin_call!({
                fixes();
                let curve = |r: f64| ops::sweep::Curve::Arc {
                    center: [0.0; 3],
                    axis: [0.0, 0.0, 1.0],
                    reference: [1.0, 0.0, 0.0],
                    radius: r,
                    start: 0.0,
                    end: TAU,
                };
                pin_body(ops::sweep::planar_faces(&[curve(2.0), curve(1.0)]), AREA)
            })),
        },
    ]
}

fn revolve_case(name: &'static str, loops: fn() -> Region, turn: scx_make::Turn) -> Run7 {
    let _ = name;
    made(
        scx_make::revolve(
            &loops(),
            &Frame::WORLD,
            turn,
            &mut PlainCx::new().cx(&doc()),
        )
        .map(|m| m.body),
        VA,
    )
}

fn ring_rect() -> Region {
    rect(1.0, 0.0, 2.0, 1.0)
}

fn cone_triangle() -> Region {
    let p = |x, y| Point2::new(x, y);
    Region::new(
        vec![
            Segment::line(p(0.0, 0.0), p(1.0, 0.0)),
            Segment::line(p(1.0, 0.0), p(0.0, 1.0)),
            Segment::line(p(0.0, 1.0), p(0.0, 0.0)),
        ],
        vec![],
        doc().resolution(),
    )
    .unwrap()
}

fn half_disc() -> Region {
    let p = |x, y| Point2::new(x, y);
    Region::new(
        vec![
            Segment::arc(p(0.0, 0.0), p(0.0, -1.0), p(0.0, 1.0), Sense::Forward),
            Segment::line(p(0.0, 1.0), p(0.0, -1.0)),
        ],
        vec![],
        doc().resolution(),
    )
    .unwrap()
}

fn tube() -> Region {
    disc([3.0, 0.0], 1.0)
}

fn horn() -> Region {
    disc([1.0, 0.0], 1.0)
}

#[cfg(scx_pin_recorder)]
fn pin_rect_profile() -> Vec<ops::sweep::Curve> {
    let p = [[1.0, 0.0], [2.0, 0.0], [2.0, 1.0], [1.0, 1.0]];
    (0..4)
        .map(|i| line3(xz(p[i]), xz(p[(i + 1) % 4])))
        .collect()
}

const QUARTER: scx_make::Turn = scx_make::Turn::Partial {
    from: 0.0,
    to: FRAC_PI_2,
};

fn cases_revolve() -> Vec<Case7> {
    vec![
        Case7 {
            name: "revolve-rect-full",
            entry: "revolve",
            // x in [1,2], y in [0,1] about y: pi (4 - 1) and 2 pi (1 + 2) + 2 pi 3
            wants: vec![both("volume", 3.0 * PI), both("area", 12.0 * PI)],
            solid: true,
            scx: || revolve_case("revolve-rect-full", ring_rect, scx_make::Turn::Full),
            pin: Ok(pin_call!(pin_body(
                pin_revolve(&pin_rect_profile(), TAU, true),
                VA
            ))),
        },
        Case7 {
            name: "revolve-rect-quarter",
            entry: "revolve",
            // a quarter of the full body's surface and volume, and the two caps (the profile)
            wants: vec![both("volume", 0.75 * PI), both("area", 3.0 * PI + 2.0)],
            solid: true,
            scx: || revolve_case("revolve-rect-quarter", ring_rect, QUARTER),
            pin: Ok(pin_call!(pin_body(
                pin_revolve(&pin_rect_profile(), FRAC_PI_2, true),
                VA
            ))),
        },
        Case7 {
            name: "revolve-triangle-cone",
            entry: "revolve",
            // the cone of radius 1 and height 1: pi / 3 and pi (1 + sqrt 2)
            wants: vec![both("volume", PI / 3.0), both("area", PI * (1.0 + SQRT_2))],
            solid: true,
            scx: || revolve_case("revolve-triangle-cone", cone_triangle, scx_make::Turn::Full),
            pin: Ok(pin_call!({
                let p = |a: [f64; 2], b: [f64; 2]| line3(xz(a), xz(b));
                pin_body(
                    pin_revolve(
                        &[
                            p([0.0, 0.0], [1.0, 0.0]),
                            p([1.0, 0.0], [0.0, 1.0]),
                            p([0.0, 1.0], [0.0, 0.0]),
                        ],
                        TAU,
                        true,
                    ),
                    VA,
                )
            })),
        },
        Case7 {
            name: "revolve-half-disc-sphere",
            entry: "revolve",
            wants: vec![both("volume", 4.0 * PI / 3.0), both("area", 4.0 * PI)],
            solid: true,
            scx: || revolve_case("revolve-half-disc-sphere", half_disc, scx_make::Turn::Full),
            pin: Ok(pin_call!({
                pin_body(
                    pin_revolve(
                        &[
                            arc3([0.0, 0.0], 1.0, -FRAC_PI_2, FRAC_PI_2),
                            line3(xz([0.0, 1.0]), xz([0.0, -1.0])),
                        ],
                        TAU,
                        true,
                    ),
                    VA,
                )
            })),
        },
        Case7 {
            name: "revolve-circle-ring-torus",
            entry: "revolve",
            // R = 3, r = 1: 2 pi^2 R r^2 and 4 pi^2 R r
            wants: vec![both("volume", 6.0 * PI * PI), both("area", 12.0 * PI * PI)],
            solid: true,
            scx: || revolve_case("revolve-circle-ring-torus", tube, scx_make::Turn::Full),
            pin: Ok(pin_call!({
                pin_body(
                    pin_revolve(&[arc3([3.0, 0.0], 1.0, 0.0, TAU)], TAU, true),
                    VA,
                )
            })),
        },
        Case7 {
            name: "revolve-circle-horn-torus",
            entry: "revolve",
            // R = r = 1, the circle touching the axis (WR-590): 2 pi^2 R r^2 and 4 pi^2 R r
            wants: vec![both("volume", 2.0 * PI * PI), both("area", 4.0 * PI * PI)],
            solid: true,
            scx: || revolve_case("revolve-circle-horn-torus", horn, scx_make::Turn::Full),
            pin: Ok(pin_call!({
                pin_body(
                    pin_revolve(&[arc3([1.0, 0.0], 1.0, 0.0, TAU)], TAU, true),
                    VA,
                )
            })),
        },
        Case7 {
            name: "revolve-sheet-rect",
            entry: "revolve_sheet",
            // the walls alone: 2 pi (1 + 2) + 2 pi 3
            wants: vec![both("area", 12.0 * PI)],
            solid: false,
            scx: || {
                made(
                    scx_make::revolve_sheet(
                        &ring_rect(),
                        &Frame::WORLD,
                        scx_make::Turn::Full,
                        &mut PlainCx::new().cx(&doc()),
                    )
                    .map(|m| m.body),
                    AREA,
                )
            },
            pin: Ok(pin_call!(pin_body(
                pin_revolve(&pin_rect_profile(), TAU, false),
                AREA
            ))),
        },
    ]
}

fn radial_cone(outer: [f64; 2], inner: [f64; 2], h: f64) -> Run7 {
    made(
        scx_make::radial(
            &scx_make::RadialCone {
                frame: Frame::WORLD,
                height: mm(h),
                outer: outer.map(mm),
                inner: inner.map(mm),
            },
            &mut PlainCx::new().cx(&doc()),
        )
        .map(|m| m.body),
        VAF,
    )
}

fn cone_volume(h: f64, r0: f64, r1: f64) -> f64 {
    PI * h / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1)
}

fn cone_wall(h: f64, r0: f64, r1: f64) -> f64 {
    PI * (r0 + r1) * (h * h + (r0 - r1) * (r0 - r1)).sqrt()
}

#[cfg(scx_pin_recorder)]
fn pin_hollow(outer: [f64; 2], inner: [f64; 2], h: f64) -> Got {
    fixes();
    let cone = |r: [f64; 2]| {
        if r[0] == r[1] {
            ops::make_cylinder([0.0; 3], r[0], h)
        } else {
            ops::make_cone([0.0; 3], r[0], r[1], h)
        }
        .unwrap()
    };
    pin_body(
        pin_boolean(cone(outer), cone(inner), ops::BooleanOp::Subtract),
        VA,
    )
}

fn cases_radial() -> Vec<Case7> {
    vec![
        Case7 {
            name: "radial-hollow-cone",
            entry: "radial",
            // outer radii 2 and 1, inner 1 and 1/2, height 3, annular ends
            wants: vec![
                both(
                    "volume",
                    cone_volume(3.0, 2.0, 1.0) - cone_volume(3.0, 1.0, 0.5),
                ),
                both(
                    "area",
                    cone_wall(3.0, 2.0, 1.0)
                        + cone_wall(3.0, 1.0, 0.5)
                        + PI * (4.0 - 1.0)
                        + PI * (1.0 - 0.25),
                ),
                count("faces", 4, Who::Scx),
            ],
            solid: true,
            scx: || radial_cone([2.0, 1.0], [1.0, 0.5], 3.0),
            pin: Ok(pin_call!(pin_hollow([2.0, 1.0], [1.0, 0.5], 3.0))),
        },
        Case7 {
            name: "radial-hinged-top",
            entry: "radial",
            // inner radii 1 and 1: the top rim is shared, no cap there
            wants: vec![
                both("volume", cone_volume(3.0, 2.0, 1.0) - PI * 3.0),
                both(
                    "area",
                    cone_wall(3.0, 2.0, 1.0) + 2.0 * PI * 3.0 + PI * (4.0 - 1.0),
                ),
                count("faces", 3, Who::Scx),
            ],
            solid: true,
            scx: || radial_cone([2.0, 1.0], [1.0, 1.0], 3.0),
            pin: Ok(pin_call!(pin_hollow([2.0, 1.0], [1.0, 1.0], 3.0))),
        },
    ]
}

fn torus_run(major: f64, minor: f64) -> Run7 {
    made(
        scx_make::torus(
            &Frame::WORLD,
            mm(major),
            mm(minor),
            &mut PlainCx::new().cx(&doc()),
        )
        .map(|m| m.body),
        VA,
    )
}

#[cfg(scx_pin_recorder)]
fn pin_torus(major: f64, minor: f64) -> Got {
    pin_body(ops::make_torus([0.0; 3], major, minor), VA)
}

fn cases_torus() -> Vec<Case7> {
    let tv = |r: f64, s: f64| 2.0 * PI * PI * r * s * s;
    let ta = |r: f64, s: f64| 4.0 * PI * PI * r * s;
    vec![
        Case7 {
            name: "torus-ring",
            entry: "torus",
            wants: vec![both("volume", tv(3.0, 1.0)), both("area", ta(3.0, 1.0))],
            solid: true,
            scx: || torus_run(3.0, 1.0),
            pin: Ok(pin_call!(pin_torus(3.0, 1.0))),
        },
        Case7 {
            name: "torus-thin-tube",
            entry: "torus",
            wants: vec![
                both("volume", tv(100.0, 0.01)),
                both("area", ta(100.0, 0.01)),
            ],
            solid: true,
            scx: || torus_run(100.0, 0.01),
            pin: Ok(pin_call!(pin_torus(100.0, 0.01))),
        },
        Case7 {
            name: "torus-near-horn",
            entry: "torus",
            wants: vec![both("volume", tv(1.01, 1.0)), both("area", ta(1.01, 1.0))],
            solid: true,
            scx: || torus_run(1.01, 1.0),
            pin: Ok(pin_call!(pin_torus(1.01, 1.0))),
        },
    ]
}

fn cases_face() -> Vec<Case7> {
    use scx_num::extent1d::Extent1d;
    use scx_num::extent2d::Extent2d;
    vec![
        Case7 {
            name: "face-plane-box",
            entry: "face",
            wants: vec![scx_only("area", 6.0), count("faces", 1, Who::Scx)],
            solid: false,
            scx: || {
                let b = scx_make::Bound::Box(Extent2d::from_intervals(
                    Extent1d::new(0.0, 3.0).unwrap(),
                    Extent1d::new(0.0, 2.0).unwrap(),
                ));
                made(
                    scx_make::face(
                        &Surface::Plane(Plane::new(Frame::WORLD)),
                        &b,
                        &mut PlainCx::new().cx(&doc()),
                    )
                    .map(|m| m.body),
                    AREA_FACES,
                )
            },
            pin: Err(
                "the pin makes a face from a surface by `create_face_from_surface` on a kernel body, not at the ops layer",
            ),
        },
        Case7 {
            name: "face-plane-disc-region",
            entry: "face",
            wants: vec![scx_only("area", PI * 0.25), count("faces", 1, Who::Scx)],
            solid: false,
            scx: || {
                made(
                    scx_make::face(
                        &Surface::Plane(Plane::new(Frame::WORLD)),
                        &scx_make::Bound::Region(disc([0.0, 0.0], 0.5)),
                        &mut PlainCx::new().cx(&doc()),
                    )
                    .map(|m| m.body),
                    AREA_FACES,
                )
            },
            pin: Err("as the box"),
        },
    ]
}

// ---------------------------------------------------------------------------------------
// frames, section_blend, the sheet blends

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn frames_run(
    path: &scx_make::Path,
    us: &[f64],
    truth: impl Fn(f64, &scx_make::Station) -> f64,
) -> Run7 {
    let stops: Vec<scx_make::Stop> = us.iter().map(|&u| scx_make::Stop::At(u)).collect();
    match scx_make::frames(path, &stops) {
        Ok(st) => {
            let mut worst = 0.0f64;
            let mut defect = 0.0f64;
            for (s, &u) in st.iter().zip(us) {
                worst = worst.max(truth(u, s));
                defect = defect.max(s.turn.defect());
            }
            let mut run = Run7::new();
            run.got.push(("frame-error", Ok(worst)));
            run.got.push(("turn-defect", Ok(defect)));
            run
        }
        Err(e) => Run7::failed(format!("{e:?}")),
    }
}

fn cases_frames() -> Vec<Case7> {
    let pin = "the pin's frames live in its sweep: `sweep_placed` takes a path and builds a body, with no entry that returns stations";
    let us = [0.0, 0.25, 0.5, 0.75, 1.0];
    let _ = us;
    vec![
        Case7 {
            name: "frames-arc-quarter",
            entry: "frames",
            // a quarter arc of radius 7 about z: the frame turns with the angle run
            wants: vec![
                zero("frame-error", 1e-12, Who::Scx),
                zero("turn-defect", 1e-13, Who::Scx),
            ],
            solid: false,
            scx: || {
                let r = 7.0;
                let path = scx_make::Path::new(
                    &[scx_make::Piece::Arc {
                        centre: p3(0.0, 0.0, 0.0),
                        axis: UnitVec3::Z,
                        start: p3(r, 0.0, 0.0),
                        angle: FRAC_PI_2,
                    }],
                    doc().resolution(),
                )
                .unwrap();
                frames_run(&path, &[0.0, 0.25, 0.5, 0.75, 1.0], |u, s| {
                    let phi = FRAC_PI_2 * u;
                    let want_at = p3(r * phi.cos(), r * phi.sin(), 0.0);
                    let want_x = Vec3::new(phi.cos(), phi.sin(), 0.0);
                    s.at.distance(want_at)
                        .max((s.turn.apply(Vec3::X) - want_x).length())
                        .max((s.turn.apply(Vec3::Z) - Vec3::Z).length())
                })
            },
            pin: Err(pin),
        },
        Case7 {
            name: "frames-helix-turn",
            entry: "frames",
            // a whole helix turn (a = 5, rise 2 per radian): the start's normal comes round
            // turned by -2 pi b / sqrt(a^2 + b^2) about the tangent
            wants: vec![
                zero("frame-error", 1e-11, Who::Scx),
                zero("turn-defect", 1e-13, Who::Scx),
            ],
            solid: false,
            scx: || {
                let (a, b) = (5.0, 2.0);
                let path = scx_make::Path::new(
                    &[scx_make::Piece::Helix {
                        centre: p3(0.0, 0.0, 0.0),
                        axis: UnitVec3::Z,
                        start: p3(a, 0.0, 0.0),
                        angle: TAU,
                        rise: b,
                    }],
                    doc().resolution(),
                )
                .unwrap();
                let c = (a * a + b * b).sqrt();
                frames_run(&path, &[0.0, 0.25, 0.5, 1.0], |u, s| {
                    let phi = TAU * u;
                    let (sn, cs) = phi.sin_cos();
                    let t = Vec3::new(-a * sn, a * cs, b) * (1.0 / c);
                    let n = Vec3::new(-cs, -sn, 0.0);
                    let t0 = Vec3::new(0.0, a, b) * (1.0 / c);
                    let n0 = Vec3::new(-1.0, 0.0, 0.0);
                    let psi = -b * phi / c;
                    let want = n * psi.cos() + t.cross(n) * psi.sin();
                    s.at.distance(p3(a * cs, a * sn, b * phi))
                        .max((s.turn.apply(t0) - t).length())
                        .max((s.turn.apply(n0) - want).length())
                })
            },
            pin: Err(pin),
        },
    ]
}

fn blend_points(u: f64, v: f64) -> [f64; 3] {
    [2.0 * v, u, u * u]
}

/// The parabolic cylinder `(2 v, t, t^2)` as five sections of five stations, the ends at G2
/// (scx's own test, MK12): the largest distance of the blend's grid points from the cylinder,
/// whatever the parametrisation (`z - y^2` and `x` within `[0, 2]`).
fn parabola_sections() -> (Vec<Vec<scx_make::SectionFrame>>, [f64; 2]) {
    let run = 5;
    let step = 1.0 / f64::from(run - 1);
    let d1 = |t: f64| [0.0, 1.0, 2.0 * t];
    let d2 = [0.0, 0.0, 2.0];
    let mut sections = Vec::new();
    let mut crown = [0.0; 2];
    for i in 0..run {
        let t = f64::from(i) * step;
        let mut section = Vec::new();
        for v in [0.0, 0.25, 0.5, 0.75, 1.0] {
            let p = blend_points(t, v);
            let mut f = scx_make::SectionFrame::at(p3(p[0], p[1], p[2]));
            if i == 0 || i == run - 1 {
                let (other, sign) = if i == 0 {
                    (blend_points(step, v), 1.0)
                } else {
                    (blend_points(1.0 - step, v), -1.0)
                };
                let speed = (1.0 + 4.0 * t * t).sqrt();
                let chord = ((p[1] - other[1]).powi(2) + (p[2] - other[2]).powi(2)).sqrt();
                crown[usize::from(i != 0)] = speed * 3.0 * step / chord - 1.0;
                let d = d1(t);
                f.leave = Vec3::new(
                    d[0] * sign / speed,
                    d[1] * sign / speed,
                    d[2] * sign / speed,
                );
                f.bend = Vec3::new(d2[0], d2[1], d2[2]) * (1.0 / (speed * speed));
            }
            section.push(f);
        }
        sections.push(section);
    }
    (sections, crown)
}

fn cases_section_blend() -> Vec<Case7> {
    vec![Case7 {
        name: "section-blend-parabolic-cylinder",
        entry: "section_blend",
        // every point of the blend is on `z = y^2`, `0 <= x <= 2`, `0 <= y <= 1`: scx's skin
        // passes through the sections and is the cylinder between them; the pin's piecewise
        // Bezier joints are exact for a quadratic too (its own test, `section_blend.rs:132`)
        wants: vec![
            zero("off-cylinder", 1e-9, Who::Both),
            zero("through", 1e-9, Who::Scx),
        ],
        solid: false,
        scx: || {
            use scx_nurbs::Approach;
            let (sections, crown) = parabola_sections();
            match scx_make::section_blend(&sections, [scx_make::EndOrder::G2; 2], crown) {
                Ok(b) => {
                    let mut worst = 0.0f64;
                    for i in 0..=8 {
                        for j in 0..=8 {
                            let (u, v) = (f64::from(i) / 8.0, f64::from(j) / 8.0);
                            match b.surface.point([u, v], [Approach::Below; 2]) {
                                Ok(p) => {
                                    worst = worst
                                        .max((p[2] - p[1] * p[1]).abs())
                                        .max((0.0 - p[0]).max(p[0] - 2.0).max(0.0));
                                }
                                Err(e) => return Run7::failed(format!("{e:?}")),
                            }
                        }
                    }
                    let mut run = Run7::new();
                    run.got.push(("off-cylinder", Ok(worst)));
                    run.got.push(("through", Ok(b.through)));
                    run
                }
                Err(e) => Run7::failed(format!("{e:?}")),
            }
        },
        pin: Ok(pin_call!({
            use solidcore::sweep::section_blend as sb;
            let (sections, crown) = parabola_sections();
            let pin_sections: Vec<Vec<sb::SectionFrame>> = sections
                .iter()
                .map(|s| {
                    s.iter()
                        .map(|f| sb::SectionFrame {
                            p: solidcore::math::Point3::new(f.p.x, f.p.y, f.p.z),
                            leave: solidcore::math::Vec3::new(f.leave.x, f.leave.y, f.leave.z),
                            bend: solidcore::math::Vec3::new(f.bend.x, f.bend.y, f.bend.z),
                            bend_change: solidcore::math::Vec3::new(
                                f.bend_change.x,
                                f.bend_change.y,
                                f.bend_change.z,
                            ),
                        })
                        .collect()
                })
                .collect();
            match sb::section_blend(&pin_sections, [sb::EndOrder::G2; 2], crown) {
                Ok(surface) => {
                    let mut worst = 0.0f64;
                    for i in 0..=8 {
                        for j in 0..=8 {
                            let (u, v) = (f64::from(i) / 8.0, f64::from(j) / 8.0);
                            match surface.evaluate_simple(
                                solidcore::Point2::new(u, v),
                                0,
                                0,
                                true,
                                true,
                                false,
                            ) {
                                Ok(d) => {
                                    let p = d[0][0];
                                    worst = worst
                                        .max((p.z - p.y * p.y).abs())
                                        .max((0.0 - p.x).max(p.x - 2.0).max(0.0));
                                }
                                Err(e) => return vec![("off-cylinder", Err(pin_err(e)))],
                            }
                        }
                    }
                    vec![("off-cylinder", Ok(worst))]
                }
                Err(e) => vec![("off-cylinder", Err(pin_err(e)))],
            }
        })),
    }]
}

fn flat(origin: Point3, z: Vec3, x: Vec3, u: [f64; 2], w: [f64; 2]) -> Brep {
    use scx_num::extent1d::Extent1d;
    use scx_num::extent2d::Extent2d;
    let plane = Plane::new(Frame::new(origin, z, x).unwrap());
    let b = scx_make::Bound::Box(Extent2d::from_intervals(
        Extent1d::new(u[0], u[1]).unwrap(),
        Extent1d::new(w[0], w[1]).unwrap(),
    ));
    scx_make::face(&Surface::Plane(plane), &b, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// `z = 0` over `[0, 20] x [0, 10]` and `x = 0` over `y, z` in `[0, 10] x [0, 20]`, meeting at a
/// right angle along the y axis.
fn corner() -> (Brep, Brep) {
    (
        flat(
            p3(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
            [0.0, 20.0],
            [0.0, 10.0],
        ),
        flat(
            p3(0.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            [0.0, 20.0],
            [-10.0, 0.0],
        ),
    )
}

/// A step: two parallel sheets one apart in height, as blend_edges' own test.
fn step() -> (Brep, scx_brep::EdgeId, Brep, scx_brep::EdgeId) {
    let a = flat(
        p3(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
        [0.0, 10.0],
        [0.0, 10.0],
    );
    let b = flat(
        p3(0.0, 0.0, 5.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
        [15.0, 25.0],
        [0.0, 10.0],
    );
    let at = |body: &Brep, q: Point3| {
        body.edges()
            .find(|e| match e.shape() {
                scx_brep::EdgeShape::Curve { curve, interval } => {
                    curve
                        .point(0.5 * (interval.min() + interval.max()))
                        .distance(q)
                        < 1e-9
                }
                scx_brep::EdgeShape::Collapsed => false,
            })
            .unwrap()
            .id()
    };
    let ea = at(&a, p3(10.0, 5.0, 0.0));
    let eb = at(&b, p3(15.0, 5.0, 5.0));
    (a, ea, b, eb)
}

fn cases_sheet_blend() -> Vec<Case7> {
    let pin = "the pin's blends are solid fillets on a body's edges (`blend`), not surfaces between sheets";
    vec![
        Case7 {
            name: "fillet-sheets-right-corner",
            entry: "fillet_sheets",
            // a radius-5 round between two right-angled sheets 10 long: the quarter cylinder
            // (pi/2) 5 10, and each sheet cut back to the contact: 15 x 10
            wants: vec![
                scx_only("fillet-area", 0.5 * PI * 5.0 * 10.0),
                scx_only("sheet-area-a", 150.0),
                scx_only("sheet-area-b", 150.0),
            ],
            solid: false,
            scx: || {
                let (a, b) = corner();
                match with_cx(|cx| {
                    scx_make::fillet_sheets(
                        &a,
                        &b,
                        scx_surface::blend::Size::Constant(mm(5.0)),
                        scx_surface::blend::Section::Circle,
                        cx,
                    )
                }) {
                    Ok(f) => {
                        let mut run = Run7::new();
                        run.got
                            .push(("fillet-area", measure(&f.fillet.made.body, scx_mass::area)));
                        run.got
                            .push(("sheet-area-a", measure(&f.sheets[0], scx_mass::area)));
                        run.got
                            .push(("sheet-area-b", measure(&f.sheets[1], scx_mass::area)));
                        run
                    }
                    Err(e) => Run7::failed(format!("{e:?}")),
                }
            },
            pin: Err(pin),
        },
        Case7 {
            name: "blend-edges-g0-step",
            entry: "blend_edges",
            // the position blend of a step of 5 over 5: the flat strip 10 long and 5 sqrt 2 wide
            wants: vec![
                scx_only("area", 10.0 * 5.0 * SQRT_2),
                count("faces", 1, Who::Scx),
            ],
            solid: false,
            scx: || {
                let (a, ea, b, eb) = step();
                let side = |body, edge| scx_make::BlendSide {
                    body,
                    edge,
                    order: scx_make::EndOrder::G0,
                };
                match scx_make::blend_edges(
                    side(&a, ea),
                    side(&b, eb),
                    5,
                    [0.0, 0.0],
                    &mut PlainCx::new().cx(&doc()),
                ) {
                    Ok(e) => made(Ok(e.made.body), AREA_FACES),
                    Err(e) => Run7::failed(format!("{e:?}")),
                }
            },
            pin: Err(pin),
        },
        Case7 {
            name: "blend-box-edge-solid",
            entry: "blend",
            // a solid fillet of one box edge (radius 2 along an edge 10 long) loses
            // (1 - pi/4) r^2 L of volume and adds one face
            wants: vec![
                both("volume", 10.0 * 6.0 * 8.0 - (1.0 - PI / 4.0) * 4.0 * 10.0),
                count("faces", 7, Who::Scx),
            ],
            solid: true,
            scx: || {
                let b = cube([0.0; 3], [10.0, 6.0, 8.0]);
                // the edge along x at y = 0, z = 0
                let Some(e) = edge_through(&b, Point3::new(5.0, 0.0, 0.0)) else {
                    return Run7::failed("no edge picked");
                };
                let asks = [scx_blend::BlendAsk {
                    edges: vec![e],
                    size: scx_blend::Size::Radius(mm(2.0)),
                    section: scx_surface::blend::Section::Circle,
                }];
                blended(
                    "blend-box-edge",
                    with_cx(|cx| scx_blend::blend(&b, &asks, cx)),
                    VF,
                )
            },
            pin: Ok(pin_call!({
                fixes();
                let b = pin_box([0.0; 3], [10.0, 6.0, 8.0]);
                let (_, order) = b.to_record().unwrap();
                // the edge along x at y = 0, z = 0: the one whose middle is (5, 0, 0)
                let mids = b.edge_samples(&order, &[0.5]).unwrap();
                let edge = mids.iter().position(|m| {
                    m.first().is_some_and(|p| {
                        (p[0] - 5.0).abs() < 1e-9 && p[1].abs() < 1e-9 && p[2].abs() < 1e-9
                    })
                });
                match edge {
                    Some(e) => match ops::blend::blend_ordered(
                        &b,
                        &order,
                        ops::blend::Blend::Round,
                        &[e],
                        &[2.0],
                        &[],
                        ops::blend::Corners::Filled,
                        ops::blend::BlendOptions::default(),
                    ) {
                        Ok(_) => pin_read(
                            &b,
                            M {
                                volume: true,
                                ..M::default()
                            },
                        ),
                        Err(e) => vec![("volume", Err(pin_err(e)))],
                    },
                    None => vec![("volume", Err("no edge picked".into()))],
                }
            })),
        },
        Case7 {
            name: "blend-cylinder-rim-solid",
            entry: "blend",
            // a round of radius 1 on the top rim of a cylinder of radius 5, height 4: a torus
            // face, losing the corner section (1 - pi/4) r^2 swept about the axis (Pappus,
            // its centroid at R - r + r / (6 (1 - pi/4)))
            wants: vec![
                both(
                    "volume",
                    PI * 25.0 * 4.0 - TAU * (4.0 * (1.0 - PI / 4.0) + 1.0 / 6.0),
                ),
                count("faces", 4, Who::Scx),
            ],
            solid: true,
            scx: || {
                let b = can([0.0; 3], [0.0, 0.0, 1.0], 5.0, 4.0);
                let Some(e) = edge_through(&b, Point3::new(-5.0, 0.0, 4.0)) else {
                    return Run7::failed("no edge picked");
                };
                let asks = [scx_blend::BlendAsk {
                    edges: vec![e],
                    size: scx_blend::Size::Radius(mm(1.0)),
                    section: scx_surface::blend::Section::Circle,
                }];
                blended(
                    "blend-cylinder-rim",
                    with_cx(|cx| scx_blend::blend(&b, &asks, cx)),
                    VF,
                )
            },
            pin: Err(
                "the pin's rim round is not set up here (its entry wants an ordered record pick); BL8c's own tests hold the closed form",
            ),
        },
    ]
}

/// The edge whose curve's middle is at `q`.
fn edge_through(b: &Brep, q: Point3) -> Option<scx_brep::EdgeId> {
    b.edges().find_map(|e| match e.shape() {
        scx_brep::EdgeShape::Curve { curve, interval } => {
            ((curve.point(interval.mid()) - q).length() < 1e-9).then(|| e.id())
        }
        _ => None,
    })
}

/// A blend's run: its body read as `m`, and the work charged.
fn blended(name: &str, r: Result<scx_blend::Blended, scx_blend::InsertError>, m: M) -> Run7 {
    match r {
        Ok(d) => {
            let got = read(&d.done.body, m);
            let mut run = Run7::new().with(got);
            run.work.push((format!("s7-{name}"), d.done.report.work));
            run.body = Some(d.done.body);
            run
        }
        Err(e) => Run7::failed(format!("{e:?}")),
    }
}

// ---------------------------------------------------------------------------------------
// The #20408 records

fn cases_20408() -> Vec<Case7> {
    vec![Case7 {
        name: "collars-20408-records",
        entry: "boolean (the pin's union_copies)",
        // the records' coaxial r = 1.3 collars overlap over exactly 2 mm: the union loses
        // pi r^2 l of the sum of the two volumes, in one solid, the inputs unchanged
        wants: vec![
            Want {
                what: "volume-lost",
                value: PI * 1.3 * 1.3 * 2.0,
                rel: 1e-6,
                abs: 1e-9,
                who: Who::Pin,
            },
            count("solids", 1, Who::Pin),
            zero("inputs-changed", 1e-9, Who::Pin),
        ],
        solid: false,
        scx: || {
            let mut run = Run7::new();
            run.unreadable = Some("scx has no reader for the SMLib record format");
            run
        },
        pin: Ok(pin_call!({
            fixes();
            let read = |n: &str| {
                std::fs::read(crate::pin_cases::ops_data().join(n))
                    .map_err(|e| e.to_string())
                    .and_then(|b| ops::Body::from_smb(b, false).map_err(pin_err))
            };
            let (a, b) = match (read("issue_20408_hoop.smb"), read("issue_20408_back.smb")) {
                (Ok(a), Ok(b)) => (a, b),
                (Err(e), _) | (_, Err(e)) => return vec![("volume-lost", Err(e))],
            };
            let v = |x: &ops::Body| x.volume(1e-8).map_err(pin_err);
            let (Ok(va), Ok(vb)) = (v(&a), v(&b)) else {
                return vec![("volume-lost", Err("input volume".into()))];
            };
            match ops::boolean::union_copies(&a, &b) {
                Ok(Some(j)) => {
                    let vj = v(&j);
                    let after = (v(&a), v(&b));
                    vec![
                        ("volume-lost", vj.map(|vj| va + vb - vj)),
                        ("solids", j.solid_count().map(|n| n as f64).map_err(pin_err)),
                        (
                            "inputs-changed",
                            match after {
                                (Ok(xa), Ok(xb)) => Ok((xa - va).abs() + (xb - vb).abs()),
                                _ => Err("input volume".into()),
                            },
                        ),
                    ]
                }
                Ok(None) => vec![("volume-lost", Err("empty".into()))],
                Err(e) => vec![("volume-lost", Err(pin_err(e)))],
            }
        })),
    }]
}

// ---------------------------------------------------------------------------------------
// The record of the pin's answers (`pin_cache`, 80 QK10, QK13): the whole file is the driver
// (the pin calls sit among the cases), so any edit to it asks for a new record.

const PIN_RECORD: &str = "slice7_pin.txt";
const PIN_DRIVERS: [&str; 2] = ["t_slice7.rs", "pin_got.rs"];

/// The record, opened once per process.
fn pins() -> &'static Pins {
    static PINS: std::sync::OnceLock<Pins> = std::sync::OnceLock::new();
    PINS.get_or_init(|| Pins::open("slice7", PIN_RECORD, &PIN_DRIVERS))
}

/// Records the pin's answer to every case that has one (the recorder's `slice7`).
#[cfg(scx_pin_recorder)]
pub fn record() {
    let pins = Pins::open("slice7", PIN_RECORD, &PIN_DRIVERS);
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

// ---------------------------------------------------------------------------------------
// The run

pub fn cases() -> Vec<Case7> {
    let mut v = Vec::new();
    v.extend(cases_boolean());
    v.extend(cases_combine_given());
    v.extend(cases_imprint());
    v.extend(cases_imprint_curves());
    v.extend(cases_intersect());
    v.extend(cases_section());
    v.extend(cases_planar());
    v.extend(cases_prism_sheet());
    v.extend(cases_revolve());
    v.extend(cases_radial());
    v.extend(cases_torus());
    v.extend(cases_face());
    v.extend(cases_frames());
    v.extend(cases_section_blend());
    v.extend(cases_sheet_blend());
    v.extend(cases_20408());
    v
}

/// A pin answer that contradicts a truth.
#[derive(Debug, Clone)]
pub struct Finding7 {
    pub case: &'static str,
    pub what: &'static str,
    pub text: String,
}

/// What the run of one case found.
struct Out7 {
    scx: Vec<String>,
    scx_ran: bool,
    work: Vec<(String, u64)>,
    pin: Option<Got>,
    findings: Vec<Finding7>,
    unreadable: Option<&'static str>,
}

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

fn judge_scx(c: &Case7, a: &Run7, b: &Run7) -> Vec<String> {
    let mut f = Vec::new();
    if a.unreadable.is_some() {
        return f;
    }
    if let Some(e) = &a.error {
        f.push(format!("scx fails: {e}"));
        return f;
    }
    for w in c.wants.iter().filter(|w| w.who != Who::Pin) {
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
    // the contract on a solid
    if c.solid {
        match &a.body {
            Some(body) => {
                let d = Document::with_resolution(body.resolution());
                let settings = Settings::new();
                let mut scratch = Scratch::default();
                let stop = Stop::new();
                let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
                if let Err(e) = scx_check::contract(body, &mut cx, scx_check::Contacts::Refused) {
                    f.push(format!("contract: {e} ({e:?})"));
                }
            }
            None => f.push("contract: no body".into()),
        }
    }
    // determinism: the second run's answers and the body's encoding equal in bits
    let bits = |g: &Got| -> Vec<(&'static str, Result<u64, String>)> {
        g.iter()
            .map(|(k, r)| (*k, r.clone().map(f64::to_bits)))
            .collect()
    };
    if bits(&a.got) != bits(&b.got) || a.error != b.error {
        f.push("two runs answer differently".into());
    }
    if let (Some(x), Some(y)) = (&a.body, &b.body) {
        match (scx_record::encode(x), scx_record::encode(y)) {
            (Ok(ex), Ok(ey)) if ex == ey => {}
            (Ok(_), Ok(_)) => f.push("two runs encode differently".into()),
            (Err(e), _) | (_, Err(e)) => f.push(format!("encode: {e}")),
        }
    }
    // work
    for (name, w) in &a.work {
        if b.work.iter().find(|(n, _)| n == name).map(|(_, v)| v) != Some(w) {
            f.push(format!("work {name}: two runs differ"));
        }
        match work_baseline(name) {
            None => f.push(format!(
                "work {name} {w}: no baseline (SCX_BLESS_WORK=1 writes slice_work.txt)"
            )),
            Some(base) if *w as f64 > base as f64 * (1.0 + WORK_RISE) => f.push(format!(
                "work {name} {w} against baseline {base}: a rise of {:.0}%",
                100.0 * (*w as f64 / base as f64 - 1.0)
            )),
            Some(_) => {}
        }
    }
    f
}

fn run_case(c: &Case7) -> Out7 {
    let a = (c.scx)();
    let b = (c.scx)();
    let scx = judge_scx(c, &a, &b);
    let mut findings = Vec::new();
    let pin = match &c.pin {
        Ok(call) => {
            let got = pins().answer(c.name, call.inputs(c.name), dec_got);
            for w in c.wants.iter().filter(|w| w.who != Who::Scx) {
                match got.iter().find(|(k, _)| *k == w.what) {
                    Some((_, Ok(v))) if w.holds(*v) => {}
                    Some((_, Ok(v))) => findings.push(Finding7 {
                        case: c.name,
                        what: w.what,
                        text: format!(
                            "truth {}, pin {v} (difference {:.2e})",
                            w.value,
                            v - w.value
                        ),
                    }),
                    Some((_, Err(e))) => findings.push(Finding7 {
                        case: c.name,
                        what: w.what,
                        text: format!("pin fails: {e}"),
                    }),
                    None => {
                        let err = got
                            .iter()
                            .find(|(k, _)| *k == "error")
                            .and_then(|(_, r)| r.as_ref().err().cloned())
                            .unwrap_or_else(|| "no answer".into());
                        findings.push(Finding7 {
                            case: c.name,
                            what: w.what,
                            text: format!("pin fails: {err}"),
                        });
                    }
                }
            }
            Some(got)
        }
        Err(_) => None,
    };
    Out7 {
        scx_ran: a.unreadable.is_none(),
        scx,
        work: a.work,
        pin,
        findings,
        unreadable: a.unreadable,
    }
}

/// The finding is covered by an entry of `pin_defects::slice7`.
#[cfg(not(scx_pin_recorder))]
fn covers(d: &pin_defects::PinDefect7, f: &Finding7) -> bool {
    d.case == f.case && d.what == f.what
}

fn bless(outs: &[(&Case7, Out7)]) {
    // Read, changed and written under one lock: `t_slice`, `t_slice7` and `t_local` share
    // the file (PF2288).
    super::bless::update(WORK_FILE, |old| {
        let mut text: String = old
            .lines()
            .filter(|l| !l.starts_with("s7-"))
            .map(|l| format!("{l}\n"))
            .collect();
        let mut rows: BTreeMap<String, u64> = BTreeMap::new();
        for (_, o) in outs {
            for (n, w) in &o.work {
                rows.insert(n.clone(), *w);
            }
        }
        for (n, w) in rows {
            let _ = writeln!(text, "{n} {w}");
        }
        text.into_bytes()
    });
}

#[cfg(not(scx_pin_recorder))]
#[test]
fn t_slice7() {
    let cs = cases();
    let outs: Vec<Out7> = std::thread::scope(|s| {
        let handles: Vec<_> = cs.iter().map(|c| s.spawn(|| run_case(c))).collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });
    let pairs: Vec<(&Case7, Out7)> = cs.iter().zip(outs).collect();
    if std::env::var_os("SCX_BLESS_WORK").is_some() {
        bless(&pairs);
        return;
    }
    let defects = pin_defects::slice7();
    let by_design = pin_defects::slice7_by_design();
    let gaps = pin_defects::slice7_scx_gaps();
    let mut used_gap: BTreeSet<usize> = BTreeSet::new();
    let mut known_gap = 0;
    let mut failures: Vec<String> = Vec::new();
    let mut lines: Vec<String> = Vec::new();
    let (mut scx_pass, mut scx_fail, mut unreadable, mut no_pin) = (0, 0, 0, 0);
    let (mut agree, mut findings_n, mut recorded, mut designed) = (0, 0, 0, 0);
    let mut used_defect: BTreeSet<usize> = BTreeSet::new();
    let mut used_design: BTreeSet<usize> = BTreeSet::new();
    for (c, o) in &pairs {
        if o.unreadable.is_some() {
            unreadable += 1;
        } else if o.scx.is_empty() {
            scx_pass += 1;
            if let Some(g) = gaps.iter().position(|g| g.case == c.name) {
                used_gap.insert(g);
                failures.push(format!(
                    "scx gap {} no longer holds: remove its entry",
                    c.name
                ));
            }
        } else if let Some(g) = gaps.iter().position(|g| g.case == c.name) {
            used_gap.insert(g);
            if o.scx.iter().any(|t| t.contains(gaps[g].shows)) {
                known_gap += 1;
            } else {
                failures.push(format!(
                    "scx gap {}: expected {:?}, got {:?}",
                    c.name, gaps[g].shows, o.scx
                ));
            }
        } else {
            scx_fail += 1;
            for t in &o.scx {
                failures.push(format!("scx {} [{}]: {t}", c.name, c.entry));
            }
        }
        match &o.pin {
            None => no_pin += 1,
            Some(got) => {
                if o.findings.is_empty() {
                    agree += 1;
                }
                for f in &o.findings {
                    findings_n += 1;
                    match defects.iter().position(|d| covers(d, f)) {
                        Some(i) => {
                            used_defect.insert(i);
                            recorded += 1;
                        }
                        None => failures.push(format!(
                            "pin {} {}: {} (no pin_defects::slice7 entry)",
                            f.case, f.what, f.text
                        )),
                    }
                }
                for (i, d) in by_design
                    .iter()
                    .enumerate()
                    .filter(|(_, d)| d.case == c.name)
                {
                    used_design.insert(i);
                    designed += 1;
                    match got.iter().find(|(k, _)| *k == d.what) {
                        Some((_, Ok(v)))
                            if (v - d.pin_gives).abs() <= 1e-6 * d.pin_gives.abs().max(1.0) => {}
                        other => failures.push(format!(
                            "by-design {} {}: the pin gives {:?}, recorded {}",
                            d.case, d.what, other, d.pin_gives
                        )),
                    }
                }
            }
        }
        // the work rows that fell
        for (n, w) in &o.work {
            if let Some(base) = work_baseline(n)
                && *w < base
            {
                lines.push(format!(
                    "difftest t_slice7 work: {n} fell from {base} to {w}"
                ));
            }
        }
        if !o.scx_ran {
            continue;
        }
    }
    for (i, d) in defects.iter().enumerate() {
        if !used_defect.contains(&i) {
            failures.push(format!(
                "pin defect {} {} covers no finding (stale): {}",
                d.case, d.what, d.reason
            ));
        }
    }
    for (i, d) in by_design.iter().enumerate() {
        if !used_design.contains(&i) {
            failures.push(format!(
                "by-design {} {} names no case (stale): {}",
                d.case, d.what, d.reason
            ));
        }
    }
    for (i, g) in gaps.iter().enumerate() {
        if !used_gap.contains(&i) {
            failures.push(format!(
                "scx gap {} names no case (stale): {}",
                g.case, g.reason
            ));
        }
    }
    let mut head = vec![
        format!(
            "difftest t_slice7: {} cases, {} pin defects recorded, {} by design, {} failures",
            pairs.len(),
            recorded,
            designed,
            failures.len()
        ),
        format!(
            "difftest t_slice7 scx: {scx_pass} pass, {scx_fail} fail, {known_gap} known gaps, {unreadable} unreadable (no reader)"
        ),
        format!(
            "difftest t_slice7 pin: {agree} cases agree with truth, {findings_n} findings ({recorded} recorded), {no_pin} cases with no matching pin entry"
        ),
    ];
    for (c, o) in &pairs {
        if let Err(why) = c.pin {
            lines.push(format!(
                "difftest t_slice7 no pin entry: {} [{}]: {why}",
                c.name, c.entry
            ));
        }
        if let Some(why) = o.unreadable {
            lines.push(format!(
                "difftest t_slice7 scx unreadable: {}: {why}",
                c.name
            ));
        }
    }
    head.extend(lines);
    for l in &head {
        println!("{l}");
    }
    assert!(
        failures.is_empty(),
        "t_slice7: {} failures:\n{}",
        failures.len(),
        failures.join("\n")
    );
}

/// The harness catches what it exists to catch: an unrecorded pin contradiction and a stale
/// entry (the pin's side is not needed, only the judging).
#[cfg(not(scx_pin_recorder))]
#[test]
fn t_slice7_controls() {
    // a truth outside the tolerance is a finding, one inside is not
    let w = both("volume", 8.0);
    assert!(w.holds(8.0 + 1e-8));
    assert!(!w.holds(8.0 * (1.0 + 1e-4)));
    // a stale defect covers nothing
    let d = pin_defects::PinDefect7 {
        case: "none",
        what: "volume",
        reason: "control",
    };
    let f = Finding7 {
        case: "a",
        what: "volume",
        text: String::new(),
    };
    assert!(!covers(&d, &f));
    // a known-wrong scx answer is a failure
    fn wrong() -> Run7 {
        let mut r = Run7::new();
        r.got.push(("volume", Ok(9.0)));
        r
    }
    let case = Case7 {
        name: "control",
        entry: "control",
        wants: vec![both("volume", 8.0)],
        solid: false,
        scx: wrong,
        pin: Err("control"),
    };
    let (a, b) = (wrong(), wrong());
    let judged = judge_scx(&case, &a, &b);
    assert!(
        judged.iter().any(|t| t.starts_with("volume: truth 8")),
        "{judged:?}"
    );
    // and an answer that differs between two runs is caught
    let mut c2 = wrong();
    c2.got[0].1 = Ok(9.0 + 1e-12);
    let judged = judge_scx(&case, &a, &c2);
    assert!(
        judged
            .iter()
            .any(|t| t.contains("two runs answer differently")),
        "{judged:?}"
    );
}
