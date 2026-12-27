// Derived from solidcore `solidcore/crates/solidcore/src/sweep/loft_rails.rs` (the station
// loop of the rail loft) at commit 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (verbatim from that file): Upstream: none (not in SMLib). The station
// maps are SolidCraft's (`crates/kernel/src/ loft_rails.rs` at 52afe21: `railed`,
// `station_map`, `rail`, `centroid`), moved into the kernel so no application builds them;
// the certificate and the placement of the stations are new (tangency-labs/solidcore#3140,
// its hull case).
// Changes: the rails' maps are the caller's ([`Guides`]), so MK10b's affine and warped
// stations plug in without this loop knowing them; a span still unproved at the wire cap
// is refused typed, as the pin's `RailPastStationCap` (PF1775; it raised the walls' accuracy
// before, research 75 §4.6, R6); the skin is re-made through every wire each round and every
// span re-certified (below). Errors are typed.

//! [`loft_guided`]: a loft held to rails (research 75 §4.1, §4.6; task MK10), by stations.
//!
//! The sections are matched and skinned as [`loft`](super::loft)'s. Each rail of the
//! [`Guides`] passes through each wire (a section, or a station added between two) at a
//! node, its parameter and the wire's `u`. On every span between neighbouring wires, CN4's
//! skin is restricted to the span and `MK10c`'s
//! [`span_bound`](scx_surface::certificate::span_bound) proves how far the rail is from it,
//! the rail and the skin moving together linearly between the nodes. Each span with a bound
//! above the tolerance, or none, gets a station at its middle parameter, made by the guides
//! from the skin's row there, and the skin is made again through every wire. This stops when
//! every span is proved within the tolerance, or at [`MAX_WIRES`] wires, where a span still
//! unproved refuses the loft, [`LoftRefusal::RailPastStationCap`] naming the bound reached
//! (the pin's; PF1775), or [`LoftError::Unbounded`] for a span with no bound at all. Nothing
//! loosens the tolerance, and no loft off its rails is returned.
//!
//! **Where a wire is on the skin (PF7529).** A loft whose rails need no station keeps the plain
//! loft's parameters. Once one does, every wire, sections and stations, is at its way along the
//! rails ([`Ways`]): the mean over the rails of the arc length from the first section to it, over
//! the whole. A station's *place* stays its share of the plain loft's step, so the parameters
//! alone move; each wire's is fixed when it is made. Kept at the plain loft's share, a station's
//! parameter follows how the plain loft runs, not the rail: a dish whose middle rises as `v^3`
//! starts at rest, so its corner edge along a straight rail did too, as `v^3`, and the body failed
//! Full. The pin spaces its wires afresh each round by chord length, which moves with every
//! station and leaves the skin farther off between the rails.
//!
//! The rails say nothing of how far apart two sections are that every one of them meets at one
//! point (no way from the one to the other along any rail). The plain loft's parameters are then
//! kept for good, stations and all, each at its share of the plain step ([`Ways::new`]'s `None`).
//! So a wall away from the rails moves, within what the loft leaves free there, at the tolerance
//! where the first station is asked for, and at no other.
//!
//! **A rail that turns a corner at a section.** So does the skin: a crease is an edge, and the walls
//! are cut into faces there ([`Loft::with_corners`]'s skin, each piece between corners on its own).
//! Smooth through it, the loft held the rail only by stations crowded beside the section, and one
//! bent face rounded the edge off by up to the tolerance (PF10626). The plain loft the stations are
//! read from turns the same corners ([`rails`](super::rails)). Asked of the sections, before any
//! skin is measured, and only of a loft with free ends that is written as several faces: an open
//! sheet, one face, runs smooth. A smooth rail drawn as a dense polyline turns at every vertex, and
//! is no corner ([`corner_at`]).
//!
//! **Beside a rail's corner elsewhere.** The skin runs smooth through a station where a rail turns
//! a corner, and bows off the rail on both sides of it by about the turn times
//! the wires' step there. A span refined on one side of such a wire is refined on the other
//! ([`beside_corners`]): refined where the bound fails alone, the dish's stations all came to one
//! side of each corner, the other left at the whole tolerance.
//!
//! **A rail along an edge.** A rail through a corner of every section runs along the edge between
//! two walls, and lies on both. The distance to the skin is then no proof: beside a flat wall that
//! reaches past the rail it is nothing, while the edge and the wall on its other side bow off (four
//! rails of two straight pieces round rectangles that widen one way gave the volume of a parabola,
//! PF10626; the pin measures each wall the rail's ends lie on, #41707). Such a span is measured
//! against the edge itself ([`line_bound`]): where two walls meet, where a wall turns a corner
//! inside, and at the side of an open sheet. Both walls run through the edge, so they are held too.
//! A rail that meets a section's corner farther off than the tolerance is not along the edge.
//!
//! **Not local.** 75 §4.4 asked to re-skin only the spans a station changes "where the
//! interpolation is local". A skin of degree 2 or more interpolates globally (a banded solve
//! per control column): a station moves every span a little, and a bound proved before it
//! is not a proof after. So every span is certified again each round; the re-skin itself is
//! one banded solve per column, cheap next to the certificates. A skin of degree 1 is local,
//! but it is only a loft of two free sections without a station.

use scx_brep::Document;
use scx_brep::op::Cx;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::units::Accuracy;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, CompatibleCurves, NurbsCurve};
use scx_nurbs_surface::skin::Skinned;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::certificate::{Node, SpanBound, line_bound, span_bound};

use super::build::{Loft, LoftCertificate, LoftEnd, LoftFaces, Plan, RailHeld, RailSpan};
use super::error::{LoftDefect, LoftError, LoftRefusal};
use super::free::GAUSS_8;
use super::grid::Flat;
use super::passes::passes;
use super::section::Section;
use crate::Made;
use crate::error::MakeError;

/// The most wires a guided loft skins, its sections included (the pin's
/// `DEFAULT_MAX_WIRES`).
pub const MAX_WIRES: usize = 257;

/// Where a rail passes through a wire.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RailNode {
    /// The rail's parameter.
    pub t: f64,
    /// The wire's parameter, `u` of the skin: wall `j`'s segment of the matched sections, or its
    /// run ([`Section::with_joins`](super::Section::with_joins)), is on `[j, j + 1]`.
    pub u: f64,
}

/// Which wire.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum WireAt {
    /// Section `k`.
    Section(usize),
    /// A station between sections `span` and `span + 1`, at the share `f` of the skin's
    /// parameter step between them.
    Station {
        /// The span.
        span: usize,
        /// The share, in `(0, 1)`.
        f: f64,
    },
}

/// A wire of a guided loft: a matched section or a station, as a curve on `u` in `[0, n]`.
#[derive(Debug, Clone, Copy)]
pub struct Wire<'a> {
    /// The curve.
    pub curve: &'a NurbsCurve<3>,
    /// Which wire it is.
    pub at: WireAt,
}

/// The rails of a guided loft and how its stations follow them (`MK10b`'s affine and warped
/// maps are such guides).
pub trait Guides {
    /// The rails.
    fn rails(&self) -> &[NurbsCurve<3>];

    /// Where each rail passes through `wire`, one node per rail in order.
    ///
    /// # Errors
    ///
    /// The guide's own: a rail that does not reach the wire.
    fn nodes(&self, wire: &Wire<'_>) -> Result<Vec<RailNode>, LoftError>;

    /// The station between sections `span` and `span + 1` at the share `f` of the step, from
    /// `skin`, the skin's row there: a curve of `skin`'s form (its degree and knots), with
    /// segment `j` on `[j, j + 1]` as every wire's.
    ///
    /// # Errors
    ///
    /// The guide's own.
    fn station(
        &self,
        span: usize,
        f: f64,
        skin: &NurbsCurve<3>,
    ) -> Result<NurbsCurve<3>, LoftError>;

    /// The rails held through a section's point farther than the resolution from where they
    /// meet it ([`LoftCertificate::held`]); none by default.
    fn held(&self) -> Vec<RailHeld> {
        Vec::new()
    }
}

/// A wire as the loop keeps it.
struct Held {
    curve: NurbsCurve<3>,
    /// The span and share it is at, sections at their span's ends.
    place: (usize, f64),
    v: f64,
    nodes: Vec<RailNode>,
}

/// The angle (radians) a rail's tangent turns by at a corner, at least: the pin's
/// `EFF_ZERO_DEG`, `1e-4` degrees, as [`slab`](super::slab)'s planes.
const CORNER: f64 = 1e-4 * core::f64::consts::PI / 180.0;

/// Adds to `failing`, spans by their first wire, those across a wire a rail turns a corner at
/// from one of them (the [module](self), "Beside a rail's corner").
// perf: two rail points and tangents per rail and end of a failing span.
fn beside_corners(
    failing: &mut Vec<usize>,
    rails: &[NurbsCurve<3>],
    wires: &[Held],
    corners: &[usize],
    tol: f64,
) -> Result<(), LoftError> {
    // A wire the skin turns a corner at too has nothing bowing off beside it.
    let turns = |k: usize| match wires.get(k) {
        Some(w) if !corners.contains(&k) => turns_at(rails, w, tol),
        _ => Ok(false),
    };
    let mut beside = Vec::new();
    for &i in failing.iter() {
        if let Some(before) = i.checked_sub(1)
            && turns(i)?
        {
            beside.push(before);
        }
        if i + 2 < wires.len() && turns(i + 1)? {
            beside.push(i + 1);
        }
    }
    failing.extend(beside);
    failing.sort_unstable();
    failing.dedup();
    Ok(())
}

/// Whether one of `rails` turns a corner where it passes through `wire`.
fn turns_at(rails: &[NurbsCurve<3>], wire: &Held, tol: f64) -> Result<bool, LoftError> {
    for (rail, node) in rails.iter().zip(&wire.nodes) {
        if corner_at(rail, node.t, tol, false)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The inner sections, by index, that one of `rails` turns a corner at, meeting section `k` of
/// `count` at the parameter `met(rail, k)`: the skin turns one there too (the [module](self)).
pub(super) fn turned_sections(
    rails: &[NurbsCurve<3>],
    count: usize,
    met: impl Fn(usize, usize) -> Option<f64>,
    tol: f64,
) -> Result<Vec<usize>, LoftError> {
    let mut out = Vec::new();
    for k in 1..count.saturating_sub(1) {
        for (i, rail) in rails.iter().enumerate() {
            let t = met(i, k).ok_or(LoftError::Defect(LoftDefect::Matching))?;
            if corner_at(rail, t, tol, true)? {
                out.push(k);
                break;
            }
        }
    }
    Ok(out)
}

/// Whether `rail` turns a corner within `tol` of its point at `t`.
/// Where `drawn`, a polyline's vertex counts only if it is no sample of a smooth curve: one that
/// turns by `a` over chords of `l` leaves them by `a l / 8`, and within `tol` the rail is held as
/// well by a loft that runs smooth there.
fn corner_at(rail: &NurbsCurve<3>, t: f64, tol: f64, drawn: bool) -> Result<bool, LoftError> {
    let (first, last) = rail.knot_vector().ends();
    let at = Point3::from_array(rail.point(t, Approach::Above)?);
    let full = |k: f64| rail.knot_vector().multiplicity(k) >= rail.degree();
    let knots = rail.knots();
    let after = knots.partition_point(|&k| k < t);
    let before = after.checked_sub(1).and_then(|i| knots.get(i));
    for &k in before.into_iter().chain(knots.get(after)) {
        if !(first < k && k < last && full(k)) {
            continue;
        }
        let [p, below] = rail.derivs::<2>(k, Approach::Below)?;
        let [_, above] = rail.derivs::<2>(k, Approach::Above)?;
        let angle = turn(below, above);
        if Point3::from_array(p).distance(at) > tol || angle <= CORNER {
            continue;
        }
        if !drawn || rail.degree() > 1 {
            return Ok(true);
        }
        let i = knots.partition_point(|&x| x < k);
        let j = knots.partition_point(|&x| x <= k);
        let mut chord = f64::INFINITY;
        for x in [i.checked_sub(1).and_then(|i| knots.get(i)), knots.get(j)] {
            let x = *x.ok_or(LoftError::Defect(LoftDefect::Matching))?;
            let end = Point3::from_array(rail.point(x, Approach::Above)?);
            chord = chord.min(end.distance(Point3::from_array(p)));
        }
        if angle * chord / 8.0 > tol {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The angle (radians) between two tangents, 0 where one is none.
fn turn(below: [f64; 3], above: [f64; 3]) -> f64 {
    let [below, above] = [below, above].map(Vec3::from_array);
    fmath::atan2(below.cross(above).length(), below.dot(above))
}

/// How far along the rails a wire is (the [module](self), "Where a wire is on the skin").
struct Ways(Vec<Way>);

/// One rail's part of [`Ways`].
struct Way {
    /// The rail's index.
    rail: usize,
    /// Its length from the first section to the last, over 0.
    whole: f64,
    /// At each section, the rail's parameter and its length before it.
    at: Vec<(f64, f64)>,
}

impl Ways {
    /// The ways of `rails` through the sections' `wires`; `None` where some section is no way
    /// past the one before along any rail (each meets both at one point), so the rails do not
    /// say how far apart they are and the plain loft's parameters stay.
    // perf: a length per rail and section, and one per rail and station, only for a loft that has
    // a station: 1.15 times the whole loft of 9 wires along a straight and a curved rail (42.6M ->
    // 49.1M instructions). Along polyline rails the span bound's cuts slide along the rail and ask
    // for stations no distance does: 1.6 times, 33 wires for 11, on two rails of 80 pieces (PF7735).
    fn new(rails: &[NurbsCurve<3>], wires: &[Held]) -> Result<Option<Self>, LoftError> {
        let mut out = Vec::with_capacity(rails.len());
        for (rail, r) in rails.iter().enumerate() {
            let mut at: Vec<(f64, f64)> = Vec::with_capacity(wires.len());
            for w in wires {
                let t = w
                    .nodes
                    .get(rail)
                    .ok_or(LoftError::Defect(LoftDefect::Matching))?
                    .t;
                let before = match at.last() {
                    Some(&(t0, before)) => before + way(r, t0, t)?,
                    None => 0.0,
                };
                at.push((t, before));
            }
            let whole = at.last().map_or(0.0, |&(_, l)| l);
            if whole > 0.0 {
                out.push(Way { rail, whole, at });
            }
        }
        let ways = Self(out);
        let apart = (1..wires.len()).all(|k| ways.section(k - 1) < ways.section(k));
        Ok(apart.then_some(ways))
    }

    /// Section `k`'s way, 0 at the first and 1 at the last.
    fn section(&self, k: usize) -> f64 {
        let share = |w: &Way| w.at.get(k).map_or(1.0, |&(_, before)| before / w.whole);
        self.0.iter().map(share).sum::<f64>() / self.0.len() as f64
    }

    /// The way of a station after section `span` through `nodes`.
    fn station(
        &self,
        rails: &[NurbsCurve<3>],
        span: usize,
        nodes: &[RailNode],
    ) -> Result<f64, LoftError> {
        let mut sum = 0.0;
        for w in &self.0 {
            let (Some(r), Some(node), Some(&(t0, before))) =
                (rails.get(w.rail), nodes.get(w.rail), w.at.get(span))
            else {
                return Err(LoftError::Defect(LoftDefect::Matching));
            };
            sum += (before + way(r, t0, node.t)?) / w.whole;
        }
        Ok(sum / self.0.len() as f64)
    }
}

/// The length of `rail` between its parameters `a` and `b`, either way round, by eight Gauss points
/// on each knot span. A wire's parameter is a choice, any increasing ones make a skin and every
/// span is bounded on the skin made, so nothing rests on how near this is to the length.
// perf: eight derivatives a knot span between the two; a certified length
// (`NurbsCurve::length_bracket`) halved a curved rail's spans thousands of times over.
fn way(rail: &NurbsCurve<3>, a: f64, b: f64) -> Result<f64, LoftError> {
    let (lo, hi) = if a <= b { (a, b) } else { (b, a) };
    let mut sum = 0.0;
    let mut from = lo;
    let inside = rail
        .knot_vector()
        .breakpoints()
        .map(|(k, _)| k)
        .filter(|&k| lo < k && k < hi);
    for to in inside.chain([hi]) {
        let (mid, half) = (0.5 * (from + to), 0.5 * (to - from));
        for &(x, w) in &GAUSS_8 {
            let [_, d] = rail.derivs::<2>(mid + half * x, Approach::Above)?;
            sum += w * half * Vec3::from_array(d).length();
        }
        from = to;
    }
    Ok(sum)
}

/// The loft through `sections`, made `how`, held to the rails of `guides` within `tolerance`
/// (the [module](self)'s loop).
///
/// The work per round is the skin through every wire and one [`span_bound`] per rail and
/// span; the rounds at most double the wires until [`MAX_WIRES`].
///
/// # Errors
///
/// [`MakeError::Loft`] with a [`LoftError`]: [`loft`](super::loft)'s; refused for a
/// `tolerance` below the document's resolution, a guide that gives a node per rail short or
/// outside the rail's or the skin's domain, or a station of another form than the skin's
/// rows; [`LoftError::Unbounded`] for a span with no bound at the wire cap; the guides' own.
pub fn loft_guided(
    sections: &[Section],
    how: &Loft,
    guides: &dyn Guides,
    tolerance: Accuracy,
    cx: &mut Cx<'_>,
) -> Result<Made<LoftFaces>, MakeError> {
    let mark = cx.scratch.owed_mark();
    let mut budget = cx.budget();
    let made = loft_guided_within(sections, how, guides, tolerance, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    crate::owing(made, cx, mark)
}

/// [`loft_guided`] under the caller's `budget`.
#[allow(clippy::too_many_arguments)]
fn loft_guided_within(
    sections: &[Section],
    how: &Loft,
    guides: &dyn Guides,
    tolerance: Accuracy,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<LoftFaces>, MakeError> {
    let doc = cx.doc;
    let stop = cx.stop;
    super::leave::plain_only(how.ends)?;
    super::build::no_corners(how)?;
    check_tolerance(tolerance, *doc)?;
    let plan = Plan::new(sections, how, *doc, budget, stop)?;
    plan.owe(cx);
    guided(&plan, guides, tolerance, cx, budget)
}

/// Refuses a `tolerance` below the document's resolution.
pub(super) fn check_tolerance(tolerance: Accuracy, doc: Document) -> Result<(), LoftError> {
    let tol = tolerance.length().mm();
    if tol.is_nan() || tol < doc.resolution().zone().mm() {
        return Err(LoftError::Refused(LoftRefusal::Tolerance { value: tol }));
    }
    Ok(())
}

/// The loft of `plan` held to `guides` ([`loft_guided`] past its checks).
pub(super) fn guided(
    plan: &Plan,
    guides: &dyn Guides,
    tolerance: Accuracy,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<LoftFaces>, MakeError> {
    let stop = cx.stop;
    let count = plan.v.len();
    let mut start = Vec::with_capacity(count);
    for (k, &v) in plan.v.iter().enumerate() {
        let curve = plan
            .curves
            .curve(k)
            .ok_or(LoftError::Defect(LoftDefect::Matching))?;
        let place = if k + 1 == count {
            (k.saturating_sub(1), 1.0)
        } else {
            (k, 0.0)
        };
        start.push(Start { curve, place, v });
    }
    let skin =
        |wires: &CompatibleCurves<3>, v: &[f64], corners: &[usize]| plan.skin(wires, v, corners);
    let done = rounds(
        start,
        plan.walls() as f64,
        guides,
        tolerance,
        &skin,
        plan.ends.iter().all(LoftEnd::is_free),
        budget,
        stop,
    )?;
    // The skin's flat walls are their planes, as a section loft's (the pin's railed skin goes
    // through `create_skin_primitive`, which runs `flat_walls_as_planes`, WR-782): a side a
    // rail keeps in its plane ([`rails`](super::rails)) is that plane.
    let zone = cx.doc.resolution().zone().mm();
    passes(&done.skinned.surface, zone, budget, stop)?;
    let (body, faces) =
        plan.body_cut(cx, &done.skinned.surface, Flat::Solid(zone), &done.corners)?;
    if let Some(owed) = faces.cuts.owed {
        cx.scratch.owe(owed, None);
    }
    Ok(Made {
        body,
        faces: LoftFaces {
            start: faces.start,
            end: faces.end,
            walls: faces.walls,
            collapsed: faces.collapsed,
            sources: faces.cuts.sources(&plan.sources),
            certificate: LoftCertificate {
                through: done.skinned.through,
                wires: done.wires,
                spans: done.spans,
                held: done.held,
                limited: None,
            },
            warnings: plan.warnings.clone(),
        },
    })
}

/// A first wire of the loop: wire `k` is [`WireAt::Section`]`(k)`.
pub(super) struct Start {
    pub(super) curve: NurbsCurve<3>,
    /// The span and share it is at, the last at its span's end.
    pub(super) place: (usize, f64),
    pub(super) v: f64,
}

/// What the loop ends with.
pub(super) struct Rounds {
    /// The last skin.
    pub(super) skinned: Skinned<3>,
    /// The wires it is through.
    pub(super) wires: usize,
    /// The sections' parameters on it.
    pub(super) sections: Vec<f64>,
    /// The parameters of the sections it turns a corner at (the [module](self), "A rail that turns
    /// a corner at a section").
    pub(super) corners: Vec<f64>,
    /// Every rail's bound on every span of it.
    pub(super) spans: Vec<RailSpan>,
    /// The guides' rails held through a section's point ([`Guides::held`]).
    pub(super) held: Vec<RailHeld>,
}

/// How a round skins its wires at their parameters, with a corner at each of the wires given last.
pub(super) type SkinOf<'a> =
    dyn Fn(&CompatibleCurves<3>, &[f64], &[usize]) -> Result<Skinned<3>, LoftError> + 'a;

/// The [module](self)'s loop from the wires `start` (on `u` in `[0, n]`), each round's skin
/// made by `skin`, which can turn a corner at a wire if `creases`.
#[allow(clippy::too_many_arguments)] // the wires, what they are held to and the run's
pub(super) fn rounds(
    start: Vec<Start>,
    n: f64,
    guides: &dyn Guides,
    tolerance: Accuracy,
    skin: &SkinOf<'_>,
    creases: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Rounds, LoftError> {
    let tol = tolerance.length().mm();
    let rails = guides.rails();
    let mut wires: Vec<Held> = Vec::with_capacity(start.len());
    for (k, s) in start.into_iter().enumerate() {
        let nodes = checked(guides, rails, &s.curve, WireAt::Section(k), k, n)?;
        wires.push(Held {
            curve: s.curve,
            place: s.place,
            v: s.v,
            nodes,
        });
    }
    let turned = if creases {
        let met = |rail: usize, k: usize| Some(wires.get(k)?.nodes.get(rail)?.t);
        turned_sections(rails, wires.len(), met, tol)?
    } else {
        Vec::new()
    };
    let mut ways: Option<Ways> = None;
    loop {
        let curves: Vec<NurbsCurve<3>> = wires.iter().map(|w| w.curve.clone()).collect();
        let compatible = CompatibleCurves::from_curves(&curves)?;
        let v: Vec<f64> = wires.iter().map(|w| w.v).collect();
        let corners: Vec<usize> = (1..wires.len().saturating_sub(1))
            .filter(|&i| {
                wires
                    .get(i)
                    .is_some_and(|w| w.place.1 == 0.0 && turned.contains(&w.place.0))
            })
            .collect();
        let skinned = skin(&compatible, &v, &corners)?;
        let spans = certify(&skinned.surface, rails, &wires, n, tolerance, budget, stop)?;
        let mut failing: Vec<usize> = spans
            .iter()
            .filter(|s| !within(s.bound, tol))
            .map(|s| s.wires[0])
            .collect();
        failing.dedup();
        beside_corners(&mut failing, rails, &wires, &corners, tol)?;
        if !failing.is_empty() && wires.len() >= MAX_WIRES {
            return Err(past_cap(&spans, tol, wires.len()));
        }
        if failing.is_empty() {
            return Ok(Rounds {
                skinned,
                wires: wires.len(),
                sections: wires
                    .iter()
                    .filter(|w| w.place.1 == 0.0 || w.place.1 == 1.0)
                    .map(|w| w.v)
                    .collect(),
                corners: corners
                    .iter()
                    .filter_map(|&i| wires.get(i).map(|w| w.v))
                    .collect(),
                spans,
                held: guides.held(),
            });
        }
        failing.truncate(MAX_WIRES - wires.len());
        let first = wires.iter().all(|w| w.place.1 == 0.0 || w.place.1 == 1.0);
        if first {
            ways = Ways::new(rails, &wires)?;
        }
        let mut added = Vec::with_capacity(failing.len());
        for &i in &failing {
            let (Some(a), Some(b)) = (wires.get(i), wires.get(i + 1)) else {
                return Err(LoftError::Defect(LoftDefect::Matching));
            };
            let span = a.place.0;
            let f_end = if b.place.0 == span { b.place.1 } else { 1.0 };
            let f = (a.place.1 + f_end) / 2.0;
            let v = (a.v + b.v) / 2.0;
            let row = skinned.surface.iso(ParamAxis::V, v)?;
            let curve = guides.station(span, f, &row)?;
            let wire = i + 1 + added.len();
            if curve.degree() != row.degree() || curve.knots() != row.knots() {
                return Err(LoftError::Refused(LoftRefusal::Guide { wire }));
            }
            let at = WireAt::Station { span, f };
            let nodes = checked(guides, rails, &curve, at, wire, n)?;
            // On the first round the sections still are at the plain loft's parameters, which a
            // station's row is read at; they move to the rails' below.
            let v = match &ways {
                Some(ways) => ways.station(rails, span, &nodes)?,
                None => v,
            };
            added.push(Held {
                curve,
                place: (span, f),
                v,
                nodes,
            });
        }
        if first && let Some(ways) = &ways {
            for (k, w) in wires.iter_mut().enumerate() {
                w.v = ways.section(k);
            }
        }
        wires.extend(added);
        let place = |w: &Held| w.place;
        wires.sort_by(|x, y| (place(x).0.cmp(&place(y).0)).then(place(x).1.total_cmp(&place(y).1)));
        // A station no way past the wire before it along the rails (they run back between two
        // sections, or stand still).
        if let Some(k) = wires
            .windows(2)
            .position(|w| !matches!(w, [a, b] if a.v < b.v))
        {
            return Err(LoftError::Refused(LoftRefusal::Guide { wire: k + 1 }));
        }
    }
}

/// The refusal of a loop at [`MAX_WIRES`] `wires` with a span of `spans` still not proved
/// within `tol` (the pin's `skin_and_certify`): [`LoftError::Unbounded`] for the first span
/// with no bound at all, else [`LoftRefusal::RailPastStationCap`] with the rail and the
/// largest bound the last skin proved.
fn past_cap(spans: &[RailSpan], tol: f64, wires: usize) -> LoftError {
    let (mut rail, mut reached) = (0, 0.0_f64);
    for s in spans {
        match s.bound {
            SpanBound::Bounded(x) if x.mm() > reached => (rail, reached) = (s.rail, x.mm()),
            SpanBound::Bounded(_) => {}
            SpanBound::Unbounded => {
                return LoftError::Unbounded {
                    rail: s.rail,
                    span: s.wires[0],
                };
            }
        }
    }
    LoftError::Refused(LoftRefusal::RailPastStationCap {
        rail,
        asked: tol,
        reached,
        wires,
    })
}

/// Whether `bound` is proved within `tol`.
fn within(bound: SpanBound, tol: f64) -> bool {
    matches!(bound, SpanBound::Bounded(x) if x.mm() <= tol)
}

/// The guide's nodes on a wire, one per rail, each inside its rail's domain and `u` in
/// `[0, n]`.
fn checked(
    guides: &dyn Guides,
    rails: &[NurbsCurve<3>],
    curve: &NurbsCurve<3>,
    at: WireAt,
    wire: usize,
    n: f64,
) -> Result<Vec<RailNode>, LoftError> {
    let nodes = guides.nodes(&Wire { curve, at })?;
    if nodes.len() != rails.len() {
        return Err(LoftError::Refused(LoftRefusal::Guide { wire }));
    }
    for (rail, (node, r)) in nodes.iter().zip(rails).enumerate() {
        let d = r.domain();
        if !(d.min() <= node.t && node.t <= d.max() && 0.0 <= node.u && node.u <= n) {
            return Err(LoftError::Refused(LoftRefusal::Node { rail, wire }));
        }
    }
    Ok(nodes)
}

/// The `u` of the edge of the walls that `rail` runs along between two neighbouring wires, its
/// `nodes` on them, if it does (the [module](self), "A rail along an edge"): an edge both nodes
/// are on within `tol`, on wires over `[0, n]`.
// perf: per span and rail, one point of a wire per edge of the skin it might be on, and up to four
// tangents where the edge is no end of a wall.
fn edge_beside(
    wires: [&Held; 2],
    rail: &NurbsCurve<3>,
    nodes: [Node; 2],
    n: f64,
    tol: f64,
) -> Result<Option<f64>, LoftError> {
    let mut at = [Point3::ORIGIN; 2];
    for (p, node) in at.iter_mut().zip(&nodes) {
        *p = Point3::from_array(rail.point(node.t, Approach::Above)?);
    }
    let point = |c: &NurbsCurve<3>, u: f64| -> Result<Point3, LoftError> {
        Ok(Point3::from_array(c.point(u, Approach::Above)?))
    };
    let mut closed = true;
    for w in wires {
        closed &= point(&w.curve, 0.0)?.distance(point(&w.curve, n)?) <= tol;
    }
    let mut best: Option<(f64, f64)> = None;
    let knots = wires[0].curve.knot_vector();
    for (u, m) in knots.breakpoints() {
        if m < wires[0].curve.degree() {
            continue;
        }
        let mut far = 0.0_f64;
        for (w, p) in wires.iter().zip(&at) {
            far = far.max(point(&w.curve, u)?.distance(*p));
        }
        if far <= tol && best.is_none_or(|(_, d)| far < d) {
            best = Some((u, far));
        }
    }
    let Some((u, _)) = best else {
        return Ok(None);
    };
    let end = u == 0.0 || u == n;
    if (end && !closed) || (n > 1.0 && u.fract() == 0.0) {
        return Ok(Some(u));
    }
    for w in wires {
        let (below, above) = if end { (n, 0.0) } else { (u, u) };
        let [_, below] = w.curve.derivs::<2>(below, Approach::Below)?;
        let [_, above] = w.curve.derivs::<2>(above, Approach::Above)?;
        if turn(below, above) > CORNER {
            return Ok(Some(u));
        }
    }
    Ok(None)
}

/// Every rail's bound on every span between neighbouring wires of `skin`, the wires over
/// `[0, n]`.
#[allow(clippy::too_many_arguments)] // the skin, what it is held to and the run's
fn certify(
    skin: &NurbsSurface<3>,
    rails: &[NurbsCurve<3>],
    wires: &[Held],
    n: f64,
    tol: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<RailSpan>, LoftError> {
    let dom = skin.domain();
    let mut out = Vec::with_capacity(rails.len() * wires.len());
    for (i, pair) in wires.windows(2).enumerate() {
        let [a, b] = pair else { continue };
        let piece = Extent2d::from_bounds(dom.x_min(), a.v, dom.x_max(), b.v)
            .ok_or(LoftError::Defect(LoftDefect::Matching))?;
        let span = skin.restrict(&piece)?;
        for (rail, r) in rails.iter().enumerate() {
            let (Some(na), Some(nb)) = (a.nodes.get(rail), b.nodes.get(rail)) else {
                return Err(LoftError::Defect(LoftDefect::Matching));
            };
            let nodes = [
                Node {
                    t: na.t,
                    uv: Point2::new(na.u, a.v),
                },
                Node {
                    t: nb.t,
                    uv: Point2::new(nb.u, b.v),
                },
            ];
            let bound = match edge_beside([a, b], r, nodes, n, tol.length().mm())? {
                Some(u) => {
                    let on = nodes.map(|x| Node {
                        uv: Point2::new(u, x.uv.y),
                        ..x
                    });
                    line_bound(&span, r, on[0], on[1], tol, budget, stop)?
                }
                None => span_bound(&span, r, nodes[0], nodes[1], tol, budget, stop)?,
            };
            out.push(RailSpan {
                rail,
                wires: [i, i + 1],
                nodes,
                bound,
            });
        }
    }
    Ok(out)
}
