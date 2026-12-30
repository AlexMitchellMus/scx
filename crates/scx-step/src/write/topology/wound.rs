// Written for solidcorex. Apache-2.0.
//! Faces that wind round their surface, cut for the file.
//!
//! A thread leaves its cylinder one face whose loop runs over as many periods as the thread has
//! turns. The body holds it so: a use's pcurve goes on past the period. A file without pcurves
//! says of such a loop only where its edges lie in space, and a reader has to find the turns
//! again. One that puts every edge back within one period finds loops that cross themselves
//! (a volume 3.6 % short, #2462). So such a face is written in pieces, each less than one turn
//! of the surface wide. **The body is not changed**, and a body without such a face is written
//! as before, byte for byte.
//!
//! **Which faces.** One with a loop wider than the period, both as it is written and with the
//! seam left out. With the seam alone a hole across it would count, without it a rim that goes
//! round once and overhangs. A face of exactly one turn lies in one period and is not cut,
//! but on a ball, whose file has no seam and gets one from the reader.
//!
//! **Where.** Along two lines of the surface half a period apart. One line would do for the
//! width, but a piece would then lie a whole turn wide between the line and itself, use one
//! edge twice, and leave its points on that edge two angles to be read at. The lines stand in
//! the middle of the widest gap that the loops' vertices, their turning points and the edges
//! that run along such a line leave (modulo the half period), the first of the widest: the
//! same lines each time the body is written. The gap is one of the parameter, so the lines are then
//! measured in space, as the file has them: the face is not cut ([`Uncut::NoClearLine`]) where a
//! vertex or a turning stretch is within the file's uncertainty of one, or where a line may be
//! farther than that from the surface as it is written or is from a vertex put on it. That is a
//! bound over the whole of each stretch, not a look at some points of it: of a line or a circle in exact
//! arithmetic from two or three points ([`line`]), of a spline from the poles of the net, with what the
//! nets of the pieces lose when their seam is moved ([`loss`]).
//!
//! **The cuts.** Every edge a line crosses is written in parts, the same curve between new
//! vertices on it, and by the same parts for both of its faces. Crossings are proved single by
//! enclosures of the pcurve's derivative. Along a line they enter and leave the face by turns, or
//! the face is not cut ([`Uncut::Undecided`]). A new vertex is the point of the edge's own curve in
//! the numbers there are, so it is on neither the edge nor the line but near both. How far it is from each,
//! as they are written, is enclosed ([`written`]) and has to be within the file's uncertainty. The most
//! of these bounds is its accuracy, listed where past the resolution.
//!
//! **What stays.** A loop that is a point stays where it is a pole the cuts end at; with any other
//! the face is not cut, and neither is one whose seam has a vertex that something else uses.
//! Records kept from a file that was read name one item, so neither a face nor an edge they are on is
//! ever written in parts ([`Uncut::Retained`]).
//!
//! **The work.** All of it is paid from the write's budget before it is done, and looks at the stop. The
//! cuts are optional: when the budget is spent the faces left stay whole
//! ([`Uncut::Exhausted`]).
//!
//! A ring cut round its axis alone leaves pieces that still go round its tube: they are cut again
//! along lines of the other direction.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc as Shared;

use scx_brep::{Brep, EdgeId, EdgeShape, Face, FaceId, Fin, Use, UseGeom, VertexId};
use scx_curve::{Curve, Curve2};
use scx_mass::MassError;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

use self::line::{CutLine, middle, reach};
use self::written::Written;
use super::super::error::BodyCause;
use super::{Fault, Named, point, spindle};

mod line;
mod loss;
mod written;

/// Halvings of an edge before a stretch of it counts as one that turns along the cut.
const HALVINGS: u32 = 40;
/// A stretch that turns is halved until it is this part of a period wide.
const FINE: f64 = 1.0 / 1024.0;
/// The lines a face is cut along in one direction.
const LINES: usize = 2;
/// The pieces an edge that turns along a cut is looked at in, at most, to tell it is clear of the
/// cut: one that needs more runs beside it for thousands of times their distance.
const BESIDE: u32 = 1 << 12;

/// The knot spans one enclosure goes over, at most, and the entries the passes of this module take
/// between two looks at the stop. A call that goes through a whole net or curve elsewhere (a knot
/// inserted, the poles as they are written) is paid for before it, and ends before the next look.
const BLOCK: u64 = 1 << 8;

/// Why a face that winds round its surface is written whole.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Uncut {
    /// The part's PMI, an identifier, a net or a mesh's link is on the face's seam, which the pieces do not
    /// have.
    SeamNamed,
    /// The lines to cut along are not clear of the face's vertices and of the places where its edges
    /// turn by the file's uncertainty, do not meet the edges they cross within it, or may be farther than
    /// it from the surface as it is written, or a new vertex may be from the edge it is put on.
    NoClearLine,
    /// A record kept from a file that was read ([`KeptNets`](super::super::KeptNets)) is on the face, or
    /// on an edge that would be cut, or a mesh is linked to such an edge. Each names one item, and the
    /// pieces are several.
    Retained,
    /// Where the lines cross the face's edges is not proved, the surface's seam cannot be moved
    /// to a line, or the pieces would lose a point the face has inside it.
    Undecided,
    /// The budget ran out while the cuts were looked for.
    Exhausted,
}

/// A curve that has cuts on it: an edge of the body, or a stretch of a cut line of a face.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(super) enum Source {
    Edge(EdgeId),
    Stretch(FaceId, usize),
}

/// A new vertex and a bound of its distance from the edge and the lines it ends, as they are written,
/// mm.
#[derive(Clone, Copy, Debug)]
pub(super) struct Node {
    pub at: Point3,
    pub off: f64,
}

/// An end of a stretch.
#[derive(Clone, Copy, Debug)]
pub(super) enum End {
    Node(usize),
    Vertex(VertexId),
}

/// A part of a cut line inside the face, the way the line's curve runs.
#[derive(Clone, Debug)]
pub(super) struct Stretch {
    /// The curve, by its index in [`Cut::lines`].
    pub line: usize,
    pub ends: [End; 2],
}

/// A run along a loop of a piece, along its source or against it. `nodes` are the new vertices it
/// lies between, the lower parameter's first; `None` for the source's own end.
#[derive(Clone, Copy, Debug)]
pub(super) struct Run {
    pub source: Source,
    pub fin: Option<Fin>,
    pub along: bool,
    pub nodes: [Option<usize>; 2],
}

/// How one face is cut.
#[derive(Debug)]
pub(super) struct Cut {
    pub lines: Vec<Curve>,
    pub stretches: Vec<Stretch>,
    /// The pieces' loops about the natural normal, each piece's outer loop first.
    pub pieces: Vec<Vec<Vec<Run>>>,
    /// Which side of the lines each piece is on.
    pub sides: Vec<usize>,
    /// A closed net for the pieces of each side, its seam moved to the middle of the other side, so
    /// that no edge of a piece ends on it.
    pub nets: Option<[Surface; LINES]>,
}

/// The cuts of a body.
#[derive(Debug, Default)]
pub(super) struct Cuts {
    pub nodes: Vec<Node>,
    /// The new vertices on each curve, in the order of its parameter.
    pub splits: BTreeMap<Source, Vec<(f64, usize)>>,
    pub faces: BTreeMap<FaceId, Cut>,
    /// Where on its curve each new vertex is, by its index in [`Self::splits`].
    pub places: BTreeMap<(Source, usize), usize>,
    pub uncut: BTreeMap<FaceId, Uncut>,
}

/// The new vertices on the curves by [`place`], each with its parameter.
type Splits = BTreeMap<Source, BTreeMap<i64, (f64, usize)>>;

/// A number for `t` that orders as it does.
fn place(t: f64) -> i64 {
    // the bits of a negative number grow the other way; `+ 0.0` makes the two zeros one
    let bits = (t + 0.0).to_bits().cast_signed();
    bits ^ (bits >> 63).cast_unsigned().wrapping_shr(1).cast_signed()
}

/// The places on `on` next to `t`, the one at it or before it first.
fn beside(on: &BTreeMap<i64, (f64, usize)>, t: f64) -> [Option<(f64, usize)>; 2] {
    let at = place(t);
    let after = (core::ops::Bound::Excluded(at), core::ops::Bound::Unbounded);
    [
        on.range(..=at).next_back().map(|x| *x.1),
        on.range(after).next().map(|x| *x.1),
    ]
}

/// Why the search for a face's cuts ended early.
enum Ended {
    Uncut(Uncut),
    Stopped,
}

impl From<Uncut> for Ended {
    fn from(u: Uncut) -> Self {
        Self::Uncut(u)
    }
}

type Look<T> = Result<T, Ended>;

const UNDECIDED: Ended = Ended::Uncut(Uncut::Undecided);

/// What pays for the search.
struct Work<'w> {
    budget: &'w mut Budget,
    stop: &'w Stop,
}

impl Work<'_> {
    /// Pays for `n` units before they are done. What does not fit is not taken: the rest is there for
    /// what the write cannot do without.
    fn pay(&mut self, n: u64) -> Look<()> {
        self.stop.check().map_err(|_| Ended::Stopped)?;
        if n > self.budget.remaining() {
            return Err(Uncut::Exhausted.into());
        }
        self.budget.charge(n).map_err(|_| Uncut::Exhausted.into())
    }

    fn step(&mut self) -> Look<()> {
        self.pay(1)
    }

    /// Looks at the stop at each [`BLOCK`]th of the entries `k` of a pass that is paid for.
    fn poll(&self, k: usize) -> Look<()> {
        if (k as u64).is_multiple_of(BLOCK) {
            self.stop.check().map_err(|_| Ended::Stopped)?;
        }
        Ok(())
    }
}

/// The knots of `all` in `[a, b]`, and one: what an enclosure over it goes through.
fn knots_in(all: &[f64], a: f64, b: f64) -> u64 {
    let below = |x: f64| all.partition_point(|k| *k < x);
    1 + below(b).saturating_sub(below(a)) as u64
}

fn spans(c: &Curve, a: f64, b: f64) -> u64 {
    match c {
        Curve::Nurbs(n) => knots_in(n.knots(), a, b),
        _ => 1,
    }
}

fn spans2(c: &Curve2, a: f64, b: f64) -> u64 {
    match c {
        Curve2::Nurbs(n) => knots_in(n.knots(), a, b),
        // read from the curve in space
        Curve2::OnChart(c) => c.spans_over(a, b) as u64,
        _ => 1,
    }
}

/// Encloses a curve over `[a, b]`: in halves of halves where it has more than [`BLOCK`] spans there.
fn in_blocks<B>(
    [a, b]: [f64; 2],
    spans: impl Fn(f64, f64) -> u64,
    over: impl Fn(f64, f64) -> B,
    hull: impl Fn(B, B) -> B,
    work: &mut Work<'_>,
) -> Look<B> {
    let mut left = vec![[a, b]];
    let mut out: Option<B> = None;
    while let Some([a, b]) = left.pop() {
        let (n, mid) = (spans(a, b), 0.5 * (a + b));
        if n > BLOCK && a < mid && mid < b {
            work.step()?;
            left.extend([[mid, b], [a, mid]]);
            continue;
        }
        work.pay(n)?;
        let here = over(a, b);
        out = Some(match out {
            Some(all) => hull(all, here),
            None => here,
        });
    }
    out.ok_or(UNDECIDED)
}

fn enclosed(c: &Curve, a: f64, b: f64, work: &mut Work<'_>) -> Look<Point3<Ivl>> {
    let hull =
        |p: Point3<Ivl>, q: Point3<Ivl>| Point3::new(p.x.hull(q.x), p.y.hull(q.y), p.z.hull(q.z));
    in_blocks(
        [a, b],
        |a, b| spans(c, a, b),
        |a, b| c.enclose_over(a, b),
        hull,
        work,
    )
}

fn enclosed2(c: &Curve2, a: f64, b: f64, work: &mut Work<'_>) -> Look<Point2<Ivl>> {
    let hull = |p: Point2<Ivl>, q: Point2<Ivl>| Point2::new(p.x.hull(q.x), p.y.hull(q.y));
    in_blocks(
        [a, b],
        |a, b| spans2(c, a, b),
        |a, b| c.enclose_over(a, b),
        hull,
        work,
    )
}

/// The image of an arc in the face's uv.
#[derive(Clone, Copy)]
enum Image<'b> {
    Pcurve(&'b Curve2),
    /// A cut line: `at` in the parameter `axis`, the other one the arc's own.
    Line {
        axis: ParamAxis,
        at: f64,
    },
}

/// A run of a loop while it is cut: its image is `image` moved by `lift`.
#[derive(Clone, Copy)]
struct Arc<'b> {
    source: Source,
    fin: Option<Fin>,
    along: bool,
    lo: f64,
    hi: f64,
    /// The new vertices at `lo` and `hi`.
    nodes: [Option<usize>; 2],
    image: Image<'b>,
    /// The edge's own curve.
    curve: Option<&'b Curve>,
    lift: [f64; 2],
}

/// A stretch of an arc in one coordinate: from `t[0]` to `t[1]` it goes from `x[0]` to `x[1]`,
/// always on, or where not `clear`, stays between them and may turn.
#[derive(Clone, Copy)]
struct Way {
    t: [f64; 2],
    x: [f64; 2],
    clear: bool,
}

/// A crossing of an arc with a line, met along the arc.
#[derive(Clone, Copy)]
struct Crossing {
    /// The arc, and the line's index.
    arc: usize,
    line: usize,
    t: f64,
    /// Along the line.
    b: f64,
    /// Whether the loop crosses towards the greater coordinate.
    up: bool,
}

/// The one of `pair`, by `u` and `v`, that is `axis`'s.
fn of_axis<T>([u, v]: [T; 2], axis: ParamAxis) -> T {
    match axis {
        ParamAxis::U => u,
        ParamAxis::V => v,
    }
}

/// `a` in the parameter `axis` and `b` in the other, by `u` and `v`.
const fn pair(axis: ParamAxis, a: f64, b: f64) -> [f64; 2] {
    match axis {
        ParamAxis::U => [a, b],
        ParamAxis::V => [b, a],
    }
}

const fn other(axis: ParamAxis) -> ParamAxis {
    match axis {
        ParamAxis::U => ParamAxis::V,
        ParamAxis::V => ParamAxis::U,
    }
}

impl Arc<'_> {
    fn uv(&self, t: f64) -> [f64; 2] {
        let [u, v] = match self.image {
            Image::Pcurve(c) => {
                let p = c.point(t);
                [p.x, p.y]
            }
            Image::Line { axis, at } => pair(axis, at, t),
        };
        [u + self.lift[0], v + self.lift[1]]
    }

    fn x(&self, axis: ParamAxis, t: f64) -> f64 {
        of_axis(self.uv(t), axis)
    }

    const fn ends(&self) -> [f64; 2] {
        if self.along {
            [self.lo, self.hi]
        } else {
            [self.hi, self.lo]
        }
    }

    /// Between which values the coordinate stays over `t`.
    fn over(&self, axis: ParamAxis, [a, b]: [f64; 2], work: &mut Work<'_>) -> Look<[f64; 2]> {
        let Image::Pcurve(c) = self.image else {
            work.step()?;
            return Ok([a, b].map(|t| self.x(axis, t)));
        };
        let at = enclosed2(c, a, b, work)?;
        let at = match axis {
            ParamAxis::U => at.x,
            ParamAxis::V => at.y,
        };
        Ok([at.lo, at.hi].map(|x| x + of_axis(self.lift, axis)))
    }

    /// The arc in stretches that go one way in `axis`, in the order of its parameter, each
    /// proved to by the enclosure of the derivative over it, and those that may turn.
    fn ways(&self, axis: ParamAxis, period: f64, work: &mut Work<'_>) -> Look<Vec<Way>> {
        let c = match self.image {
            Image::Pcurve(c) => c,
            Image::Line { axis: held, .. } => {
                let x = [self.lo, self.hi].map(|t| self.x(axis, t));
                return Ok(vec![Way {
                    t: [self.lo, self.hi],
                    x,
                    clear: held != axis,
                }]);
            }
        };
        let mut out: Vec<Way> = Vec::new();
        // A long edge starts in pieces of about a quarter turn: an enclosure goes over every span
        // in its range, and one over several turns decides nothing.
        let turns = (self.x(axis, self.hi) - self.x(axis, self.lo)).abs() / period;
        let n = if turns.is_finite() {
            (4.0 * turns).ceil().clamp(1.0, 1e6) as u32
        } else {
            1
        };
        let end = |k: u32| match k {
            0 => self.lo,
            k if k == n => self.hi,
            k => self.lo + (self.hi - self.lo) * (f64::from(k) / f64::from(n)),
        };
        let mut quarters = (0..n).map(|k| ([end(k), end(k + 1)], 0_u32));
        let mut left: Vec<([f64; 2], u32)> = Vec::new();
        // perf: a few enclosures of the pcurve for each quarter turn of an edge, on the faces at
        // least a period wide only
        while let Some(([a, b], depth)) = left.pop().or_else(|| quarters.next()) {
            let (spans, mid) = (spans2(c, a, b), 0.5 * (a + b));
            if spans > BLOCK && a < mid && mid < b {
                work.step()?;
                left.push(([mid, b], depth + 1));
                left.push(([a, mid], depth + 1));
                continue;
            }
            work.pay(spans)?;
            let jet = c.enclose_jet_over(a, b);
            let (at, rate) = match axis {
                ParamAxis::U => (jet.point.x, jet.d[0].x),
                ParamAxis::V => (jet.point.y, jet.d[0].y),
            };
            let ends = [self.x(axis, a), self.x(axis, b)];
            if rate.lo > 0.0 || rate.hi < 0.0 {
                out.push(Way {
                    t: [a, b],
                    x: ends,
                    clear: true,
                });
                continue;
            }
            let whole = at.hi - at.lo;
            if whole <= FINE * period || depth >= HALVINGS || mid <= a || mid >= b {
                if whole.is_nan() || whole > period {
                    return Err(UNDECIDED);
                }
                let lift = of_axis(self.lift, axis);
                out.push(Way {
                    t: [a, b],
                    x: [at.lo + lift, at.hi + lift],
                    clear: false,
                });
                continue;
            }
            left.push(([mid, b], depth + 1));
            left.push(([a, mid], depth + 1));
        }
        Ok(out)
    }
}

/// The parameter in `t` at which the arc's coordinate, which goes one way there, is `value`.
fn root(arc: &Arc<'_>, axis: ParamAxis, way: &Way, value: f64) -> f64 {
    let [mut a, mut b] = way.t;
    let rises = way.x[1] > way.x[0];
    loop {
        let m = 0.5 * (a + b);
        if m <= a || m >= b {
            return m;
        }
        if (arc.x(axis, m) < value) == rises {
            a = m;
        } else {
            b = m;
        }
    }
}

/// Where `arcs` cross the lines at `at` of `axis` (each with its images a `period` apart, where
/// there is one), in the order each arc's loop meets them. A line in a stretch that may turn is
/// not decided.
fn crossings<'x, 'b: 'x>(
    arcs: impl IntoIterator<Item = (&'x Arc<'b>, &'x [Way])>,
    axis: ParamAxis,
    at: &[f64],
    period: Option<f64>,
    work: &mut Work<'_>,
) -> Look<Vec<Crossing>> {
    let mut out = Vec::new();
    for (i, (arc, ways)) in arcs.into_iter().enumerate() {
        work.pay(1 + ways.len() as u64)?;
        let first = out.len();
        for way in ways {
            let (lo, hi) = (way.x[0].min(way.x[1]), way.x[0].max(way.x[1]));
            let mut on: Vec<Crossing> = Vec::new();
            for (line, &x) in at.iter().enumerate() {
                let mut k = period.map_or(0.0, |p| ((lo - x) / p).ceil());
                let mut image = period.map_or(x, |p| x + k * p);
                while image <= hi {
                    if image >= lo {
                        work.step()?;
                        if !way.clear {
                            return Err(UNDECIDED);
                        }
                        // an image on the end two stretches share is the lower one's
                        if image > lo || lo == hi {
                            let t = root(arc, axis, way, image);
                            on.push(Crossing {
                                arc: i,
                                line,
                                t,
                                b: arc.x(other(axis), t),
                                up: (way.x[1] > way.x[0]) == arc.along,
                            });
                        }
                    }
                    let Some(p) = period else { break };
                    k += 1.0;
                    let next = x + k * p;
                    // so far out that a period is less than two numbers are apart
                    if next.is_nan() || next <= image {
                        return Err(UNDECIDED);
                    }
                    image = next;
                }
            }
            on.sort_by(|a, b| a.t.total_cmp(&b.t));
            out.extend(on);
        }
        if !arc.along
            && let Some(own) = out.get_mut(first..)
        {
            own.reverse();
        }
    }
    Ok(out)
}

/// Each arc with its ways.
fn with_ways<'x, 'b>(
    arcs: &'x [Arc<'b>],
    ways: &'x [Vec<Way>],
) -> impl Iterator<Item = (&'x Arc<'b>, &'x [Way])> {
    arcs.iter().zip(ways.iter().map(Vec::as_slice))
}

/// The middle of the widest part of the circle of length `round` that none of `held` covers, and
/// the part's width; the first of the widest.
fn widest(held: impl Iterator<Item = [f64; 2]>, round: f64) -> Option<(f64, f64)> {
    let mut on: Vec<[f64; 2]> = Vec::new();
    for [lo, hi] in held {
        let width = hi - lo;
        if width.is_nan() || width >= round {
            return None;
        }
        let lo = lo.rem_euclid(round);
        on.push([lo, lo + width]);
        // the part past the start of the circle
        if lo + width > round {
            on.push([0.0, lo + width - round]);
        }
    }
    on.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let (first, mut end) = on.first().map(|f| (f[0], f[1]))?;
    let mut best = (0.0, 0.0);
    let closing = [first + round, first + round];
    for [lo, hi] in on.into_iter().skip(1).chain([closing]) {
        // two gaps of one width up to rounding are one width: the first is taken
        if lo - end > best.1 * (1.0 + 1e-9) + 1e-12 * round {
            best = (0.5 * (lo + end), lo - end);
        }
        end = end.max(hi);
    }
    (best.1 > 0.0).then_some((best.0.rem_euclid(round), best.1))
}

/// A loop of a face or of a part of it.
struct Ring<'b> {
    arcs: Vec<Arc<'b>>,
    /// The part of the face it bounds, by the lines on its two sides, and whether a line of either
    /// direction cuts it.
    part: usize,
    cut: bool,
}

/// How a loop lies in one coordinate.
struct Lie {
    /// By how much it is wider than the period.
    past: f64,
    near: f64,
    /// Whether it goes round.
    round: bool,
}

struct Search<'b, 'w> {
    body: &'b Brep,
    face: Face<'b>,
    periods: [Option<f64>; 2],
    uncertainty: f64,
    named: &'b Named,
    work: Work<'w>,
    lines: Vec<CutLine>,
    stretches: Vec<Stretch>,
    /// Between which values of the other parameter each stretch runs.
    laid: Vec<[f64; 2]>,
    nodes: Vec<Node>,
    splits: Splits,
    /// The poles the face holds, the lower one first.
    poles: [Option<End>; 2],
}

/// The cuts of every face of `b` that winds round its surface. `named` has the edges something in
/// the file refers to.
pub(super) fn cuts(
    b: &Brep,
    named: &Named,
    uncertainty: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Cuts, Fault> {
    let mut out = Cuts::default();
    let mut splits = Splits::new();
    for face in b.faces() {
        let mut work = Work {
            budget: &mut *budget,
            stop,
        };
        match cut(
            b,
            face,
            named,
            uncertainty,
            &mut out,
            &mut splits,
            &mut work,
        ) {
            Ok(()) => {}
            Err(Ended::Uncut(why)) => {
                out.uncut.insert(face.id(), why);
            }
            Err(Ended::Stopped) => {
                return Err(cancelled());
            }
        }
    }
    let work = Work { budget, stop };
    let mut done = 0_usize;
    for (source, on) in splits {
        let mut own = Vec::with_capacity(on.len());
        for (_, (t, node)) in on {
            work.poll(done).map_err(|_| cancelled())?;
            done += 1;
            out.places.insert((source, node), own.len());
            own.push((t, node));
        }
        out.splits.insert(source, own);
    }
    Ok(out)
}

fn cancelled() -> Fault {
    BodyCause::Sign(MassError::Cancelled).into()
}

/// Cuts `face`, if it winds round its surface.
fn cut<'b>(
    b: &'b Brep,
    face: Face<'b>,
    named: &'b Named,
    uncertainty: f64,
    out: &mut Cuts,
    splits: &mut Splits,
    work: &mut Work<'_>,
) -> Look<()> {
    let domain = face.surface().domain();
    let periods = [domain.u.period(), domain.v.period()];
    if periods == [None, None] {
        return Ok(());
    }
    // perf: one enclosure of each use of a face on a closed surface; a face whose loops are
    // each narrower than the period ends here
    let mut may = false;
    for lp in face.loops() {
        may = may_wind(lp, periods, work)?;
        if may {
            break;
        }
    }
    if !may {
        return Ok(());
    }
    let Opened {
        mut rings,
        seams,
        points,
        lost,
        mixed,
    } = open_loops(face, periods, work)?;
    if rings.is_empty() && !mixed {
        return Ok(());
    }
    lift(&mut rings, periods);
    let mut search = Search {
        body: b,
        face,
        periods,
        uncertainty,
        named,
        work: Work {
            budget: &mut *work.budget,
            stop: work.stop,
        },
        lines: Vec::new(),
        stretches: Vec::new(),
        laid: Vec::new(),
        nodes: Vec::new(),
        splits: Splits::new(),
        poles: [None, None],
    };
    if mixed {
        // A loop through a pole is not cut. Between two poles it says how far round it goes.
        for run in &runs_between_poles(face, periods, &mut search.work)? {
            for axis in [ParamAxis::U, ParamAxis::V] {
                if of_axis(periods, axis).is_some() {
                    let lie = search.lie(run, axis)?;
                    if lie.past > lie.near {
                        return Err(UNDECIDED);
                    }
                }
            }
        }
        return Ok(());
    }
    let (mut first, mut unread) = (None, None);
    for axis in [ParamAxis::U, ParamAxis::V] {
        for ring in &rings {
            match search.winds(ring, axis) {
                Ok(true) if first.is_none() => first = Some(axis),
                Ok(_) => {}
                Err(Ended::Stopped) => return Err(Ended::Stopped),
                Err(why) => unread = Some(why),
            }
        }
    }
    // A rim that goes round once and overhangs is wider than a turn by itself: with the face's
    // seam the loop is within one all the same, and so is written as it is.
    if let Some(axis) = first {
        let mut wide = false;
        for ring in &whole_loops(face, periods, &mut search.work)? {
            wide |= search.winds(ring, axis)?;
        }
        if !wide {
            return Ok(());
        }
    }
    let Some(first) = first else {
        // it may wind: written as it is, and listed
        return unread.map_or(Ok(()), Err);
    };
    if named.single_faces.contains(&face.id()) {
        return Err(Uncut::Retained.into());
    }
    if seams.iter().any(|e| named.edges.contains(e))
        || lost.iter().any(|v| named.vertices.contains(v))
    {
        return Err(Uncut::SeamNamed.into());
    }
    // a vertex of the seam alone goes with it, one that has another edge would be missed
    for v in &lost {
        let v = b.vertex(*v).ok_or(UNDECIDED)?;
        if v.edges().any(|e| !seams.contains(&e.id())) {
            return Err(UNDECIDED);
        }
    }
    let [low, high] = face.surface().pole_lines();
    for (v, at) in &points {
        let near = |pole: &Option<scx_surface::Pole>| {
            pole.is_some_and(|pole| at.distance(pole.point) <= uncertainty)
        };
        let end = [low, high].iter().position(near).ok_or(UNDECIDED)?;
        let slot = search.poles.get_mut(end).ok_or(UNDECIDED)?;
        if slot.replace(End::Vertex(*v)).is_some() {
            return Err(UNDECIDED);
        }
    }
    let mut seam: Option<(ParamAxis, [f64; LINES])> = None;
    // a part of a spindle torus is written as the surface it is, which has periods
    // (perf: read from the box of the face in uv, which is paid for here and read again where the
    // surface is written)
    let own_form = match face.surface() {
        Surface::Procedural(p) => {
            for u in face.loops().flat_map(scx_brep::Loop::uses) {
                let UseGeom::Pcurve { curve, interval } = u.geom() else {
                    search.work.step()?;
                    continue;
                };
                search
                    .work
                    .pay(spans2(curve, interval.min(), interval.max()))?;
            }
            face.uv_box_by(|n| search.work.pay(n))?;
            spindle(face, p).is_some().then(|| p.bound())
        }
        _ => None,
    };
    let nets = !face.surface().is_analytic();
    if nets && (first == ParamAxis::V || !periods.contains(&None)) {
        return Err(UNDECIDED);
    }
    let mut rings = search.along(rings, first, &mut seam)?;
    let then = other(first);
    let mut more = false;
    for ring in &rings {
        if of_axis(periods, then).is_some() {
            let lie = search.lie(ring, then)?;
            more |= lie.round || search.winds(ring, then)?;
        }
    }
    if more {
        if nets {
            return Err(UNDECIDED);
        }
        rings = search.along(rings, then, &mut seam)?;
    }
    for ring in &rings {
        for axis in [ParamAxis::U, ParamAxis::V] {
            if of_axis(periods, axis).is_some() && (search.lie(ring, axis)?.round) {
                return Err(UNDECIDED);
            }
        }
    }
    let pieces = search.pieces(&rings)?;
    // a pole that was a loop of its own has to be the end of a cut now
    let kept = |v: &VertexId| {
        let mut ends = search.stretches.iter().flat_map(|s| s.ends);
        ends.any(|e| matches!(e, End::Vertex(on) if on == *v))
    };
    if !points.iter().all(|(v, _)| kept(v)) {
        return Err(UNDECIDED);
    }
    let cut_rings = rings.iter().filter(|r| r.cut);
    let sides = cut_rings.map(|r| r.part % LINES).collect();
    let mut off = own_form.unwrap_or(0.0);
    let nets = match seam.filter(|_| nets && own_form.is_none()) {
        Some((axis, at)) => {
            let [(a, off_a), (b, off_b)] =
                [search.seam_at(axis, at[0])?, search.seam_at(axis, at[1])?];
            off = off_a.max(off_b);
            Some([a, b])
        }
        None => None,
    };
    // the lines were taken from the net the face has, and are written on one of these
    let lines = search.lines.iter().map(CutLine::loss).fold(0.0, f64::max);
    if (lines + off).is_nan() || lines + off > uncertainty {
        return Err(Uncut::NoClearLine.into());
    }
    search.commit(out, splits, &points, pieces, sides, nets)
}

impl Search<'_, '_> {
    /// The face's net closed in `axis`, with its seam at `at`, and a bound of how far it is from the
    /// net as it was, mm.
    fn seam_at(&mut self, axis: ParamAxis, at: f64) -> Look<(Surface, f64)> {
        let net = self.face.surface().net().ok_or(UNDECIDED)?;
        let points = net.points();
        self.work
            .pay(points.nrows().saturating_mul(points.ncols()) as u64)?;
        let d = net.domain();
        let (lo, span) = match axis {
            ParamAxis::U => (d.min().x, d.max().x - d.min().x),
            ParamAxis::V => (d.min().y, d.max().y - d.min().y),
        };
        let moved = net.seam_moved(axis, lo + (at - lo).rem_euclid(span));
        let moved = moved.map_err(|_| UNDECIDED)?;
        let off = loss::of_net(net, axis, &moved, &mut self.work)?;
        Ok((Surface::Nurbs(Shared::new(moved)), off))
    }

    /// Puts the face's cut with those of the body, whole or not at all. A cut of an edge that
    /// another face cut within the file's uncertainty is that one's: its vertex is on this face's line
    /// too then, or the face is not cut.
    fn commit(
        self,
        out: &mut Cuts,
        splits: &mut Splits,
        points: &[(VertexId, Point3)],
        mut pieces: Vec<Vec<Vec<Run>>>,
        sides: Vec<usize>,
        nets: Option<[Surface; LINES]>,
    ) -> Look<()> {
        const UNCLEAR: Ended = Ended::Uncut(Uncut::NoClearLine);
        let Self {
            body,
            face,
            uncertainty,
            mut work,
            lines,
            mut stretches,
            laid,
            nodes,
            splits: own,
            ..
        } = self;
        // The file has each piece of a cut edge twice and each run of a loop once: it is paid for
        // here, where the face can still stay whole.
        let runs = pieces.iter().flatten().map(Vec::len).sum::<usize>();
        work.pay((runs + 2 * nodes.len() + 2 * stretches.len()) as u64)?;
        let base = out.nodes.len();
        let mut now: Vec<usize> = (0..nodes.len()).map(|k| base + k).collect();
        let mut new: Vec<(Source, f64, usize)> = Vec::new();
        // each new vertex by the curves it ends, as they are written: the most of them
        let mut off: BTreeMap<usize, f64> = BTreeMap::new();
        // every pass from here on is paid for, and looks at the stop
        for (&source, cuts) in &own {
            let there = splits.get(&source);
            let curve = match source {
                Source::Edge(edge) => {
                    let edge = body.edge(edge).ok_or(UNDECIDED)?;
                    let EdgeShape::Curve { curve, .. } = &edge.geometry().shape else {
                        return Err(UNDECIDED);
                    };
                    Some((curve, Written::new(curve, &mut work)?))
                }
                Source::Stretch(..) => None,
            };
            let mut last = f64::NEG_INFINITY;
            for (k, &(t, node)) in cuts.values().enumerate() {
                work.poll(k)?;
                let at = nodes.get(node).ok_or(UNDECIDED)?.at;
                let mut near = None;
                for (s, old) in there
                    .map_or([None; 2], |on| beside(on, t))
                    .into_iter()
                    .flatten()
                {
                    let there = out.nodes.get(old).ok_or(UNDECIDED)?.at;
                    let (curve, _) = curve.as_ref().ok_or(UNDECIDED)?;
                    if near.is_none()
                        && there.distance(at) <= uncertainty
                        && negligible(curve, s, t, at, uncertainty, &mut work)?
                    {
                        near = Some((s, old));
                    }
                }
                let (t, old) = near.unwrap_or((t, base + node));
                // two cuts of this face are not one of another's
                if t <= last {
                    return Err(UNCLEAR);
                }
                last = t;
                *now.get_mut(node).ok_or(UNDECIDED)? = old;
                if near.is_none() {
                    // the edge's parts end there, on the edge as it is written
                    if let Some((_, edge)) = &curve {
                        let by = edge.off(at, t, &mut work)?;
                        if by.is_nan() || by > uncertainty {
                            return Err(UNCLEAR);
                        }
                        off.insert(old, by);
                    }
                    new.push((source, t, old));
                }
            }
        }
        let renamed = |n: usize| now.get(n).copied().ok_or(UNDECIDED);
        // every line at a vertex that stays, measured there
        let mut on_line = |line: &CutLine, node: usize, b: f64, work: &mut Work<'_>| -> Look<()> {
            let stays = renamed(node)?;
            let at = match stays.checked_sub(base) {
                Some(k) => nodes.get(k),
                None => out.nodes.get(stays),
            };
            let by = line.off(at.ok_or(UNDECIDED)?.at, b, work)?;
            if by.is_nan() || by > uncertainty {
                return Err(UNCLEAR);
            }
            let most = off.entry(stays).or_insert(0.0);
            *most = most.max(by);
            Ok(())
        };
        for (k, (stretch, b)) in stretches.iter().zip(&laid).enumerate() {
            work.poll(k)?;
            let line = lines.get(stretch.line).ok_or(UNDECIDED)?;
            for (end, &b) in stretch.ends.iter().zip(b) {
                match end {
                    End::Node(n) => on_line(line, *n, b, &mut work)?,
                    End::Vertex(v) => {
                        let p = points.iter().find(|p| p.0 == *v).ok_or(UNDECIDED)?;
                        let by = line.off(p.1, b, &mut work)?;
                        if by.is_nan() || by > uncertainty {
                            return Err(UNCLEAR);
                        }
                    }
                }
            }
            let across = own.get(&Source::Stretch(face.id(), k));
            for (k, &(t, node)) in across.into_iter().flat_map(BTreeMap::values).enumerate() {
                work.poll(k)?;
                on_line(line, node, t, &mut work)?;
            }
        }
        for (k, end) in stretches.iter_mut().flat_map(|s| &mut s.ends).enumerate() {
            work.poll(k)?;
            if let End::Node(n) = end {
                *n = renamed(*n)?;
            }
        }
        for (k, run) in pieces.iter_mut().flatten().flatten().enumerate() {
            work.poll(k)?;
            for node in run.nodes.iter_mut().flatten() {
                *node = renamed(*node)?;
            }
            // nothing is left of the edge between them
            if run.nodes[0].is_some() && run.nodes[0] == run.nodes[1] {
                return Err(UNCLEAR);
            }
        }
        // nothing is refused from here on, and a stop ends the write with all of it
        out.nodes.extend(nodes);
        for (k, (node, by)) in off.into_iter().enumerate() {
            work.poll(k)?;
            if let Some(node) = out.nodes.get_mut(node) {
                node.off = node.off.max(by);
            }
        }
        for (k, (source, t, node)) in new.into_iter().enumerate() {
            work.poll(k)?;
            splits
                .entry(source)
                .or_default()
                .insert(place(t), (t, node));
        }
        out.faces.insert(
            face.id(),
            Cut {
                lines: lines.into_iter().map(|l| l.curve).collect(),
                stretches,
                pieces,
                sides,
                nets,
            },
        );
        Ok(())
    }
}

/// The point of the surface of `face` at `uv`, a closed net's within its domain.
fn point_at(face: Face<'_>, mut uv: [f64; 2]) -> Point3 {
    let domain = face.surface().domain();
    for (x, d) in uv.iter_mut().zip([domain.u, domain.v]) {
        if let Some(p) = d.period() {
            *x -= d.turns(*x).unwrap_or(0.0) * p;
        }
    }
    face.surface().point(Point2::new(uv[0], uv[1]))
}

/// Whether `curve` stays within `gap` of `at` all the way between `s` and `t`: an edge can come back
/// to where it was, and what lies between is not nothing then.
fn negligible(
    curve: &Curve,
    s: f64,
    t: f64,
    at: Point3,
    gap: f64,
    work: &mut Work<'_>,
) -> Look<bool> {
    let (a, b) = (s.min(t), s.max(t));
    if a == b {
        return Ok(true);
    }
    let over = enclosed(curve, a, b, work)?;
    Ok(middle(&over).distance(at) + reach(&over) <= gap)
}

/// Whether the uses of `lp` are together about a period wide, so that it may wind round.
fn may_wind(lp: scx_brep::Loop<'_>, periods: [Option<f64>; 2], work: &mut Work<'_>) -> Look<bool> {
    let mut left = periods.map(|p| p.map(|p| p * (1.0 - FINE)));
    for u in lp.uses() {
        let UseGeom::Pcurve { curve, interval } = u.geom() else {
            work.step()?;
            continue;
        };
        let at = enclosed2(curve, interval.min(), interval.max(), work)?;
        let width = [at.x.hi - at.x.lo, at.y.hi - at.y.lo];
        for (left, width) in left.iter_mut().zip(width) {
            if let Some(left) = left {
                *left -= width;
                // one that is not a number may be anything
                if left.is_nan() || *left <= 0.0 {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

/// The arc of a use that is not a point.
fn arc_of(u: Use<'_>) -> Option<Arc<'_>> {
    let UseGeom::Pcurve {
        curve: image,
        interval,
    } = u.geom()
    else {
        return None;
    };
    let edge = u.edge();
    let curve = match &edge.geometry().shape {
        EdgeShape::Curve { curve, .. } => Some(curve),
        EdgeShape::Collapsed => None,
    };
    Some(Arc {
        curve,
        source: Source::Edge(edge.id()),
        fin: Some(u.fin()),
        along: u.sense() == Sense::Forward,
        lo: interval.min(),
        hi: interval.max(),
        nodes: [None; 2],
        image: Image::Pcurve(image),
        lift: [0.0; 2],
    })
}

/// The loops of `face` as they are written, seams and all.
fn whole_loops<'b>(
    face: Face<'b>,
    periods: [Option<f64>; 2],
    work: &mut Work<'_>,
) -> Look<Vec<Ring<'b>>> {
    let mut rings = Vec::new();
    for lp in face.loops() {
        let mut arcs = Vec::new();
        for u in lp.uses() {
            work.step()?;
            arcs.extend(Some(u).filter(|u| !point(*u)).and_then(arc_of));
        }
        rings.extend(ring_of(arcs));
    }
    lift(&mut rings, periods);
    Ok(rings)
}

/// The runs of the loops of `face` from pole to pole, and the loops with no pole.
fn runs_between_poles<'b>(
    face: Face<'b>,
    periods: [Option<f64>; 2],
    work: &mut Work<'_>,
) -> Look<Vec<Ring<'b>>> {
    let mut rings = Vec::new();
    for lp in face.loops() {
        let mut runs = vec![Vec::new()];
        for u in lp.uses() {
            work.step()?;
            if point(u) {
                runs.push(Vec::new());
            } else if let Some(run) = runs.last_mut() {
                run.extend(arc_of(u));
            }
        }
        // the loop closes: what is after its last pole goes on to its first
        if runs.len() > 1
            && let Some(mut last) = runs.pop()
            && let Some(first) = runs.first_mut()
        {
            last.append(first);
            *first = last;
        }
        rings.extend(runs.into_iter().filter_map(ring_of));
    }
    lift(&mut rings, periods);
    Ok(rings)
}

fn ring_of(arcs: Vec<Arc<'_>>) -> Option<Ring<'_>> {
    (!arcs.is_empty()).then_some(Ring {
        arcs,
        part: 0,
        cut: false,
    })
}

/// The loops of a face with its seam edges left out.
struct Opened<'b> {
    rings: Vec<Ring<'b>>,
    /// The edges left out.
    seams: BTreeSet<EdgeId>,
    /// The vertices of the loops that are points then.
    points: Vec<(VertexId, Point3)>,
    /// The other vertices of the seams that no loop has any more.
    lost: Vec<VertexId>,
    /// Whether a loop goes through a pole.
    mixed: bool,
}

/// The loops of `face` with its seam edges left out. An edge is a seam where the face alone uses it,
/// once each way, a whole number of periods apart.
fn open_loops<'b>(
    face: Face<'b>,
    periods: [Option<f64>; 2],
    work: &mut Work<'_>,
) -> Look<Opened<'b>> {
    let mut uses: Vec<Use<'_>> = Vec::new();
    let mut next: Vec<usize> = Vec::new();
    for lp in face.loops() {
        let first = uses.len();
        for u in lp.uses() {
            work.step()?;
            uses.push(u);
        }
        let n = uses.len() - first;
        next.extend((0..n).map(|k| first + (k + 1) % n.max(1)));
    }
    let mut seen: BTreeMap<EdgeId, usize> = BTreeMap::new();
    let mut mate: Vec<Option<usize>> = vec![None; uses.len()];
    let mut seams = BTreeSet::new();
    for (i, u) in uses.iter().enumerate() {
        work.poll(i)?;
        if point(*u) {
            continue;
        }
        let edge = u.edge();
        let Some(j) = seen.insert(edge.id(), i) else {
            continue;
        };
        let twin = uses.get(j).ok_or(UNDECIDED)?;
        let EdgeShape::Curve { interval, .. } = edge.geometry().shape else {
            continue;
        };
        let mid = interval.mid();
        let (p, q) = (u.uv_at(mid), twin.uv_at(mid));
        let apart = [p.x - q.x, p.y - q.y];
        let turns = [ParamAxis::U, ParamAxis::V]
            .map(|k| of_axis(periods, k).map_or(0.0, |p| (of_axis(apart, k) / p).round()));
        if edge.fins().len() == 2 && u.sense() != twin.sense() && turns != [0.0, 0.0] {
            *mate.get_mut(i).ok_or(UNDECIDED)? = Some(j);
            *mate.get_mut(j).ok_or(UNDECIDED)? = Some(i);
            seams.insert(edge.id());
        }
    }
    let mut taken: Vec<bool> = mate.iter().map(Option::is_some).collect();
    let follow = |i: usize| {
        let mut n = *next.get(i)?;
        // each step passes one seam use
        for _ in 0..=uses.len() {
            match *mate.get(n)? {
                Some(m) => n = *next.get(m)?,
                None => return Some(n),
            }
        }
        None
    };
    let (mut rings, mut points) = (Vec::new(), Vec::new());
    let mut mixed = false;
    let mut left: BTreeSet<VertexId> = BTreeSet::new();
    for start in 0..uses.len() {
        if taken.get(start).copied() != Some(false) {
            continue;
        }
        let mut arcs = Vec::new();
        let mut poles = 0;
        let mut at = start;
        while !core::mem::replace(taken.get_mut(at).ok_or(UNDECIDED)?, true) {
            work.step()?;
            let u = *uses.get(at).ok_or(UNDECIDED)?;
            left.extend(u.edge().ends());
            if point(u) {
                poles += 1;
                points.push((u.edge().ends()[0], u.start().point()));
            } else if let Some(arc) = arc_of(u) {
                arcs.push(arc);
            }
            at = follow(at).ok_or(UNDECIDED)?;
        }
        mixed |= poles > 0 && !arcs.is_empty();
        rings.extend(ring_of(arcs));
    }
    let mut lost = BTreeSet::new();
    for (i, u) in uses.iter().enumerate() {
        work.poll(i)?;
        if !seams.contains(&u.edge().id()) {
            continue;
        }
        lost.extend(u.edge().ends().into_iter().filter(|v| !left.contains(v)));
    }
    Ok(Opened {
        rings,
        seams,
        points,
        lost: lost.into_iter().collect(),
        mixed,
    })
}

/// Moves each arc by whole periods to where the one before it ends. Over a pole two lines half a
/// period apart follow each other, the part between them on the left of the way: the smaller
/// angles after a line that came up, the greater after one that came down.
fn lift(rings: &mut [Ring<'_>], periods: [Option<f64>; 2]) {
    for ring in rings {
        let mut from: Option<([f64; 2], bool)> = None;
        for arc in &mut ring.arcs {
            let [a, z] = arc.ends();
            if let Some((from, up)) = from {
                let start = arc.uv(a);
                let half = if up { 0.5 - 1e-9 } else { 0.5 + 1e-9 };
                let by = from.iter().zip(start).zip(periods);
                for (lift, ((from, start), p)) in arc.lift.iter_mut().zip(by) {
                    if let Some(p) = p {
                        *lift += ((from - start) / p + half).floor() * p;
                    }
                }
            }
            let up = arc.along && matches!(arc.image, Image::Line { .. });
            from = Some((arc.uv(z), up));
        }
    }
}

impl<'b> Search<'b, '_> {
    /// How `ring` lies in `axis`: its width is right to the file's uncertainty.
    fn lie(&mut self, ring: &Ring<'b>, axis: ParamAxis) -> Look<Lie> {
        let period = of_axis(self.periods, axis).ok_or(UNDECIDED)?;
        self.work.pay(ring.arcs.len() as u64)?;
        let near = self.near(ring, axis, period);
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        let mut turning = Vec::new();
        for arc in &ring.arcs {
            for way in arc.ways(axis, period, &mut self.work)? {
                for x in way.t.map(|t| arc.x(axis, t)) {
                    if !x.is_finite() {
                        return Err(UNDECIDED);
                    }
                    lo = lo.min(x);
                    hi = hi.max(x);
                }
                if !way.clear {
                    turning.push((arc, way));
                }
            }
        }
        // a stretch that may turn is as wide as its enclosure says or less: halved where that
        // reaches past the points met
        while let Some((arc, way)) = turning.pop() {
            let [a, b] = way.x;
            if !(a.is_finite() && b.is_finite()) {
                return Err(UNDECIDED);
            }
            if a.min(b) >= lo - 0.25 * near && a.max(b) <= hi + 0.25 * near {
                continue;
            }
            let [t0, t1] = way.t;
            let mid = 0.5 * (t0 + t1);
            if mid <= t0 || mid >= t1 {
                continue;
            }
            let x = arc.x(axis, mid);
            lo = lo.min(x);
            hi = hi.max(x);
            for t in [[t0, mid], [mid, t1]] {
                let x = arc.over(axis, t, &mut self.work)?;
                turning.push((arc, Way { t, x, ..way }));
            }
        }
        let first = ring.arcs.first().map(|a| a.uv(a.ends()[0]));
        let last = ring.arcs.last().map(|a| a.uv(a.ends()[1]));
        let (Some(first), Some(last)) = (first, last) else {
            return Err(UNDECIDED);
        };
        let turns = ((of_axis(last, axis) - of_axis(first, axis)) / period).round();
        if !((hi - lo).is_finite() && turns.is_finite()) {
            return Err(UNDECIDED);
        }
        Ok(Lie {
            past: hi - lo - period,
            near,
            round: turns != 0.0,
        })
    }

    /// The angle of `axis` that is the file's uncertainty long at `ring`, by the farthest of its
    /// vertices.
    fn near(&self, ring: &Ring<'b>, axis: ParamAxis, period: f64) -> f64 {
        let reach = ring.arcs.iter().map(|a| {
            let p = a.uv(a.lo);
            let q = match axis {
                ParamAxis::U => [p[0] + 0.25 * period, p[1]],
                ParamAxis::V => [p[0], p[1] + 0.25 * period],
            };
            self.at(p).distance(self.at(q))
        });
        let quarter = reach.fold(0.0, f64::max);
        let least = 1e-12 * period;
        if quarter > 0.0 {
            (0.25 * period * self.uncertainty / quarter).max(least)
        } else {
            least
        }
    }

    /// Whether `ring` is wider than the period in `axis`, by more than the angle the file's
    /// uncertainty is long there. One turn exactly is not: it lies in one period, and its two
    /// ends stay apart in the parameter plane as those of a seam do. On a ball it is: the file has
    /// no seam there ([`Item::unseamed`](super::Item::unseamed)), and a loop that takes up the
    /// whole turn leaves a reader no angle to put one at.
    fn winds(&mut self, ring: &Ring<'b>, axis: ParamAxis) -> Look<bool> {
        if of_axis(self.periods, axis).is_none() {
            return Ok(false);
        }
        let lie = self.lie(ring, axis)?;
        let whole = !lie.round && matches!(self.face.surface(), Surface::Sphere(_));
        Ok(lie.past > lie.near || (whole && lie.past >= -lie.near))
    }

    fn at(&self, uv: [f64; 2]) -> Point3 {
        point_at(self.face, uv)
    }

    /// Cuts `rings` along the lines of `axis`, and joins them again on both sides of each.
    fn along(
        &mut self,
        rings: Vec<Ring<'b>>,
        axis: ParamAxis,
        seam: &mut Option<(ParamAxis, [f64; LINES])>,
    ) -> Look<Vec<Ring<'b>>> {
        let period = of_axis(self.periods, axis).ok_or(UNDECIDED)?;
        let across = of_axis(self.periods, other(axis));
        // the greater `a` is on the right of the way `b` grows; the lines of `v` run with `u`
        // and have the greater `v` on their left
        let mirrored = axis == ParamAxis::V;
        self.work
            .pay(rings.iter().map(|r| r.arcs.len() as u64).sum())?;
        let mut arcs: Vec<Arc<'b>> = Vec::new();
        let mut follows: Vec<usize> = Vec::new();
        // the part of the face each arc bounded, and whether its loop was cut before
        let mut part_of: Vec<(usize, bool)> = Vec::new();
        let mut parts = 0;
        for ring in rings {
            let first = arcs.len();
            let n = ring.arcs.len();
            follows.extend((0..n).map(|k| first + (k + 1) % n));
            part_of.extend(core::iter::repeat_n((ring.part, ring.cut), n));
            parts = parts.max(ring.part + 1);
            arcs.extend(ring.arcs);
        }
        let mut ways = Vec::with_capacity(arcs.len());
        for arc in &arcs {
            ways.push(arc.ways(axis, period, &mut self.work)?);
        }
        let half = period / LINES as f64;
        let held = arcs.iter().zip(&ways).flat_map(|(arc, ways)| {
            let ends = [arc.lo, arc.hi].map(|t| [arc.x(axis, t); 2]);
            let turning = ways.iter().filter(|w| !w.clear).map(|w| {
                let [a, b] = w.x;
                [a.min(b), a.max(b)]
            });
            ends.into_iter().chain(turning)
        });
        let (at, _) = widest(held, half).ok_or(Uncut::NoClearLine)?;
        let at: [f64; LINES] = core::array::from_fn(|k| at + half * k as f64);
        let line_at = |line: usize| at.get(line).copied().ok_or(UNDECIDED);
        let base = self.lines.len();
        for &x in &at {
            let face = self.face;
            let on = |uv| point_at(face, uv);
            let line = CutLine::new(
                face.surface(),
                axis,
                x,
                on,
                self.uncertainty,
                &mut self.work,
            )?;
            self.clear_of(&line, &arcs, &ways)?;
            self.lines.push(line);
        }
        let met = crossings(
            with_ways(&arcs, &ways),
            axis,
            &at,
            Some(period),
            &mut self.work,
        )?;
        *seam = Some((axis, at.map(|x| x + 1.5 * half)));

        // the arcs in their parts between crossings, and what follows each
        let mut cut: Vec<Arc<'b>> = Vec::new();
        let mut owner: Vec<usize> = Vec::new();
        // each crossing: the parts before and after it, and its vertex
        let mut around: Vec<(usize, usize, usize)> = Vec::with_capacity(met.len());
        let mut first_of: Vec<usize> = Vec::with_capacity(arcs.len());
        let mut of_arc = met.iter().enumerate().peekable();
        let mut last_of: Vec<usize> = Vec::with_capacity(arcs.len());
        for (i, arc) in arcs.iter().enumerate() {
            first_of.push(cut.len());
            let [mut from, to] = arc.ends();
            let [mut after, last] = if arc.along {
                arc.nodes
            } else {
                [arc.nodes[1], arc.nodes[0]]
            };
            let piece = |a: f64, b: f64, nodes: [Option<usize>; 2]| Arc {
                lo: a.min(b),
                hi: a.max(b),
                nodes: if arc.along {
                    nodes
                } else {
                    [nodes[1], nodes[0]]
                },
                ..*arc
            };
            let mut last_node = None;
            while let Some((_, c)) = of_arc.next_if(|(_, c)| c.arc == i) {
                let node = self.node(arc, c, last_node)?;
                last_node = Some(node);
                around.push((cut.len(), cut.len() + 1, node));
                cut.push(piece(from, c.t, [after, Some(node)]));
                after = Some(node);
                owner.push(i);
                from = c.t;
            }
            last_of.push(cut.len());
            cut.push(piece(from, to, [after, last]));
            owner.push(i);
        }
        let n = cut.len();
        let mut next: Vec<usize> = (0..n).map(|k| k + 1).collect();
        for (i, &last) in last_of.iter().enumerate() {
            let to = follows.get(i).and_then(|f| first_of.get(*f)).copied();
            *next.get_mut(last).ok_or(UNDECIDED)? = to.ok_or(UNDECIDED)?;
        }

        // the stretches of each line within each part of the face
        let stretch_from = self.stretches.len();
        let mut laid: Vec<(usize, usize, [f64; 2])> = Vec::new();
        let mut at_pole: [Vec<Option<usize>>; 2] = [vec![None; LINES], vec![None; LINES]];
        // what runs up and down each stretch is followed by: set as they are laid
        let mut up_next: Vec<Option<usize>> = Vec::new();
        let mut down_next: Vec<Option<usize>> = Vec::new();
        let up = |s: usize| n + 2 * s;
        let mut sorted: BTreeMap<(usize, usize), Vec<usize>> = BTreeMap::new();
        for (i, c) in met.iter().enumerate() {
            let part = part_of.get(c.arc).ok_or(UNDECIDED)?.0;
            sorted.entry((part, c.line)).or_default().push(i);
        }
        for part in 0..parts {
            for (line, x) in at.into_iter().enumerate() {
                let mut on = sorted.remove(&(part, line)).unwrap_or_default();
                let b_of = |i: &usize| {
                    let b = met.get(*i).map_or(f64::NAN, |c| c.b);
                    across.map_or(b, |p| b.rem_euclid(p))
                };
                on.sort_by(|i, j| b_of(i).total_cmp(&b_of(j)));
                // the face lies on the side of the greater `b` where the loop goes up across
                let opens = |i: &usize| met.get(*i).is_some_and(|c| c.up != mirrored);
                if on.is_empty() {
                    if self.crosses_none(&arcs, axis, x, across)? {
                        let s = laid.len();
                        let Some(round) = across else {
                            // from pole to pole
                            let ends = [self.pole(0)?, self.pole(1)?];
                            let span = self.pole_span()?;
                            self.stretch(base + line, ends, span)?;
                            laid.push((line, s, span));
                            up_next.push(None);
                            down_next.push(None);
                            for of in &mut at_pole {
                                *of.get_mut(line).ok_or(UNDECIDED)? = Some(s);
                            }
                            continue;
                        };
                        let uv = match axis {
                            ParamAxis::U => [x, 0.0],
                            ParamAxis::V => [0.0, x],
                        };
                        let node = self.nodes.len();
                        self.nodes.push(Node {
                            at: self.at(uv),
                            off: 0.0,
                        });
                        self.stretch(base + line, [End::Node(node); 2], [0.0, round])?;
                        laid.push((line, s, [0.0, round]));
                        up_next.push(Some(up(s)));
                        down_next.push(Some(up(s) + 1));
                    }
                    continue;
                }
                let mut from_pole = false;
                if !on.first().is_some_and(&opens) {
                    if across.is_some() {
                        on.rotate_left(1);
                    } else {
                        from_pole = true;
                    }
                }
                let mut k = 0;
                while k < on.len() || from_pole {
                    let s = laid.len();
                    let lower = if from_pole { None } else { on.get(k).copied() };
                    k += usize::from(!from_pole);
                    from_pole = false;
                    let upper = on.get(k).copied();
                    k += 1;
                    if lower.is_some_and(|i| !opens(&i)) || upper.is_some_and(|i| opens(&i)) {
                        return Err(UNDECIDED);
                    }
                    let side = |i: Option<usize>| i.and_then(|i| around.get(i)).copied();
                    let (low, high) = (side(lower), side(upper));
                    if across.is_some() && (low.is_none() || high.is_none()) {
                        return Err(UNDECIDED);
                    }
                    let ends = [
                        low.map_or_else(|| self.pole(0), |l| Ok(End::Node(l.2)))?,
                        high.map_or_else(|| self.pole(1), |h| Ok(End::Node(h.2)))?,
                    ];
                    let b0 = match lower {
                        Some(i) => b_of(&i),
                        None => self.pole_span()?[0],
                    };
                    let mut b1 = match upper {
                        Some(i) => b_of(&i),
                        None => self.pole_span()?[1],
                    };
                    if let (Some(p), true) = (across, b1 <= b0) {
                        b1 += p;
                    }
                    if b1.is_nan() || b1 <= b0 {
                        return Err(UNDECIDED);
                    }
                    // With the greater `a` on the right of the way up, the loop that comes from
                    // the smaller `a` turns up the line, and the one from the greater turns down.
                    // Mirrored, it is the loop from the greater that turns up.
                    up_next.push(high.map(|h| h.1));
                    down_next.push(low.map(|l| l.1));
                    if let Some((before, ..)) = low {
                        *next.get_mut(before).ok_or(UNDECIDED)? = up(s);
                    } else {
                        *at_pole[0].get_mut(line).ok_or(UNDECIDED)? = Some(s);
                    }
                    if let Some((before, ..)) = high {
                        *next.get_mut(before).ok_or(UNDECIDED)? = up(s) + 1;
                    } else {
                        *at_pole[1].get_mut(line).ok_or(UNDECIDED)? = Some(s);
                    }
                    self.stretch(base + line, ends, [b0, b1])?;
                    laid.push((line, s, [b0, b1]));
                }
            }
        }
        // At a pole a loop comes up one line and goes down the one before it, whose far side is
        // the same part; at the lower pole the other way round.
        for (end, of) in at_pole.iter().enumerate() {
            if of.iter().all(Option::is_none) {
                continue;
            }
            for line in 0..LINES {
                let beside = if end == 1 {
                    (line + LINES - 1) % LINES
                } else {
                    (line + 1) % LINES
                };
                let (Some(Some(s)), Some(Some(to))) = (of.get(line), of.get(beside)) else {
                    return Err(UNDECIDED);
                };
                let (list, then) = if end == 1 {
                    (&mut up_next, up(*to) + 1)
                } else {
                    (&mut down_next, up(*to))
                };
                *list.get_mut(*s).ok_or(UNDECIDED)? = Some(then);
            }
        }
        for (a, b) in up_next.iter().zip(&down_next) {
            next.push(a.ok_or(UNDECIDED)?);
            next.push(b.ok_or(UNDECIDED)?);
        }
        for (line, s, [b0, b1]) in &laid {
            self.work.step()?;
            for along in [true, false] {
                cut.push(Arc {
                    source: Source::Stretch(self.face.id(), stretch_from + s),
                    fin: None,
                    curve: None,
                    along,
                    lo: *b0,
                    hi: *b1,
                    nodes: [None; 2],
                    image: Image::Line {
                        axis,
                        at: line_at(*line)?,
                    },
                    lift: [0.0; 2],
                });
            }
        }
        self.joined(&cut, &next, n, axis, at[0], half, &laid, |k| {
            owner.get(k).and_then(|i| part_of.get(*i)).copied()
        })
    }

    /// The loops that `next` joins `cut` to. The first `n` are arcs of the loops there were,
    /// the others the two ways along each stretch of `laid`.
    fn joined(
        &self,
        cut: &[Arc<'b>],
        next: &[usize],
        n: usize,
        axis: ParamAxis,
        at: f64,
        half: f64,
        laid: &[(usize, usize, [f64; 2])],
        part_of: impl Fn(usize) -> Option<(usize, bool)>,
    ) -> Look<Vec<Ring<'b>>> {
        let mut taken = vec![false; cut.len()];
        let mut out = Vec::new();
        for start in 0..cut.len() {
            if taken.get(start).copied() != Some(false) {
                continue;
            }
            let mut ring = Vec::new();
            let mut beside = None;
            let (mut was, mut was_cut) = (None, false);
            let mut k = start;
            while let Some(t) = taken.get_mut(k) {
                if core::mem::replace(t, true) {
                    break;
                }
                ring.push(*cut.get(k).ok_or(UNDECIDED)?);
                if k < n {
                    let of = part_of(k);
                    was_cut |= of.is_some_and(|p| p.1);
                    was = was.or_else(|| of.map(|p| p.0));
                } else {
                    beside = beside.or(Some(k));
                }
                k = *next.get(k).ok_or(UNDECIDED)?;
            }
            if k != start {
                return Err(UNDECIDED);
            }
            // between which lines: a middle of an arc is on neither
            let of = if let Some(a) = ring.iter().find(|a| matches!(a.source, Source::Edge(_))) {
                let mid = 0.5 * (a.lo + a.hi);
                ((a.x(axis, mid) - at) / half)
                    .floor()
                    .rem_euclid(LINES as f64) as usize
            } else {
                // stretches alone: a whole line round, or lines from pole to pole
                let k = beside.ok_or(UNDECIDED)?;
                let line = laid.get((k - n) / 2).map(|l| l.0).ok_or(UNDECIDED)?;
                let upward = (k - n).is_multiple_of(2);
                if upward == (axis == ParamAxis::U) {
                    (line + LINES - 1) % LINES
                } else {
                    line
                }
            };
            out.push(Ring {
                arcs: ring,
                part: was.unwrap_or(0) * LINES + of,
                // a loop cut before bounds its part though no line of this direction meets it
                cut: beside.is_some() || was_cut,
            });
        }
        lift(&mut out, self.periods);
        Ok(out)
    }

    /// Whether a line at `at` that no loop crosses lies in the face. Asked at a height where a
    /// loop is: the face is beside the first loop met from the line if that goes up there.
    fn crosses_none(
        &mut self,
        arcs: &[Arc<'b>],
        axis: ParamAxis,
        at: f64,
        across: Option<f64>,
    ) -> Look<bool> {
        if across.is_none() && !(self.face.surface().pole_lines().iter().all(Option::is_some)) {
            return Ok(false);
        }
        // cut in the other direction already, a part that no loop crosses has none of the line
        if self.lines.len() > LINES {
            return Ok(false);
        }
        let along = other(axis);
        let period = of_axis(self.periods, axis).ok_or(UNDECIDED)?;
        let mut ways = Vec::with_capacity(arcs.len());
        for arc in arcs {
            ways.push(arc.ways(along, across.unwrap_or(1.0), &mut self.work)?);
        }
        let (lo, hi) = ways
            .iter()
            .flatten()
            .flat_map(|w| w.x)
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
                (lo.min(x), hi.max(x))
            });
        let Some(b) = clear_in(&ways, lo, hi) else {
            return Err(UNDECIDED);
        };
        let met = crossings(with_ways(arcs, &ways), along, &[b], across, &mut self.work)?;
        let first = met.iter().filter_map(|c| {
            let arc = arcs.get(c.arc)?;
            Some(((arc.x(axis, c.t) - at).rem_euclid(period), c.up))
        });
        let first = first.min_by(|a, b| a.0.total_cmp(&b.0)).ok_or(UNDECIDED)?;
        // `up` is along `b`: with the greater `a` on its right the face is on its left
        Ok(first.1 == (axis == ParamAxis::U))
    }

    /// The pole the face holds at one end of its axis.
    fn pole(&mut self, end: usize) -> Look<End> {
        let pole = self
            .face
            .surface()
            .pole_lines()
            .get(end)
            .copied()
            .flatten()
            .ok_or(UNDECIDED)?;
        if let Some(at) = self.poles.get(end).copied().flatten() {
            return Ok(at);
        }
        let node = End::Node(self.nodes.len());
        self.nodes.push(Node {
            at: pole.point,
            off: 0.0,
        });
        if let Some(pole) = self.poles.get_mut(end) {
            *pole = Some(node);
        }
        Ok(node)
    }

    fn pole_span(&self) -> Look<[f64; 2]> {
        let [low, high] = self.face.surface().pole_lines();
        let domain = self.face.surface().domain().v;
        let low = low.map_or(f64::NEG_INFINITY, |p| p.v);
        let high = high.map_or(f64::INFINITY, |p| p.v);
        if domain.period().is_some() {
            return Err(UNDECIDED);
        }
        Ok([low, high])
    }

    /// Puts a stretch on `line` between `ends`, at `b` of the other parameter, where the line as it is
    /// written stays with the surface, and the stretch is longer than the file's uncertainty.
    fn stretch(&mut self, line: usize, ends: [End; 2], b: [f64; 2]) -> Look<()> {
        let of = self.lines.get(line).ok_or(UNDECIDED)?;
        let axis = of.axis();
        let face = self.face;
        let strays = of.strays(b, |uv| point_at(face, uv), &mut self.work)?;
        let on = |b: f64| point_at(face, pair(axis, of.at(), b));
        let [from, mid, to] = [b[0], 0.5 * (b[0] + b[1]), b[1]].map(on);
        let short = from.distance(mid).max(from.distance(to)) <= self.uncertainty;
        if strays > self.uncertainty || short {
            return Err(Uncut::NoClearLine.into());
        }
        self.stretches.push(Stretch { line, ends });
        self.laid.push(b);
        Ok(())
    }

    /// Whether `line` stands clear of the ends of `arcs` and of where they turn along it, by the
    /// file's uncertainty.
    fn clear_of(&mut self, line: &CutLine, arcs: &[Arc<'b>], ways: &[Vec<Way>]) -> Look<()> {
        const UNCLEAR: Ended = Ended::Uncut(Uncut::NoClearLine);
        let gap = self.uncertainty;
        for (arc, ways) in arcs.iter().zip(ways) {
            for t in [arc.lo, arc.hi] {
                if !line.clears(self.on(arc, t), gap, &mut self.work)? {
                    return Err(UNCLEAR);
                }
            }
            let Some(curve) = arc.curve else { continue };
            for way in ways.iter().filter(|w| !w.clear) {
                let mut left = vec![way.t];
                let mut looks = 0;
                while let Some([a, b]) = left.pop() {
                    looks += 1;
                    let mid = 0.5 * (a + b);
                    if looks > BESIDE || mid <= a || mid >= b {
                        return Err(UNCLEAR);
                    }
                    let over = enclosed(curve, a, b, &mut self.work)?;
                    if line.clears(middle(&over), gap + reach(&over), &mut self.work)? {
                        continue;
                    }
                    left.extend([[a, mid], [mid, b]]);
                }
            }
        }
        Ok(())
    }

    /// The new vertex where `arc` crosses a line: on the arc's own curve. `last` is the one the arc
    /// crossed a line at before.
    fn node(&mut self, arc: &Arc<'_>, c: &Crossing, last: Option<usize>) -> Look<usize> {
        self.work.step()?;
        if let Source::Edge(e) = arc.source
            && self.named.single_edges.contains(&e)
        {
            return Err(Uncut::Retained.into());
        }
        let p = self.on(arc, c.t);
        if !p.is_finite() {
            return Err(UNDECIDED);
        }
        let on = self.splits.get(&arc.source);
        for (t, node) in on
            .map_or([None; 2], |on| beside(on, c.t))
            .into_iter()
            .flatten()
        {
            let near = t == c.t
                || self.on(arc, t).distance(p) <= self.uncertainty
                    && match arc.curve {
                        Some(curve) => {
                            negligible(curve, t, c.t, p, self.uncertainty, &mut self.work)?
                        }
                        None => true,
                    };
            if near {
                // the other use of the same curve met the same line there; this one does not
                // cross twice at one point
                return if last == Some(node) {
                    Err(Uncut::NoClearLine.into())
                } else {
                    Ok(node)
                };
            }
        }
        for t in [arc.lo, arc.hi] {
            if self.on(arc, t).distance(p) <= self.uncertainty {
                return Err(Uncut::NoClearLine.into());
            }
        }
        let node = self.nodes.len();
        self.nodes.push(Node { at: p, off: 0.0 });
        let on = self.splits.entry(arc.source).or_default();
        on.insert(place(c.t), (c.t, node));
        Ok(node)
    }

    /// The point of the arc's own curve at `t`.
    fn on(&self, arc: &Arc<'_>, t: f64) -> Point3 {
        if let Some(c) = arc.curve {
            return c.point(t);
        }
        self.at(arc.uv(t))
    }

    /// The parts of the face between the lines: each loop that a line cuts bounds one, and each
    /// that none does is a hole of the one it lies in.
    fn pieces(&mut self, rings: &[Ring<'b>]) -> Look<Vec<Vec<Vec<Run>>>> {
        self.work
            .pay(rings.iter().map(|r| 1 + r.arcs.len() as u64).sum())?;
        let mut pieces: Vec<Vec<Vec<Run>>> = Vec::new();
        let mut of: Vec<Option<usize>> = vec![None; rings.len()];
        let run = |ring: &Ring<'_>| -> Vec<Run> {
            ring.arcs
                .iter()
                .map(|a| Run {
                    source: a.source,
                    fin: a.fin,
                    along: a.along,
                    nodes: a.nodes,
                })
                .collect()
        };
        for (i, ring) in rings.iter().enumerate().filter(|(_, r)| r.cut) {
            if let Some(of) = of.get_mut(i) {
                *of = Some(pieces.len());
            }
            pieces.push(vec![run(ring)]);
        }
        let mut below: BTreeMap<usize, usize> = BTreeMap::new();
        if rings.iter().any(|r| !r.cut) {
            let mut laid = Vec::with_capacity(rings.len());
            for ring in rings {
                laid.push(self.laid(ring)?);
            }
            for (i, _) in rings.iter().enumerate().filter(|(_, r)| !r.cut) {
                below.insert(i, self.ring_below(&laid, i)?);
            }
        }
        for &i in below.keys() {
            // down from hole to hole to a loop whose piece is known, then all on the way have it
            let mut way = Vec::new();
            let mut at = i;
            let piece = loop {
                self.work.step()?;
                if let Some(piece) = of.get(at).copied().flatten() {
                    break piece;
                }
                if way.len() > below.len() {
                    return Err(UNDECIDED);
                }
                way.push(at);
                at = *below.get(&at).ok_or(UNDECIDED)?;
            };
            for hole in way {
                *of.get_mut(hole).ok_or(UNDECIDED)? = Some(piece);
            }
            let hole = rings.get(i).map(run).ok_or(UNDECIDED)?;
            pieces.get_mut(piece).ok_or(UNDECIDED)?.push(hole);
        }
        Ok(pieces)
    }

    /// `ring` with each arc's way in `u`.
    fn laid<'r>(&mut self, ring: &'r Ring<'b>) -> Look<Laid<'r, 'b>> {
        let period = self.periods[0].unwrap_or(1.0);
        let mut ways = Vec::with_capacity(ring.arcs.len());
        for arc in &ring.arcs {
            ways.push(arc.ways(ParamAxis::U, period, &mut self.work)?);
        }
        let xs = ways.iter().flatten().flat_map(|w| w.x);
        let span = xs.fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], x| {
            [lo.min(x), hi.max(x)]
        });
        Ok(Laid { ring, ways, span })
    }

    /// The loop next below the hole that is the `own`th of `rings`, along `v`: one of its own
    /// piece, as the face lies between.
    // perf: one comparison of widths for each hole no line cuts and each loop of the face, and
    // one pass over the loops of its part that reach over its angles
    fn ring_below(&mut self, rings: &[Laid<'_, 'b>], own: usize) -> Look<usize> {
        let period = self.periods[0].unwrap_or(1.0);
        let hole = rings.get(own).ok_or(UNDECIDED)?;
        let [lo, hi] = hole.span;
        // the whole turns that bring an angle to the hole's
        let by = |x: f64| ((lo - x) / period).ceil() * period;
        self.work.pay(rings.len() as u64)?;
        let near = rings.iter().enumerate().filter(|(i, near)| {
            let [a, b] = near.span;
            *i != own && near.ring.part == hole.ring.part && a + by(b) <= hi
        });
        let near: Vec<(usize, &Laid<'_, 'b>)> = near.collect();
        let mut held: Vec<[f64; 2]> = Vec::new();
        for way in hole.ways.iter().flatten() {
            hold(&mut held, way, 0.0);
        }
        for (_, near) in &near {
            for ways in &near.ways {
                self.work.pay(1 + ways.len() as u64)?;
                for way in ways {
                    hold(&mut held, way, by(way.x[0].max(way.x[1])));
                }
            }
        }
        // clear of the vertices and turning points of all of them
        let x = clear_of_held(held, lo, hi).ok_or(UNDECIDED)?;
        let (axis, along) = (ParamAxis::U, ParamAxis::V);
        let mine = with_ways(&hole.ring.arcs, &hole.ways);
        let mine = crossings(mine, axis, &[x], None, &mut self.work)?;
        let b = mine.iter().map(|c| c.b).fold(f64::INFINITY, f64::min);
        let arcs = near
            .iter()
            .flat_map(|(i, near)| with_ways(&near.ring.arcs, &near.ways).map(move |arc| (*i, arc)));
        let (of, arcs): (Vec<usize>, Vec<_>) = arcs.unzip();
        let met = crossings(arcs, axis, &[x], self.periods[0], &mut self.work)?;
        let round = of_axis(self.periods, along);
        let down = |c: &Crossing| round.map_or(b - c.b, |p| (b - c.b).rem_euclid(p));
        // the face is on the left of its loops, so above one that runs up in `u`
        met.iter()
            .filter(|c| down(c) > 0.0)
            .min_by(|a, b| down(a).total_cmp(&down(b)))
            .filter(|c| c.up)
            .and_then(|c| of.get(c.arc).copied())
            .ok_or(UNDECIDED)
    }
}

/// A loop with each arc's way in `u`, and the angles it is over.
struct Laid<'r, 'b> {
    ring: &'r Ring<'b>,
    ways: Vec<Vec<Way>>,
    span: [f64; 2],
}

/// The middle of the widest part of `[lo, hi]` that holds no end of `ways` and none that turns.
fn clear_in(ways: &[Vec<Way>], lo: f64, hi: f64) -> Option<f64> {
    let mut held = Vec::new();
    for way in ways.iter().flatten() {
        hold(&mut held, way, 0.0);
    }
    clear_of_held(held, lo, hi)
}

/// Adds to `held` what a line may not go through of `way` moved by `by`.
fn hold(held: &mut Vec<[f64; 2]>, way: &Way, by: f64) {
    let [a, b] = way.x.map(|x| x + by);
    if way.clear {
        held.extend([[a; 2], [b; 2]]);
    } else {
        held.push([a.min(b), a.max(b)]);
    }
}

fn clear_of_held(mut held: Vec<[f64; 2]>, lo: f64, hi: f64) -> Option<f64> {
    held.extend([[lo; 2], [hi; 2]]);
    held.retain(|h| h[1] >= lo && h[0] <= hi);
    held.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let mut best = (0.0, None);
    let mut end = lo;
    for [a, b] in held {
        if a - end > best.0 {
            best = (a - end, Some(0.5 * (a + end)));
        }
        end = end.max(b);
    }
    best.1
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests;
