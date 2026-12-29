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
//! same lines each time the body is written. Where they do not stand clear of every vertex by
//! the file's uncertainty the face is not cut ([`Uncut::NoClearLine`]).
//!
//! **The cuts.** Every edge a line crosses is written in parts, the same curve between new
//! vertices on it, and by the same parts for both of its faces. Crossings are proved single by
//! enclosures of the pcurve's derivative. Along a line they enter and leave the face by turns, or
//! the face is not cut ([`Uncut::Undecided`]). A new vertex is on the edge's own curve; how far
//! it is from the line written is its accuracy, listed where past the resolution.
//!
//! A ring cut round its axis alone leaves pieces that still go round its tube: they are cut again
//! along lines of the other direction.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, EdgeId, EdgeShape, Face, FaceId, Fin, Use, UseGeom, VertexId};
use scx_curve::{Circle, Curve, Curve2, Line};
use scx_mass::MassError;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

use super::super::error::BodyCause;
use super::{Fault, Named, point};

/// Halvings of an edge before a stretch of it counts as one that turns along the cut.
const HALVINGS: u32 = 40;
/// A stretch that turns is halved until it is this part of a period wide.
const FINE: f64 = 1.0 / 1024.0;
/// The lines a face is cut along in one direction.
const LINES: usize = 2;

/// Why a face that winds round its surface is written whole.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Uncut {
    /// The part's PMI, an identifier or a net is on the face's seam, which the pieces do not have.
    SeamNamed,
    /// No line of the surface is clear of the face's vertices by the file's uncertainty.
    NoClearLine,
    /// Where the lines cross the face's edges is not proved, or the surface's seam cannot be moved
    /// to a line.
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

/// A new vertex and its distance from the line that made it, mm.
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
    /// Where the seam of a closed net goes for the pieces of each side, by the parameter it is
    /// closed in: the middle of the other side, so that no edge of a piece ends on it.
    pub seam: Option<(ParamAxis, [f64; LINES])>,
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
    pub uncut: Vec<(FaceId, Uncut)>,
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
    fn step(&mut self) -> Look<()> {
        self.stop.check().map_err(|_| Ended::Stopped)?;
        self.budget
            .charge(1)
            .map_err(|_| Ended::Uncut(Uncut::Exhausted))
    }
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
            Image::Line { axis, at } => match axis {
                ParamAxis::U => [at, t],
                ParamAxis::V => [t, at],
            },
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
    fn over(&self, axis: ParamAxis, [a, b]: [f64; 2]) -> [f64; 2] {
        let Image::Pcurve(c) = self.image else {
            return [a, b].map(|t| self.x(axis, t));
        };
        let at = c.enclose_over(a, b);
        let at = match axis {
            ParamAxis::U => at.x,
            ParamAxis::V => at.y,
        };
        [at.lo, at.hi].map(|x| x + of_axis(self.lift, axis))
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
        let mut left: Vec<_> = (0..n)
            .rev()
            .map(|k| ([end(k), end(k + 1)], 0_u32))
            .collect();
        // perf: a few enclosures of the pcurve for each quarter turn of an edge, on the faces at
        // least a period wide only
        while let Some(([a, b], depth)) = left.pop() {
            work.step()?;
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
            let mid = 0.5 * (a + b);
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
fn crossings(
    arcs: &[Arc<'_>],
    ways: &[Vec<Way>],
    axis: ParamAxis,
    at: &[f64],
    period: Option<f64>,
    work: &mut Work<'_>,
) -> Look<Vec<Crossing>> {
    let mut out = Vec::new();
    for (i, (arc, ways)) in arcs.iter().zip(ways).enumerate() {
        let first = out.len();
        for way in ways {
            let (lo, hi) = (way.x[0].min(way.x[1]), way.x[0].max(way.x[1]));
            let mut on: Vec<Crossing> = Vec::new();
            for (line, &x) in at.iter().enumerate() {
                let mut image = period.map_or(x, |p| x + ((lo - x) / p).ceil() * p);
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
                    image += p;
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
    /// The part of the face it bounds, by the lines on its two sides, and whether a line cuts it.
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
    face: Face<'b>,
    periods: [Option<f64>; 2],
    uncertainty: f64,
    work: Work<'w>,
    lines: Vec<Curve>,
    stretches: Vec<Stretch>,
    nodes: Vec<Node>,
    splits: BTreeMap<Source, Vec<(f64, usize)>>,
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
    for face in b.faces() {
        let mut work = Work {
            budget: &mut *budget,
            stop,
        };
        match cut(face, named, uncertainty, &mut out, &mut work) {
            Ok(()) => {}
            Err(Ended::Uncut(why)) => out.uncut.push((face.id(), why)),
            Err(Ended::Stopped) => {
                return Err(BodyCause::Sign(MassError::Cancelled).into());
            }
        }
    }
    for (&source, on) in &out.splits {
        let on = on.iter().enumerate();
        out.places
            .extend(on.map(|(i, &(_, node))| ((source, node), i)));
    }
    Ok(out)
}

/// Cuts `face`, if it winds round its surface.
fn cut(
    face: Face<'_>,
    named: &Named,
    uncertainty: f64,
    out: &mut Cuts,
    work: &mut Work<'_>,
) -> Look<()> {
    let domain = face.surface().domain();
    let periods = [domain.u.period(), domain.v.period()];
    if periods == [None, None] {
        return Ok(());
    }
    // perf: one enclosure of each use of a face on a closed surface; a face whose loops are
    // each narrower than the period ends here
    if !face.loops().any(|lp| may_wind(lp, periods)) {
        return Ok(());
    }
    let Some((mut rings, seams, points)) = open_loops(face, periods) else {
        return Ok(());
    };
    lift(&mut rings, periods);
    let mut search = Search {
        face,
        periods,
        uncertainty,
        work: Work {
            budget: &mut *work.budget,
            stop: work.stop,
        },
        lines: Vec::new(),
        stretches: Vec::new(),
        nodes: Vec::new(),
        splits: BTreeMap::new(),
        poles: [None, None],
    };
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
        for ring in &whole_loops(face, periods) {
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
    if seams.iter().any(|e| named.edges.contains(e)) {
        return Err(Uncut::SeamNamed.into());
    }
    let [low, high] = face.surface().pole_lines();
    for (slot, pole) in search.poles.iter_mut().zip([low, high]) {
        let Some(pole) = pole else { continue };
        *slot = points
            .iter()
            .find(|(_, at)| at.distance(pole.point) <= uncertainty)
            .map(|(v, _)| End::Vertex(*v));
    }
    let mut seam: Option<(ParamAxis, [f64; LINES])> = None;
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
    let cut_rings = rings.iter().filter(|r| r.cut);
    let sides = cut_rings.map(|r| r.part % LINES).collect();
    let Search {
        lines,
        stretches,
        nodes,
        splits,
        ..
    } = search;
    commit(
        out,
        face.id(),
        uncertainty,
        nodes,
        splits,
        Cut {
            lines,
            stretches,
            pieces,
            sides,
            seam: seam.filter(|_| nets),
        },
    )
}

/// Puts a face's cut with those of the body. A cut of an edge that another face cut within the
/// file's uncertainty is that one's.
fn commit(
    out: &mut Cuts,
    face: FaceId,
    uncertainty: f64,
    nodes: Vec<Node>,
    splits: BTreeMap<Source, Vec<(f64, usize)>>,
    mut cut: Cut,
) -> Look<()> {
    let mut now: Vec<usize> = Vec::with_capacity(nodes.len());
    for node in nodes {
        now.push(out.nodes.len());
        out.nodes.push(node);
    }
    for (source, cuts) in splits {
        let on = out.splits.entry(source).or_default();
        for (t, node) in cuts {
            let i = on.partition_point(|s| s.0 < t);
            let Some(new) = now.get(node).copied() else {
                return Err(UNDECIDED);
            };
            let Some(at) = out.nodes.get(new).map(|n| n.at) else {
                return Err(UNDECIDED);
            };
            let near = [i.checked_sub(1), Some(i)]
                .into_iter()
                .flatten()
                .find_map(|i| {
                    let old = on.get(i)?.1;
                    (out.nodes.get(old)?.at.distance(at) <= uncertainty).then_some(old)
                });
            match near {
                Some(old) => {
                    if let Some(n) = now.get_mut(node) {
                        *n = old;
                    }
                }
                None => on.insert(i, (t, new)),
            }
        }
    }
    for s in &mut cut.stretches {
        for end in &mut s.ends {
            if let End::Node(n) = end {
                *n = now.get(*n).copied().ok_or(UNDECIDED)?;
            }
        }
    }
    let runs = cut.pieces.iter_mut().flatten().flatten();
    for node in runs.flat_map(|r| &mut r.nodes).flatten() {
        *node = now.get(*node).copied().ok_or(UNDECIDED)?;
    }
    out.faces.insert(face, cut);
    Ok(())
}

/// Whether the uses of `lp` are together about a period wide, so that it may wind round.
fn may_wind(lp: scx_brep::Loop<'_>, periods: [Option<f64>; 2]) -> bool {
    let mut left = periods.map(|p| p.map(|p| p * (1.0 - FINE)));
    for u in lp.uses() {
        let UseGeom::Pcurve { curve, interval } = u.geom() else {
            continue;
        };
        let at = curve.enclose_over(interval.min(), interval.max());
        let width = [at.x.hi - at.x.lo, at.y.hi - at.y.lo];
        for (left, width) in left.iter_mut().zip(width) {
            if let Some(left) = left {
                *left -= width;
                // one that is not a number may be anything
                if left.is_nan() || *left <= 0.0 {
                    return true;
                }
            }
        }
    }
    false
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
fn whole_loops(face: Face<'_>, periods: [Option<f64>; 2]) -> Vec<Ring<'_>> {
    let mut rings = Vec::new();
    for lp in face.loops() {
        let uses = lp.uses().filter(|u| !point(*u));
        let arcs: Vec<_> = uses.filter_map(arc_of).collect();
        if !arcs.is_empty() {
            rings.push(Ring {
                arcs,
                part: 0,
                cut: false,
            });
        }
    }
    lift(&mut rings, periods);
    rings
}

type Opened<'b> = (Vec<Ring<'b>>, Vec<EdgeId>, Vec<(VertexId, Point3)>);

/// The loops of `face` with its seam edges left out, those edges, and the vertices of the loops
/// that are points then. An edge is a seam where the face alone uses it, once each way, a whole
/// number of periods apart. `None` for a face with a point inside a loop, or with nothing left.
fn open_loops(face: Face<'_>, periods: [Option<f64>; 2]) -> Option<Opened<'_>> {
    let mut uses: Vec<Use<'_>> = Vec::new();
    let mut next: Vec<usize> = Vec::new();
    for lp in face.loops() {
        let first = uses.len();
        uses.extend(lp.uses());
        let n = uses.len() - first;
        next.extend((0..n).map(|k| first + (k + 1) % n.max(1)));
    }
    let mut seen: BTreeMap<EdgeId, usize> = BTreeMap::new();
    let mut mate: Vec<Option<usize>> = vec![None; uses.len()];
    let mut seams = Vec::new();
    for (i, u) in uses.iter().enumerate().filter(|(_, u)| !point(**u)) {
        let edge = u.edge();
        let Some(j) = seen.insert(edge.id(), i) else {
            continue;
        };
        let twin = uses.get(j)?;
        let EdgeShape::Curve { interval, .. } = edge.geometry().shape else {
            continue;
        };
        let mid = interval.mid();
        let (p, q) = (u.uv_at(mid), twin.uv_at(mid));
        let apart = [p.x - q.x, p.y - q.y];
        let turns = [ParamAxis::U, ParamAxis::V]
            .map(|k| of_axis(periods, k).map_or(0.0, |p| (of_axis(apart, k) / p).round()));
        if edge.fins().len() == 2 && u.sense() != twin.sense() && turns != [0.0, 0.0] {
            *mate.get_mut(i)? = Some(j);
            *mate.get_mut(j)? = Some(i);
            seams.push(edge.id());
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
    for start in 0..uses.len() {
        if *taken.get(start)? {
            continue;
        }
        let mut arcs = Vec::new();
        let mut poles = 0;
        let mut at = start;
        while !core::mem::replace(taken.get_mut(at)?, true) {
            let u = *uses.get(at)?;
            if point(u) {
                poles += 1;
                points.push((u.edge().ends()[0], u.start().point()));
            } else if let Some(arc) = arc_of(u) {
                arcs.push(arc);
            }
            at = follow(at)?;
        }
        if poles > 0 && !arcs.is_empty() {
            return None;
        }
        if !arcs.is_empty() {
            rings.push(Ring {
                arcs,
                part: 0,
                cut: false,
            });
        }
    }
    (!rings.is_empty()).then_some((rings, seams, points))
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
        let near = self.near(ring, axis, period);
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        let mut turning = Vec::new();
        for arc in &ring.arcs {
            for way in arc.ways(axis, period, &mut self.work)? {
                for x in way.t.map(|t| arc.x(axis, t)) {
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
                self.work.step()?;
                let x = arc.over(axis, t);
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

    /// The surface's point at `uv`, a closed net's within its domain.
    fn at(&self, mut uv: [f64; 2]) -> Point3 {
        let domain = self.face.surface().domain();
        for (x, d) in uv.iter_mut().zip([domain.u, domain.v]) {
            if let Some(p) = d.period() {
                *x -= d.turns(*x).unwrap_or(0.0) * p;
            }
        }
        self.face.surface().point(Point2::new(uv[0], uv[1]))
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
        let mut arcs: Vec<Arc<'b>> = Vec::new();
        let mut follows: Vec<usize> = Vec::new();
        let mut part_of: Vec<usize> = Vec::new();
        let mut parts = 0;
        for ring in rings {
            let first = arcs.len();
            let n = ring.arcs.len();
            follows.extend((0..n).map(|k| first + (k + 1) % n));
            part_of.extend(core::iter::repeat_n(ring.part, n));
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
        let met = crossings(&arcs, &ways, axis, &at, Some(period), &mut self.work)?;
        let base = self.lines.len();
        for &x in &at {
            let line = self.line(axis, x)?;
            self.lines.push(line);
        }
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
            while let Some((_, c)) = of_arc.next_if(|(_, c)| c.arc == i) {
                let node = self.node(arc, c, axis, line_at(c.line)?)?;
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
            let part = part_of.get(c.arc).copied().ok_or(UNDECIDED)?;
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
                            self.stretches.push(Stretch {
                                line: base + line,
                                ends,
                            });
                            let span = self.pole_span()?;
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
                        self.stretches.push(Stretch {
                            line: base + line,
                            ends: [End::Node(node); 2],
                        });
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
                    self.stretches.push(Stretch {
                        line: base + line,
                        ends,
                    });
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
        part_of: impl Fn(usize) -> Option<usize>,
    ) -> Look<Vec<Ring<'b>>> {
        let mut taken = vec![false; cut.len()];
        let mut out = Vec::new();
        for start in 0..cut.len() {
            if taken.get(start).copied() != Some(false) {
                continue;
            }
            let mut ring = Vec::new();
            let mut beside = None;
            let mut was = None;
            let mut k = start;
            while let Some(t) = taken.get_mut(k) {
                if core::mem::replace(t, true) {
                    break;
                }
                ring.push(*cut.get(k).ok_or(UNDECIDED)?);
                if k < n {
                    was = was.or_else(|| part_of(k));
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
                cut: beside.is_some(),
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
        let met = crossings(arcs, &ways, along, &[b], across, &mut self.work)?;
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

    /// The new vertex where `arc` crosses a line at `at` of `axis`: on the arc's own curve.
    fn node(&mut self, arc: &Arc<'_>, c: &Crossing, axis: ParamAxis, at: f64) -> Look<usize> {
        self.work.step()?;
        if let Some(list) = self.splits.get(&arc.source) {
            // the other use of the same curve met the same line there
            let i = list.partition_point(|s| s.0 < c.t);
            for i in [i.checked_sub(1), Some(i)].into_iter().flatten() {
                if let Some(&(t, node)) = list.get(i)
                    && (t == c.t || self.apart(arc, t, c.t) <= self.uncertainty)
                {
                    return Ok(node);
                }
            }
        }
        let p = self.on(arc, c.t);
        let line = match axis {
            ParamAxis::U => [at, c.b],
            ParamAxis::V => [c.b, at],
        };
        let off = p.distance(self.at(line));
        if !(p.is_finite() && off.is_finite()) {
            return Err(UNDECIDED);
        }
        for t in [arc.lo, arc.hi] {
            if self.on(arc, t).distance(p) <= self.uncertainty {
                return Err(Uncut::NoClearLine.into());
            }
        }
        let node = self.nodes.len();
        self.nodes.push(Node { at: p, off });
        let list = self.splits.entry(arc.source).or_default();
        list.insert(list.partition_point(|s| s.0 < c.t), (c.t, node));
        Ok(node)
    }

    fn apart(&self, arc: &Arc<'_>, s: f64, t: f64) -> f64 {
        self.on(arc, s).distance(self.on(arc, t))
    }

    /// The point of the arc's own curve at `t`.
    fn on(&self, arc: &Arc<'_>, t: f64) -> Point3 {
        if let Some(c) = arc.curve {
            return c.point(t);
        }
        self.at(arc.uv(t))
    }

    /// The curve of the line at `at` of `axis`, the way the other parameter grows.
    fn line(&self, axis: ParamAxis, at: f64) -> Look<Curve> {
        let surface = self.face.surface();
        let p = |b: f64| {
            self.at(match axis {
                ParamAxis::U => [at, b],
                ParamAxis::V => [b, at],
            })
        };
        let circle = |a: Point3, quarter: Point3, centre: Point3| {
            let (x, y) = (a - centre, quarter - centre);
            let frame = Frame::new(centre, x.cross(y), x).ok_or(UNDECIDED)?;
            let r = Length::from_mm(x.length());
            Circle::new(frame, r, Sense::Forward)
                .map(Curve::from)
                .map_err(|_| UNDECIDED)
        };
        match surface {
            Surface::Cylinder(_) | Surface::Cone(_) => {
                let (a, b) = (p(0.0), p(1.0));
                Line::new(a, b - a).map(Curve::from).map_err(|_| UNDECIDED)
            }
            Surface::Sphere(s) => {
                let [low, high] = self.pole_span()?;
                circle(p(0.5 * (low + high)), p(high), s.frame().origin())
            }
            Surface::Torus(_) => {
                let round = of_axis(self.periods, other(axis)).ok_or(UNDECIDED)?;
                let (a, z) = (p(0.0), p(0.5 * round));
                circle(a, p(0.25 * round), a + (z - a) * 0.5)
            }
            _ => {
                let net = surface.net().ok_or(UNDECIDED)?;
                let d = net.domain();
                let (lo, span) = match axis {
                    ParamAxis::U => (d.min().x, d.max().x - d.min().x),
                    ParamAxis::V => (d.min().y, d.max().y - d.min().y),
                };
                let at = lo + (at - lo).rem_euclid(span);
                net.iso(axis, at).map(Curve::from).map_err(|_| UNDECIDED)
            }
        }
    }

    /// The parts of the face between the lines: each loop that a line cuts bounds one, and each
    /// that none does is a hole of the one it lies in.
    fn pieces(&mut self, rings: &[Ring<'b>]) -> Look<Vec<Vec<Vec<Run>>>> {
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
        for (&i, &to) in &below {
            let mut at = to;
            let mut seen = BTreeSet::from([i]);
            while let Some(&then) = below.get(&at) {
                if !seen.insert(at) {
                    return Err(UNDECIDED);
                }
                at = then;
            }
            let piece = of.get(at).copied().flatten().ok_or(UNDECIDED)?;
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
        let (mut arcs, mut theirs, mut of, mut moved) = (vec![], vec![], vec![], vec![]);
        for (i, near) in rings.iter().enumerate() {
            self.work.step()?;
            let [a, b] = near.span;
            if i == own || near.ring.part != hole.ring.part || a + by(b) > hi {
                continue;
            }
            for (arc, ways) in near.ring.arcs.iter().zip(&near.ways) {
                self.work.step()?;
                arcs.push(*arc);
                theirs.push(ways.clone());
                of.push(i);
                let there = |w: &Way| {
                    let by = by(w.x[0].max(w.x[1]));
                    Way {
                        t: w.t,
                        x: w.x.map(|x| x + by),
                        clear: w.clear,
                    }
                };
                moved.push(ways.iter().map(there).collect::<Vec<_>>());
            }
        }
        // clear of the vertices and turning points of all of them
        let all: Vec<&Vec<Way>> = hole.ways.iter().chain(&moved).collect();
        let x = clear_in_all(&all, lo, hi).ok_or(UNDECIDED)?;
        let (axis, along) = (ParamAxis::U, ParamAxis::V);
        let mine = crossings(
            &hole.ring.arcs,
            &hole.ways,
            axis,
            &[x],
            None,
            &mut self.work,
        )?;
        let b = mine.iter().map(|c| c.b).fold(f64::INFINITY, f64::min);
        let met = crossings(&arcs, &theirs, axis, &[x], self.periods[0], &mut self.work)?;
        let round = of_axis(self.periods, along);
        let down = |c: &Crossing| round.map_or(b - c.b, |p| (b - c.b).rem_euclid(p));
        met.iter()
            .filter(|c| down(c) > 0.0)
            .min_by(|a, b| down(a).total_cmp(&down(b)))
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
    clear_in_all(&ways.iter().collect::<Vec<_>>(), lo, hi)
}

fn clear_in_all(ways: &[&Vec<Way>], lo: f64, hi: f64) -> Option<f64> {
    let mut held: Vec<[f64; 2]> = vec![[lo; 2], [hi; 2]];
    for list in ways {
        for w in *list {
            let [a, b] = w.x;
            if w.clear {
                held.extend([[a; 2], [b; 2]]);
            } else {
                held.push([a.min(b), a.max(b)]);
            }
        }
    }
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
mod tests {
    use super::widest;

    /// Hundreds of vertices leave a gap, the first of the widest is taken whatever their order,
    /// and a loop that turns at every angle leaves none.
    #[test]
    fn the_widest_free_part_of_a_turn() {
        let at = |k: u32| [f64::from(k) / 700.0; 2];
        let dense = |k: &u32| *k != 211 && *k != 508;
        let points: Vec<_> = (0..700).filter(dense).map(at).collect();
        let (x, width) = widest(points.iter().copied(), 1.0).unwrap();
        assert!((x - 211.0 / 700.0).abs() < 1e-12 && (width - 2.0 / 700.0).abs() < 1e-12);
        let other = widest(points.iter().rev().copied(), 1.0).unwrap();
        assert_eq!((x, width), other);
        let turning = (0..700_u32).map(|k| [f64::from(k) / 700.0, f64::from(k + 2) / 700.0]);
        assert_eq!(widest(turning, 1.0), None);
        assert_eq!(widest([[0.2, 1.3]].into_iter(), 1.0), None);
    }
}
