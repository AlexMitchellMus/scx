// Written for solidcorex. Apache-2.0.
//! End-joining and simplifying: the step between a reader's loose pieces and
//! [`Region::new`](crate::Region::new) (research 79 DX9).
//!
//! [`join`] takes pieces (lines, arcs, whole circles) in no order and either direction, and
//! chains those whose ends lie within a stated gap, the resolution ([`Resolution`]: how
//! close two places must be to be one). Every join is reported with its gap, so a caller
//! sees how far each end moved. The ends of a join are made one point, their midpoint, so a
//! chain's joints are exact and a closed chain closes at any resolution.
//!
//! [`simplify`] replaces each run of lines that meet end to end by the fewest lines that
//! keep every point of the run within a stated distance (Douglas-Peucker). Arcs and circles
//! are kept as they are and end a run.
//!
//! | solidcore at the pin (`sketch_import.rs`) | here |
//! |---|---|
//! | a fixed 1e-4 mm default, clamped to `1e-9..10`, inside the application | the gap is the caller's [`Resolution`], with no default or clamp here |
//! | ends merged as the points of a sketch, the join not reported | each join a [`Join`] with its two ends, its gap and its point |
//! | `simplify_lines`: run vertices met within the join tolerance | joints are exact after [`join`]; a run goes on only through a shared point |
//! | a work budget that keeps an over-long run as drawn, noted as a warning | the same budget, as [`Simplified::complete`] |

use core::fmt;
use std::collections::BTreeMap;

use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;

use crate::Segment;

/// Which end of a piece.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum PieceEnd {
    /// Where the piece starts.
    Start,
    /// Where the piece ends.
    End,
}

/// One end of one input piece.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct EndRef {
    /// The piece, by its index in the input.
    pub piece: usize,
    /// Its end.
    pub end: PieceEnd,
}

/// Two ends made one point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Join {
    /// The lesser end (by piece, then start before end).
    pub a: EndRef,
    /// The greater end.
    pub b: EndRef,
    /// The distance between the two ends as given, rounded (at most the gap).
    pub gap: f64,
    /// The point they were made: the midpoint of the two ends.
    pub at: Point2,
}

/// One input piece as placed in a chain.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Member {
    /// The piece, by its index in the input.
    pub piece: usize,
    /// Whether the chain runs it from its end to its start.
    pub reversed: bool,
}

/// Pieces joined end to end.
#[derive(Debug, Clone, PartialEq)]
pub struct Chain {
    /// The segments in order, each starting exactly where the one before ends, and (when
    /// `closed`) the last ending where the first starts. Moved ends are the join points.
    pub segments: Vec<Segment>,
    /// The pieces they came from, in the same order.
    pub members: Vec<Member>,
    /// Whether the last piece joins the first.
    pub closed: bool,
}

/// What [`join`] made.
#[derive(Debug, Clone, PartialEq)]
pub struct Joined {
    /// The chains, by the least piece index each holds.
    pub chains: Vec<Chain>,
    /// Every join made, by gap, then by ends.
    pub joins: Vec<Join>,
}

/// Why pieces cannot be joined.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum JoinError {
    /// A coordinate of a piece is a NaN or an infinity.
    NotFinite {
        /// The piece.
        piece: usize,
    },
}

impl JoinError {
    /// What the caller does next: the pieces are the caller's, so `Refused`.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotFinite { .. } => "join_not_finite",
        }
    }
}

impl fmt::Display for JoinError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotFinite { piece } => {
                write!(f, "piece {piece} has a coordinate that is not finite")
            }
        }
    }
}

impl core::error::Error for JoinError {}

fn end_ref(id: usize) -> EndRef {
    EndRef {
        piece: id / 2,
        end: if id.is_multiple_of(2) {
            PieceEnd::Start
        } else {
            PieceEnd::End
        },
    }
}

/// `s` with its start moved to `p`.
fn with_start(s: Segment, p: Point2) -> Segment {
    match s {
        Segment::Line { end, .. } => Segment::line(p, end),
        Segment::Arc {
            centre, end, sense, ..
        } => Segment::arc(centre, p, end, sense),
        Segment::Ellipse {
            centre,
            major,
            ratio,
            end,
            sense,
            ..
        } => Segment::ellipse(centre, major, ratio, [p, end], sense),
        Segment::Cubic { c1, c2, end, .. } => Segment::cubic(p, c1, c2, end),
        other => other,
    }
}

fn with_end(s: Segment, p: Point2) -> Segment {
    match s {
        Segment::Line { start, .. } => Segment::line(start, p),
        Segment::Arc {
            centre,
            start,
            sense,
            ..
        } => Segment::arc(centre, start, p, sense),
        Segment::Ellipse {
            centre,
            major,
            ratio,
            start,
            sense,
            ..
        } => Segment::ellipse(centre, major, ratio, [start, p], sense),
        Segment::Cubic { start, c1, c2, .. } => Segment::cubic(start, c1, c2, p),
        other => other,
    }
}

fn midpoint(a: Point2, b: Point2) -> Point2 {
    Point2::new(a.x + (b.x - a.x) * 0.5, a.y + (b.y - a.y) * 0.5)
}

/// The cell of a coordinate in a grid of size `g`; far coordinates saturate, which only
/// puts more ends in one cell.
#[allow(clippy::cast_possible_truncation)]
fn cell(v: f64, g: f64) -> i64 {
    (v / g).floor() as i64
}

/// One end of a piece that has ends: its number (`2 * piece`, plus one for the end) and
/// its point.
#[derive(Clone, Copy)]
struct Endpoint {
    id: usize,
    at: Point2,
}

/// The chains of `pieces` joined where two ends lie within `res` of each other.
///
/// Each end joins at most one other end. Pairs are taken nearest first (ties by end index),
/// so the result does not depend on how the pieces are listed beyond their indices. A pair
/// of ends of two pieces joins, either connecting two chains or closing one (a piece never
/// closes on itself, and a circle has no ends). An end with several candidates within the
/// gap joins the nearest one that is still free, and the others stay open: a T-junction is
/// not a join.
///
/// Whether a pair is within the gap is decided on the rounded distance
/// `hypot(dx, dy) <= gap` (`scx_num::fmath::hypot`); a pair whose true distance differs from the gap by the last bit
/// may fall either side. The candidate pairs are found on a grid of the gap's size, so ends
/// that all lie within one gap of each other (a thousand pieces ending at one point) cost
/// the square of their number.
///
/// # Errors
///
/// [`JoinError::NotFinite`] for a piece with a NaN or infinite coordinate.
pub fn join(pieces: &[Segment], res: Resolution) -> Result<Joined, JoinError> {
    for (i, s) in pieces.iter().enumerate() {
        if !s.coordinates().iter().all(|c| c.is_finite()) {
            return Err(JoinError::NotFinite { piece: i });
        }
    }
    let gap = res.zone().mm();
    let n = pieces.len();
    // The ends of the pieces that have ends: a circle's seam is not one.
    let ends: Vec<Endpoint> = pieces
        .iter()
        .enumerate()
        .filter(|(_, s)| !matches!(s, Segment::Circle { .. }))
        .flat_map(|(i, s)| {
            [
                Endpoint {
                    id: i * 2,
                    at: s.start(),
                },
                Endpoint {
                    id: i * 2 + 1,
                    at: s.end(),
                },
            ]
        })
        .collect();
    let mut grid: BTreeMap<(i64, i64), Vec<Endpoint>> = BTreeMap::new();
    for &e in &ends {
        grid.entry((cell(e.at.x, gap), cell(e.at.y, gap)))
            .or_default()
            .push(e);
    }
    let mut pairs: Vec<(f64, Endpoint, Endpoint)> = Vec::new();
    for &a in &ends {
        let (cx, cy) = (cell(a.at.x, gap), cell(a.at.y, gap));
        for dx in -1..=1_i64 {
            for dy in -1..=1_i64 {
                let key = (cx.saturating_add(dx), cy.saturating_add(dy));
                for &b in grid.get(&key).into_iter().flatten() {
                    if b.id > a.id && a.id / 2 != b.id / 2 {
                        let d = fmath::hypot(b.at.x - a.at.x, b.at.y - a.at.y);
                        if d <= gap {
                            pairs.push((d, a, b));
                        }
                    }
                }
            }
        }
    }
    pairs.sort_by(|x, y| {
        x.0.total_cmp(&y.0)
            .then(x.1.id.cmp(&y.1.id))
            .then(x.2.id.cmp(&y.2.id))
    });
    // Per end: the end it joined and the point both became, the same from either side.
    let mut mate: Vec<Option<(usize, Point2)>> = vec![None; n * 2];
    let mut joins = Vec::new();
    for (d, a, b) in pairs {
        if mate.get(a.id).is_some_and(Option::is_some)
            || mate.get(b.id).is_some_and(Option::is_some)
        {
            continue;
        }
        let at = midpoint(a.at, b.at);
        for (me, other) in [(a.id, b.id), (b.id, a.id)] {
            if let Some(slot) = mate.get_mut(me) {
                *slot = Some((other, at));
            }
        }
        joins.push(Join {
            a: end_ref(a.id),
            b: end_ref(b.id),
            gap: d,
            at,
        });
    }
    let mate_of = |id: usize| mate.get(id).copied().flatten();

    let mut seen = vec![false; n];
    let mut chains = Vec::new();
    for first in 0..n {
        if seen.get(first).copied().unwrap_or(true) {
            continue;
        }
        let is_circle = pieces
            .get(first)
            .is_some_and(|s| matches!(s, Segment::Circle { .. }));
        // The chain's start: walk back from this piece's start to the chain's open end, or
        // (a closed chain) all the way round to this piece. So the least piece of a chain
        // always runs forward.
        let mut start_id = first * 2;
        if !is_circle {
            let mut cur = start_id;
            for _ in 0..=n {
                match mate_of(cur) {
                    None => {
                        start_id = cur;
                        break;
                    }
                    Some((m, _)) => {
                        // `m` ends the previous piece; that piece was entered by its other end.
                        cur = m ^ 1;
                        if cur / 2 == first {
                            break;
                        }
                    }
                }
            }
        }
        let mut segments = Vec::new();
        let mut members = Vec::new();
        let mut closed = is_circle;
        let mut id = start_id;
        // `id` is the end the next piece is entered by.
        for _ in 0..=n {
            let piece = id / 2;
            if let Some(flag) = seen.get_mut(piece) {
                *flag = true;
            }
            let Some(&original) = pieces.get(piece) else {
                break;
            };
            let reversed = id % 2 == 1;
            let mut s = if reversed {
                original.reversed()
            } else {
                original
            };
            if let Some((_, p)) = mate_of(id) {
                s = with_start(s, p);
            }
            let out_end = id ^ 1;
            if let Some((_, p)) = mate_of(out_end) {
                s = with_end(s, p);
            }
            segments.push(s);
            members.push(Member { piece, reversed });
            match mate_of(out_end) {
                None => break,
                Some((m, _)) => {
                    if m == start_id {
                        closed = true;
                        break;
                    }
                    id = m;
                }
            }
        }
        chains.push(Chain {
            segments,
            members,
            closed,
        });
    }
    chains.sort_by_key(|c| c.members.iter().map(|m| m.piece).min());
    Ok(Joined { chains, joins })
}

/// What [`simplify`] made.
#[derive(Debug, Clone, PartialEq)]
pub struct Simplified {
    /// The segments: every run of lines replaced, everything else as given.
    pub segments: Vec<Segment>,
    /// False when a run was too long for the work budget (about `64 n + 100 000` distance
    /// tests for `n` vertices) and was kept as given.
    pub complete: bool,
}

/// The distance from `p` to the segment `a`-`b`.
fn dist_to_segment(p: Point2, a: Point2, b: Point2) -> f64 {
    let (dx, dy) = (b.x - a.x, b.y - a.y);
    let l2 = dx * dx + dy * dy;
    let t = if l2 > 0.0 {
        (((p.x - a.x) * dx + (p.y - a.y) * dy) / l2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    fmath::hypot(p.x - (a.x + t * dx), p.y - (a.y + t * dy))
}

/// Which of `points` Douglas-Peucker keeps for `tol`: its ends, and every point further
/// than `tol` from the chord of its final neighbours. An explicit stack, so a long run
/// cannot overflow. `None` when the work budget ran out.
fn douglas_peucker(points: &[Point2], tol: f64) -> Option<Vec<bool>> {
    let n = points.len();
    let mut keep = vec![false; n];
    for k in [0, n.saturating_sub(1)] {
        *keep.get_mut(k)? = true;
    }
    let budget = n.saturating_mul(64).saturating_add(100_000);
    let mut work = 0usize;
    let mut stack = vec![(0usize, n.saturating_sub(1))];
    while let Some((i, j)) = stack.pop() {
        if j <= i + 1 {
            continue;
        }
        let (a, b) = (*points.get(i)?, *points.get(j)?);
        let (mut far, mut at) = (0.0_f64, i);
        for (k, q) in points.iter().enumerate().take(j).skip(i + 1) {
            work += 1;
            let d = dist_to_segment(*q, a, b);
            if d > far {
                far = d;
                at = k;
            }
        }
        if work > budget {
            return None;
        }
        if far > tol {
            *keep.get_mut(at)? = true;
            stack.push((i, at));
            stack.push((at, j));
        }
    }
    Some(keep)
}

/// The lines through consecutive points.
fn lines(pts: &[Point2]) -> impl Iterator<Item = Segment> + '_ {
    pts.iter()
        .zip(pts.iter().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
}

/// Where a closed loop is cut: a loop of mixed segments starts at its first non-line, so no
/// run wraps the seam. A loop of lines only that chains end to start starts at its
/// lexicographically least vertex (by x, then y; the first such vertex if repeated). That vertex
/// is an extreme point of the loop, so it is a corner of every simplification and never lies in
/// the middle of a straight run: the result is the same whichever vertex the loop was given from.
fn loop_start(segments: &[Segment]) -> usize {
    if let Some(i) = segments
        .iter()
        .position(|s| !matches!(s, Segment::Line { .. }))
    {
        return i;
    }
    let n = segments.len();
    let chained = (0..n).all(|i| {
        segments
            .get(i)
            .zip(segments.get((i + 1) % n))
            .is_some_and(|(a, b)| a.end() == b.start())
    });
    if !chained {
        return 0;
    }
    segments
        .iter()
        .enumerate()
        .min_by(|(_, a), (_, b)| {
            let (a, b) = (a.start(), b.start());
            a.x.total_cmp(&b.x).then(a.y.total_cmp(&b.y))
        })
        .map_or(0, |(i, _)| i)
}

/// `segments`, a loop or an open chain, with each run of lines that meet end to end (the
/// end of one exactly the start of the next) replaced by the fewest lines keeping every
/// point of the run within `dist` of the new run. Arcs and circles are kept and end a run.
/// A run's ends are kept, so the segments around it still join.
///
/// A closed loop of lines only is thinned from its least vertex (see `loop_start`) and the vertex
/// farthest from it, so it simplifies alike from any start, and keeps at least three corners (a loop that would keep fewer is left as given). Whether the
/// simplified loop is still a valid region is [`Region::new`](crate::Region::new)'s to say:
/// a coarse `dist` can make a loop touch itself.
///
/// A `dist` that is not positive and finite changes nothing.
#[must_use]
pub fn simplify(segments: &[Segment], dist: Length, closed: bool) -> Simplified {
    let tol = dist.mm();
    if !(tol > 0.0 && tol.is_finite()) || segments.is_empty() {
        return Simplified {
            segments: segments.to_vec(),
            complete: true,
        };
    }
    let rot = if closed { loop_start(segments) } else { 0 };
    let ordered: Vec<Segment> = segments
        .iter()
        .skip(rot)
        .chain(segments.iter().take(rot))
        .copied()
        .collect();
    let mut out: Vec<Segment> = Vec::with_capacity(ordered.len());
    let mut complete = true;
    let mut run: Vec<Point2> = Vec::new();
    // The run's vertices thinned, or `None` when the budget ran out.
    let thin = |run: &[Point2], whole_loop: bool| -> Option<Vec<Point2>> {
        let keep = if whole_loop {
            // Split at the vertex farthest from the first: both halves keep their ends.
            let first = *run.first()?;
            let (far, _) = run
                .iter()
                .enumerate()
                .skip(1)
                .take(run.len().saturating_sub(2))
                .max_by(|a, b| first.distance(*a.1).total_cmp(&first.distance(*b.1)))?;
            let mut a = douglas_peucker(run.get(..=far)?, tol)?;
            a.extend(douglas_peucker(run.get(far..)?, tol)?.into_iter().skip(1));
            a
        } else {
            douglas_peucker(run, tol)?
        };
        Some(
            run.iter()
                .zip(&keep)
                .filter(|(_, k)| **k)
                .map(|(p, _)| *p)
                .collect(),
        )
    };
    let mut flush = |run: &mut Vec<Point2>, out: &mut Vec<Segment>, whole_loop: bool| {
        if run.len() >= 2 {
            let pts = match thin(run, whole_loop) {
                // A loop never drops below three corners (four points, the first repeated).
                Some(p) if !whole_loop || p.len() >= 4 => p,
                Some(_) => run.clone(),
                None => {
                    complete = false;
                    run.clone()
                }
            };
            out.extend(lines(&pts));
        }
        run.clear();
    };
    let all_lines = ordered.iter().all(|s| matches!(s, Segment::Line { .. }));
    for s in &ordered {
        match *s {
            Segment::Line { start, end } => {
                if run.last().is_some_and(|&l| l != start) {
                    flush(&mut run, &mut out, false);
                }
                if run.is_empty() {
                    run.push(start);
                }
                run.push(end);
            }
            other => {
                flush(&mut run, &mut out, false);
                out.push(other);
            }
        }
    }
    let whole = closed && all_lines && run.len() > 3 && run.first() == run.last();
    flush(&mut run, &mut out, whole);
    Simplified {
        segments: out,
        complete,
    }
}

/// `segments`, a loop or an open chain, with each run of arcs of one circle that meet end
/// to end (the same centre and sense, the end of one exactly the start of the next) joined
/// into one arc, so a turn or sweep of the profile gets one wall for the run (the pin's
/// `join_profile_arcs`, #18538). A closed loop whose segments are all one such run is its
/// whole circle, its seam where [`Segment::Circle`] puts it. A run whose arcs turn a whole
/// time or more, other segments, and a lone segment are kept as given. A run may cross a
/// closed loop's start.
#[must_use]
pub fn join_circle_arcs(segments: &[Segment], closed: bool) -> Vec<Segment> {
    let n = segments.len();
    let joins = |i: usize, j: usize| match (segments.get(i), segments.get(j)) {
        (
            Some(&Segment::Arc {
                centre: c0,
                end,
                sense: s0,
                ..
            }),
            Some(&Segment::Arc {
                centre: c1,
                start,
                sense: s1,
                ..
            }),
        ) => c0 == c1 && s0 == s1 && end == start,
        _ => false,
    };
    if n < 2 {
        return segments.to_vec();
    }
    let wraps = |i: usize| closed && joins((i + n - 1) % n, i);
    if (0..n).all(wraps) {
        if let Some(&Segment::Arc {
            centre,
            start,
            sense,
            ..
        }) = segments.first()
            && turned(segments) < 1.5 * TURN_LIMIT
        {
            return vec![Segment::circle(
                centre,
                fmath::hypot(start.x - centre.x, start.y - centre.y),
                sense,
            )];
        }
        return segments.to_vec();
    }
    // Start at a segment no run comes into, so runs end at the loop's own seams.
    let begin = (0..n).find(|&i| !wraps(i)).unwrap_or(0);
    let order: Vec<usize> = (0..n).map(|k| (begin + k) % n).collect();
    let mut out = Vec::with_capacity(n);
    let mut k = 0;
    while k < n {
        let mut last = k;
        while let (Some(&a), Some(&b)) = (order.get(last), order.get(last + 1)) {
            if !joins(a, b) {
                break;
            }
            last += 1;
        }
        let run: Vec<Segment> = order
            .get(k..=last)
            .unwrap_or_default()
            .iter()
            .filter_map(|&j| segments.get(j).copied())
            .collect();
        match (run.first(), run.last()) {
            (
                Some(&Segment::Arc {
                    centre,
                    start,
                    sense,
                    ..
                }),
                Some(&Segment::Arc { end, .. }),
            ) if run.len() > 1 && turned(&run) < TURN_LIMIT => {
                out.push(Segment::arc(centre, start, end, sense));
            }
            _ => out.extend(run),
        }
        k = last + 1;
    }
    out
}

/// A run of arcs turning this far or more (a hair under a whole turn) is not one arc; a
/// whole loop of them, which turns a whole number of times, is its circle only when it turns
/// once (less than one and a half times this).
const TURN_LIMIT: f64 = 2.0 * core::f64::consts::PI - 1e-9;

/// How far a run of arcs of one circle turns, in radians: each arc's own sweep, from its
/// start to its end the way its sense runs, added up.
fn turned(run: &[Segment]) -> f64 {
    let tau = 2.0 * core::f64::consts::PI;
    run.iter()
        .map(|s| match *s {
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let a = fmath::atan2(start.y - centre.y, start.x - centre.x);
                let b = fmath::atan2(end.y - centre.y, end.x - centre.x);
                let d = if sense == crate::Sense::Forward {
                    b - a
                } else {
                    a - b
                };
                let d = d.rem_euclid(tau);
                if d == 0.0 { tau } else { d }
            }
            _ => tau,
        })
        .sum()
}
