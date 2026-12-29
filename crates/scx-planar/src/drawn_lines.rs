// Written for solidcorex. Apache-2.0.
//! Straight lines drawn on a region ([`InnerLine`]): the walks a face of the region with those
//! lines on it is bounded by ([`Region::walks_along`]), and the region of an outline that runs out
//! along a line and back over it ([`outline_region`]).
//!
//! A [`Region`] keeps its rule: its boundary runs over no place twice. A notch in a plate, both of
//! its long sides moved onto the line halfway between them, runs over that line twice and bounds
//! nothing there. What it leaves is the plate without the notch, and the line drawn on it: an edge
//! that the plate's face lies on both sides of, and that another sheet, standing on the plate along
//! that line, can share (issue #1378).

use core::f64::consts::TAU;

use scx_num::fmath::atan2;
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};

use crate::error::{PlanarError, SegmentRef};
use crate::region::{InnerLine, Region, held_ends};
use crate::segment::Segment;

/// A step of a walk round a region with lines drawn on it, the region on its left.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LinedStep {
    /// A segment of a loop, as the region runs it.
    Segment(SegmentRef),
    /// A line, by its index: from its first end to its second, or `back`.
    Line {
        /// The line.
        line: usize,
        /// Whether it is run from its second end to its first.
        back: bool,
    },
}

/// Where an end of a line drawn on a region is held.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LineEnd {
    /// The joint of a loop that this segment starts at.
    Joint(SegmentRef),
    /// A place inside the region, by its index in [`LinedWalks::places`].
    Inside(usize),
}

/// The boundary of a face of a region with lines drawn on it ([`Region::walks_along`]).
#[derive(Debug, Clone, PartialEq)]
pub struct LinedWalks {
    /// The walks. The outer loop's is the first; each line is in one of them, once each way.
    pub walks: Vec<Vec<LinedStep>>,
    /// Where each line's ends are held.
    pub ends: Vec<[LineEnd; 2]>,
    /// The places inside the region that lines end at.
    pub places: Vec<Point2>,
}

/// Why a face of a region cannot have the lines given drawn on it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LinesFault {
    /// The region does not hold them ([`Region::holds_lines`]): one lies outside it, or comes
    /// within the resolution of a loop or of another line away from a shared end, or that is not
    /// decided.
    NotHeld,
    /// With this line they cut the region in two, or close a ring in it: more faces than one.
    Cut {
        /// The line.
        line: usize,
    },
}

impl core::fmt::Display for LinesFault {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::NotHeld => write!(
                f,
                "a line drawn on the region leaves it, or touches its boundary or another line"
            ),
            Self::Cut { line } => write!(f, "line {line} cuts the region in two"),
        }
    }
}

impl core::error::Error for LinesFault {}

/// How far `to` lies clockwise from `from`, in `[0, 2 pi)`.
fn clockwise(from: Vec2, to: Vec2) -> f64 {
    let a = atan2(to.cross(from), from.dot(to));
    if a < 0.0 { a + TAU } else { a }
}

/// The way `s` leaves its start, and the way back into it from its end.
fn ways(s: &Segment) -> [Vec2; 2] {
    let way = |d: Vec2, beside: f64, end: Point2| {
        // no derivative there: a control point lies on the end
        let still = d == Vec2::new(0.0, 0.0);
        if still { s.point_at(beside) - end } else { d }
    };
    [
        way(s.derivative_at(0.0), 1e-3, s.start()),
        way(-s.derivative_at(1.0), 1.0 - 1e-3, s.end()),
    ]
}

/// The root of `i` in the forest `up`.
fn root(up: &[usize], mut i: usize) -> usize {
    while let Some(&j) = up.get(i).filter(|&&j| j != i) {
        i = j;
    }
    i
}

impl Region {
    /// The walks that bound a face of the region with `lines` drawn on it: each loop, the region on
    /// its left, going out along every line that starts at one of its joints and back, and a walk of
    /// its own round the lines that no loop reaches. A line from one loop to another joins the two
    /// into one walk. At a joint the walk takes the way next clockwise from the one it came by.
    ///
    /// # Errors
    ///
    /// [`LinesFault`].
    pub fn walks_along(&self, lines: &[InnerLine]) -> Result<LinedWalks, LinesFault> {
        let refs: Vec<SegmentRef> = self.walks().into_iter().flatten().collect();
        let loops: Vec<(SegmentRef, Segment)> = refs
            .into_iter()
            .filter_map(|r| Some((r, *self.in_loop(r.in_loop)?.segments().get(r.segment)?)))
            .collect();
        let only: Vec<Segment> = loops.iter().map(|(_, s)| *s).collect();
        let res = self.resolution().zone().mm();
        let held = held_ends(&only, lines, res).filter(|_| self.holds_lines(lines));
        let held = held.ok_or(LinesFault::NotHeld)?;

        let mut places: Vec<(Point2, u32)> = Vec::new();
        let mut ends = Vec::with_capacity(lines.len());
        for two in &held {
            let mut end = |e: usize| -> Option<LineEnd> {
                let e = two.get(e)?;
                if e.joint {
                    let at = loops.iter().find(|(_, s)| s.start() == e.at)?;
                    return Some(LineEnd::Joint(at.0));
                }
                let one = (e.at, e.name);
                let known = places.iter().position(|p| *p == one);
                Some(LineEnd::Inside(known.unwrap_or_else(|| {
                    places.push(one);
                    places.len() - 1
                })))
            };
            ends.push([
                end(0).ok_or(LinesFault::NotHeld)?,
                end(1).ok_or(LinesFault::NotHeld)?,
            ]);
        }

        // Each loop is one node and each place another: a line within one tree closes a ring.
        let node = |e: LineEnd| match e {
            LineEnd::Inside(k) => self.holes().len() + 1 + k,
            LineEnd::Joint(at) => match at.in_loop {
                crate::LoopId::Outer => 0,
                crate::LoopId::Hole(h) => 1 + h,
            },
        };
        let mut up: Vec<usize> = (0..=self.holes().len() + places.len()).collect();
        for (line, two) in ends.iter().enumerate() {
            let [a, b] = two.map(|e| root(&up, node(e)));
            if a == b {
                return Err(LinesFault::Cut { line });
            }
            if let Some(u) = up.get_mut(a) {
                *u = b;
            }
        }

        // The ways out of each end along the lines there, clockwise from outside the region.
        let out = |at: LineEnd| -> Vec<LinedStep> {
            let from = match at {
                LineEnd::Inside(_) => Vec2::new(1.0, 0.0),
                LineEnd::Joint(r) => {
                    let segment = |f: &dyn Fn(&Segment) -> bool| only.iter().find(|s| f(s));
                    let leaves = loops.iter().find(|(l, _)| *l == r).map(|(_, s)| s);
                    let place = leaves.map(Segment::start);
                    let arrives = segment(&|s| Some(s.end()) == place);
                    let (Some(leaves), Some(arrives)) = (leaves, arrives) else {
                        return Vec::new();
                    };
                    let ([leave, _], [_, arrive]) = (ways(leaves), ways(arrives));
                    let inside = clockwise(arrive, leave);
                    let half = if inside == 0.0 {
                        0.0
                    } else {
                        0.5 * (TAU - inside)
                    };
                    let (sin, cos) = (scx_num::fmath::sin(half), scx_num::fmath::cos(half));
                    Vec2::new(
                        arrive.x * cos - arrive.y * sin,
                        arrive.x * sin + arrive.y * cos,
                    )
                }
            };
            let mut ways: Vec<(f64, LinedStep)> = Vec::new();
            for (line, (two, [a, b])) in ends.iter().zip(&held).enumerate() {
                for back in [false, true] {
                    let (end, way) = if back {
                        (two[1], a.at - b.at)
                    } else {
                        (two[0], b.at - a.at)
                    };
                    if end == at {
                        ways.push((clockwise(from, way), LinedStep::Line { line, back }));
                    }
                }
            }
            ways.sort_by(|a, b| a.0.total_cmp(&b.0));
            ways.into_iter().map(|(_, s)| s).collect()
        };
        let next = |step: LinedStep| -> Option<LinedStep> {
            match step {
                LinedStep::Segment(r) => {
                    let end = loops.iter().find(|(l, _)| *l == r)?.1.end();
                    let at = loops.iter().find(|(_, s)| s.start() == end)?.0;
                    let first = out(LineEnd::Joint(at)).first().copied();
                    Some(first.unwrap_or(LinedStep::Segment(at)))
                }
                LinedStep::Line { line, back } => {
                    let two = ends.get(line)?;
                    let at = if back { two[0] } else { two[1] };
                    let ways = out(at);
                    let came = LinedStep::Line { line, back: !back };
                    let i = ways.iter().position(|w| *w == came)?;
                    match (ways.get(i + 1), at) {
                        (Some(&w), _) => Some(w),
                        (None, LineEnd::Joint(r)) => Some(LinedStep::Segment(r)),
                        (None, LineEnd::Inside(_)) => ways.first().copied(),
                    }
                }
            }
        };
        let along = |line| [false, true].map(|back| LinedStep::Line { line, back });
        let steps: Vec<LinedStep> = loops
            .iter()
            .map(|(r, _)| LinedStep::Segment(*r))
            .chain((0..lines.len()).flat_map(along))
            .collect();
        let mut walks: Vec<Vec<LinedStep>> = Vec::new();
        for &start in &steps {
            if walks.iter().flatten().any(|s| *s == start) {
                continue;
            }
            let mut walk = vec![start];
            let mut at = start;
            loop {
                at = next(at).ok_or(LinesFault::NotHeld)?;
                if at == start {
                    break;
                }
                if walk.len() >= steps.len() {
                    return Err(LinesFault::NotHeld);
                }
                walk.push(at);
            }
            walks.push(walk);
        }
        Ok(LinedWalks {
            walks,
            ends,
            places: places.into_iter().map(|(p, _)| p).collect(),
        })
    }
}

/// A corner of an outline being read: where it is, and its index among the corners given.
#[derive(Clone, Copy)]
struct Corner {
    at: Point2,
    given: u32,
}

/// How far `p` lies from the straight stretch from `a` to `b`.
fn off(p: Point2, a: Point2, b: Point2) -> f64 {
    let d = b - a;
    let t = (p - a).dot(d) / d.dot(d);
    p.distance(a + d * t.clamp(0.0, 1.0))
}

/// Takes the places where the closed outline `corners` runs out and straight back over itself out
/// of it, and gives the lines it ran over there, by the corners at their ends.
///
/// At such a tip, a corner or a side no longer than the resolution `res`, the two sides beside it
/// lie on one another as far as the shorter goes. That stretch is the line, and the outline goes on
/// from its foot; there may be the next tip, of a slit with a bend in it. A slit left alone, with no
/// area beside it, is lines only.
fn take_spurs(corners: &mut Vec<Corner>, res: f64) -> Vec<[Corner; 2]> {
    let mut lines: Vec<[Corner; 2]> = Vec::new();
    // `gone` is within the resolution of `kept`, or is the same place
    let merge = |lines: &mut Vec<[Corner; 2]>, kept: Corner, gone: Corner| {
        for end in lines.iter_mut().flatten() {
            if end.given == gone.given {
                *end = kept;
            }
        }
    };
    // round the outline until no corner is a tip
    let (mut i, mut plain) = (0, 0);
    while plain < corners.len() && corners.len() > 2 {
        let n = corners.len();
        let at = |k: usize| corners.get(k % n).copied();
        // The tip is corner `i`, or the short side from it to the next.
        let tip = [1, 2].into_iter().find_map(|wide| {
            let (c, last) = (at(i)?, at(i + wide - 1)?);
            let (a, b) = (at(i + n - 1)?, at(i + wide)?);
            if wide == 2 && (n < 4 || c.at.distance(last.at) > res) {
                return None;
            }
            let (to_a, to_b) = (c.at.distance(a.at), c.at.distance(b.at));
            let (near, far) = if to_a <= to_b { (a, b) } else { (b, a) };
            let back = to_a.min(to_b) > res && off(near.at, c.at, far.at) <= res;
            back.then_some((near, c, last, a, b))
        });
        let Some((near, c, last, a, b)) = tip else {
            (i, plain) = ((i + 1) % n, plain + 1);
            continue;
        };
        merge(&mut lines, c, last);
        lines.push([near, c]);
        let mut gone = vec![c.given, last.given];
        if a.at.distance(b.at) <= res {
            merge(&mut lines, a, b);
            gone.push(b.given);
        }
        corners.retain(|k| !gone.contains(&k.given));
        // the corners beside it may be the next tip
        i = corners.iter().position(|k| k.given == a.given).unwrap_or(0);
        plain = 0;
    }
    if let [a, b] = corners[..] {
        // out and back again, with nothing between
        lines.push([a, b]);
        corners.clear();
    } else if corners.len() == 1 {
        corners.clear();
    }
    lines
}

/// The region of an outline and its holes, each given by its corners in order, and the lines to
/// draw on it where the outline runs out along a line and straight back over it: a notch that was
/// closed onto the line halfway across it. A corner stays where such a line meets the outline. A
/// hole that is closed whole is lines only, away from every loop. An outline that does no such thing
/// gives [`Region::new`]'s region of its sides, and no lines.
///
/// The lines are named by their corners, counted through the outline and then each hole.
/// [`Region::walks_along`] gives the walks of a face with them.
///
/// # Errors
///
/// [`Region::new`]'s, of the outline as given where it has no such line, and else of what is left
/// of it; a side is named by the corner given that it starts at.
pub fn outline_region(
    outer: &[Point2],
    holes: &[Vec<Point2>],
    res: Resolution,
) -> Result<(Region, Vec<InnerLine>), PlanarError> {
    let sides = |c: &[Point2]| -> Vec<Segment> {
        let next = c.iter().cycle().skip(1);
        c.iter()
            .zip(next)
            .map(|(&a, &b)| Segment::line(a, b))
            .collect()
    };
    let given = Region::new(sides(outer), holes.iter().map(|h| sides(h)).collect(), res);
    let refused = match given {
        Ok(region) => return Ok((region, Vec::new())),
        Err(e) => e,
    };
    let finite = |p: &Point2| p.x.is_finite() && p.y.is_finite();
    if !core::iter::once(outer)
        .chain(holes.iter().map(Vec::as_slice))
        .flatten()
        .all(finite)
    {
        return Err(refused);
    }
    let zone = res.zone().mm();
    let mut count = 0_u32;
    let mut read = |c: &[Point2]| -> (Vec<Corner>, Vec<[Corner; 2]>, u32) {
        let first = count;
        let mut corners = Vec::with_capacity(c.len());
        for &at in c {
            corners.push(Corner { at, given: count });
            count = count.saturating_add(1);
        }
        let lines = take_spurs(&mut corners, zone);
        (corners, lines, first)
    };
    let mut found = Vec::new();
    let mut left = Vec::new();
    for (l, c) in core::iter::once(outer)
        .chain(holes.iter().map(Vec::as_slice))
        .enumerate()
    {
        let (corners, lines, first) = read(c);
        found.extend(lines);
        if l == 0 || !corners.is_empty() {
            left.push((l, corners, first));
        }
    }
    if found.is_empty() {
        return Err(refused);
    }
    let mut loops = left
        .iter()
        .map(|(_, c, _)| sides(&c.iter().map(|k| k.at).collect::<Vec<_>>()));
    let region = Region::new(loops.next().unwrap_or_default(), loops.collect(), res);
    // a hole closed whole is no hole of what is left
    let hole = |k: usize| left.get(1 + k).map_or(k, |(l, ..)| l - 1);
    let region = region.map_err(|e| {
        let e = match e {
            PlanarError::HoleOutside { hole: k } => PlanarError::HoleOutside { hole: hole(k) },
            PlanarError::HoleInHole { outer, inner } => PlanarError::HoleInHole {
                outer: hole(outer),
                inner: hole(inner),
            },
            e => e,
        };
        e.renamed(|at| {
            let k = match at.in_loop {
                crate::LoopId::Outer => 0,
                crate::LoopId::Hole(h) => 1 + h,
            };
            let Some((l, corners, first)) = left.get(k) else {
                return at;
            };
            let given = corners.get(at.segment).map(|c| (c.given - first) as usize);
            SegmentRef {
                in_loop: l
                    .checked_sub(1)
                    .map_or(crate::LoopId::Outer, crate::LoopId::Hole),
                segment: given.unwrap_or(at.segment),
            }
        })
    })?;
    let on_loop = |k: &Corner| {
        let mut corners = left.iter().flat_map(|(_, c, _)| c);
        corners.any(|c| c.given == k.given)
    };
    let lines = found
        .iter()
        .map(|two| InnerLine {
            ends: two.map(|k| k.at),
            names: two.map(|k| k.given),
            on_loop: [on_loop(&two[0]), on_loop(&two[1])],
            spread: 0.0,
        })
        .collect();
    Ok((region, lines))
}
