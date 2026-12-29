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
use std::collections::BTreeMap;

use scx_base::union_find::{join, root};
use scx_num::fmath::atan2;
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};

use crate::error::{PlanarError, SegmentRef};
use crate::region::{End, InnerLine, Region, held_ends};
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

/// The most pairs of a line with a side of the region, or with another line, that
/// [`Region::walks_along`] holds against each other.
pub const MAX_LINE_PAIRS: usize = 1 << 20;

/// Why a face of a region cannot have the lines given drawn on it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum LinesFault {
    /// The region does not hold them ([`Region::holds_lines`]): one lies outside it, or comes
    /// within the resolution of a loop or of another line away from a shared end, or that is not
    /// decided.
    NotHeld,
    /// Each line is held against every side and every other line, and that is more pairs than
    /// [`MAX_LINE_PAIRS`].
    TooMany {
        /// The pairs.
        pairs: usize,
    },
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
            Self::TooMany { pairs } => write!(
                f,
                "{pairs} pairs of a line with a side or another line: at most {MAX_LINE_PAIRS} are held"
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

impl Region {
    /// The walks that bound a face of the region with `lines` drawn on it: each of
    /// [`Region::walks`], the region on its left, going out along every line that starts at one of
    /// its joints and back, and a walk of its own round the lines that no loop reaches. A line from
    /// one walk to another joins the two into one. At a joint the walk takes the way next clockwise
    /// from the one it came by. Where the boundary touches itself, at a pinch, there is a joint for
    /// each part of the region there, and a line belongs to the one it runs into.
    ///
    /// # Errors
    ///
    /// [`LinesFault`].
    pub fn walks_along(&self, lines: &[InnerLine]) -> Result<LinedWalks, LinesFault> {
        // Each side: which it is, its walk, itself, and the sides after and before it there.
        let mut sides: Vec<Side> = Vec::new();
        let own = self.walks();
        let trees = own.len();
        for (of, walk) in own.into_iter().enumerate() {
            let (first, n) = (sides.len(), walk.len());
            for (i, at) in walk.into_iter().enumerate() {
                let segment = self
                    .in_loop(at.in_loop)
                    .and_then(|l| l.segments().get(at.segment));
                sides.push(Side {
                    at,
                    of,
                    segment: *segment.ok_or(LinesFault::NotHeld)?,
                    next: first + (i + 1) % n,
                    before: first + (i + n - 1) % n,
                });
            }
        }
        let pairs = lines.len().saturating_mul(sides.len() + lines.len());
        if pairs > MAX_LINE_PAIRS {
            return Err(LinesFault::TooMany { pairs });
        }
        let only: Vec<Segment> = sides.iter().map(|s| s.segment).collect();
        let res = self.resolution().zone().mm();
        let held = held_ends(&only, lines, res).filter(|_| self.holds_lines(lines));
        let held = held.ok_or(LinesFault::NotHeld)?;

        // Every joint is a node, by the side that starts there, and then every place inside. At a
        // pinch several start: a line is at the one whose part of the region it runs into.
        // (adding 0.0 makes the two zeros one)
        let bits = |p: Point2| ((p.x + 0.0).to_bits(), (p.y + 0.0).to_bits());
        let mut joints: BTreeMap<_, Vec<usize>> = BTreeMap::new();
        for (i, s) in sides.iter().enumerate() {
            joints.entry(bits(s.segment.start())).or_default().push(i);
        }
        let joint = |at: Point2, way: Vec2| {
            let [one] = joints.get(&bits(at))?[..] else {
                let beside = |&i: &usize| Some((beside(&sides, i, way)?, i));
                let all = joints.get(&bits(at))?.iter().filter_map(beside);
                return all.min_by(|a, b| a.0.total_cmp(&b.0)).map(|(_, i)| i);
            };
            Some(one)
        };
        let mut inside = BTreeMap::new();
        let mut places = Vec::new();
        let mut nodes = Vec::with_capacity(lines.len());
        for two in &held {
            let mut node = |e: End, far: End| {
                if e.joint {
                    return joint(e.at, far.at - e.at);
                }
                let k = *inside.entry((bits(e.at), e.name)).or_insert(places.len());
                if k == places.len() {
                    places.push(e.at);
                }
                Some(sides.len() + k)
            };
            let [a, b] = *two;
            let [a, b] = [node(a, b), node(b, a)];
            nodes.push([a.ok_or(LinesFault::NotHeld)?, b.ok_or(LinesFault::NotHeld)?]);
        }

        // Each walk is one tree, loops that touch being one, and each place another: a line within
        // one tree closes a ring.
        let tree = |n: usize| {
            sides
                .get(n)
                .map_or_else(|| trees + (n - sides.len()), |s| s.of)
        };
        let mut up: Vec<usize> = (0..trees + places.len()).collect();
        for (line, two) in nodes.iter().enumerate() {
            let [a, b] = two.map(|n| root(&mut up, tree(n)));
            if a == b {
                return Err(LinesFault::Cut { line });
            }
            join(&mut up, a, b);
        }

        // At each node the ways out along the lines there, clockwise from outside the region.
        let mut out: Vec<Vec<(f64, usize)>> = vec![Vec::new(); sides.len() + places.len()];
        for (line, (two, [a, b])) in nodes.iter().zip(&held).enumerate() {
            for (back, (&n, way)) in two.iter().zip([b.at - a.at, a.at - b.at]).enumerate() {
                let from = match sides.get(n) {
                    Some(s) => outside(&s.segment, sides.get(s.before).map(|b| &b.segment)),
                    None => Vec2::new(1.0, 0.0),
                };
                if let Some(ways) = out.get_mut(n) {
                    ways.push((clockwise(from, way), sides.len() + 2 * line + back));
                }
            }
        }
        // Steps are numbered: the sides, then each line out and back. After each side comes the
        // first way out of the joint it ends at, after a way back into a node the next one there.
        let steps = sides.len() + 2 * lines.len();
        let mut after: Vec<usize> = sides.iter().map(|s| s.next).collect();
        after.resize(steps, 0);
        let back = |step: usize| sides.len() + ((step - sides.len()) ^ 1);
        for (n, ways) in out.iter_mut().enumerate() {
            ways.sort_by(|a, b| a.0.total_cmp(&b.0));
            let Some(&(_, first)) = ways.first() else {
                continue;
            };
            // past the last way: the side that starts at the joint, or round again
            let onward = ways.iter().skip(1).map(|w| w.1);
            let end = if n < sides.len() { n } else { first };
            for (&(_, way), next) in ways.iter().zip(onward.chain([end])) {
                if let Some(a) = after.get_mut(back(way)) {
                    *a = next;
                }
            }
            if let Some(a) = sides.get(n).and_then(|s| after.get_mut(s.before)) {
                *a = first;
            }
        }
        let step = |i: usize| match sides.get(i) {
            Some(s) => LinedStep::Segment(s.at),
            None => LinedStep::Line {
                line: (i - sides.len()) / 2,
                back: !(i - sides.len()).is_multiple_of(2),
            },
        };
        let mut walked = vec![false; steps];
        let mut walks: Vec<Vec<LinedStep>> = Vec::new();
        for start in 0..steps {
            let mut walk = Vec::new();
            let mut at = start;
            // `after` is one to one, so a walk ends where it began
            while let Some(w) = walked.get_mut(at).filter(|w| !**w) {
                *w = true;
                walk.push(step(at));
                at = after.get(at).copied().unwrap_or(start);
            }
            if !walk.is_empty() {
                walks.push(walk);
            }
        }
        let end = |n: usize| match sides.get(n) {
            Some(s) => LineEnd::Joint(s.at),
            None => LineEnd::Inside(n - sides.len()),
        };
        Ok(LinedWalks {
            walks,
            ends: nodes.iter().map(|two| two.map(end)).collect(),
            places,
        })
    }
}

/// A side of a region's walks, in the order they run.
struct Side {
    at: SegmentRef,
    /// The walk, by its number.
    of: usize,
    segment: Segment,
    next: usize,
    before: usize,
}

/// How far beside the region's part at the joint that side `i` starts at the way `to` leaves: not at
/// all for the part it runs into, but for rounding.
fn beside(sides: &[Side], i: usize, to: Vec2) -> Option<f64> {
    let s = sides.get(i)?;
    let [_, arrive] = ways(&sides.get(s.before)?.segment);
    let [leave, _] = ways(&s.segment);
    let inside = clockwise(arrive, leave);
    let inside = if inside == 0.0 { TAU } else { inside };
    let to = clockwise(arrive, to);
    Some(if to <= inside {
        0.0
    } else {
        (to - inside).min(TAU - to)
    })
}

/// A way outside the region from the joint that `leaves` starts at and `arrives` ends at: halfway
/// clockwise from the side that leaves to the one that arrives, the region on the left of both.
fn outside(leaves: &Segment, arrives: Option<&Segment>) -> Vec2 {
    let [leave, _] = ways(leaves);
    let [_, arrive] = arrives.map_or([leave; 2], ways);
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

/// How far `p` lies from the straight stretch from `a` to `b`.
fn off(p: Point2, [a, b]: [Point2; 2]) -> f64 {
    let d = b - a;
    let long = d.dot(d);
    if long == 0.0 {
        return p.distance(a);
    }
    p.distance(a + d * ((p - a).dot(d) / long).clamp(0.0, 1.0))
}

/// The corners of a closed outline that are left, each with its neighbours, while the places where
/// it runs out and straight back over itself are taken out of it.
struct Outline {
    at: Vec<Point2>,
    /// The corners before and after each.
    beside: Vec<[usize; 2]>,
    /// The side as given that the one from each corner to the next lies on.
    side: Vec<[Point2; 2]>,
    left: Vec<bool>,
    count: usize,
    /// The corner each stands for now: itself, or the one it was taken to be the same place as.
    same: Vec<usize>,
    /// The lines it ran over, by the corners at their ends.
    lines: Vec<[usize; 2]>,
    /// The resolution.
    res: f64,
}

impl Outline {
    fn new(at: &[Point2], res: f64) -> Self {
        let n = at.len();
        let next = at.iter().copied().cycle().skip(1);
        Self {
            at: at.to_vec(),
            beside: (0..n).map(|i| [(i + n - 1) % n, (i + 1) % n]).collect(),
            side: at.iter().zip(next).map(|(&a, b)| [a, b]).collect(),
            left: vec![true; n],
            count: n,
            same: (0..n).collect(),
            lines: Vec::new(),
            res,
        }
    }

    /// Whether `far`, a distance of `p` from something as near the origin, is less than the
    /// resolution by more than it rounds.
    fn thin(&self, far: f64, p: Point2) -> bool {
        far + 16.0 * f64::EPSILON * (p.x.abs() + p.y.abs() + self.res) < self.res
    }

    /// Takes corner `gone` out. The side to the next corner then starts at the one before it, and
    /// lies on `side`.
    fn drop(&mut self, gone: usize, side: Option<[Point2; 2]>) -> Option<()> {
        let [a, b] = *self.beside.get(gone)?;
        *self.beside.get_mut(a)?.get_mut(1)? = b;
        *self.beside.get_mut(b)?.get_mut(0)? = a;
        *self.side.get_mut(a)? = side?;
        *self.left.get_mut(gone)? = false;
        self.count -= 1;
        Some(())
    }

    /// Where the outline runs out to corner `c` and straight back, takes the stretch the two sides
    /// share out of it, and gives the corner it goes on from.
    fn take(&mut self, c: usize) -> Option<usize> {
        if self.count < 3 || !*self.left.get(c)? {
            return None;
        }
        let at = |k: usize| self.at.get(k).copied();
        // The tip is the corner, or the side from it to the next.
        let tip = [false, true].into_iter().find_map(|wide| {
            let [a, next] = *self.beside.get(c)?;
            let last = if wide { next } else { c };
            let [_, b] = *self.beside.get(last)?;
            if wide && (self.count < 4 || !self.thin(at(c)?.distance(at(last)?), at(c)?)) {
                return None;
            }
            let (to_a, to_b) = (at(c)?.distance(at(a)?), at(last)?.distance(at(b)?));
            // The nearer end is held against the side as given across from it.
            let (near, across) = if to_a <= to_b {
                (a, *self.side.get(last)?)
            } else {
                (b, *self.side.get(a)?)
            };
            let back = to_a.min(to_b) > self.res && self.thin(off(at(near)?, across), at(near)?);
            back.then_some((near, last, a, b, across))
        });
        let (near, last, a, b, across) = tip?;
        self.lines.push([near, c]);
        if last != c {
            *self.same.get_mut(last)? = c;
            self.drop(last, self.side.get(last).copied())?;
        }
        self.drop(c, Some(across))?;
        if self.thin(self.at.get(a)?.distance(*self.at.get(b)?), *self.at.get(a)?) {
            *self.same.get_mut(b)? = a;
            self.drop(b, self.side.get(b).copied())?;
        }
        Some(a)
    }

    /// Takes every such place out: the corners left, and the lines the outline ran over, by the
    /// corners at their ends. `None` for an outline that is no longer than the resolution.
    ///
    /// At a tip, a corner or a side shorter than the resolution, the two sides beside it lie on one
    /// another as far as the shorter goes. That stretch is the line, and the outline goes on from
    /// its foot; there may be the next tip, of a slit with a bend in it. The corner at each foot is
    /// held against the side across from it as it was given, so what is taken is thinner than the
    /// resolution all along: between two feet each side is straight. A slit left alone, with no area
    /// beside it, is lines only.
    fn read(mut self) -> Option<(Vec<usize>, Vec<[usize; 2]>)> {
        let mut look: Vec<usize> = (0..self.at.len()).rev().collect();
        while let Some(c) = look.pop() {
            if let Some(a) = self.take(c) {
                // the corners about the foot may be the next tip
                let before = self.beside.get(a).map(|b| b[0]);
                look.extend(before);
                look.push(a);
            }
        }
        let mut left: Vec<usize> = (0..self.at.len())
            .filter(|&i| self.left.get(i) == Some(&true))
            .collect();
        if let [a, b] = left[..] {
            // out and back again, with nothing between
            if self.at.get(a)?.distance(*self.at.get(b)?) <= self.res {
                return None;
            }
            self.lines.push([a, b]);
        }
        if left.len() < 3 {
            left.clear();
        }
        if left.is_empty() && self.lines.is_empty() {
            return None;
        }
        let same = &mut self.same;
        let lines = self.lines.iter().map(|l| l.map(|k| root(same, k)));
        let lines = lines.collect();
        Some((left, lines))
    }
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
/// of it; a side is named by the corner given that it starts at. What is taken out is thinner than
/// the resolution all along: a notch as wide as the resolution at one place, or wider, is refused as
/// it was given.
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
    // Of each loop that is left: which it is and its corners. The lines are named by the corners,
    // counted through all the loops.
    let mut left: Vec<(usize, &[Point2], Vec<usize>)> = Vec::new();
    let mut lines = Vec::new();
    let mut first = 0;
    for (l, c) in core::iter::once(outer)
        .chain(holes.iter().map(Vec::as_slice))
        .enumerate()
    {
        // One no longer than the resolution stays as it was given: [`Region::new`] refuses and
        // names it.
        let read = Outline::new(c, res.zone().mm()).read();
        let (corners, over) = read.unwrap_or_else(|| ((0..c.len()).collect(), Vec::new()));
        let mut stays = vec![false; c.len()];
        for &k in &corners {
            if let Some(s) = stays.get_mut(k) {
                *s = true;
            }
        }
        for two in over {
            let end = |k: usize| c.get(k).copied();
            let [Some(a), Some(b)] = two.map(end) else {
                return Err(refused);
            };
            lines.push(InnerLine {
                ends: [a, b],
                names: two.map(|k| u32::try_from(first + k).unwrap_or(u32::MAX)),
                on_loop: two.map(|k| stays.get(k) == Some(&true)),
                spread: 0.0,
            });
        }
        first += c.len();
        if l == 0 || !corners.is_empty() || c.is_empty() {
            left.push((l, c, corners));
        }
    }
    if lines.is_empty() {
        return Err(refused);
    }
    let mut loops = left.iter().map(|(_, c, corners)| {
        let at: Vec<Point2> = corners.iter().filter_map(|&k| c.get(k).copied()).collect();
        sides(&at)
    });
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
            PlanarError::Empty {
                in_loop: crate::LoopId::Hole(k),
            } => PlanarError::Empty {
                in_loop: crate::LoopId::Hole(hole(k)),
            },
            e => e,
        };
        e.renamed(|at| {
            let k = match at.in_loop {
                crate::LoopId::Outer => 0,
                crate::LoopId::Hole(h) => 1 + h,
            };
            let Some((l, _, corners)) = left.get(k) else {
                return at;
            };
            let given = corners.get(at.segment).copied();
            SegmentRef {
                in_loop: l
                    .checked_sub(1)
                    .map_or(crate::LoopId::Outer, crate::LoopId::Hole),
                segment: given.unwrap_or(at.segment),
            }
        })
    })?;
    Ok((region, lines))
}
