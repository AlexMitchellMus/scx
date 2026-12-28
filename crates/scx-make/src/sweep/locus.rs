// Written for solidcorex. Apache-2.0.
//! Where the two runs of a swept profile meet at a sharp corner between lines and arcs of one
//! plane (the pin's `cad_geom::path_corner`, #40620).
//!
//! A point of the profile keeps its distance `d` from the path, so on each side of the corner
//! it runs on the path's curve moved `d` square to itself. On the inside of the corner the two
//! moved curves cross where the point is `d` from both sides, so the runs meet on the locus of
//! the points equally far from the two sides: between two lines the line halving the corner,
//! between a line and an arc a parabola (its focus the arc's centre), between two arcs an
//! ellipse or a hyperbola (its foci the two centres). The plane halving the corner touches that
//! locus at the corner only, and a cut on it loses what lies between the two. On the outside
//! the profile goes straight on from both sides and the runs meet on the plane.
//!
//! The locus is followed from the corner inward, one conic for each pair of path pieces its feet
//! stand on, until the profile reaches no farther or the two feet stand opposite each other,
//! where the distance stops growing: farther in, the two sides leave nothing between them. Past
//! the end of a side it goes on beside the straight line on from there (the profile swept on to
//! the mitre at that end), if it leaves the profile within [`GOES_ON`] of its reach; else only
//! as far as the run is swept on there.
//!
//! The runs are cut on the plane (module `cornered`), so a sweep whose profile reaches to where
//! the two part by more than shows in its volume is refused: module `flat_loss` says by how much.

use core::f64::consts::TAU;

use scx_num::fmath;
use scx_num::vector2d::{UnitVec2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::loop_corner::circles_cross;
use scx_planar::sketch_geom::Circle;

use crate::frames::{G1_TANGENTS, Piece};

/// How far past a side's end the locus may go on to leave the profile, in what the profile
/// reaches in: enough for lines at up to 150 degrees (the pin's `GOES_ON`).
const GOES_ON: f64 = 4.0;

/// Two feet stand opposite each other at the end of a piece where the directions in from them
/// are opposite but for this (radians, the pin's `OPPOSED`): the joints of a smooth side may
/// be out of tangent by as much.
const OPPOSED: f64 = 1e-3;

/// An arc of a [`Step`]: its angle at the end nearer the corner, the angle it turns by going
/// away from the corner, and 1 where its centre lies to the inside of the corner, else -1.
#[derive(Clone, Copy, Debug)]
pub(super) struct Round {
    pub(super) centre: Vec2,
    pub(super) radius: f64,
    pub(super) turn: f64,
    pub(super) toward: f64,
}

/// What a cutter takes in the corner's plane: the points `p` of `n . p <= most` for each.
pub(super) type Cut = [(Vec2, f64); 4];

/// A path piece followed away from the corner, in the corner's plane.
#[derive(Clone, Copy, Debug)]
pub(super) struct Step {
    pub(super) from: Vec2,
    pub(super) to: Vec2,
    /// The unit directions at its two ends, away from the corner.
    pub(super) ways: [Vec2; 2],
    /// 1 where the inside of the corner is on the left going away from it, else -1.
    pub(super) left: f64,
    pub(super) length: f64,
    pub(super) round: Option<Round>,
}

impl Step {
    /// Whether `next`, the piece after it, goes on along its line or circle.
    fn goes_on(&self, next: &Self, zone: f64) -> bool {
        match (self.round, next.round) {
            (None, None) => true,
            (Some(a), Some(b)) => {
                (a.centre - b.centre).length() <= zone && a.toward * b.toward > 0.0
            }
            _ => false,
        }
    }

    /// The straight line on past the piece's far end, `length` long.
    pub(super) fn beyond(&self, length: f64) -> Self {
        let [_, way] = self.ways;
        Self {
            from: self.to,
            to: self.to + way * length,
            ways: [way; 2],
            length,
            round: None,
            left: self.left,
        }
    }

    /// How much it bends to the corner's inside, by its length.
    pub(super) fn bend(&self) -> f64 {
        self.round.map_or(0.0, |r| r.toward / r.radius)
    }

    /// The unit normals to the inside at its two ends.
    pub(super) fn normals(&self) -> [Vec2; 2] {
        self.ways.map(|w| w.perp() * self.left)
    }

    /// How far inside the path `p` lies, from this piece carried on along its line or circle.
    pub(super) fn level(&self, p: Vec2) -> f64 {
        match self.round {
            None => (p - self.from).dot(self.normals()[0]),
            Some(r) => r.toward * (r.radius - (p - r.centre).length()),
        }
    }

    /// The unit direction [`Step::level`] grows in at `p`.
    fn inward(&self, p: Vec2) -> Option<Vec2> {
        match self.round {
            None => Some(self.normals()[0]),
            Some(r) => Some((r.centre - p).normalized()?.as_vec() * r.toward),
        }
    }

    /// How far along the piece, from its end nearer the corner, the foot of `p` lies: negative
    /// before that end on a line, past the piece's length there on an arc.
    pub(super) fn along(&self, p: Vec2) -> f64 {
        match self.round {
            None => (p - self.from).dot(self.ways[0]),
            Some(r) => {
                let (u, v) = (self.from - r.centre, p - r.centre);
                let turned = fmath::atan2(u.cross(v), u.dot(v)) * r.turn.signum();
                // a foot that little before the start is at the start: the joints are only
                // that smooth
                let whole = if turned < -G1_TANGENTS {
                    turned + TAU
                } else {
                    turned.max(0.0)
                };
                whole * r.radius
            }
        }
    }

    /// The circle of the points at `level`; `None` for a line.
    fn circle_at(&self, level: f64) -> Option<Circle> {
        self.round.map(|r| Circle {
            centre: r.centre.to_point(),
            radius: r.radius - r.toward * level,
        })
    }

    /// How far along the piece the curve moved `level` in from it first crosses the line through
    /// the corner along the unit `way`; `None` where it does not.
    pub(super) fn crossed(&self, way: Vec2, level: f64) -> Option<f64> {
        let slack = 1e-9 * (1.0 + self.length);
        let points = match self.round {
            None => {
                let n = self.normals()[0];
                vec![way * ((level + n.dot(self.from)) / n.dot(way))]
            }
            Some(r) => {
                let radius = r.radius - r.toward * level;
                let on = r.centre.dot(way);
                let off = r.centre.cross(way).abs();
                let half = (radius - off) * (radius + off);
                if radius <= 0.0 || half < 0.0 {
                    return None;
                }
                let half = half.sqrt();
                vec![way * (on - half), way * (on + half)]
            }
        };
        points
            .into_iter()
            .filter(|p| p.is_finite() && p.dot(way) >= 0.0)
            .map(|p| self.along(p))
            .filter(|s| *s >= -slack && *s <= self.length + slack)
            .min_by(f64::total_cmp)
    }

    /// The point `along` the piece moved `level` in.
    pub(super) fn place(&self, along: f64, level: f64) -> Vec2 {
        match self.round {
            None => self.from + self.ways[0] * along + self.normals()[0] * level,
            Some(r) => {
                let (sin, cos) = fmath::sin_cos(r.turn.signum() * along / r.radius);
                let spoke = (self.from - r.centre) * (1.0 - r.toward * level / r.radius);
                r.centre + spoke * cos + spoke.perp() * sin
            }
        }
    }

    /// How far in from the far end of `self`, square to it, a point lies as far from `other`.
    fn level_over_end(&self, other: &Self) -> f64 {
        let n = self.normals()[1];
        match other.round {
            None => {
                let m = other.normals()[0];
                m.dot(self.to - other.from) / (1.0 - m.dot(n))
            }
            Some(r) => {
                // |e + n t| = radius - toward t, e from the centre: the squares of t cancel
                let e = self.to - r.centre;
                (r.radius - e.length()) * (r.radius + e.length())
                    / (2.0 * (e.dot(n) + r.toward * r.radius))
            }
        }
    }
}

/// The points at `level` from both pieces.
fn both_at(a: &Step, b: &Step, level: f64) -> Vec<Vec2> {
    let line_circle = |l: &Step, c: Circle| {
        let centre = c.centre.to_vec();
        let foot = centre - l.normals()[0] * (l.level(centre) - level);
        let off = (centre - foot).length();
        let half = (c.radius - off) * (c.radius + off);
        if half < 0.0 {
            return Vec::new();
        }
        let half = l.ways[0] * half.sqrt();
        vec![foot - half, foot + half]
    };
    match (a.circle_at(level), b.circle_at(level)) {
        (None, None) => {
            let (n, m) = (a.normals()[0], b.normals()[0]);
            let (p, q) = (level + n.dot(a.from), level + m.dot(b.from));
            vec![(m.perp() * -p + n.perp() * q) * (1.0 / n.cross(m))]
        }
        (None, Some(c)) if c.radius > 0.0 => line_circle(a, c),
        (Some(c), None) if c.radius > 0.0 => line_circle(b, c),
        (Some(c), Some(e)) if c.radius > 0.0 && e.radius > 0.0 => {
            circles_cross(c, e, 0.0, a.from.to_point()).map_or_else(Vec::new, |p| {
                // and its mirror image in the line of the centres
                let u = (e.centre - c.centre)
                    .normalized()
                    .map_or(Vec2::new(0.0, 0.0), UnitVec2::as_vec);
                let w = p - c.centre;
                vec![p.to_vec(), c.centre.to_vec() + u * (2.0 * w.dot(u)) - w]
            })
        }
        _ => Vec::new(),
    }
}

/// The points whose feet on the two pieces stand opposite each other, each with its level.
fn opposite(a: &Step, b: &Step) -> Vec<(Vec2, f64)> {
    let line_arc = |l: &Step, r: Round| {
        let h = l.level(r.centre);
        let level = 0.5 * (h + r.toward * r.radius);
        vec![(r.centre + l.normals()[0] * (level - h), level)]
    };
    match (a.round, b.round) {
        (None, None) => Vec::new(),
        (None, Some(r)) => line_arc(a, r),
        (Some(r), None) => line_arc(b, r),
        (Some(r), Some(q)) => {
            let Some((apart, u)) = (q.centre - r.centre).length_and_unit() else {
                return Vec::new();
            };
            [1.0, -1.0]
                .into_iter()
                .map(|s| {
                    let t = -r.toward * q.toward * s;
                    let level = 0.5 * r.toward * s * (s * r.radius - apart - t * q.radius);
                    let at = r.centre + u.as_vec() * (s * (r.radius - r.toward * level));
                    (at, level)
                })
                .collect()
        }
    }
}

/// A stretch of the locus: the steps its feet stand on, and the level it ends at.
#[derive(Clone, Copy, Debug)]
pub(super) struct Stretch {
    feet: [usize; 2],
    to: f64,
}

/// The locus on the inside of a corner ([`Corner::locus`]).
pub(super) struct Locus {
    /// The steps of each side it was followed beside, the straight run past its end last.
    sides: [Vec<Step>; 2],
    /// By side, how many of its first steps are straight.
    straight: [usize; 2],
    /// In order; none ends at a lower level than one before it.
    stretches: Vec<Stretch>,
    level: f64,
}

impl Locus {
    /// How far along the two sides, `first` their first pieces, the feet of its point `level` in
    /// stand. `None` where no point there is that far from both, past its end, and where a foot
    /// is on a later piece than the first, but for a straight one the first goes on along.
    pub(super) fn feet(&self, level: f64, first: &[Step; 2]) -> Option<[f64; 2]> {
        if level >= self.level {
            return None;
        }
        let s = self
            .stretches
            .get(self.stretches.partition_point(|s| s.to < level))?;
        let [a, b] = &self.sides;
        let [i, j] = s.feet;
        let [m, n] = self.straight;
        if !((i == 0 || i < m) && (j == 0 || j < n)) {
            return None;
        }
        let [p, q] = first;
        // two arcs, or an arc and a line, meet once more behind the corner
        let slack = 1e-9 * (1.0 + a.get(i)?.length.min(b.get(j)?.length) + level);
        let gone = |z: &Vec2| p.along(*z) + q.along(*z);
        let at = both_at(p, q, level)
            .into_iter()
            .filter(|z| p.along(*z) >= -slack && q.along(*z) >= -slack)
            .min_by(|x, y| gone(x).total_cmp(&gone(y)))?;
        Some([p.along(at), q.along(at)])
    }
}

/// A sharp corner between two smooth sides of a path, as far as each is made of lines and arcs
/// in the corner's plane.
#[derive(Clone, Debug)]
pub(super) struct Corner {
    /// The corner, the unit axis the path turns about there by the right hand, the way into it
    /// and the direction square to both, on the inside.
    at: Point3,
    axis: Vec3,
    x: Vec3,
    y: Vec3,
    /// Each side's steps, from the corner away.
    pub(super) sides: [Vec<Step>; 2],
    /// Whether they are the whole side.
    whole: [bool; 2],
}

impl Corner {
    /// The corner at `at` between the ways `into` and `out`, `before` the pieces of the smooth
    /// side into it from the corner back, `after` those out of it from the corner on. `None`
    /// where a side does not start there with a line or an arc in the plane of the two ways.
    pub(super) fn new<'a>(
        at: Point3,
        (into, out): (UnitVec3, UnitVec3),
        before: impl Iterator<Item = &'a Piece>,
        after: impl Iterator<Item = &'a Piece>,
        zone: f64,
    ) -> Option<Self> {
        let x = into.as_vec();
        let axis = x.cross(out.as_vec()).normalized()?.as_vec();
        let mut c = Self {
            at,
            axis,
            x,
            y: axis.cross(x),
            sides: [Vec::new(), Vec::new()],
            whole: [true; 2],
        };
        let (back, back_whole) = c.steps(before, -1.0, zone);
        let (on, on_whole) = c.steps(after, 1.0, zone);
        if back.is_empty() || on.is_empty() {
            return None;
        }
        c.sides = [back, on];
        c.whole = [back_whole, on_whole];
        Some(c)
    }

    fn local(&self, p: Point3) -> Vec2 {
        let d = p - self.at;
        Vec2::new(d.dot(self.x), d.dot(self.y))
    }

    /// The unit axis the path turns about there.
    pub(super) const fn axis(&self) -> Vec3 {
        self.axis
    }

    /// The unit direction to the inside of the corner, square to the path on the way out.
    pub(super) fn inward(&self, out: UnitVec3) -> Vec3 {
        self.axis.cross(out.as_vec())
    }

    /// `pieces`, from the corner away, as steps in the corner's plane, as far as each is one,
    /// and whether that is all of them. `left` is -1 for the side into the corner, whose pieces
    /// are followed against their own way.
    fn steps<'a>(
        &self,
        pieces: impl Iterator<Item = &'a Piece>,
        left: f64,
        zone: f64,
    ) -> (Vec<Step>, bool) {
        let mut out: Vec<Step> = Vec::new();
        for p in pieces {
            let Some(step) = self.step(p, left, zone) else {
                return (out, false);
            };
            // a piece split in two is one
            match out.last_mut() {
                Some(l) if l.goes_on(&step, zone) => {
                    l.to = step.to;
                    l.ways[1] = step.ways[1];
                    l.length += step.length;
                    if let (Some(a), Some(b)) = (&mut l.round, step.round) {
                        a.turn += b.turn;
                    }
                }
                _ => out.push(step),
            }
        }
        (out, true)
    }

    /// `piece` as a step in the corner's plane; `left` is -1 for one followed against its way.
    pub(super) fn step(&self, piece: &Piece, left: f64, zone: f64) -> Option<Step> {
        let (start, end) = super::cornered::ends(piece);
        let flat = |p: Point3| (p - self.at).dot(self.axis).abs() <= zone;
        if !(flat(start) && flat(end)) {
            return None;
        }
        let round = match *piece {
            Piece::Line { .. } => None,
            Piece::Arc {
                centre,
                axis,
                start,
                angle,
            } => {
                let k = axis.as_vec();
                let radius = (start - centre).length();
                if !flat(centre) || k.cross(self.axis).length() * radius > zone {
                    return None;
                }
                let sweep = angle * k.dot(self.axis).signum();
                Some(Round {
                    centre: self.local(centre),
                    radius,
                    turn: left * sweep,
                    // to the left of the path where it turns to the left
                    toward: sweep.signum(),
                })
            }
            Piece::Helix { .. } => return None,
        };
        let (a, b) = piece.tangents()?;
        let way = |t: UnitVec3| {
            let t = t.as_vec();
            Some(
                Vec2::new(t.dot(self.x), t.dot(self.y))
                    .normalized()?
                    .as_vec()
                    * left,
            )
        };
        let (from, to, ways) = if left > 0.0 {
            (start, end, [way(a)?, way(b)?])
        } else {
            (end, start, [way(b)?, way(a)?])
        };
        let (from, to) = (self.local(from), self.local(to));
        let length = round.map_or_else(|| (to - from).length(), |r| r.radius * r.turn.abs());
        (length > zone).then_some(Step {
            from,
            to,
            ways,
            left,
            length,
            round,
        })
    }

    /// The corner's plane's coordinates of the direction `n`.
    pub(super) fn flat(&self, n: Vec3) -> Vec2 {
        Vec2::new(n.dot(self.x), n.dot(self.y))
    }

    /// The locus for a profile reaching `inner` to the inside, the runs swept straight on past
    /// the far end of each side by `past`, `None` where the path ends. `None` where it is not
    /// known that far in.
    pub(super) fn locus_to(&self, inner: f64, past: [Option<f64>; 2], zone: f64) -> Option<Locus> {
        let reach = inner + 0.05 * inner + 1e-3;
        let past = past.map(|p| p.unwrap_or(0.0));
        let (on, ended) =
            self.followed(inner, reach, past.map(|p| p.max(GOES_ON * inner)), zone)?;
        if ended {
            Some(self.followed(inner, reach, past, zone)?.0)
        } else {
            Some(on)
        }
    }

    /// The unit direction halving the corner, to its inside.
    pub(super) fn halving(&self) -> Option<Vec2> {
        let [before, after] = &self.sides;
        let halving = before.first()?.normals()[0] + after.first()?.normals()[0];
        Some(halving.normalized()?.as_vec())
    }

    /// The locus for a profile reaching `inner` to the inside, followed to `reach`, each side
    /// going straight on past its end by `past`; and whether it ends inside the profile
    /// because a side does.
    fn followed(
        &self,
        inner: f64,
        mut reach: f64,
        past: [f64; 2],
        zone: f64,
    ) -> Option<(Locus, bool)> {
        let mut sides = self.sides.clone();
        for ((side, whole), past) in sides.iter_mut().zip(self.whole).zip(past) {
            if whole && past > zone {
                side.extend(side.last().map(|s| s.beyond(past)));
            }
        }
        let [before, after] = &sides;
        let (mut i, mut j) = (0, 0);
        let (mut p, mut level) = (Vec2::new(0.0, 0.0), 0.0);
        let mut stretches = Vec::new();
        for _ in 0..before.len() + after.len() {
            // (none left: a side that goes on in a way not known here)
            let (a, b) = (before.get(i)?, after.get(j)?);
            for r in [a, b].iter().filter_map(|s| s.round) {
                if r.toward > 0.0 {
                    if r.radius <= inner + zone {
                        return None;
                    }
                    reach = reach.min(0.5 * (inner + r.radius));
                }
            }
            // where this pair's stretch may end: over the end of either piece, at the reach, or
            // where the feet stand opposite; the last two end the locus for good
            let mut ends: Vec<(Vec2, f64, bool)> = [(a, b), (b, a)]
                .into_iter()
                .map(|(s, o)| {
                    let level = s.level_over_end(o);
                    let n = s.normals()[1];
                    let q = s.to + n * level;
                    let opposed = o.inward(q).is_some_and(|m| (m + n).length() <= OPPOSED);
                    (q, level, opposed)
                })
                .collect();
            ends.extend(both_at(a, b, reach).into_iter().map(|q| (q, reach, true)));
            ends.extend(opposite(a, b).into_iter().map(|(q, l)| (q, l, true)));
            let slack = 1e-9 * (1.0 + a.length.min(b.length) + reach);
            let (from_a, from_b) = (a.along(p), b.along(p));
            ends.retain(|(q, l, _)| {
                let (on_a, on_b) = (a.along(*q), b.along(*q));
                q.is_finite()
                    && *l > level - slack
                    && *l <= reach + slack
                    && (a.level(*q) - l).abs() <= slack
                    && (b.level(*q) - l).abs() <= slack
                    && on_a >= from_a - slack
                    && on_a <= a.length + slack
                    && on_b >= from_b - slack
                    && on_b <= b.length + slack
            });
            // the first of them the locus comes to, going away from the corner on both sides;
            // of those in one place, one it ends at for good
            let gone = |e: &(Vec2, f64, bool)| a.along(e.0) + b.along(e.0);
            let first = *ends.iter().min_by(|x, y| gone(x).total_cmp(&gone(y)))?;
            let near = gone(&first) + 4.0 * slack;
            let (q, l, last) = *ends
                .iter()
                .find(|e| e.2 && gone(e) <= near)
                .unwrap_or(&first);
            (p, level) = (q, l);
            // (one may end by the slack under the one before it: no level is its own)
            let before_it = stretches
                .last()
                .map_or(f64::NEG_INFINITY, |s: &Stretch| s.to);
            stretches.push(Stretch {
                feet: [i, j],
                to: level.max(before_it),
            });
            if a.along(q) >= a.length - slack {
                i += 1;
            }
            if b.along(q) >= b.length - slack {
                j += 1;
            }
            let out = last || level > inner + slack;
            let ended = (i == before.len() && self.whole[0]) || (j == after.len() && self.whole[1]);
            if out || ended {
                let straight = sides
                    .each_ref()
                    .map(|s| s.iter().take_while(|s| s.round.is_none()).count());
                let locus = Locus {
                    sides,
                    straight,
                    stretches,
                    level,
                };
                return Some((locus, !out));
            }
        }
        None
    }
}
