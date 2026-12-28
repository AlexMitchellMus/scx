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
//! the two part by more than shows in its volume is refused: [`Corner::off_flat`] says by how much.
//! It is not known (`None`) for a side out of the corner's plane and a helix. Of a profile
//! reaching the centre of an arc that bends to the corner's inside, the part short of it tells.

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

/// How far in toward the centre of an arc the levels are looked at, for a profile reaching it.
const SHORT_OF_CENTRE: f64 = 0.95;

/// How many places along a run are looked at on each level, for whether the other run holds them.
const ALONG: u32 = 16;

/// How many levels of a profile are looked at.
const LEVELS: u32 = 128;

/// An arc of a [`Step`]: its angle at the end nearer the corner, the angle it turns by going
/// away from the corner, and 1 where its centre lies to the inside of the corner, else -1.
#[derive(Clone, Copy, Debug)]
struct Round {
    centre: Vec2,
    radius: f64,
    turn: f64,
    toward: f64,
}

/// What a cutter takes in the corner's plane: the points `p` of `n . p <= most` for each.
pub(super) type Cut = [(Vec2, f64); 4];

/// What the flat cuts at a corner do to a sweep's volume ([`Corner::off_flat`]).
#[derive(Clone, Copy, Debug)]
pub(super) struct Off {
    /// How much of the volume they leave out, or add.
    pub(super) by: f64,
    /// How much less than the profile's area times the path's length the corner leaves.
    pub(super) taken: f64,
}

/// A path piece followed away from the corner, in the corner's plane.
#[derive(Clone, Copy, Debug)]
struct Step {
    from: Vec2,
    to: Vec2,
    /// The unit directions at its two ends, away from the corner.
    ways: [Vec2; 2],
    /// 1 where the inside of the corner is on the left going away from it, else -1.
    left: f64,
    length: f64,
    round: Option<Round>,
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
    fn beyond(&self, length: f64) -> Self {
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

    /// The unit normals to the inside at its two ends.
    fn normals(&self) -> [Vec2; 2] {
        self.ways.map(|w| w.perp() * self.left)
    }

    /// How far inside the path `p` lies, from this piece carried on along its line or circle.
    fn level(&self, p: Vec2) -> f64 {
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
    fn along(&self, p: Vec2) -> f64 {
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
    fn crossed(&self, way: Vec2, level: f64) -> Option<f64> {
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

    /// How much of the curve moved `level` in from the piece lies in `cut` between `from` and `to`
    /// along it, where it is `lost`: looked at [`ALONG`] places of each stretch.
    fn within(
        &self,
        cut: &Cut,
        level: f64,
        [from, to]: [f64; 2],
        lost: impl Fn(Vec2) -> bool,
    ) -> f64 {
        let shrunk = self
            .round
            .map_or(1.0, |r| 1.0 - r.toward * level / r.radius);
        if to <= from || shrunk <= 0.0 {
            return 0.0;
        }
        let mut stops = vec![from, to];
        for &(n, most) in cut {
            // where n . p = most
            match self.round {
                None => {
                    let at = n.dot(self.from + self.normals()[0] * level);
                    stops.push((most - at) / n.dot(self.ways[0]));
                }
                Some(r) => {
                    let radius = r.radius - r.toward * level;
                    let half = fmath::acos((most - n.dot(r.centre)) / (radius * n.length()));
                    let spoke = self.from - r.centre;
                    let to = fmath::atan2(spoke.cross(n), spoke.dot(n)) * r.turn.signum();
                    stops.extend(
                        [-half, half]
                            .into_iter()
                            .flat_map(|h| [-1.0, 0.0, 1.0].map(|k| to + h + k * TAU))
                            .map(|turned| turned * r.radius),
                    );
                }
            }
        }
        stops.retain(|s| *s >= from && *s <= to);
        stops.sort_by(f64::total_cmp);
        let inside = |s: f64| {
            let p = self.place(s, level);
            cut.iter().all(|&(n, most)| n.dot(p) <= most)
        };
        stops
            .iter()
            .zip(stops.iter().skip(1))
            .filter(|(a, b)| inside(0.5 * (**a + **b)))
            .map(|(a, b)| {
                let step = (b - a) / f64::from(ALONG);
                let at = |k: u32| self.place(a + step * (f64::from(k) + 0.5), level);
                (0..ALONG)
                    .filter(|&k| lost(at(k)))
                    .map(|_| step)
                    .sum::<f64>()
                    * shrunk
            })
            .sum()
    }

    /// The point `along` the piece moved `level` in.
    fn place(&self, along: f64, level: f64) -> Vec2 {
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
struct Stretch {
    feet: [usize; 2],
    to: f64,
}

/// The locus on the inside of a corner ([`Corner::locus`]).
struct Locus {
    /// The steps of each side it was followed beside, the straight run past its end last.
    sides: [Vec<Step>; 2],
    stretches: Vec<Stretch>,
    end: Vec2,
    level: f64,
}

impl Locus {
    /// How much of the curves moved `level` in the two sides lose to the corner where they are
    /// cut on the locus. `None` where no point there is that far from both.
    fn taken(&self, level: f64, whole: [Option<f64>; 2]) -> Option<f64> {
        let s = self
            .stretches
            .iter()
            .find(|s| level <= s.to)
            .or_else(|| self.stretches.last())?;
        let [a, b] = &self.sides;
        let [i, j] = s.feet;
        let (p, q) = (a.get(i)?, b.get(j)?);
        // past the locus' end the two feet stand opposite there
        let at = if level >= self.level {
            self.end
        } else {
            // two arcs, or an arc and a line, meet once more behind the corner
            let slack = 1e-9 * (1.0 + p.length.min(q.length) + level);
            let gone = |z: &Vec2| p.along(*z) + q.along(*z);
            both_at(p, q, level)
                .into_iter()
                .filter(|z| p.along(*z) >= -slack && q.along(*z) >= -slack)
                .min_by(|x, y| gone(x).total_cmp(&gone(y)))?
        };
        Some(
            moved_to(a, (i, p.along(at)), level, whole[0])
                + moved_to(b, (j, q.along(at)), level, whole[1]),
        )
    }

    /// [`Locus::taken`] where both are cut on the plane halving the corner, along `halving`.
    fn taken_flat(&self, halving: Vec2, level: f64, whole: [Option<f64>; 2]) -> Option<f64> {
        let mut all = 0.0;
        for (steps, whole) in self.sides.iter().zip(whole) {
            let foot = steps
                .iter()
                .enumerate()
                .find_map(|(k, s)| Some((k, s.crossed(halving, level)?)))?;
            all += moved_to(steps, foot, level, whole);
        }
        Some(all)
    }
}

/// How long the curve moved `level` in from `steps` is as far as `along` the `foot`th of them:
/// no more than `whole`, its length where the path ends with the side.
fn moved_to(steps: &[Step], (foot, along): (usize, f64), level: f64, whole: Option<f64>) -> f64 {
    let moved = |s: &Step, along: f64| {
        s.round
            .map_or(along, |r| along * (1.0 - r.toward * level / r.radius))
    };
    let before: f64 = steps.iter().take(foot).map(|s| moved(s, s.length)).sum();
    let all = before + steps.get(foot).map_or(0.0, |s| moved(s, along));
    whole.map_or(all, |own| {
        all.min(
            steps
                .iter()
                .scan(0.0, |far, s| {
                    *far += s.length;
                    (*far <= own * (1.0 + G1_TANGENTS)).then(|| moved(s, s.length))
                })
                .sum(),
        )
    })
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
    sides: [Vec<Step>; 2],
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

    fn step(&self, piece: &Piece, left: f64, zone: f64) -> Option<Step> {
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

    /// What it does to the volume that both runs are cut on the plane halving the corner and not
    /// on the locus: the difference in length of the curve the profile's points run on at each
    /// level, times the profile's `width` there, summed over the levels the points stand at,
    /// `outer` to `inner` inside the path; and what the `cuts` of the two runs take of an arc
    /// that comes back past the plane ([`Corner::cut_off`]). The runs are swept straight on past
    /// the far end of each side by `past`, `None` where the path ends. Without bound where such
    /// a curve does not cross that plane or the locus runs on past the first piece of a side,
    /// but where the two runs cover it between them ([`Corner::covered`]); `None` where the
    /// locus is not known at any of these levels.
    pub(super) fn off_flat(
        &self,
        [outer, inner]: [f64; 2],
        past: [Option<f64>; 2],
        cuts: &[Cut; 2],
        width: &dyn Fn(f64) -> f64,
        zone: f64,
    ) -> Option<Off> {
        let halving = self.halving()?;
        // straight on to the plane from both sides, outside the corner
        let a = self.sides[0].first()?;
        let lean = (a.ways[0].dot(halving) / a.normals()[0].dot(halving)).abs();
        let back = self.cut_off([outer, inner], cuts, width, lean, zone);
        let mut taken = 0.0;
        levels(outer, inner.min(0.0), |level, step| {
            taken += 2.0 * level * lean * width(level) * step;
        });
        if inner <= zone {
            return Some(Off { by: back, taken });
        }
        // as far in as short of every centre the path bends round on this side
        let centre = self
            .sides
            .iter()
            .flatten()
            .filter_map(|s| s.round)
            .filter(|r| r.toward > 0.0)
            .map(|r| r.radius)
            .fold(f64::INFINITY, f64::min);
        let far = |inner: f64| {
            let reach = inner + 0.05 * inner + 1e-3;
            let past = past.map(|p| p.unwrap_or(0.0));
            let on = self.followed(inner, reach, past.map(|p| p.max(GOES_ON * inner)), zone)?;
            if on.1 {
                self.followed(inner, reach, past, zone)
            } else {
                Some(on)
            }
        };
        let least = outer.max(0.0);
        let (most, (locus, _)) = [inner, SHORT_OF_CENTRE * centre]
            .into_iter()
            .filter(|&l| l <= inner && l > least)
            .find_map(|l| Some((l, far(l)?)))?;
        let own = |k: usize| {
            past.get(k).copied().flatten().is_none().then(|| {
                self.sides
                    .get(k)
                    .map_or(0.0, |s| s.iter().map(|s| s.length).sum())
            })
        };
        let whole = [own(0), own(1)];
        let last = locus
            .stretches
            .iter()
            .find(|s| most <= s.to)
            .or_else(|| locus.stretches.last())?;
        // a line that goes on straight past its end is one line
        let on_first = |side: &[Step], foot: usize| {
            foot == 0 || side.iter().take(foot + 1).all(|s| s.round.is_none())
        };
        let [i, j] = last.feet;
        let told = on_first(&locus.sides[0], i)
            && on_first(&locus.sides[1], j)
            && locus.taken_flat(halving, most, whole).is_some();
        let held = most >= inner && self.covered(halving, [outer, inner], width, zone);
        if !told {
            let by = if held { back } else { f64::INFINITY };
            return Some(Off { by, taken });
        }
        let (mut short, mut over) = (0.0, 0.0);
        let mut known = true;
        levels(least, most, |level, step| {
            let Some(on) = locus.taken(level, whole) else {
                known = false;
                return;
            };
            let flat = locus.taken_flat(halving, level, whole);
            // cut there each run is shorter by more, or by less
            let off = flat.map_or(f64::INFINITY, |f| f - on) * width(level) * step;
            if off > 0.0 {
                short += off;
            } else {
                over -= off;
            }
            taken += on * width(level) * step;
        });
        known.then(|| Off {
            // what is left over may lie in the other run
            by: back + if held { short } else { (short - over).abs() },
            taken,
        })
    }

    /// The unit direction halving the corner, to its inside.
    fn halving(&self) -> Option<Vec2> {
        let [before, after] = &self.sides;
        let halving = before.first()?.normals()[0] + after.first()?.normals()[0];
        Some(halving.normalized()?.as_vec())
    }

    /// Whether the two runs, cut on the plane halving the corner along `halving`, make the swept
    /// body between them all the same, for a profile that starts at the path or outside and is as
    /// wide at every level: what the cut takes from one lies in the other or nearer to its side
    /// than to its own, and what it leaves nearer to the other's side lies in the other. Looked at
    /// on [`LEVELS`] levels, [`ALONG`] places along each piece.
    fn covered(
        &self,
        halving: Vec2,
        [outer, inner]: [f64; 2],
        width: &dyn Fn(f64) -> f64,
        zone: f64,
    ) -> bool {
        let mut held = outer <= zone && even([outer, inner], width, zone);
        let [before, after] = &self.sides;
        for (a, b) in [(before, after), (after, before)] {
            let Some(first) = a.first() else {
                return false;
            };
            levels(0.0, inner, |level, _| {
                // as far as the cut goes: an arc's to its middle
                let most = first.length * if first.round.is_some() { 0.5 } else { 1.0 };
                let end = first.crossed(halving, level).map_or(most, |s| s.min(most));
                let step = end / f64::from(ALONG);
                held &= (1..=ALONG).all(|k| {
                    let p = first.place(step * f64::from(k), level);
                    holds(b, p, [outer.min(-level), inner], 0.0, zone)
                });
                let from = core::iter::once(end).chain(core::iter::repeat(0.0));
                held &= a.iter().zip(from).all(|(s, from)| {
                    let step = (s.length - from) / f64::from(ALONG);
                    (0..ALONG).all(|k| {
                        let p = s.place(from + step * (f64::from(k) + 0.5), level);
                        let near = level * (1.0 - G1_TANGENTS) - zone;
                        !holds(b, p, [-near, near], 0.0, 0.0)
                            || holds(b, p, [outer, inner], 0.0, zone)
                    })
                });
            });
        }
        held
    }

    /// How much volume the `cuts` of the two runs take where an arc next to the corner has left
    /// the corner's plane and comes back past it, and the other run does not hold what they take.
    /// Each cut is kept to the arc's nearer half.
    fn cut_off(
        &self,
        [outer, inner]: [f64; 2],
        cuts: &[Cut; 2],
        width: &dyn Fn(f64) -> f64,
        lean: f64,
        zone: f64,
    ) -> f64 {
        let Some(halving) = self.halving() else {
            return 0.0;
        };
        let mut all = 0.0;
        let [before, after] = &self.sides;
        let even = even([outer, inner], width, zone);
        for (steps, other, cut) in [(before, after, &cuts[0]), (after, before, &cuts[1])] {
            let Some(first) = steps.first().filter(|s| s.round.is_some()) else {
                continue;
            };
            let half = 0.5 * first.length;
            levels(outer, inner, |level, step| {
                // inside the path it starts where it crosses the plane, outside before the
                // corner, on the lead
                let from = if level > 0.0 {
                    first.crossed(halving, level)
                } else {
                    Some(0.0)
                };
                if let Some(from) = from {
                    all += first.within(cut, level, [from, half], |p| {
                        !(even && holds(other, p, [outer, inner], lean, zone))
                    }) * width(level)
                        * step;
                }
            });
        }
        all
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
            stretches.push(Stretch {
                feet: [i, j],
                to: level,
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
                let locus = Locus {
                    stretches,
                    end: p,
                    level,
                    sides,
                };
                return Some((locus, !out));
            }
        }
        None
    }
}

/// Calls `at` with the middle and the length of each of [`LEVELS`] steps from `from` to `to`.
fn levels(from: f64, to: f64, mut at: impl FnMut(f64, f64)) {
    let step = (to - from) / f64::from(LEVELS);
    if step > 0.0 {
        for k in 0..LEVELS {
            at(from + step * (f64::from(k) + 0.5), step);
        }
    }
}

/// Whether the profile is as wide at every level from `outer` to `inner`.
fn even([outer, inner]: [f64; 2], width: &dyn Fn(f64) -> f64, zone: f64) -> bool {
    let across = width(0.5 * (outer + inner));
    let mut even = true;
    levels(outer, inner, |level, _| {
        even &= (width(level) - across).abs() <= zone;
    });
    even
}

/// Whether the profile, between the levels `outer` and `inner`, passes over `p` along `side`, or
/// on the straight run before it to the corner's plane, `lean` times as long as the level.
fn holds(side: &[Step], p: Vec2, [outer, inner]: [f64; 2], lean: f64, zone: f64) -> bool {
    let within = |level: f64| level >= outer - zone && level <= inner + zone;
    let lead = side.first().is_some_and(|s| {
        let (on, level) = (p.dot(s.ways[0]), p.dot(s.normals()[0]));
        on <= 0.0 && level <= 0.0 && on >= lean * level && within(level)
    });
    lead || side.iter().any(|s| {
        let on = s.along(p);
        on >= 0.0 && on <= s.length && within(s.level(p))
    })
}
