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
//! Beside an arc each run is cut on the locus itself ([`Corner::mitre`]): in the corner's plane it
//! is made of lines and conics, so nothing is fitted. A corner cut on the plane all the same
//! (module `cornered`) whose profile reaches to where the two part by more than shows in its
//! volume is refused: module `flat_loss` says by how much.

use core::f64::consts::{PI, TAU};

use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::Segment;
use scx_planar::loop_corner::circles_cross;
use scx_planar::sketch_geom::Circle;

use crate::error::MakeError;
use crate::frames::{G1_TANGENTS, Piece};

/// How far past a side's end the locus may go on to leave the profile, in what the profile
/// reaches in: enough for lines at up to 150 degrees (the pin's `GOES_ON`).
const GOES_ON: f64 = 4.0;

/// Two feet stand opposite each other at the end of a piece where the directions in from them
/// are opposite but for this (radians, the pin's `OPPOSED`): the joints of a smooth side may
/// be out of tangent by as much.
const OPPOSED: f64 = 1e-3;

/// The most pairs of stretches two pieces are halved into to hold them apart ([`held_apart`]): a
/// bound on work, not on the answer.
const HALVINGS: usize = 4096;

/// Two places of an outline nearer than this are one (mm, the pin's `NO_LENGTH`).
const JOINED: f64 = 1e-9;

/// The side of a corner.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Side {
    /// The path into the corner.
    Before,
    /// The path out of it.
    After,
}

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

    /// The piece moved in to `level`, from the foot `along` it back to its end nearer the
    /// corner.
    fn moved_back(&self, level: f64, along: f64) -> Segment {
        let near = self.from + self.normals()[0] * level;
        match self.round {
            None => Segment::line((near + self.ways[0] * along).to_point(), near.to_point()),
            Some(r) => {
                let turned = r.turn * (along / self.length);
                let far = r.centre + (near - r.centre).rotate(turned);
                let sense = if r.turn > 0.0 {
                    Sense::Reversed
                } else {
                    Sense::Forward
                };
                Segment::arc(r.centre.to_point(), far.to_point(), near.to_point(), sense)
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

/// The locus between `a` and `b` from `p` to `q`, both equally far from the two: a line, or
/// the conic as a rational quadratic through both with its tangents there.
fn locus_piece(a: &Step, b: &Step, p: Vec2, q: Vec2, zone: f64) -> Option<Segment> {
    let straight = Some(Segment::line(p.to_point(), q.to_point()));
    let chord = (q - p).normalized()?.as_vec();
    if a.round.is_none() && b.round.is_none() {
        return straight;
    }
    // square to the difference of the two directions the distances grow in
    let tangent = |x: Vec2| Some((a.inward(x)? - b.inward(x)?).normalized()?.as_vec().perp());
    let (t, s) = (tangent(p)?, tangent(q)?);
    let det = t.cross(s);
    // the conic lies in the triangle of its ends and the apex: flatter than a hundredth of the
    // resolution it is its chord, on both runs alike
    if t.cross(chord).abs().max(s.cross(chord).abs()) * (q - p).length() < 0.01 * zone {
        return straight;
    }
    if det == 0.0 {
        return None;
    }
    let apex = p + t * ((q - p).cross(s) / det);
    let weight = if a.round.is_some() && b.round.is_some() {
        // the conic crosses the line from the chord's middle to the apex a share w / (1 + w)
        // of the way
        let middle = (p + q) * 0.5;
        let nearer = |f: f64| {
            let x = middle + (apex - middle) * f;
            a.level(x) - b.level(x)
        };
        let (mut lo, mut hi) = (0.0, 1.0);
        let at_middle = nearer(lo);
        if at_middle * nearer(hi) >= 0.0 {
            return None;
        }
        // halved to the last bit
        for _ in 0..f64::MANTISSA_DIGITS {
            let mid = 0.5 * (lo + hi);
            if nearer(mid) * at_middle > 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let f = 0.5 * (lo + hi);
        f / (1.0 - f)
    } else {
        1.0 // a parabola
    };
    Segment::conic(p.to_point(), apex.to_point(), q.to_point(), weight)
}

/// A stretch of the locus: the steps its feet stand on, and the level it ends at.
#[derive(Clone, Copy, Debug)]
pub(super) struct Stretch {
    feet: [usize; 2],
    to: f64,
    /// Where it ends.
    end: Vec2,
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
    /// How far in it was followed.
    reach: f64,
}

impl Locus {
    /// Where it ends, the corner itself for one of no length.
    fn end(&self) -> Vec2 {
        self.stretches.last().map_or(Vec2::new(0.0, 0.0), |s| s.end)
    }

    /// The place on it `level` in from both sides, and the steps its feet stand on; past its end
    /// its end. `None` where no point there is that far from both.
    fn at(&self, level: f64) -> Option<([usize; 2], Vec2)> {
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
            self.end()
        } else {
            // two arcs, or an arc and a line, meet once more behind the corner
            let slack = 1e-9 * (1.0 + p.length.min(q.length) + level);
            let gone = |z: &Vec2| p.along(*z) + q.along(*z);
            both_at(p, q, level)
                .into_iter()
                .filter(|z| p.along(*z) >= -slack && q.along(*z) >= -slack)
                .min_by(|x, y| gone(x).total_cmp(&gone(y)))?
        };
        Some((s.feet, at))
    }

    /// The steps on `side`, and which of them the foot on that side stands on.
    fn beside(&self, side: Side, [i, j]: [usize; 2]) -> (&[Step], usize) {
        let [before, after] = &self.sides;
        match side {
            Side::Before => (before, i),
            Side::After => (after, j),
        }
    }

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

/// The cut of a corner on its locus ([`Corner::mitre`]).
pub(super) struct Mitre {
    locus: Locus,
    pieces: Vec<Segment>,
    /// Whether it may leave the plane halving the corner by more than the zone as far in as the
    /// profile reaches; `false` is proved for the whole of it there, and the plane is the mitre.
    pub(super) curved: bool,
    /// No less than how far what it takes from a run comes over that plane, along the run.
    pub(super) off: f64,
    /// Whether the foot on a side passes the path's own pieces there, onto the straight run on.
    pub(super) past_end: bool,
    /// Where it ends short of the profile's reach, the two sides leaving nothing farther in
    /// there or one of them ending: that place, in the corner's plane.
    pub(super) ends_inside: Option<Point3>,
}

impl Mitre {
    /// How far along the path from the corner the cut takes the run on `side` where it runs
    /// `level` inside the path.
    pub(super) fn taken(&self, side: Side, level: f64) -> Option<f64> {
        if level <= 0.0 {
            return Some(0.0);
        }
        let (feet, at) = self.locus.at(level)?;
        let (steps, foot) = self.locus.beside(side, feet);
        let before: f64 = steps.iter().take(foot).map(|s| s.length).sum();
        Some(before + steps.get(foot)?.along(at))
    }

    /// Whether the pieces next to the corner, under a profile reaching `outer` to its outside and
    /// `inner` to its inside, are known to meet nowhere but on the cut. All of a run beyond the
    /// plane halving the corner is taken, and within [`Self::off`] of it the cut parts the two; so
    /// it is enough that neither piece comes back there. A line does not. An arc of no more than
    /// half a turn goes away from the plane, then towards it at most once: it does not where the
    /// two ends of its last spoke are clear.
    pub(super) fn apart(&self, outer: f64, inner: f64, zone: f64) -> bool {
        let [before, after] = &self.locus.sides;
        let (Some(a), Some(b)) = (before.first(), after.first()) else {
            return false;
        };
        let Some(halving) = (a.normals()[0] + b.normals()[0]).normalized() else {
            return false;
        };
        let clear = |s: &Step| {
            let own = halving.as_vec().cross(s.ways[0]).signum();
            s.round.is_none_or(|r| {
                r.turn.abs() <= PI
                    && [-outer, inner].iter().all(|&level| {
                        let q = s.to + s.normals()[1] * level;
                        own * halving.as_vec().cross(q) > self.off + 2.0 * zone
                    })
            })
        };
        self.ends_inside.is_none() && clear(a) && clear(b)
    }

    /// The piece next to the corner on `side`.
    fn piece(&self, side: Side) -> Option<&Step> {
        let [before, after] = &self.locus.sides;
        match side {
            Side::Before => before.first(),
            Side::After => after.first(),
        }
    }

    /// How far along the piece next to the corner on `side`, a line carried on past its end by
    /// `past`, what the cut leaves of it keeps to its own side, under a profile reaching `outer` to
    /// the outside of the corner and `inner` to its inside.
    ///
    /// A point's own side is told by its levels, how far inside each of the two pieces it lies when
    /// they are carried on along their lines and circles. A point `d >= 0` inside its own piece is there
    /// where it is farther than `d` inside the other: the locus is where it is as far. One outside its
    /// own piece is there where it is inside the other, or on its own side of the plane halving the
    /// corner. A point of both pieces cannot be on both sides so told.
    ///
    /// A place where a level is on its own side vouches for all of the way to it from the cut, for a
    /// level that runs the way the piece does: on an arc it stops short of the centre, or its spoke
    /// would turn round there, and nothing is told. Follow it from the corner and take each test as a
    /// function of the way gone: the other piece's level against `d`, or against 0, as the signed
    /// distance to its line, or as the squared distance to its centre against the square of the radius
    /// that level has there, signed; and the halving plane's as a projection.
    /// - Along a line each is linear or quadratic: rising all the way, or rising and then falling.
    /// - Along an arc each is `C + A cos t + B sin t`, `t` the angle gone. `B > 0`, as the level sets
    ///   out into its own side: its slope at the corner is that of the two tangents, to which the
    ///   move along the normal adds nothing. It stands where `tan t = B / A`, once short of half a
    ///   turn, and there it is greatest. Past half a turn it has a least place too, so no more than
    ///   that is asked.
    ///
    /// So a test that is not below zero where it starts, and is above it at the place, is so all
    /// between. They start: inside, on the cut, where the two levels are one; outside, on the outer
    /// half at the corner; and the second goes over from the plane's test to the other piece's where
    /// both hold at one place.
    ///
    /// Between the levels tried at a place: the other piece's level less the own is concave in it, so
    /// least at an end, but against a circle seen from outside. There it changes by no more than twice
    /// the way to the nearest level tried.
    fn own_to(&self, side: Side, past: f64, (outer, inner): (f64, f64), zone: f64) -> Option<f64> {
        let (a, b) = (self.piece(Side::Before)?, self.piece(Side::After)?);
        let halving = (a.normals()[0] + b.normals()[0]).normalized()?.as_vec();
        let (step, other) = match side {
            Side::Before => (a, b),
            Side::After => (b, a),
        };
        // (a spoke that runs through the centre turns round there)
        let turns = |r: &Round| {
            let most = if r.toward > 0.0 { inner } else { outer };
            most >= r.radius - zone
        };
        if step.round.as_ref().is_some_and(turns) {
            return Some(0.0);
        }
        // the levels are the two pieces' own only where the cut stands on both
        if self.locus.at(inner)?.0 != [0, 0] {
            return Some(0.0);
        }
        let cut = self.taken(side, inner)?;
        let own = halving.cross(step.ways[0]).signum();
        let most = step.round.map_or(step.length + past, |r| {
            step.length * (PI / r.turn.abs()).min(1.0)
        });
        let clear = 4.0 * zone;
        // the level inside a circle seen from outside is least within a stretch of the profile, by no
        // more than half its length for each point's own level and the other's
        let bulges = other.round.is_some_and(|r| r.toward < 0.0);
        let over = |from: f64, to: f64, left: &dyn Fn(f64, Vec2) -> f64, along: f64| {
            let n = if bulges { SPLITS } else { 1 };
            let part = (to - from) / f64::from(n);
            let slack = if bulges { part } else { 0.0 };
            (0..=n).all(|k| {
                let d = from + part * f64::from(k);
                left(d, step.place(along, d)) > clear + slack
            })
        };
        let (mut held, mut both) = (0.0, false);
        for k in 1..=PARTS {
            let s = most * f64::from(k) / f64::from(PARTS);
            let inside = s >= cut && over(0.0, inner, &|d, q| other.level(q) - d, s);
            let beside = over(-outer, 0.0, &|_, q| other.level(q), s);
            let before = [-outer, 0.0].iter().all(|&d| {
                let q = step.place(s, d);
                own * halving.cross(q) > clear
            });
            both |= before && beside;
            if inside && (before || (both && beside)) {
                held = s;
            }
        }
        // (its last stretch may be no longer than a rounding)
        let whole = step.length + if step.round.is_none() { past } else { 0.0 };
        Some(if whole - held <= zone { whole } else { held })
    }

    /// Whether the two pieces next to the corner are shown to meet nowhere but on the cut, where
    /// [`Self::apart`] does not say it: an arc that comes back over the plane, as of a half disc.
    /// `outer` and `inner` are the profile's reach, `leads` how far the runs are swept straight on
    /// past the corner and past the two pieces' far ends. `other` is the corner at which the same two
    /// pieces meet again round a closed path, with the reach there.
    ///
    /// All of it is in the corner's plane: the profile is carried square to the path, so each piece
    /// lies over its band there. What each cut leaves of the two on their own sides it parts
    /// ([`Self::own_to`]). Every other two stretches of the two bands are held apart by the
    /// distance between them ([`held_apart`]).
    pub(super) fn meets_once(
        &self,
        reach: (f64, f64),
        leads: [f64; 3],
        other: Option<(&Self, (f64, f64))>,
        zone: f64,
        pay: &mut dyn FnMut(usize) -> Result<(), MakeError>,
    ) -> Result<bool, MakeError> {
        if self.ends_inside.is_some() || other.is_some_and(|(o, _)| o.ends_inside.is_some()) {
            return Ok(false);
        }
        // four pieces to follow at most, each at so many places over so many levels
        pay(4 * (PARTS * 2 * SPLITS) as usize)?;
        let [near, before, after] = leads;
        let (Some(a), Some(b)) = (
            self.bands(Side::Before, (near, before), reach, other, zone),
            self.bands(Side::After, (near, after), reach, other, zone),
        ) else {
            return Ok(false);
        };
        let (outer, inner) = reach;
        for p in &a {
            for q in &b {
                let parted = p.own.iter().zip(q.own).any(|(&p, q)| p && q);
                if !parted && !held_apart(p, q, (-outer, inner), zone, pay)? {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// The piece on `side` and the straight runs on past its two ends, `near` and `far` long, in
    /// stretches.
    fn bands(
        &self,
        side: Side,
        (near, far): (f64, f64),
        reach: (f64, f64),
        other: Option<(&Self, (f64, f64))>,
        zone: f64,
    ) -> Option<Vec<Band>> {
        let step = *self.piece(side)?;
        let length = step.length;
        // into the other corner the piece runs out of this one
        let back = match side {
            Side::Before => Side::After,
            Side::After => Side::Before,
        };
        let own = self.own_to(side, far, reach, zone)?;
        // from the far end back
        let from_far = match other {
            Some((o, reach)) => {
                if (o.piece(back)?.length - length).abs() > zone {
                    return None;
                }
                Some(o.own_to(back, near, reach, zone)?)
            }
            None => None,
        };
        let back_to = from_far.map_or(f64::INFINITY, |s| length - s);
        let mut at = [0.0, own.min(length), back_to.clamp(0.0, length), length];
        at.sort_by(f64::total_cmp);
        let mut out: Vec<Band> = at
            .iter()
            .zip(at.iter().skip(1))
            .filter(|(s, t)| t > s)
            .map(|(&from, &to)| Band {
                step,
                from,
                to,
                own: [to <= own, from >= back_to],
            })
            .collect();
        // the run on past the corner lies outside it, up to the plane; an arc's past its far end is
        // not told
        let (way, line) = (step.ways[0], step.round.is_none());
        let on = [
            (
                Step {
                    from: step.from - way * near,
                    to: step.from,
                    ways: [way; 2],
                    length: near,
                    round: None,
                    left: step.left,
                },
                [true, line && back_to <= -near],
            ),
            (
                step.beyond(far),
                [line && own >= length + far, other.is_some()],
            ),
        ];
        // (a path that ends there goes on by nothing)
        out.extend(
            on.into_iter()
                .filter(|(on, _)| on.length > 0.0)
                .map(|(step, own)| Band {
                    step,
                    from: 0.0,
                    to: step.length,
                    own,
                }),
        );
        Some(out)
    }

    /// The outline of what the corner takes from the run along `side`, in the corner's frame
    /// ([`Corner::axes`]), counter-clockwise: everything nearer the other side, out to `outer`
    /// on the outside of the corner, where the run is swept on straight past it by `lead`. `None`
    /// where the run ends square there: behind the corner it then takes next to nothing, for the
    /// run's own other end may come round to it (a sector of 302 degrees).
    pub(super) fn outline(
        &self,
        side: Side,
        outer: f64,
        lead: Option<f64>,
    ) -> Option<Vec<Segment>> {
        let feet = self.locus.stretches.last()?.feet;
        let (steps, foot) = self.locus.beside(side, feet);
        let first = steps.first()?;
        let normal = first.normals()[0];
        let (end, level, reach) = (self.locus.end(), self.locus.level, self.locus.reach);
        let [before, after] = &self.locus.sides;
        let halving = (before.first()?.normals()[0] + after.first()?.normals()[0])
            .normalized()?
            .as_vec();
        let (cos, sin) = (halving.dot(normal), halving.cross(normal).abs());
        let spare = 0.05 * (reach + outer) + 1e-3;
        // behind the corner no farther than the run is carried on: its other end may stand
        // close behind a short side
        let behind = lead.map_or(0.0, |lead| 1.05 * lead.max(outer * sin / cos)) + 1e-3;
        let outer = (outer + spare).min(behind * cos / sin);
        let start = halving * (-outer / cos);
        let origin = Vec2::new(0.0, 0.0);
        // from outside the corner in along the plane and the locus ...
        let line = |a: Vec2, b: Vec2| Segment::line(a.to_point(), b.to_point());
        let mut out = vec![line(start, origin)];
        out.extend(self.pieces.iter().copied());
        // ... square to this side past what the profile reaches ...
        let last = steps.get(foot)?;
        let far = end + last.inward(end)? * (reach - level);
        out.push(line(end, far));
        // ... back beside the path to the corner ...
        for (i, step) in steps.iter().enumerate().take(foot + 1).rev() {
            let along = if i == foot {
                step.along(end).min(step.length)
            } else {
                step.length
            };
            out.push(step.moved_back(reach, along));
        }
        // ... and round the end of the run carried on past it
        let on = first.ways[0] * -behind;
        let (inside, outside) = (normal * reach, normal * -outer);
        out.extend([
            line(inside, inside + on),
            line(inside + on, outside + on),
            line(outside + on, start),
        ]);
        Some(match side {
            Side::After => joined(out),
            // the inside is on the right going back along the way in
            Side::Before => joined(out.iter().rev().map(Segment::reversed).collect()),
        })
    }
}

/// At how many places along a piece it is asked whether it keeps to its own side of a corner.
const PARTS: u32 = 64;

/// Into how many parts the profile's levels are cut there beside an arc that bends away.
const SPLITS: u32 = 16;

/// A stretch of a [`Step`], and by corner whether it is on its own side there ([`Mitre::own_to`]).
struct Band {
    step: Step,
    from: f64,
    to: f64,
    own: [bool; 2],
}

/// A part of a [`Band`]: from where to where along it, and between which levels.
type Patch = [(f64, f64); 2];

impl Band {
    /// A disc that holds the part `p`: its middle, and how far that goes along the band and across.
    fn disc(&self, [(s, t), (lo, hi)]: Patch) -> (Vec2, [f64; 2]) {
        let grown = self.step.round.map_or(1.0, |r| {
            [lo, hi]
                .map(|d| (1.0 - r.toward * d / r.radius).abs())
                .into_iter()
                .fold(0.0, f64::max)
        });
        (
            self.step.place(0.5 * (s + t), 0.5 * (lo + hi)),
            [0.5 * (t - s) * grown, 0.5 * (hi - lo)],
        )
    }
}

/// Whether two bands between the `levels` are apart by more than the resolution, shown by discs about
/// ever smaller parts of the two. No where they are not, or where that takes more than [`HALVINGS`].
fn held_apart(
    a: &Band,
    b: &Band,
    levels: (f64, f64),
    zone: f64,
    pay: &mut dyn FnMut(usize) -> Result<(), MakeError>,
) -> Result<bool, MakeError> {
    let clear = 4.0 * zone;
    let mut left: Vec<[Patch; 2]> = vec![[[(a.from, a.to), levels], [(b.from, b.to), levels]]];
    for _ in 0..HALVINGS {
        let Some([p, q]) = left.pop() else {
            return Ok(true);
        };
        pay(1)?;
        let ((x, [ax, ay]), (y, [bx, by])) = (a.disc(p), b.disc(q));
        let gap = (x - y).length();
        if gap - ax - ay - bx - by > clear {
            continue;
        }
        // (two points of the bands that near)
        if gap.is_nan() || gap <= clear {
            return Ok(false);
        }
        // the longest side of the two parts is halved
        let halves = |(s, t): (f64, f64)| [(s, 0.5 * (s + t)), (0.5 * (s + t), t)];
        let of = |[along, across]: Patch, by_length: bool| {
            if by_length {
                halves(along).map(|along| [along, across])
            } else {
                halves(across).map(|across| [along, across])
            }
        };
        if ax.max(ay) >= bx.max(by) {
            left.extend(of(p, ax >= ay).map(|p| [p, q]));
        } else {
            left.extend(of(q, bx >= by).map(|q| [p, q]));
        }
    }
    Ok(false)
}

/// `segs` without those of no length, each starting where the one before it ends.
fn joined(segs: Vec<Segment>) -> Vec<Segment> {
    let mut out: Vec<Segment> = Vec::with_capacity(segs.len());
    for s in segs {
        if s.start().distance(s.end()) > JOINED {
            out.push(s);
        }
    }
    let ends: Vec<Point2> = out.iter().map(Segment::end).collect();
    for (k, s) in out.iter_mut().enumerate() {
        // the lines take up the last bits between two feet found on their own
        if let (Segment::Line { start, .. }, Some(&at)) =
            (s, ends.get((k + ends.len() - 1) % ends.len()))
        {
            *start = at;
        }
    }
    let starts: Vec<Point2> = out.iter().map(Segment::start).collect();
    for (k, s) in out.iter_mut().enumerate() {
        if let (Segment::Line { end, .. }, Some(&at)) = (s, starts.get((k + 1) % starts.len())) {
            *end = at;
        }
    }
    out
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

    /// The corner's place and the way into it.
    pub(super) const fn place(&self) -> (Point3, Vec3) {
        (self.at, self.x)
    }

    /// Whether each side is all in the corner's plane, so that its steps are all of it.
    pub(super) const fn in_plane(&self) -> bool {
        let [before, after] = self.whole;
        before && after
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

    /// The cut on the locus for a profile reaching `inner` to the inside, its run swept straight
    /// on past the far end of each side by `past`, `None` where the path ends. `None` where the
    /// locus is not known, or the profile does not reach inside.
    ///
    /// It holds for as long as the locus is beside both sides, whatever it takes from a run past
    /// the other side's free end: what is on that side of it would stay as a tongue out past the
    /// end (PF11426; solidcore cuts it too).
    pub(super) fn mitre(&self, inner: f64, past: [Option<f64>; 2], zone: f64) -> Option<Mitre> {
        if !inner.is_finite() || inner <= zone {
            return None;
        }
        let locus = self.locus_to(inner, past, zone)?;
        let halving = self.halving()?;
        let off = |p: Vec2| halving.cross(p).abs();
        let (mut pieces, mut curved, mut p) = (Vec::new(), false, Vec2::new(0.0, 0.0));
        // (the level the stretch starts at)
        let (mut from, mut most) = (0.0_f64, 0.0_f64);
        let [a, b] = &locus.sides;
        for s in &locus.stretches {
            let [i, j] = s.feet;
            // (a conic lies in the triangle of its ends and the apex)
            let farthest = |piece: &Segment| {
                let apex = match piece {
                    Segment::Conic { apex, .. } => off(apex.to_vec()),
                    _ => 0.0,
                };
                off(piece.end().to_vec()).max(apex)
            };
            if (s.end - p).length() > JOINED {
                let (on, by) = (a.get(i)?, b.get(j)?);
                let piece = locus_piece(on, by, p, s.end, zone)?;
                // the cut goes on past what the profile reaches, where it takes nothing
                let inside = if s.to > inner && inner > from {
                    let end = locus.at(inner).map_or(s.end, |(_, end)| end);
                    if (end - p).length() > JOINED {
                        farthest(&locus_piece(on, by, p, end, zone)?)
                    } else {
                        0.0
                    }
                } else if inner > from {
                    farthest(&piece)
                } else {
                    0.0
                };
                curved |= inside > zone;
                most = most.max(farthest(&piece));
                pieces.push(piece);
            }
            from = s.to;
            p = s.end;
        }
        let [i, j] = locus.stretches.last()?.feet;
        let past_end = i >= self.sides[0].len() || j >= self.sides[1].len();
        let [before, after] = &locus.sides;
        let ends_inside =
            (locus.level < inner - zone).then(|| self.at + self.x * p.x + self.y * p.y);
        // farther in than an end inside the profile a run is cut square at the foot there
        // ([`Mitre::outline`]): how far that comes over the plane, onto the run's own side
        if ends_inside.is_some() {
            for (steps, foot) in [(before, i), (after, j)] {
                let own = halving.cross(steps.first()?.ways[0]).signum();
                for (k, s) in steps.iter().enumerate().take(foot + 1) {
                    let along = if k == foot {
                        s.along(p).min(s.length)
                    } else {
                        s.length
                    };
                    let back = s.moved_back(locus.reach, along);
                    // (an arc stands off its chord by no more than its sagitta)
                    let bulge = s.round.map_or(0.0, |r| {
                        let half = 0.5 * along / r.radius;
                        (r.radius - r.toward * locus.reach).abs() * (1.0 - fmath::cos(half))
                    });
                    for q in [back.start().to_vec(), back.end().to_vec(), p] {
                        most = most.max(own * halving.cross(q) + bulge);
                    }
                }
            }
        }
        // a run meets the plane at the cosine of half the turn
        let off = most / a.first()?.normals()[0].dot(halving).abs();
        Some(Mitre {
            locus,
            pieces,
            curved,
            off,
            past_end,
            ends_inside,
        })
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
                end: p,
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
                    reach: reach.max(level),
                };
                return Some((locus, !out));
            }
        }
        None
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use core::f64::consts::PI;

    use scx_num::fmath;
    use scx_num::units::Resolution;
    use scx_num::vector3d::{Point3, UnitVec3};

    use super::{Corner, HALVINGS, Mitre, Side};
    use crate::frames::Piece;

    /// A line along `+x` into a right angle to the left, then an arc of radius 3 on by `degrees`,
    /// to the left or to the right, under a profile reaching 1 out and `inner` in: whether the
    /// two are known to meet nowhere but on the cut, either way round.
    fn apart(left: bool, degrees: f64, inner: f64) -> [bool; 2] {
        let zone = Resolution::DEFAULT.zone().mm();
        let line = |from: Point3, to: Point3| Piece::Line { from, to };
        let (side, axis) = if left {
            (-1.0, UnitVec3::Z)
        } else {
            (1.0, -UnitVec3::Z)
        };
        let angle = degrees * PI / 180.0;
        let (sin, cos) = fmath::sin_cos(angle);
        let (far, end) = (
            Point3::new(-20.0, 0.0, 0.0),
            Point3::new(side * 3.0 * (1.0 - cos), 3.0 * sin, 0.0),
        );
        let arc = |axis: UnitVec3, start: Point3| Piece::Arc {
            centre: Point3::new(side * 3.0, 0.0, 0.0),
            axis,
            start,
            angle,
        };
        let corner = |ways: (UnitVec3, UnitVec3), before: Piece, after: Piece| {
            Corner::new(Point3::ORIGIN, ways, [before].iter(), [after].iter(), zone)
        };
        let o = Point3::ORIGIN;
        let there = corner((UnitVec3::X, UnitVec3::Y), line(far, o), arc(axis, o));
        // the same path run back
        let other = corner((-UnitVec3::Y, -UnitVec3::X), arc(-axis, end), line(o, far));
        [there, other].map(|c| {
            let mitre = c.unwrap().mitre(inner, [None, None], zone).unwrap();
            mitre.apart(1.0, inner, zone)
        })
    }

    /// The cut at a corner of `degrees` to the left at the origin between a line of `length` along
    /// `+x` and an arc of `radius` turning `sweep` on to the left, the profile reaching 2 either way.
    fn left_corner(length: f64, degrees: f64, (radius, sweep): (f64, f64)) -> Option<Mitre> {
        let (sin, cos) = fmath::sin_cos(degrees * PI / 180.0);
        let line = Piece::Line {
            from: Point3::new(-length, 0.0, 0.0),
            to: Point3::ORIGIN,
        };
        let arc = Piece::Arc {
            centre: Point3::new(-sin * radius, cos * radius, 0.0),
            axis: UnitVec3::Z,
            start: Point3::ORIGIN,
            angle: sweep,
        };
        let out = arc.tangents().unwrap().0;
        let zone = Resolution::DEFAULT.zone().mm();
        let ways = (UnitVec3::X, out);
        let c = Corner::new(Point3::ORIGIN, ways, [line].iter(), [arc].iter(), zone)?;
        c.mitre(2.0, [None, None], zone)
    }

    /// An arc that comes back over the plane halving the corner is apart from the line where it goes
    /// by it farther off than the two bands are wide, or past its end; not where it runs into it, and
    /// not where the bands overlap, though the middle lines stay apart. Half a circle
    /// closed by its diameter is parted by the cuts at its two corners and the distance between them;
    /// one so small that its bands touch, or a band turned aside there, is not.
    #[test]
    fn an_arc_that_comes_back_over_the_plane_is_apart_where_its_band_stays_clear() {
        let zone = Resolution::DEFAULT.zone().mm();
        let reach = (2.0, 2.0);
        let once = |m: &Mitre, leads: [f64; 3], other: Option<&Mitre>| {
            assert!(!m.apart(2.0, 2.0, zone));
            let mut work = 0;
            let other = other.map(|o| (o, reach));
            let told = m.meets_once(reach, leads, other, zone, &mut |w| {
                work += w;
                Ok(())
            });
            assert!(work <= 16 * HALVINGS, "{work}");
            told.unwrap()
        };
        // its highest place, `radius (1 - cos 30)` over the line, is where the line ends: 5.36, 4.05
        // and 3.99
        for (radius, clear) in [(40.0, true), (30.2, true), (29.8, false)] {
            let m = left_corner(0.5 * radius, 150.0, (radius, 1.2)).unwrap();
            assert_eq!(once(&m, [9.0, 0.0, 0.0], None), clear, "{radius}");
        }
        // an arc shorter than the profile is wide, all of it on its own side
        let m = left_corner(20.0, 60.0, (3.0, 1.3)).unwrap();
        assert!(once(&m, [1.3, 0.0, 0.0], None));
        // it comes down through the line's way at 16 before the corner, on the line or past its end,
        // or on the run swept on past that
        for (length, past, clear) in [(20.0, 0.0, false), (11.0, 0.0, true), (11.0, 4.0, false)] {
            let m = left_corner(length, 90.0, (8.0, 4.0)).unwrap();
            assert_eq!(once(&m, [2.5, past, 0.0], None), clear, "{length} {past}");
        }
        // the half disc: its first corner, and its second in that corner's own axes
        for (r, clear) in [(200.0, true), (8.0, true), (3.0, false)] {
            let first = left_corner(2.0 * r, 90.0, (r, PI)).unwrap();
            let o = Point3::ORIGIN;
            let arc = Piece::Arc {
                centre: Point3::new(0.0, r, 0.0),
                axis: UnitVec3::Z,
                start: Point3::new(0.0, 2.0 * r, 0.0),
                angle: PI,
            };
            let line = Piece::Line {
                from: o,
                to: Point3::new(0.0, 2.0 * r, 0.0),
            };
            let ways = (UnitVec3::X, UnitVec3::Y);
            let turned = Corner::new(o, ways, [arc].iter(), [line].iter(), zone);
            let second = turned.unwrap().mitre(2.0, [None, None], zone).unwrap();
            let leads = [2.5; 3];
            assert_eq!(once(&first, leads, Some(&second)), clear, "{r}");
            assert_eq!(once(&second, leads, Some(&first)), clear, "{r}");
            assert!(!once(&first, leads, None), "{r}");
        }
    }

    /// What an arc keeps to its own side of the cut is told for a profile that ends short of the arc's
    /// centre, and nothing where it comes within the resolution of it: on the inside of the corner
    /// for an arc that turns on to the left, on the outside for one that turns back.
    #[test]
    fn a_profile_that_reaches_an_arc_s_centre_tells_nothing_of_its_side() {
        let zone = Resolution::DEFAULT.zone().mm();
        let on = left_corner(20.0, 0.2, (2.5, 1.0)).unwrap();
        let (sin, cos) = fmath::sin_cos(PI / 3.0);
        let line = Piece::Line {
            from: Point3::new(-20.0, 0.0, 0.0),
            to: Point3::ORIGIN,
        };
        let arc = Piece::Arc {
            centre: Point3::new(sin * 2.5, -cos * 2.5, 0.0),
            axis: -UnitVec3::Z,
            start: Point3::ORIGIN,
            angle: 1.0,
        };
        let ways = (UnitVec3::X, arc.tangents().unwrap().0);
        let back = Corner::new(Point3::ORIGIN, ways, [line].iter(), [arc].iter(), zone).unwrap();
        let back = back.mitre(1.0, [None, None], zone).unwrap();
        let own = |m: &Mitre, reach| m.own_to(Side::After, 0.0, reach, zone).unwrap();
        // (beside the centre a level hardly moves, and has its margin to clear)
        assert!(own(&on, (1.0, 2.5 - 20.0 * zone)) > 0.0);
        assert!(own(&on, (1.0, 2.5 - 0.5 * zone)) <= 0.0);
        assert!(own(&back, (2.5 - 2.0 * zone, 1.0)) > 0.0);
        assert!(own(&back, (2.5 - 0.5 * zone, 1.0)) <= 0.0);
    }

    /// The locus of a line and an arc of radius `r` at a right angle is `d^2 / (2 sqrt(2) r)` off the
    /// plane at `d` inside. The plane is the mitre where that is within the resolution at the profile's
    /// own reach; the cut goes on by a twentieth past it, where it is not at either radius.
    #[test]
    fn the_plane_is_the_mitre_where_the_locus_is_within_the_resolution_of_it_over_the_profile() {
        let zone = Resolution::DEFAULT.zone().mm();
        let o = Point3::ORIGIN;
        for (r, curved) in [(36_000.0, false), (34_500.0, true)] {
            let line = Piece::Line {
                from: Point3::new(-20.0, 0.0, 0.0),
                to: o,
            };
            let arc = Piece::Arc {
                centre: Point3::new(r, 0.0, 0.0),
                axis: -UnitVec3::Z,
                start: o,
                angle: 15.0 / r,
            };
            let ways = (UnitVec3::X, UnitVec3::Y);
            let c = Corner::new(o, ways, [line].iter(), [arc].iter(), zone).unwrap();
            let mitre = c.mitre(1.0, [None, None], zone).unwrap();
            assert_eq!(mitre.curved, curved, "{r}");
            assert!(mitre.off > zone, "{r}: {}", mitre.off);
        }
    }

    /// The plane halving the corner runs from it to `(-3, 3)`. An arc to the right leaves it for
    /// good within half a turn. One to the left meets it after a quarter turn on the path, and
    /// before that where the profile reaches in: at 60 degrees its last spoke ends 0.29 short of
    /// the plane from 0.5 inside, and past it from 1 inside.
    #[test]
    fn a_corners_pieces_are_apart_where_the_arc_does_not_come_back_over_the_plane() {
        assert_eq!(apart(false, 60.0, 0.5), [true; 2]);
        assert_eq!(apart(false, 170.0, 0.5), [true; 2]);
        assert_eq!(apart(false, 190.0, 0.5), [false; 2]);
        assert_eq!(apart(true, 60.0, 0.5), [true; 2]);
        assert_eq!(apart(true, 60.0, 1.0), [false; 2]);
        assert_eq!(apart(true, 120.0, 0.5), [false; 2]);
    }
}
