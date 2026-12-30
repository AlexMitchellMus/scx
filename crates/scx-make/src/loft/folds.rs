// Written for solidcorex. Apache-2.0.
// After solidcore at ba1011fe0d: `solidcore-sweep/src/sweep/loft_sections/folds.rs`
// (`walls_fold`, `unfolded_start`, `turn`, `furthest_within`, `samples`, `Placed::parallel`;
// #27055, PF2087). Changes: the walls are sampled on the curves the skin is made of
// (`nurbs::written`, run `j` on `[j, j + 1]`; the pin rebuilds their parameters from its
// segments, `RunParams`), and a section's starts are tried on its run from the nearest start
// (the pin's grid runs from the section's own start), of equals the nearest that one.

//! Whether the walls between two matched sections in parallel planes fold through themselves,
//! and the start of a smooth section that keeps them from it.
//!
//! **The walls of two sections.** Between two sections the skin is ruled: the point of the
//! first at the parameter `u` joins the point of the second at the same `u` in a straight line,
//! `S(u, v) = (1 - v) A(u) + v B(u)`. With `D = B(u) - A(u)`, the wall's normal along that line
//! is `(1 - v) A'(u) x D + v B'(u) x D`: linear in `v`, so it vanishes on the line exactly where
//! `A' x D` and `B' x D` point opposite ways. Both are square to `D`, so the angle from the one
//! to the other, signed about `D`, goes round continuously with `u`, and the walls fold (the
//! normal turns over through a cusp and the wall passes through itself) exactly where that angle
//! reaches half a turn. The check samples the angle at the curves' points and derivatives, and
//! finds a fold where a sample is within [`HALF_TURN_TOL`] of half a turn, or where two samples
//! in a row lie on either side of it.
//!
//! **Depth.** A slice across the loft at `v` runs at the speed `(1 - v) A' + v B'`. Over a stretch
//! of `u` past half a turn the slice where that speed is least, `|A' x B'| / |A' - B'|` (or a
//! section's own, where no slice between them is slower), runs back: the way it goes elsewhere is
//! the other way round. So the wall lies over itself there by the
//! length it runs back for, the least speed summed over the stretch, and leaves itself on both sides
//! of that slice. Where the stretch does not end inside the wall but at a corner, or is the whole of
//! a closed wall, all of it is turned round: it is over what is beside it by as much as it is wide,
//! in the section where it is less wide. So is it taken where a place of the stretch cannot be read:
//! a fold is never called shallow for what was not seen of it.
//!
//! That length is read at places, for the message, and decides nothing.
//!
//! **Which folds are let go.** A fold that ends inside the wall is not refused where it is shown to be
//! no deeper than the resolution (issue 1477, [`Ruled::shallow`]). Take one direction `e` in the
//! sections' plane, and the stretch between the last sample before the fold and the first after it.
//! Going along a slice, `S(u, v) . e` moves by `(1 - v) A' . e + v B' . e`, so no slice there runs back
//! along `e` by more than the section that runs back more along it. How far a section does is bounded
//! above by its control polygon's own way back, piece by piece (a curve with weights above 0 crosses
//! no plane more often than its polygon), in enclosed arithmetic. `e` is square to the way the two
//! sections part, along which they run against each other. Every sample of the stretch must have been
//! read, and neither section may stand still in it: at a joint without speed the walls' edges have no
//! direction. Where any of this is not shown the fold is refused.
//! One that goes on to a corner is, however narrow: the wall lies over the one beside it
//! there, and a side of about the resolution turned round so gave a body whose edges cross. For the
//! first: the sections' own points
//! are no better known. That is a reading and not a proof. The depth is summed over places, so a fold
//! a little deeper may be read as within the resolution, and what is built then owes
//! `Owed::WallsFold` as every loft of two level sections does.
//!
//! **Work.** Every sample and every place a depth is read at charges the budget one unit for each
//! of the two curves, and polls the stop, before it is read.
//!
//! **A smooth start.** Two sections that are each one smooth run pair by their runs'
//! parameters from their starts, so the second section's start is the one choice their pairing
//! has. Where the nearest start folds, [`unfolded_start`] tries starts on a grid of the run's
//! parameter and takes the one whose angle turns least far from nought (the bottleneck of the
//! pairing), of equals the one nearest the nearest start along the run. Where every start
//! folds, the nearest stays and [`walls_fold`] refuses the loft.
//!
//! Sampled (`Owed::WallsFold`): the angle is read at samples, not bounded over each piece.

use core::f64::consts::{FRAC_PI_2, PI};

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::piece_bounds::enclosed_piece;
use scx_nurbs::{Approach, NurbsCurve};

use super::crossing::spend;
use super::error::{LoftDefect, LoftError};
use super::nurbs::{self, Ends};
use super::runs::joined_pieces;
use super::section::{Placed, nearest, started_at, stations};

/// How close to half a turn (radians) a sampled angle between the wall's normals at its two
/// ends counts as a fold: the wall's normal there is no more than rounding from vanishing.
const HALF_TURN_TOL: f64 = 1e-9;
/// The fewest samples a run is checked at, and how many each of its pieces adds.
const SAMPLES_PER_PIECE: usize = 32;
/// The most samples a run is checked at.
const MOST_SAMPLES: usize = 4096;
/// [`unfolded_start`] tries as many starts round a smooth section as a run of this many more
/// pieces than it has is sampled at (so at least 256), and at most [`MOST_STARTS`].
const START_PIECES: usize = 8;
const MOST_STARTS: usize = 2048;
/// How much of the larger of `|A'| |D|` and `|B'| |D|` a normal at a wall's end must keep to
/// have a direction: below it the wall's line runs along its section there, and the sample is
/// left out.
const NORMAL_SHARE: f64 = 1e-12;
/// How often the step between two samples is halved toward the end of a fold.
const HALVED: u32 = 40;
/// How often [`Ruled::shallow`] halves a piece of a section, and the share of the resolution each piece
/// may count too much.
const HALVINGS: u32 = 24;
const SLACK: f64 = 1.0 / 65_536.0;
/// How many parts of each step between samples a fold's depth is summed over, and of all of it at
/// most.
const PARTS: f64 = 64.0;
const MOST_PARTS: f64 = 65_536.0;

/// Whether the planes of two sections are parallel, as the skin keeps a section's start (their
/// normals within the angular zero, the pin's `EFF_ZERO_RAD`).
pub(super) fn parallel(a: &Placed, b: &Placed) -> bool {
    let (la, lb) = (a.n.length(), b.n.length());
    la > 0.0 && lb > 0.0 && a.n.cross(b.n).length() <= EFF_ZERO_RAD * la * lb
}

/// A sample of the walls: the point and derivative of the first section's curve and of the
/// second's.
type Pair = (Point3, Vec3, Point3, Vec3);

/// The point and derivative of `c` at the parameter `u` of its domain's `[0, 1]`.
fn at(c: &NurbsCurve<3>, u: f64) -> Option<(Point3, Vec3)> {
    let d = c.domain();
    let t = d.min() + d.length() * u;
    let [p, v] = c.derivs::<2>(t, Approach::Above).ok()?;
    Some((Point3::from_array(p), Vec3::from_array(v)))
}

/// The angle from the wall's normal at the first section to its normal at the second, signed
/// about the wall's line from the first point to the second; `None` where either has no
/// direction (the points meet, or the line runs along a section).
fn turn((pa, ta, pb, tb): Pair) -> Option<f64> {
    let d = pb - pa;
    let dl = d.length();
    let (n0, n1) = (ta.cross(d), tb.cross(d));
    let scale = ta.length().max(tb.length()) * dl;
    // A NaN length makes `scale` NaN, so the finite test turns it away first.
    if !scale.is_finite()
        || dl <= 0.0
        || n0.length() <= NORMAL_SHARE * scale
        || n1.length() <= NORMAL_SHARE * scale
    {
        return None;
    }
    let a = fmath::atan2(n0.cross(n1).dot(d) / dl, n0.dot(n1));
    a.is_finite().then_some(a)
}

/// The furthest the angle of [`turn`] goes from nought along `turns` (in order, round again to
/// the first when `closed`), or `None` where it reaches half a turn (within [`HALF_TURN_TOL`]
/// of it, or two samples in a row on either side of it), or goes further than `bound`.
fn furthest_within(
    turns: impl Iterator<Item = Option<f64>>,
    closed: bool,
    bound: f64,
) -> Option<f64> {
    let (mut worst, mut first, mut last) = (0.0_f64, None::<f64>, None::<f64>);
    let crosses = |a: f64, b: f64| (a - b).abs() > PI;
    for a in turns.flatten() {
        if a.abs() >= PI - HALF_TURN_TOL || a.abs() > bound || last.is_some_and(|b| crosses(a, b)) {
            return None;
        }
        worst = worst.max(a.abs());
        first.get_or_insert(a);
        last = Some(a);
    }
    if closed && first.zip(last).is_some_and(|(a, b)| crosses(a, b)) {
        return None;
    }
    Some(worst)
}

/// How many samples a run of `pieces` pieces (the more of its two sections') is checked at.
fn samples(pieces: usize) -> usize {
    SAMPLES_PER_PIECE
        .saturating_mul(pieces.max(1))
        .min(MOST_SAMPLES)
}

/// Where the walls between two sections fold through themselves.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Fold {
    /// Where the wall turns over, about the middle of the stretch that does.
    pub(super) place: Point3,
    /// How far the wall runs back over itself there, in mm (the [module](self)'s **Depth**): read at
    /// places, no bound.
    pub(super) by: f64,
    /// Whether it ends inside the wall and is shown to be no deeper than the resolution.
    pub(super) shallow: bool,
}

/// Where the ruled walls between the two matched sections `placed` (in parallel planes; any
/// other count is not looked at), with `joins[j]` saying piece `j` goes on the run of the one before,
/// fold through themselves, but for a fold shown to be no deeper than `gap` (the [module](self)'s
/// rule): the deepest such place, sampled on the curves the skin is made of. Pieces meet within `gap`,
/// the resolution. `None` says that no other fold was seen, not that there is none.
///
/// # Errors
///
/// [`LoftError::Exhausted`] and [`LoftError::Stopped`] where the reads run out of `budget` or `stop`
/// is set: what is left unread is not taken for a wall that does not fold.
/// As [`nurbs::written`].
pub(super) fn walls_fold(
    placed: &[Placed],
    joins: Option<&[bool]>,
    gap: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Fold>, LoftError> {
    if placed.len() != 2 {
        return Ok(None);
    }
    let (curves, walls) = nurbs::written(placed, joins, None, gap)?;
    let ([a, b], Some(on)) = (&curves[..], placed.first()) else {
        return Ok(None);
    };
    let (pieces, level) = (on.pieces.len(), on.n);
    if walls == 0 {
        return Ok(None);
    }
    // The pieces of each run: from each piece that starts a wall to the next.
    let starts: Vec<usize> = (0..pieces)
        .filter(|&j| j == 0 || !joins.and_then(|s| s.get(j)).is_some_and(|&on| on))
        .chain([pieces])
        .collect();
    let one_run = walls == 1;
    let mut deepest: Option<Fold> = None;
    for (r, w) in starts.windows(2).enumerate() {
        let n = samples(w.get(1).zip(w.first()).map_or(1, |(e, s)| e - s));
        // A closed loop of one run comes round to its start; runs of their own end on a vertex.
        let count = if one_run { n } else { n + 1 };
        let wall = Ruled {
            curves: [a, b],
            from: r as f64 / walls as f64,
            step: 1.0 / (n as f64 * walls as f64),
            count,
            closed: one_run,
        };
        let mut turns = Vec::with_capacity(count);
        for i in 0..count {
            spend(budget, stop, 2)?;
            // A place not read says nothing of the others: a fold seen beside it stays one.
            turns.push(wall.at(i as f64).and_then(turn));
        }
        if furthest_within(turns.iter().copied(), one_run, f64::INFINITY).is_some() {
            continue;
        }
        for fold in wall.folds(&turns, (level, gap), budget, stop)? {
            if !fold.shallow && deepest.is_none_or(|d| fold.by > d.by) {
                deepest = Some(fold);
            }
        }
    }
    Ok(deepest)
}

/// One run of the ruled wall between two sections' curves, read at `count` samples `step` apart
/// along both from `from`. Places along it are in samples.
struct Ruled<'a> {
    curves: [&'a NurbsCurve<3>; 2],
    from: f64,
    step: f64,
    count: usize,
    /// Whether the last sample is followed by the first.
    closed: bool,
}

impl Ruled<'_> {
    /// The wall's sample at `s`, each derivative one along its curve's own parameter.
    fn at(&self, s: f64) -> Option<Pair> {
        let mut u = self.from + s * self.step;
        if self.closed && u >= 1.0 {
            u -= 1.0;
        }
        let [a, b] = self.curves;
        let ((p, d), (q, e)) = (at(a, u)?, at(b, u)?);
        Some((p, d, q, e))
    }

    /// The wall's sample at `s`, each derivative one over a sample's step.
    fn steps(&self, s: f64) -> Option<Pair> {
        let (p, a, q, b) = self.at(s)?;
        let [on_a, on_b] = self.curves.map(|c| c.domain().length() * self.step);
        Some((p, a * on_a, q, b * on_b))
    }

    /// The stretches of the wall that turn over, where its samples `turns` are at half a turn or
    /// past it, going round continuously from the sample that turns least. `level` is the sections'
    /// normal and `gap` the resolution.
    fn folds(
        &self,
        turns: &[Option<f64>],
        (level, gap): (Vec3, f64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Fold>, LoftError> {
        let n = self.count;
        let known = turns
            .iter()
            .enumerate()
            .filter_map(|(i, t)| Some((i, (*t)?)));
        let least = known.min_by(|(_, a), (_, b)| a.abs().total_cmp(&b.abs()));
        let Some((first, start)) = least else {
            return Ok(Vec::new());
        };
        // The samples in order each way from the first, round to it again in a closed wall, with the
        // angle followed.
        let follow = |ways: &mut dyn Iterator<Item = usize>| {
            let mut last = start;
            let mut out = vec![(first as f64, start)];
            for i in ways {
                let Some(Some(t)) = turns.get(i % n) else {
                    continue;
                };
                last += (t - last) - 2.0 * PI * ((t - last) / (2.0 * PI)).round();
                out.push((i as f64, last));
            }
            out
        };
        let mut read = if self.closed {
            follow(&mut (first + 1..=first + n))
        } else {
            let mut back = follow(&mut (0..first).rev());
            back.reverse();
            back.extend(follow(&mut (first + 1..n)).into_iter().skip(1));
            back
        };
        // A wall closed on itself that does not come round to the angle it started from is folded
        // all round it.
        let whole = self.closed && read.last().is_some_and(|&(_, t)| (t - start).abs() > PI);
        if whole {
            for (_, t) in &mut read {
                *t = PI;
            }
        }
        let over = |t: f64| t.abs() >= PI - HALF_TURN_TOL;
        let mut out = Vec::new();
        for stretch in read.chunk_by(|a, b| over(a.1) == over(b.1)) {
            let (Some(&(from, t)), Some(&(to, _))) = (stretch.first(), stretch.last()) else {
                continue;
            };
            if !over(t) {
                continue;
            }
            // The place between a sample that is not over and one that is.
            let mut edge = |mut out: f64, mut within: f64| {
                for _ in 0..HALVED {
                    let mid = f64::midpoint(out, within);
                    spend(budget, stop, 2)?;
                    if self.is_past(mid, t) {
                        within = mid;
                    } else {
                        out = mid;
                    }
                }
                Ok::<f64, LoftError>(within)
            };
            let before = read.iter().rfind(|(i, _)| *i < from).map(|b| b.0);
            let after = read.iter().find(|(i, _)| *i > to).map(|a| a.0);
            let ends = [
                before.map_or(Ok(from), |b| edge(b, from))?,
                after.map_or(Ok(to), |a| edge(a, to))?,
            ];
            let mut fold = self.fold(
                ends,
                from,
                t,
                before.is_some() && after.is_some(),
                budget,
                stop,
            )?;
            if let Some(reach) = before.zip(after) {
                let seen = read.iter().filter(|(i, _)| (reach.0..=reach.1).contains(i));
                let all = seen.count() as f64 == reach.1 - reach.0 + 1.0;
                fold.shallow = !whole
                    && all
                    && self.shallow([reach.0, reach.1], ends, level, gap, budget, stop)?;
            }
            out.push(fold);
        }
        Ok(out)
    }

    /// Whether the wall is past half a turn the way of `t` at `s`, a place beside one that is. An
    /// angle within a quarter turn of 0 is not: two sections that run the same way there have it
    /// on either side of 0 by rounding alone.
    fn is_past(&self, s: f64, t: f64) -> bool {
        let angle = self.at(s).and_then(turn).map(|x| x * t.signum());
        angle.is_some_and(|x| x <= -FRAC_PI_2 || x >= PI - HALF_TURN_TOL)
    }

    /// How far the wall runs back at `s` for a sample's step, where it is past half a turn the
    /// way of `t`: the least speed of a slice through the wall's line there, 0 where it is not past.
    fn turned(&self, s: f64, t: f64) -> Option<f64> {
        let (p, a, q, b) = self.steps(s)?;
        let apart = a - b;
        let across = a.cross(b);
        // Past half a turn one way is short of it the other way.
        let past = -t.signum() * across.dot(q - p).signum();
        let least = if a.dot(apart) < 0.0 || b.dot(apart) > 0.0 {
            a.length().min(b.length())
        } else {
            across.length() / apart.length()
        };
        least.is_finite().then_some((past * least).max(0.0))
    }

    /// Whether the fold seen between the samples `reach`, over about `ends`, is shown to be no deeper
    /// than `gap` (the [module](self)'s rule), the sections square to `level`.
    fn shallow(
        &self,
        reach: [f64; 2],
        ends: [f64; 2],
        level: Vec3,
        gap: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, LoftError> {
        spend(budget, stop, 8)?;
        let steps = |[from, to]: [f64; 2]| {
            let ((p, _, q, _), (x, _, y, _)) = (self.at(from)?, self.at(to)?);
            Some((x - p, y - q))
        };
        let (Some((a, b)), Some((on_a, on_b))) = (steps(ends), steps(reach)) else {
            return Ok(false);
        };
        let Some(e) = level.cross(a - b).normalized().map(Vec3::from) else {
            return Ok(false);
        };
        let e = if (on_a + on_b).dot(e) < 0.0 { -e } else { e };
        for c in self.curves {
            let d = c.domain();
            let u = reach.map(|s| self.from + s * self.step);
            // A closed wall's stretch may go on past its end, at its start.
            let parts = if self.closed && u[0] >= 1.0 {
                vec![[u[0] - 1.0, u[1] - 1.0]]
            } else if self.closed && u[1] > 1.0 {
                vec![[u[0], 1.0], [0.0, u[1] - 1.0]]
            } else {
                vec![[u[0], u[1].min(1.0)]]
            };
            let parts = parts
                .into_iter()
                .map(|p| p.map(|u| d.min() + d.length() * u));
            if !runs_back_within(c, parts, e, gap, budget, stop)? {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// The fold over the stretch `ends`, turned the way of `t`, with the sample `seen` in it;
    /// `inside` where the wall goes on unfolded at both of them.
    fn fold(
        &self,
        ends: [f64; 2],
        seen: f64,
        t: f64,
        inside: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Fold, LoftError> {
        let [from, to] = ends;
        let lost = || LoftError::Defect(LoftDefect::Matching);
        let parts = ((to - from).max(1.0) * PARTS).min(MOST_PARTS).ceil();
        let part = (to - from) / parts;
        let places = (0..parts as usize).map(|i| from + (i as f64 + 0.5) * part);
        let mut back = inside.then_some(0.0);
        for s in places.clone() {
            let Some(sum) = back else { break };
            spend(budget, stop, 2)?;
            // A place not read leaves the length unknown: the whole stretch counts then.
            back = self.turned(s, t).map(|x| sum + x * part);
        }
        let by = if let Some(back) = back {
            back
        } else {
            let mut start = None;
            let mut wide = [0.0_f64; 2];
            for s in core::iter::once(from).chain(places).chain([to]) {
                spend(budget, stop, 2)?;
                let Some((x, _, y, _)) = self.at(s) else {
                    continue;
                };
                let (p, q) = *start.get_or_insert((x, y));
                wide = [wide[0].max(x.distance(p)), wide[1].max(y.distance(q))];
            }
            wide[0].min(wide[1])
        };
        // The slice that stands still or runs back there; where the middle has none, that of the
        // sample the fold was seen at.
        for s in [f64::midpoint(from, to), seen] {
            spend(budget, stop, 2)?;
            let Some((p, a, q, b)) = self.steps(s) else {
                continue;
            };
            let v = (a.dot(a - b) / (a - b).length_squared()).clamp(0.0, 1.0);
            let place = p + (q - p) * v;
            if place.is_finite() {
                return Ok(Fold {
                    place,
                    by,
                    shallow: false,
                });
            }
        }
        Err(lost())
    }
}

/// Whether `c` is shown to run back along `e` by no more than `gap` in all over the stretches
/// `parts` of its parameter, one after the other, and to stand still nowhere on them. A piece costs
/// one unit for each of its control points, before it is read.
fn runs_back_within(
    c: &NurbsCurve<3>,
    parts: impl Iterator<Item = [f64; 2]>,
    e: Vec3,
    gap: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LoftError> {
    let Some(&o) = c.points().first() else {
        return Ok(false);
    };
    // The control points from the first, times their weights, and the weights.
    let from_first = |[x, y, z]: [f64; 3]| {
        let [a, b, c] = o;
        [(x, a), (y, b), (z, c)].map(|(p, o)| Ivl::from(p) - Ivl::from(o))
    };
    let held: Vec<[Ivl; 4]> = match c.weights().zip(c.weighted_points()) {
        Some((w, q)) => (c.points().iter().zip(w).zip(q))
            .map(|((&p, &w), &[qx, qy, qz])| {
                let w = Ivl::from(w);
                let ([x, y, z], [a, b, c]) = (from_first(p), o);
                let on = |p: Ivl, q: f64, o: f64| (w * p).hull(Ivl::from(q) - w * Ivl::from(o));
                [on(x, qx, a), on(y, qy, b), on(z, qz, c), w]
            })
            .collect(),
        None => (c.points().iter())
            .map(|&p| {
                let [x, y, z] = from_first(p);
                [x, y, z, Ivl::from(1.0)]
            })
            .collect(),
    };
    let dot = |[x, y, z]: [Ivl; 3], [a, b, c]: [f64; 3]| {
        x * Ivl::from(a) + y * Ivl::from(b) + z * Ivl::from(c)
    };
    let less = |[x, y, z]: [Ivl; 3], [a, b, c]: [Ivl; 3]| [x - a, y - b, z - c];
    let e = e.to_array();
    let price = c.degree() as u64 + 1;
    let mut back = Ivl::from(0.0);
    let mut before: Option<[Ivl; 3]> = None;
    for [lo, hi] in parts {
        spend(budget, stop, c.points().len() as u64)?;
        let knots = c.knot_vector().knots();
        let mut at = vec![lo];
        at.extend(knots.iter().copied().filter(|&k| lo < k && k < hi));
        at.push(hi);
        at.dedup();
        // The pieces still to be read, the next one last.
        let mut left: Vec<(f64, f64, u32)> = (at.windows(2).rev())
            .filter_map(|w| Some((*w.first()?, *w.last()?, 0)))
            .collect();
        while let Some((lo, hi, halved)) = left.pop() {
            spend(budget, stop, price)?;
            let Some(net) = enclosed_piece(c.knot_vector(), &held, lo, hi) else {
                return Ok(false);
            };
            if !net.iter().all(|[_, _, _, w]| w.is_positive()) {
                return Ok(false);
            }
            let net: Vec<[Ivl; 3]> = (net.iter())
                .map(|&[x, y, z, w]| [x / w, y / w, z / w])
                .collect();
            let (Some(&first), Some(&last)) = (net.first(), net.last()) else {
                return Ok(false);
            };
            let way = less(last, first);
            let over = way.map(Ivl::mid);
            let steps = || {
                net.iter()
                    .zip(net.iter().skip(1))
                    .map(|(&a, &b)| less(b, a))
            };
            // Every step of the polygon goes the way of its chord, so the curve moves everywhere.
            let moves = steps().all(|s| dot(s, over).is_positive());
            let against = |s: [Ivl; 3]| (-dot(s, e).lo).max(0.0);
            let most = steps().fold(Ivl::from(0.0), |sum, s| sum + Ivl::from(against(s)));
            // The curve runs back by no less than its ends do.
            let least = (-dot(way, e).hi).max(0.0);
            let mid = f64::midpoint(lo, hi);
            if moves && (most.hi - least <= gap * SLACK || halved == HALVINGS) {
                // From the end of the piece before, in case the curve jumps there.
                let from = before.map_or(0.0, |b| against(less(first, b)));
                back = back + most + Ivl::from(from);
                before = Some(last);
                if back.hi > gap {
                    return Ok(false);
                }
            } else if halved < HALVINGS && lo < mid && mid < hi {
                left.push((mid, hi, halved + 1));
                left.push((lo, mid, halved + 1));
            } else {
                return Ok(false);
            }
        }
    }
    Ok(back.hi <= gap)
}

/// The closed section `p` as one run: its pieces joined at the speed they meet with
/// ([`joined_pieces`], as the skin joins a run).
fn run(p: &Placed, gap: f64) -> Result<NurbsCurve<3>, LoftError> {
    joined_pieces(&nurbs::each(p, Ends::Meet)?, gap)
}

/// For the section `here` (one smooth run, not yet started) paired with `there` (one smooth run
/// from its start, in a parallel plane), and `near`, the length along `here` from its first
/// vertex where it would start: `None` when the walls from that start do not fold, or when every
/// start folds; else the length of the start, on a grid of the run's parameter from `near`,
/// whose walls turn least far from nought, of equals the nearest `near` along the run.
///
/// Sampled (`Owed::WallsFold`), and a fallback where the nearest start folds (the pin's own,
/// `Owed::PinRetry`, RD79): the caller owes both.
///
/// # Errors
///
/// As [`nurbs::each`] and [`joined_pieces`].
pub(super) fn unfolded_start(
    there: &Placed,
    here: &Placed,
    near: f64,
    gap: f64,
) -> Result<Option<f64>, LoftError> {
    let (before, _) = stations(&here.pieces);
    let mut started = here.clone();
    if started_at(&mut started.pieces, &before, near).is_none() {
        return Ok(None);
    }
    let (a, b) = (run(there, gap)?, run(&started, gap)?);
    let pieces = there.pieces.len().max(here.pieces.len());
    let n = samples(pieces.saturating_add(START_PIECES)).min(MOST_STARTS);
    let side = |c: &NurbsCurve<3>| -> Option<Vec<(Point3, Vec3)>> {
        (0..n).map(|i| at(c, i as f64 / n as f64)).collect()
    };
    let (Some(first), Some(second)) = (side(&a), side(&b)) else {
        return Ok(None);
    };
    let (first, second) = (&first, &second);
    let turns = |shift: usize| {
        first.iter().enumerate().map(move |(i, &(p, d))| {
            second
                .get((i + shift) % n)
                .and_then(|&(q, e)| turn((p, d, q, e)))
        })
    };
    if furthest_within(turns(0), true, f64::INFINITY).is_some() {
        return Ok(None);
    }
    let mut best: Option<(f64, f64, usize)> = None;
    for shift in 1..n {
        // A start whose walls already turn as far as the best's somewhere is no better: the
        // samples stop there (`bound`).
        let bound = best.map_or(f64::INFINITY, |(w, _, _)| w);
        let Some(worst) = furthest_within(turns(shift), true, bound) else {
            continue;
        };
        let u = shift as f64 / n as f64;
        let away = u.min(1.0 - u);
        if best.is_none_or(|(w, a, _)| worst < w || (worst == w && away < a)) {
            best = Some((worst, away, shift));
        }
    }
    let Some((_, _, shift)) = best else {
        return Ok(None);
    };
    let Some((q, _)) = at(&b, shift as f64 / n as f64) else {
        return Ok(None);
    };
    Ok(Some(nearest(&here.pieces, &before, here.local(q), 0.0)))
}
