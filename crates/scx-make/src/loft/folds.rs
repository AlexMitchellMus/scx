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
//! in the section where it is less wide. A fold no deeper than the resolution is none (issue 1477):
//! the sections' own points are no better known.
//!
//! **A smooth start.** Two sections that are each one smooth run pair by their runs'
//! parameters from their starts, so the second section's start is the one choice their pairing
//! has. Where the nearest start folds, [`unfolded_start`] tries starts on a grid of the run's
//! parameter and takes the one whose angle turns least far from nought (the bottleneck of the
//! pairing), of equals the one nearest the nearest start along the run. Where every start
//! folds, the nearest stays and [`walls_fold`] refuses the loft.
//!
//! Sampled (`Owed::WallsFold`): the angle is read at samples, not bounded over each piece.

use core::f64::consts::PI;

use scx_num::fmath;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};

use super::error::LoftError;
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
    /// How far the wall runs back over itself there, in mm (the [module](self)'s **Depth**).
    pub(super) by: f64,
}

/// Where the ruled walls between the two matched sections `placed` (in parallel planes; any
/// other count is not looked at), with
/// `joins[j]` saying piece `j` goes on the run of the one before, fold through themselves by more
/// than `gap` (the [module](self)'s rule): the deepest such place, sampled on the curves the skin is
/// made of. Pieces meet within `gap`, the resolution.
///
/// # Errors
///
/// As [`nurbs::written`].
pub(super) fn walls_fold(
    placed: &[Placed],
    joins: Option<&[bool]>,
    gap: f64,
) -> Result<Option<Fold>, LoftError> {
    if placed.len() != 2 {
        return Ok(None);
    }
    let (curves, walls) = nurbs::written(placed, joins, None, gap)?;
    let ([a, b], Some(pieces)) = (&curves[..], placed.first().map(|p| p.pieces.len())) else {
        return Ok(None);
    };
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
            let Some(pair) = wall.at(i as f64) else {
                return Ok(None);
            };
            turns.push(turn(pair));
        }
        if furthest_within(turns.iter().copied(), one_run, f64::INFINITY).is_some() {
            continue;
        }
        for fold in wall.folds(&turns) {
            if fold.by > deepest.map_or(gap, |d| d.by) {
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
    /// past it, going round continuously from the sample that turns least.
    fn folds(&self, turns: &[Option<f64>]) -> Vec<Fold> {
        let n = self.count;
        let known = turns
            .iter()
            .enumerate()
            .filter_map(|(i, t)| Some((i, (*t)?)));
        let least = known.min_by(|(_, a), (_, b)| a.abs().total_cmp(&b.abs()));
        let Some((first, start)) = least else {
            return Vec::new();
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
            let edge = |mut out: f64, mut within: f64| {
                for _ in 0..HALVED {
                    let mid = f64::midpoint(out, within);
                    if self.turned(mid, t).is_some_and(|x| x > 0.0) {
                        within = mid;
                    } else {
                        out = mid;
                    }
                }
                within
            };
            let before = read.iter().rfind(|(i, _)| *i < from).map(|b| b.0);
            let after = read.iter().find(|(i, _)| *i > to).map(|a| a.0);
            let ends = [
                before.map_or(from, |b| edge(b, from)),
                after.map_or(to, |a| edge(a, to)),
            ];
            out.extend(self.fold(ends, t, before.is_some() && after.is_some()));
        }
        out
    }

    /// How far the wall runs back at `s` for a sample's step, where it is past half a turn the
    /// way of `t`: the least speed of a slice through the wall's line there, negative where it is
    /// not past.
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
        least.is_finite().then_some(past * least)
    }

    /// The fold over the stretch `ends`, turned the way of `t`; `inside` where the wall goes on
    /// unfolded at both of them.
    fn fold(&self, ends: [f64; 2], t: f64, inside: bool) -> Option<Fold> {
        let [from, to] = ends;
        let parts = ((to - from).max(1.0) * PARTS).min(MOST_PARTS).ceil();
        let part = (to - from) / parts;
        let places = (0..parts as usize).map(|i| from + (i as f64 + 0.5) * part);
        let by = if inside {
            let back = places.clone().filter_map(|s| self.turned(s, t));
            back.map(|x| x.max(0.0) * part).sum()
        } else {
            let (p, _, q, _) = self.at(from)?;
            let wide = places
                .clone()
                .chain([to])
                .filter_map(|s| self.at(s))
                .map(|(x, _, y, _)| [x.distance(p), y.distance(q)])
                .fold([0.0; 2], |[a, b]: [f64; 2], [x, y]| [a.max(x), b.max(y)]);
            wide[0].min(wide[1])
        };
        // Where it is the thinnest along its line. In the middle of the stretch both curves may
        // stand still, as at a joint of two that do, and say nothing of it: then as near as one does.
        let middle = f64::midpoint(from, to);
        let thinnest = |s: f64| {
            let (p, a, q, b) = self.steps(s)?;
            let v = (a.dot(a - b) / (a - b).length_squared()).clamp(0.0, 1.0);
            let place = p + (q - p) * v;
            place.is_finite().then_some(place)
        };
        let mut near: Vec<f64> = places.collect();
        near.sort_by(|a, b| (a - middle).abs().total_cmp(&(b - middle).abs()));
        let place = core::iter::once(middle).chain(near).find_map(thinnest)?;
        Some(Fold { place, by })
    }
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
