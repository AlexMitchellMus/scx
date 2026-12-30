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
//! **Depth.** A slice across the loft at `v` runs at the speed `(1 - v) A' + v B'`. Where the angle is
//! just half a turn, at each end of a fold, one slice has a cusp: that at `v = |A'| / (|A'| + |B'|)`.
//! Past the one cusp it runs back until the other, so the wall lies over itself there by the length
//! between the fold's two ends in the slice halfway between those two, and leaves itself on both sides
//! of that slice. Where the stretch does not end inside the wall but at a corner, or is the whole of
//! a closed wall, all of it is turned round: it is over what is beside it by as much as it is wide,
//! in the section where it is less wide. So is it taken where a cusp cannot be read.
//!
//! That length is a reading, for the message, and decides nothing.
//!
//! **Which folds are let go.** A fold that ends inside the wall is not refused where it is shown to be
//! no deeper than the resolution in space (issue 1477, [`Ruled::shallow`]). The slices lie at different
//! heights, so the wall can only meet itself inside one: at two places `u1 < u2` of a slice at `v`, and
//! between them the slice is a loop. Every loop between the last sample before the fold and the first
//! after it is shown to be no wider than the resolution, in every direction:
//!
//! - The slice has a cusp only where the angle is just half a turn, at the two ends of the fold. `V` is
//!   the stretch of `v` round these two, a little wider; `g` is the way the slice in its middle runs
//!   past the fold, and `h` is square to it in the plane.
//! - Before `V` the slices run one way along `h`, for the first section does and so does the slice where
//!   `V` begins, and every slice between them is a mean of the two. Behind `V` they run the other way
//!   along `h`, by the same reasoning. What never turns back along `h` has no loop. Nor does either
//!   section stand still, where the wall's edge would have no direction.
//! - In `V` a slice runs back along `g`, or along `h`, by no more than the slice at one end of `V` or
//!   the other does. A loop ends where it began, so it is no wider along either than the slice runs back
//!   along it: its width is at most the root of the sum of the two squares.
//!
//! How far a slice runs back is bounded above by its control polygon's own way back, piece by piece (a
//! curve crosses no plane more often than its polygon), and that a slice runs one way along `h` is read
//! off the polygon's steps, all in enclosed arithmetic.
//!
//! Where any of this is not shown the fold is refused, as before: one that goes on to a corner, one with
//! a place that could not be read or without speed, one that is deeper, one whose slices bend so much
//! beside it that no direction `h` serves, one in a wall whose control points turn back on themselves
//! where a section's do ([`step_turns_back`]: the full check reads any fold of such a net as a flaw,
//! however shallow), and one between rational sides (arcs), which this does not
//! read.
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
use scx_surface::{step_has_direction, step_turns_back};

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
/// How often [`Ruled::shallow`] halves a piece of the wall, and the share of the resolution each piece
/// may count too much.
const HALVINGS: u32 = 24;
const SLACK: f64 = 1.0 / 65_536.0;
/// How wide a loop may be to the side for the stretch `V` of slices round a fold, as shares of the
/// resolution, tried in this order.
const SHARES: [f64; 3] = [1.0 / 128.0, 1.0 / 16.0, 1.0 / 3.0];
/// How many parts of each step between samples a fold's width is read at, and of all of it at most.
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
    /// How far the wall runs back over itself there, in mm (the [module](self)'s **Depth**): a
    /// reading, no bound.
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

    /// How far from the first section to the second the slice is that has a cusp at `s`, where the two
    /// sections run just against each other.
    fn cusp(&self, s: f64) -> Option<f64> {
        let (_, a, _, b) = self.at(s)?;
        let v = a.length() / (a.length() + b.length());
        (0.0 < v && v < 1.0).then_some(v)
    }

    /// Whether the control points of `c` on this wall turn back on themselves, as the health test of the
    /// wall's face reads them.
    fn net_turns_back(&self, c: &NurbsCurve<3>) -> bool {
        let (d, p) = (c.domain(), c.degree());
        let samples = if self.closed {
            self.count
        } else {
            self.count - 1
        };
        // The wall's ends are knots, which the shares of the domain come near.
        let half = 0.5 * self.step;
        let within = [
            self.from - half,
            self.from + (samples as f64 + 0.5) * self.step,
        ]
        .map(|u| d.min() + d.length() * u);
        let knots = c.knot_vector().knots();
        // The point `i` is of the spans from its knot `i` to its knot `i + p + 1`.
        let on: Vec<Point3> = (c.points().iter().enumerate())
            .filter(|(i, _)| {
                let of = knots.get(i + 1..=i + p).unwrap_or_default();
                of.iter().all(|&k| within[0] <= k && k <= within[1])
            })
            .map(|(_, &q)| Point3::from_array(q))
            .collect();
        let steps: Vec<Vec3> = (on.iter().zip(on.iter().skip(1)))
            .filter(|&(&p, &q)| step_has_direction(p, q))
            .map(|(&p, &q)| q - p)
            .collect();
        let round = steps.last().zip(steps.first()).filter(|_| self.closed);
        (steps.iter().zip(steps.iter().skip(1)).chain(round)).any(|(&a, &b)| step_turns_back(a, b))
    }

    /// Whether the fold seen between the samples `reach`, over `ends`, is shown to be no deeper in space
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
        let [first, second] = self.curves;
        if first.domain() != second.domain() {
            return Ok(false);
        }
        spend(budget, stop, 8)?;
        let [from, to] = ends.map(|s| self.cusp(s));
        let [start, end] = reach.map(|s| self.at(s));
        let (Some(((from, to), ((p, _, q, _), (x, _, y, _)))), true) =
            (from.zip(to).zip(start.zip(end)), level.length() > 0.0)
        else {
            return Ok(false);
        };
        let (a, b) = (x - p, y - q);
        let middle = f64::midpoint(from, to);
        let Some(g) = (a * (1.0 - middle) + b * middle).normalized() else {
            return Ok(false);
        };
        let g = Vec3::from(g);
        let Some(h) = level.cross(g).normalized().map(Vec3::from) else {
            return Ok(false);
        };
        // The second section goes on along `h`, the first back.
        let apart = (b - a).dot(h);
        let h = if apart < 0.0 { -h } else { h };
        let d = first.domain();
        let u = reach.map(|s| self.from + s * self.step);
        // A closed wall's stretch may go on past its end, at its start.
        let [from_u, to_u] = u;
        let parts = if self.closed && from_u >= 1.0 {
            vec![[from_u - 1.0, to_u - 1.0]]
        } else if self.closed && to_u > 1.0 {
            // It goes on there only where it ends in the point it started from.
            if self
                .curves
                .iter()
                .any(|c| c.points().first() != c.points().last())
            {
                return Ok(false);
            }
            vec![[from_u, 1.0], [0.0, to_u - 1.0]]
        } else {
            vec![[from_u, to_u.min(1.0)]]
        };
        let parts: Vec<[f64; 2]> = (parts.into_iter())
            .map(|p| p.map(|u| d.min() + d.length() * u))
            .collect();
        spend(
            budget,
            stop,
            (first.points().len() + second.points().len()) as u64,
        )?;
        if self.curves.iter().any(|c| self.net_turns_back(c)) {
            return Ok(false);
        }
        let nets = self.curves.map(from_first);
        // The narrower `V`, the less of the resolution its width takes; the wider, the more the slices
        // beside it may bend.
        for share in SHARES {
            let more = share * gap / apart.abs();
            let slices = [from.min(to) - more, from.max(to) + more];
            if !slices.iter().all(|v| (0.0..1.0).contains(v)) {
                return Ok(false);
            }
            let read = Slices {
                curves: self.curves,
                nets: &nets,
                at: slices,
                ways: [g.to_array(), h.to_array()],
            };
            if read.loops_within(&parts, gap, budget, stop)? {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// The fold over the stretch `ends`, with the sample `seen` in it;
    /// `inside` where the wall goes on unfolded at both of them.
    fn fold(
        &self,
        ends: [f64; 2],
        seen: f64,
        inside: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Fold, LoftError> {
        let [from, to] = ends;
        let lost = || LoftError::Defect(LoftDefect::Matching);
        let parts = ((to - from).max(1.0) * PARTS).min(MOST_PARTS).ceil();
        let part = (to - from) / parts;
        let places = (0..parts as usize).map(|i| from + (i as f64 + 0.5) * part);
        spend(budget, stop, 4)?;
        let back = || {
            let v = f64::midpoint(self.cusp(from)?, self.cusp(to)?);
            let ((p, _, q, _), (x, _, y, _)) = (self.at(from)?, self.at(to)?);
            Some(((x - p) * (1.0 - v) + (y - q) * v).length())
        };
        let by = if let Some(back) = inside.then(back).flatten() {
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

/// The control points of a curve, each from the first, enclosed, their weights left out
/// ([`unweighted`]).
fn from_first(c: &NurbsCurve<3>) -> Vec<[Ivl; 4]> {
    let Some(&[a, b, c0]) = c.points().first() else {
        return Vec::new();
    };
    let less = |p: f64, o: f64| Ivl::from(p) - Ivl::from(o);
    (c.points().iter())
        .map(|&[x, y, z]| [less(x, a), less(y, b), less(z, c0), Ivl::from(1.0)])
        .collect()
}

/// Whether every control point the knot span of `c` from `lo` on is made of has the weight 1. (A section
/// is written with weights throughout, for the arcs it may hold.)
fn unweighted(c: &NurbsCurve<3>, lo: f64) -> bool {
    let Some(w) = c.weights() else { return true };
    let after = c.knot_vector().knots().partition_point(|&k| k <= lo);
    let on = after
        .checked_sub(c.degree() + 1)
        .and_then(|i| w.get(i..after));
    on.is_some_and(|w| w.iter().all(|&w| w == 1.0))
}

/// A Bezier's control points at one degree more.
fn raised(net: &[[Ivl; 3]]) -> Vec<[Ivl; 3]> {
    let count = net.len();
    let share = |i: usize| Ivl::from(i as f64) / Ivl::from(count as f64);
    let none = [Ivl::from(0.0); 3];
    let before = core::iter::once(&none).chain(net);
    let after = net.iter().chain([&none]);
    (before.zip(after).enumerate())
        .map(|(i, (a, b))| mean_of([a, b], share(count - i)))
        .collect()
}

/// `(1 - v) a + v b`.
fn mean_of([a, b]: [&[Ivl; 3]; 2], v: Ivl) -> [Ivl; 3] {
    let u = Ivl::from(1.0) - v;
    let ([x, y, z], [i, j, k]) = (*a, *b);
    [u * x + v * i, u * y + v * j, u * z + v * k]
}

/// `a . b`.
fn dot([x, y, z]: [Ivl; 3], [a, b, c]: [f64; 3]) -> Ivl {
    x * Ivl::from(a) + y * Ivl::from(b) + z * Ivl::from(c)
}

/// How far one after another the control points `net` go along `way`.
fn steps(net: &[[Ivl; 3]], way: [f64; 3]) -> impl Iterator<Item = Ivl> {
    net.iter().zip(net.iter().skip(1)).map(move |(a, b)| {
        let ([x, y, z], [i, j, k]) = (*a, *b);
        dot([i - x, j - y, k - z], way)
    })
}

/// The slices of the wall between two sections, `curves`, about those `at` two shares of the way from
/// the first to the second.
struct Slices<'a> {
    curves: [&'a NurbsCurve<3>; 2],
    /// [`from_first`] of each.
    nets: &'a [Vec<[Ivl; 4]>; 2],
    at: [f64; 2],
    /// The [module](self)'s `g` and `h`.
    ways: [[f64; 3]; 2],
}

impl Slices<'_> {
    /// Whether every loop of a slice over the stretches `parts` of the curves' parameter, one after the
    /// other, is shown to be no wider than `gap` (the [module](self)'s rule). A piece costs one unit for
    /// each control point of the four curves read on it, before it is read.
    fn loops_within(
        &self,
        parts: &[[f64; 2]],
        gap: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, LoftError> {
        let [a, b] = self.curves;
        let [g, h] = self.ways;
        let against = h.map(|x| -x);
        let price = 4 * (a.degree().max(b.degree()) as u64 + 1);
        // How far the slice where `V` begins and the one where it ends run back along `g`, and how far
        // they go along `h`, each its own way.
        let mut back = [Ivl::from(0.0); 2];
        let mut aside = [Ivl::from(0.0); 2];
        for &[lo, hi] in parts {
            let knots = [a, b].map(|c| c.knot_vector().knots());
            spend(budget, stop, knots.iter().map(|k| k.len() as u64).sum())?;
            let mut at = vec![lo, hi];
            for (c, knots) in self.curves.iter().zip(knots) {
                let inside: Vec<f64> = (knots.iter().copied())
                    .filter(|&k| lo < k && k < hi)
                    .collect();
                // A knot held as often as this may part the curve.
                if inside.chunk_by(|x, y| x == y).any(|k| k.len() > c.degree()) {
                    return Ok(false);
                }
                at.extend(inside);
            }
            at.sort_by(f64::total_cmp);
            at.dedup();
            // Between sides with weights the wall's slices are not read.
            let plain = |&lo: &f64| self.curves.iter().all(|c| unweighted(c, lo));
            if !at.iter().take(at.len() - 1).all(plain) {
                return Ok(false);
            }
            // The pieces still to be read, the next one last.
            let mut left: Vec<(f64, f64, u32)> = (at.windows(2).rev())
                .filter_map(|w| Some((*w.first()?, *w.last()?, 0)))
                .collect();
            while let Some((lo, hi, halved)) = left.pop() {
                spend(budget, stop, price)?;
                let Some([a, s, t, b]) = self.nets_on(lo, hi) else {
                    return Ok(false);
                };
                let one_way = |net: &[[Ivl; 3]], way| steps(net, way).all(Ivl::is_positive);
                let parted = one_way(&a, against)
                    && one_way(&s, against)
                    && one_way(&t, h)
                    && one_way(&b, h);
                let runs = [&s, &t].map(|net| {
                    let most = steps(net, g)
                        .fold(Ivl::from(0.0), |sum, s| sum + Ivl::from((-s.lo).max(0.0)));
                    // It runs back by no less than its ends do.
                    let all = steps(net, g).fold(Ivl::from(0.0), |sum, s| sum + s);
                    (most, (-all.hi).max(0.0))
                });
                let close = runs
                    .iter()
                    .all(|(most, least)| most.hi - least <= gap * SLACK);
                let mid = f64::midpoint(lo, hi);
                if parted && (close || halved == HALVINGS) {
                    for (sum, (most, _)) in back.iter_mut().zip(runs) {
                        *sum = *sum + most;
                    }
                    for (sum, (net, way)) in aside.iter_mut().zip([(&s, against), (&t, h)]) {
                        *sum = steps(net, way).fold(*sum, |sum, s| sum + s);
                    }
                    if back.iter().any(|b| b.hi > gap) {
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
        // A slice in `V` runs back one way along `h` no farther than the one end's slice goes that way,
        // and the other way no farther than the other's.
        let ([s, t], [i, j]) = (back, aside);
        let (along, across) = (Ivl::from(s.hi.max(t.hi)), Ivl::from(i.hi.min(j.hi)));
        Ok((along * along + across * across).sqrt().hi <= gap)
    }

    /// The Bezier control points over `[lo, hi]`, a piece of one knot span of both, of the first
    /// section, the slices [`Slices::at`] and the second section, all of one degree.
    fn nets_on(&self, lo: f64, hi: f64) -> Option<[Vec<[Ivl; 3]>; 4]> {
        let ([a, b], [on_a, on_b]) = (self.curves, self.nets);
        let net = |c: &NurbsCurve<3>, on: &[[Ivl; 4]]| -> Option<Vec<[Ivl; 3]>> {
            let net = enclosed_piece(c.knot_vector(), on, lo, hi)?;
            Some(net.into_iter().map(|[x, y, z, _]| [x, y, z]).collect())
        };
        let (mut a, mut b) = (net(a, on_a)?, net(b, on_b)?);
        while a.len() < b.len() {
            a = raised(&a);
        }
        while b.len() < a.len() {
            b = raised(&b);
        }
        let [s, t] = self.at.map(|v| {
            let v = Ivl::from(v);
            a.iter().zip(&b).map(|(a, b)| mean_of([a, b], v)).collect()
        });
        Some([a, s, t, b])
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
