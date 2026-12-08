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

/// Whether the ruled walls between the two matched sections `placed` (in parallel planes; any
/// other count is not looked at), with
/// `joins[j]` saying piece `j` goes on the run of the one before, fold through themselves
/// anywhere (the [module](self)'s rule), sampled on the curves the skin is made of. Pieces meet
/// within `gap`.
///
/// # Errors
///
/// As [`nurbs::written`].
pub(super) fn walls_fold(
    placed: &[Placed],
    joins: Option<&[bool]>,
    gap: f64,
) -> Result<bool, LoftError> {
    if placed.len() != 2 {
        return Ok(false);
    }
    let (curves, walls) = nurbs::written(placed, joins, None, gap)?;
    let ([a, b], Some(pieces)) = (&curves[..], placed.first().map(|p| p.pieces.len())) else {
        return Ok(false);
    };
    if walls == 0 {
        return Ok(false);
    }
    // The pieces of each run: from each piece that starts a wall to the next.
    let starts: Vec<usize> = (0..pieces)
        .filter(|&j| j == 0 || !joins.and_then(|s| s.get(j)).is_some_and(|&on| on))
        .chain([pieces])
        .collect();
    let one_run = walls == 1;
    let mut all: Vec<Option<f64>> = Vec::new();
    for (r, w) in starts.windows(2).enumerate() {
        let n = samples(w.get(1).zip(w.first()).map_or(1, |(e, s)| e - s));
        // A closed loop of one run comes round to its start; runs of their own end on a vertex.
        let count = if one_run { n } else { n + 1 };
        let mut turns = Vec::with_capacity(count);
        for i in 0..count {
            let u = (r as f64 + i as f64 / n as f64) / walls as f64;
            let (Some((p, d)), Some((q, e))) = (at(a, u), at(b, u)) else {
                return Ok(false);
            };
            turns.push(turn((p, d, q, e)));
        }
        if !one_run && furthest_within(turns.iter().copied(), false, f64::INFINITY).is_none() {
            return Ok(true);
        }
        all.extend(turns);
    }
    Ok(one_run && furthest_within(all.into_iter(), true, f64::INFINITY).is_none())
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
