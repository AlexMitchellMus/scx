// Written for solidcorex. Apache-2.0.
//! Fillet sense: a solve that keeps each fillet an arc of its corner (research 88, PF1362; the
//! pin's `solve_sensed`).
//!
//! A fillet is an arc with lines tangent at its ends. A system holds only its points, so the
//! solve can leave the fillet's corner mirrored, or the arc looped round the other way, and
//! every residual still holds. [`solve_sensed`] is [`solve_from`] followed by a post-solve
//! step over the caller's [`Fillet`]s, judged against the reference pose:
//!
//! - an arc whose corner mirrored with its lines following is the corner's short arc again
//!   with its ends swapped: [`Sensed::swapped`] tells the caller to store it the other way round;
//! - an arc one of whose two lines cut back through it (the corner mirrored, the arc did not)
//!   is reflected across the line that stayed and solved again;
//! - an arc that looped the other way round, or a line folded back onto it, is no fillet of a
//!   corner: the solve is refused, [`SensedError::Folded`], and the caller keeps its values.
//!
//! An arc carrying an [`Constraint::ArcSweep`] keeps its own turn and is not judged. A
//! [`Constraint::PointAlongArc`] or [`Constraint::ArcLength`] on a swapped arc reads the
//! swapped arc: the re-solve after a mirror solves it so, and a solve whose swap would leave
//! one unmet is refused.

use core::f64::consts::{PI, TAU};
use core::fmt;

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::units::Resolution;

use crate::solve::{self, Objective, Prepare, SolveError, Solved, solve_from};
use crate::system::{Constraint, ConstraintId, PointVar, System};

/// The largest residual a swapped arc's along-arc constraint may show and still hold (mm),
/// as the pin's.
const ALONG_MET: f64 = 1e-6;

/// An arc and the lines tangent at its ends: the caller's record of a fillet.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Fillet {
    /// The arc's centre.
    pub centre: PointVar,
    /// The arc's start: the arc runs counter-clockwise from here to [`Fillet::end`].
    pub start: PointVar,
    /// The arc's end.
    pub end: PointVar,
    /// The lines tangent at its ends (none, one or two).
    pub lines: Vec<FilletLine>,
}

/// A line tangent to a [`Fillet`] at one of its ends.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct FilletLine {
    /// The touch point: the arc's start or end, and an end of the line.
    pub touch: PointVar,
    /// The line's other end.
    pub far: PointVar,
    /// The tangent constraint, named when the solve is refused.
    pub tangent: ConstraintId,
}

/// Why a [`Fillet`] cannot be judged.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum FilletError {
    /// A point names a variable not in the system.
    UnknownVar {
        /// The variable's index.
        index: usize,
    },
    /// A line's touch point is neither the arc's start nor its end.
    TouchNotAnEnd {
        /// The line's index in [`Fillet::lines`].
        line: usize,
    },
    /// A line's tangent constraint is not in the system.
    UnknownConstraint {
        /// The line's index in [`Fillet::lines`].
        line: usize,
    },
    /// More than two lines.
    TooManyLines,
}

impl fmt::Display for FilletError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnknownVar { index } => write!(f, "variable {index} is not in the system"),
            Self::TouchNotAnEnd { line } => {
                write!(f, "line {line} touches the arc away from its ends")
            }
            Self::UnknownConstraint { line } => {
                write!(f, "line {line}'s tangent constraint is not in the system")
            }
            Self::TooManyLines => f.write_str("more than two lines are tangent at its ends"),
        }
    }
}

impl core::error::Error for FilletError {}

/// Why [`solve_sensed`] gave no solution.
#[derive(Debug, Clone, PartialEq)]
pub enum SensedError {
    /// The solve itself failed.
    Solve(SolveError),
    /// A fillet cannot be judged.
    Fillet {
        /// The fillet's index.
        index: usize,
        /// The cause.
        cause: FilletError,
    },
    /// The solve left an arc looped the other way round, a line folded back onto it, a
    /// mirrored corner whose arc no re-solve put back, or a swapped arc's along-arc
    /// constraint unmet: the tangent (or along-arc) constraints concerned, in the order found.
    Folded {
        /// The constraints.
        constraints: Vec<ConstraintId>,
    },
}

impl fmt::Display for SensedError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Solve(e) => write!(f, "{e}"),
            Self::Fillet { index, cause } => write!(f, "fillet {index}: {cause}"),
            Self::Folded { constraints } => write!(
                f,
                "the solve folds {} fillet constraints over",
                constraints.len()
            ),
        }
    }
}

impl core::error::Error for SensedError {}

/// A sensed solution.
#[derive(Debug, Clone, PartialEq)]
pub struct Sensed {
    /// The solution.
    pub solved: Solved,
    /// Per fillet, whether its arc is now stored the other way round: the caller swaps its
    /// start and end (and those of the along-arc constraints on it).
    pub swapped: Vec<bool>,
}

/// What a solve did to a fillet, against how it started.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Turn {
    /// Still the same arc between its lines.
    Kept,
    /// It ran round the other way with its lines following: the corner it rounds mirrored.
    /// Its ends swapped, it is that corner's short arc again.
    Swap,
    /// One of its two lines cut back through it: the corner mirrored, the arc did not. The
    /// arc reflected across the line that stayed (`across`, an index of [`Fillet::lines`])
    /// with the turned line's touch point is the start to solve again from.
    Mirror {
        /// The turned line's touch point.
        touch: PointVar,
        /// The line that stayed.
        across: usize,
    },
    /// It looped the other way round, or a line folded back onto it: no arc of a corner.
    /// The tangent constraints of its lines whose sense was clear.
    Over(Vec<ConstraintId>),
}

/// A fillet read at some values: its counter-clockwise sweep and each line's sense (+1 when
/// the line leaves the arc along its travel, -1 when it cuts back, `None` too short to tell).
struct Sense {
    sweep: f64,
    lines: Vec<Option<f64>>,
}

fn at(x: &[f64], p: PointVar) -> (f64, f64) {
    (
        x.get(p.x.index()).copied().unwrap_or(f64::NAN),
        x.get(p.y.index()).copied().unwrap_or(f64::NAN),
    )
}

fn sub(a: (f64, f64), b: (f64, f64)) -> (f64, f64) {
    (a.0 - b.0, a.1 - b.1)
}

fn angle(v: (f64, f64)) -> f64 {
    fmath::atan2(v.1, v.0)
}

/// `f` read at `x`, its ends swapped when `swapped`.
fn sense(f: &Fillet, swapped: bool, x: &[f64]) -> Sense {
    let (s, e) = if swapped {
        (f.end, f.start)
    } else {
        (f.start, f.end)
    };
    let c = at(x, f.centre);
    let sweep = (angle(sub(at(x, e), c)) - angle(sub(at(x, s), c))).rem_euclid(TAU);
    let lines = f
        .lines
        .iter()
        .map(|l| {
            let outward = if l.touch == e { 1.0 } else { -1.0 };
            let p = at(x, l.touch);
            let r = sub(p, c);
            let along = (-r.1, r.0);
            let leaving = sub(at(x, l.far), p);
            let d = (along.0 * leaving.0 + along.1 * leaving.1) * outward;
            let scale = fmath::hypot(along.0, along.1) * fmath::hypot(leaving.0, leaving.1);
            (d.abs() > 1e-9 * scale).then(|| d.signum())
        })
        .collect();
    Sense { sweep, lines }
}

fn turn(f: &Fillet, before: &Sense, after: &Sense) -> Turn {
    let turned = (after.sweep - before.sweep).abs();
    let jump = turned > PI;
    // A sweep that changed by half a turn is the same arc stored the other way round: its
    // ends swapped. Comparing with `>` alone misses it, as the difference rounds just under pi.
    let flip = (turned - PI).abs() <= 1e-9;
    // A line whose sense was clear and no longer is collapsed onto the arc: turned too.
    let lines: Vec<(usize, bool)> = before
        .lines
        .iter()
        .zip(&after.lines)
        .enumerate()
        .filter_map(|(i, (was, is))| was.map(|w| (i, *is != Some(w))))
        .collect();
    let all = lines.iter().all(|&(_, t)| t);
    let any = lines.iter().any(|&(_, t)| t);
    let line = |i: usize| f.lines.get(i);
    match (jump, any, all) {
        (false, false, _) if flip => Turn::Swap,
        (false, false, _) => Turn::Kept,
        (true, _, true) => Turn::Swap,
        (false, true, false) if lines.len() == 2 => {
            let turned = lines.iter().find(|l| l.1).and_then(|l| line(l.0));
            let stayed = lines.iter().find(|l| !l.1).map(|l| l.0);
            match (turned, stayed) {
                (Some(t), Some(across)) => Turn::Mirror {
                    touch: t.touch,
                    across,
                },
                _ => Turn::Kept,
            }
        }
        _ => Turn::Over(
            lines
                .iter()
                .filter_map(|&(i, _)| line(i).map(|l| l.tangent))
                .collect(),
        ),
    }
}

/// Every fillet is still an arc of its corner from `before` to `after` (one system's values,
/// moved): its lines keep their sense at the arc and the arc its side of its chord. What a
/// feasible move of the cursor may keep (the pin's `fillets_kept`, read by its sketch drag).
/// Fillets without lines are kept; a fillet naming a point outside the values reads NaN there
/// and is not kept.
#[must_use]
pub fn fillets_kept(fillets: &[Fillet], before: &[f64], after: &[f64]) -> bool {
    fillets
        .iter()
        .filter(|f| !f.lines.is_empty())
        .all(|f| turn(f, &sense(f, false, before), &sense(f, false, after)) == Turn::Kept)
}

/// The turns of the judged fillets from `before` to `x`, applying the swaps to `swapped`.
/// `restore` swaps even an arc whose lines all leave it: after a mirror, the ends the mirror
/// swapped are put back however the solve left them.
fn settle(
    fillets: &[Fillet],
    before: &[(usize, Sense)],
    swapped: &mut [bool],
    x: &[f64],
    restore: bool,
) -> Vec<(usize, Turn)> {
    let mut turns = Vec::new();
    for (i, b) in before {
        let (Some(f), Some(&sw)) = (fillets.get(*i), swapped.get(*i)) else {
            continue;
        };
        let a = sense(f, sw, x);
        // A swap gives the corner its arc back when its lines cut back through it. An arc whose
        // lines all leave it already rounds its corner, whatever the reference showed (a
        // mirrored start): swapping that one would make the fillet its complement.
        let leave = !a.lines.is_empty() && a.lines.iter().all(|l| *l == Some(1.0));
        match turn(f, b, &a) {
            Turn::Kept => {}
            Turn::Swap if leave && !restore => {}
            t => turns.push((*i, t)),
        }
    }
    for (i, t) in &turns {
        if matches!(t, Turn::Swap)
            && let Some(sw) = swapped.get_mut(*i)
        {
            *sw = !*sw;
        }
    }
    turns
}

/// `f`'s centre and `touch` reflected across line `across` at `x` (each coordinate not fixed),
/// or `false` when that line has no length (nothing moves).
fn mirror(system: &System, f: &Fillet, touch: PointVar, across: usize, x: &mut [f64]) -> bool {
    let Some(l) = f.lines.get(across) else {
        return false;
    };
    let (pa, pb) = (at(x, l.touch), at(x, l.far));
    let d = sub(pb, pa);
    let len = fmath::hypot(d.0, d.1);
    if !(len > 0.0 && len.is_finite()) {
        return false;
    }
    let d = (d.0 / len, d.1 / len);
    for p in [f.centre, touch] {
        let q = sub(at(x, p), pa);
        let k = 2.0 * (q.0 * d.0 + q.1 * d.1);
        let r = (pa.0 + d.0 * k - q.0, pa.1 + d.1 * k - q.1);
        for (v, val) in [(p.x, r.0), (p.y, r.1)] {
            if !system.is_fixed(v)
                && let Some(e) = x.get_mut(v.index())
            {
                *e = val;
            }
        }
    }
    true
}

/// Whether `c` reads fillet `f`'s arc in its stored direction.
fn along(c: &Constraint, f: &Fillet) -> bool {
    match *c {
        Constraint::PointAlongArc {
            centre, start, end, ..
        }
        | Constraint::ArcLength {
            centre, start, end, ..
        } => centre == f.centre && start == f.start && end == f.end,
        _ => false,
    }
}

/// `c` with its arc's ends swapped.
fn swap_ends(c: Constraint) -> Constraint {
    match c {
        Constraint::PointAlongArc {
            p,
            centre,
            start,
            end,
            t,
        } => Constraint::PointAlongArc {
            p,
            centre,
            start: end,
            end: start,
            t,
        },
        Constraint::ArcLength {
            centre,
            start,
            end,
            length,
        } => Constraint::ArcLength {
            centre,
            start: end,
            end: start,
            length,
        },
        c => c,
    }
}

/// `system` with the along-arc constraints of each swapped fillet reading the swapped arc.
fn turned(system: &System, fillets: &[Fillet], swapped: &[bool]) -> System {
    let mut out = system.clone();
    out.map_constraints(|c| {
        let hit = fillets
            .iter()
            .zip(swapped)
            .any(|(f, &sw)| sw && along(c, f));
        if hit { swap_ends(*c) } else { *c }
    });
    out
}

fn check(system: &System, fillets: &[Fillet]) -> Result<(), SensedError> {
    let n = system.len_vars();
    let ncons = system.constraints().len();
    for (index, f) in fillets.iter().enumerate() {
        let fail = |cause| SensedError::Fillet { index, cause };
        if f.lines.len() > 2 {
            return Err(fail(FilletError::TooManyLines));
        }
        let mut points = vec![f.centre, f.start, f.end];
        points.extend(f.lines.iter().flat_map(|l| [l.touch, l.far]));
        for p in points {
            for v in [p.x, p.y] {
                if v.index() >= n {
                    return Err(fail(FilletError::UnknownVar { index: v.index() }));
                }
            }
        }
        for (line, l) in f.lines.iter().enumerate() {
            if l.touch != f.start && l.touch != f.end {
                return Err(fail(FilletError::TouchNotAnEnd { line }));
            }
            if l.tangent.index() >= ncons {
                return Err(fail(FilletError::UnknownConstraint { line }));
            }
        }
    }
    Ok(())
}

/// [`solve_from`] keeping each fillet an arc of its corner (the pin's `solve_sensed`): a line
/// tangent at an arc's end keeps its sense there (it leaves the arc, as it did in
/// `reference`), and the arc stays on its side of its chord. A corner that mirrored gets its
/// arc on the mirrored side: its ends swapped ([`Sensed::swapped`]), or the arc reflected
/// across the line that stayed and solved again (one more solve, on the same budget). Fillets
/// without lines, and arcs with an [`Constraint::ArcSweep`] of their own, are not judged.
///
/// # Errors
/// [`SensedError::Fillet`] for a fillet that names a point or constraint not in the system,
/// a touch point that is not an arc end, or more than two lines; [`SensedError::Solve`] when
/// the solve fails; [`SensedError::Folded`] when it would loop an arc round the other way,
/// fold a line back onto it, leave a mirrored corner whose arc no re-solve puts back, or
/// leave a swapped arc's along-arc constraint unmet.
#[allow(clippy::too_many_arguments)]
pub fn solve_sensed(
    system: &System,
    fillets: &[Fillet],
    start: &[f64],
    reference: &[f64],
    resolution: Resolution,
    prepare: Prepare,
    objective: Objective,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Sensed, SensedError> {
    check(system, fillets)?;
    let swept = |f: &Fillet| {
        system.constraints().iter().any(|c| {
            matches!(*c, Constraint::ArcSweep { centre, start, end, .. }
                if centre == f.centre && ((start, end) == (f.start, f.end) || (start, end) == (f.end, f.start)))
        })
    };
    let before: Vec<(usize, Sense)> = fillets
        .iter()
        .enumerate()
        .filter(|(_, f)| !f.lines.is_empty() && !swept(f))
        .map(|(i, f)| (i, sense(f, false, reference)))
        .collect();
    let run = |sys: &System, x: &[f64], budget: &mut Budget| {
        solve_from(
            sys, x, reference, resolution, prepare, objective, budget, stop,
        )
        .map_err(SensedError::Solve)
    };
    let solved = run(system, start, budget)?;
    let mut swapped = vec![false; fillets.len()];
    if before.is_empty() {
        return Ok(Sensed { solved, swapped });
    }
    let turns = settle(fillets, &before, &mut swapped, &solved.values, false);
    let mirrors: Vec<(usize, PointVar, usize)> = turns
        .iter()
        .filter_map(|(i, t)| match *t {
            Turn::Mirror { touch, across } => Some((*i, touch, across)),
            _ => None,
        })
        .collect();
    if !mirrors.is_empty() {
        let mut x = solved.values.clone();
        let mut again_swapped = swapped.clone();
        for &(i, touch, across) in &mirrors {
            if let Some(f) = fillets.get(i)
                && mirror(system, f, touch, across, &mut x)
                && let Some(sw) = again_swapped.get_mut(i)
            {
                *sw = !*sw;
            }
        }
        // The re-solve reads each mirrored arc the other way round, as the caller will store it.
        let sys = turned(system, fillets, &again_swapped);
        if let Ok(again) = run(&sys, &x, budget) {
            let again_turns = settle(fillets, &before, &mut again_swapped, &again.values, true);
            if again_turns.iter().all(|(_, t)| matches!(t, Turn::Swap)) {
                let folded = unmet_along(system, fillets, &again_swapped, &again.values);
                if folded.is_empty() {
                    return Ok(Sensed {
                        solved: again,
                        swapped: again_swapped,
                    });
                }
                return Err(SensedError::Folded {
                    constraints: folded,
                });
            }
        }
    }
    let mut folded: Vec<ConstraintId> = Vec::new();
    for (i, t) in &turns {
        let cs: Vec<ConstraintId> = match t {
            Turn::Over(cs) => cs.clone(),
            Turn::Mirror { .. } => fillets
                .get(*i)
                .map_or_else(Vec::new, |f| f.lines.iter().map(|l| l.tangent).collect()),
            _ => Vec::new(),
        };
        for c in cs {
            if !folded.contains(&c) {
                folded.push(c);
            }
        }
    }
    // A swap puts the arc on the other side of its chord: a point held along it would now sit
    // elsewhere on the circle while the solve reported success. Read it again.
    for c in unmet_along(system, fillets, &swapped, &solved.values) {
        if !folded.contains(&c) {
            folded.push(c);
        }
    }
    if folded.is_empty() {
        Ok(Sensed { solved, swapped })
    } else {
        Err(SensedError::Folded {
            constraints: folded,
        })
    }
}

/// The along-arc constraints of the swapped fillets that the swapped arc leaves unmet at `x`.
fn unmet_along(
    system: &System,
    fillets: &[Fillet],
    swapped: &[bool],
    x: &[f64],
) -> Vec<ConstraintId> {
    let mut out = Vec::new();
    for (k, c) in system.constraints().iter().enumerate() {
        let hit = fillets
            .iter()
            .zip(swapped)
            .any(|(f, &sw)| sw && along(c, f));
        if hit && solve::worst(&swap_ends(*c), x).is_ok_and(|r| r <= ALONG_MET) {
            continue;
        }
        if hit {
            out.push(ConstraintId::new(u32::try_from(k).unwrap_or(u32::MAX)));
        }
    }
    out
}
