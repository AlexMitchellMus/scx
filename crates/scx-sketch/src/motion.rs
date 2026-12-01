// Written for solidcorex. Apache-2.0.
//! Least motion (research 79 `SK3c`, §39): among the solutions of a part, the one nearest the
//! start.
//!
//! The solve first finds a solution as usual (construction, elimination and LM, which
//! prefer small steps but do not minimise them). This module then moves that solution along
//! the solution set to the nearest point to the start `x0`, over the part's whole problem:
//! every free variable is an unknown (what construction and elimination bound or merged is
//! released again), fixed variables are constants. The point sought solves
//!
//! ```text
//!   minimise ½|x - x0|²_W   subject to   c(x) = 0
//! ```
//!
//! in the metric `|e|²_W = Σ wᵢ eᵢ²`, where a coordinate of a point held on a curve (a point
//! on a line or circle, a midpoint) weighs [`SLIDE_WEIGHT`], an end of a mirror axis
//! [`MIRROR_AXIS_WEIGHT`], and every other weighs 1: such a
//! point is placed relative to its curve, so it slides along the curve rather than the
//! curve's other points moving (the pin's damping weights, research 79 `SK10b`). The
//! iteration runs in the scaled coordinates `y = W^½ x`, where the metric is Euclidean; the
//! text below is in those coordinates.
//!
//! with first-order optimality `x - x0 = -Jᵀλ` (the displacement is a combination of the
//! constraints' gradients). Each step linearises the constraints at `x` and factors the Gram
//! matrix `JJᵀ` by a pivoted Cholesky that drops dependent rows (consistent redundant
//! constraints leave a zero pivot, so no row needs to be independent). It then takes
//!
//! - the normal step `-J⁺c`, the shortest move that satisfies the linearised constraints, and
//! - the tangent step `-(I - J⁺J)(x - x0)`, the move along them that shortens the distance to
//!   `x0` most; its length is the reduced gradient's.
//!
//! The tangent step ignores the constraints' curvature, so it overshoots when the move is
//! long against the radius of curvature. It is halved until the trial keeps the residuals no
//! larger than they were (or half the step) and the reduced gradient shrinks. A fixed point
//! has `c = 0` and a zero reduced gradient, so it satisfies the optimality condition exactly;
//! the curvature only sets how fast it is reached. A function-value merit would not do: the
//! distance is quadratic at the optimum, so a position error of `1e-13` changes it by `1e-25`.
//!
//! The iteration ends when a step is below rounding, or when no step is accepted. The last
//! accepted iterate within the zone and no more than the zone farther from `x0` than the
//! solve's own solution is returned (the nearest within the zone would favour points just off
//! the constraints, which are nearer).

use scx_num::budget::{Budget, Stop};

use crate::solve::{Halt, local};
use crate::system::{ConstraintId, System, Var};

/// A part with more rows than this keeps the solve's own solution: the Gram matrix is dense
/// (`rows²` entries and `rows³/3` multiply-adds a step).
pub(crate) const ROWS_MAX: usize = 1000;
/// A step at most this share of the variables' size (and the component's) is below
/// rounding (as in the LM's end).
const STEP_FLOOR: f64 = 1.0 / (1u64 << 50) as f64;
/// A pivot at most this share of the largest diagonal is a dependent row.
const PIVOT_FLOOR: f64 = 1e-12;
/// The tangent-step halvings tried before the iteration gives up.
const HALVINGS: u32 = 30;
/// The weight of a coordinate of a point held on a curve in the distance minimised: moving
/// it costs a hundredth of moving any other (its scale `√w` is a tenth).
pub(crate) const SLIDE_WEIGHT: f64 = 0.01;
/// The weight of a coordinate of a mirror axis's end (an end of a [`Symmetric`]'s axis):
/// moving it costs 1e8 times moving any other point (the pin's `MIRROR_AXIS_WEIGHT`), so
/// the axis stays put when the geometry it mirrors is edited.
///
/// [`Symmetric`]: crate::system::Constraint::Symmetric
pub(crate) const MIRROR_AXIS_WEIGHT: f64 = 1e8;

/// Each part variable's scale `√wᵢ` in the metric (see the module doc).
fn scales(system: &System, cons: &[usize], vars: &[Var]) -> Vec<f64> {
    use crate::system::Constraint;
    let mut out = vec![1.0; vars.len()];
    for c in cons.iter().filter_map(|&ci| system.constraints().get(ci)) {
        let (Constraint::PointOnLine { p, .. }
        | Constraint::PointOnCircle { p, .. }
        | Constraint::Midpoint { m: p, .. }
        | Constraint::OnCircle { p, .. }) = *c
        else {
            continue;
        };
        for v in [p.x, p.y] {
            if let Ok(k) = vars.binary_search_by_key(&v.index(), |u| u.index())
                && let Some(e) = out.get_mut(k)
            {
                *e = SLIDE_WEIGHT.sqrt();
            }
        }
    }
    // A mirror axis's ends weigh `MIRROR_AXIS_WEIGHT` (after the slides: an axis end held on
    // a curve still stays): the axis stays put while what it mirrors is edited.
    for c in cons.iter().filter_map(|&ci| system.constraints().get(ci)) {
        let Constraint::Symmetric { a, b, .. } = *c else {
            continue;
        };
        for v in [a.x, a.y, b.x, b.y] {
            if let Ok(k) = vars.binary_search_by_key(&v.index(), |u| u.index())
                && let Some(e) = out.get_mut(k)
            {
                *e = MIRROR_AXIS_WEIGHT.sqrt();
            }
        }
    }
    out
}

/// Why a part's refinement ended.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum MotionEnd {
    /// A step fell below rounding: the displacement is a combination of the constraints'
    /// gradients (a first-order optimum, certified by the iteration's fixed point).
    Converged,
    /// The steps stopped shrinking, no step was accepted, or a derivative did not exist: the
    /// best iterate is returned, which is no farther from the start than the solve's own.
    Stalled,
    /// The part has more rows than the dense method takes ([`ROWS_MAX`]): the solve's own
    /// solution is returned unrefined.
    TooLarge,
}

/// What refining one part cost and how it ended.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Refinement {
    /// The part's first constraint (its number).
    pub first: ConstraintId,
    /// Its free variables.
    pub vars: usize,
    /// Its residual rows.
    pub rows: usize,
    /// Steps taken (accepted).
    pub iterations: u32,
    /// Trial steps (each factors the Gram matrix once and evaluates the residuals at least
    /// once); one budget unit each.
    pub trials: u32,
    /// The distance the part's variables ended from the start, `|x - x0|` (mm, unweighted).
    pub moved: f64,
    /// Why it ended.
    pub end: MotionEnd,
}

/// The constraints' rows linearised at one point: `c` and `J` as sparse rows over the part's
/// columns.
struct Lin {
    c: Vec<f64>,
    rows: Vec<Vec<(usize, f64)>>,
}

/// The rows are in the scaled coordinates: column `j` is divided by `scale[j]`.
fn linearize(
    system: &System,
    cons: &[usize],
    vars: &[Var],
    scale: &[f64],
    x: &[f64],
) -> Option<Lin> {
    let mut out = Lin {
        c: Vec::new(),
        rows: Vec::new(),
    };
    for &ci in cons {
        let c = system.constraints().get(ci)?;
        let lin = c.linearize(local(c, x)).ok()?;
        let (lv, k) = c.vars();
        for (r, d) in lin.r.iter().zip(&lin.d).take(lin.len) {
            out.c.push(*r);
            out.rows.push(
                lv.iter()
                    .take(k)
                    .enumerate()
                    .filter_map(|(a, v)| {
                        let col = vars.binary_search_by_key(&v.index(), |u| u.index()).ok()?;
                        let s = scale.get(col).copied().unwrap_or(1.0);
                        Some((col, d.get(a).copied().unwrap_or(0.0) / s))
                    })
                    .collect(),
            );
        }
    }
    Some(out)
}

/// A square matrix in row-major storage, read and written without indexing.
struct Square {
    m: usize,
    a: Vec<f64>,
}

impl Square {
    fn new(m: usize) -> Self {
        Self {
            m,
            a: vec![0.0; m * m],
        }
    }

    fn get(&self, i: usize, j: usize) -> f64 {
        self.a.get(i * self.m + j).copied().unwrap_or(0.0)
    }

    fn set(&mut self, i: usize, j: usize, v: f64) {
        if let Some(e) = self.a.get_mut(i * self.m + j) {
            *e = v;
        }
    }

    fn add(&mut self, i: usize, j: usize, v: f64) {
        if let Some(e) = self.a.get_mut(i * self.m + j) {
            *e += v;
        }
    }

    fn swap(&mut self, i: usize, j: usize, k: usize, l: usize) {
        let (x, y) = (self.get(i, j), self.get(k, l));
        self.set(i, j, y);
        self.set(k, l, x);
    }
}

/// The pivoted Cholesky factor of `JJᵀ`, dropping dependent rows (a pivot at most
/// [`PIVOT_FLOOR`] of the largest diagonal); the first maximal diagonal wins ties.
struct Gram {
    l: Square,
    perm: Vec<usize>,
    rank: usize,
}

impl Gram {
    fn new(rows: &[Vec<(usize, f64)>], n: usize) -> Self {
        let m = rows.len();
        let mut cols: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
        for (i, row) in rows.iter().enumerate() {
            for &(j, v) in row {
                if let Some(list) = cols.get_mut(j) {
                    list.push((i, v));
                }
            }
        }
        let mut g = Square::new(m);
        for list in &cols {
            for &(i, v) in list {
                for &(k, w) in list {
                    g.add(i, k, v * w);
                }
            }
        }
        let maxd = (0..m).map(|i| g.get(i, i)).fold(0.0, f64::max);
        let tol = maxd * PIVOT_FLOOR;
        let mut l = Square::new(m);
        let mut perm: Vec<usize> = (0..m).collect();
        let mut rank = 0;
        for k in 0..m {
            let (mut p, mut pv) = (k, g.get(k, k));
            for j in k + 1..m {
                if g.get(j, j) > pv {
                    p = j;
                    pv = g.get(j, j);
                }
            }
            if pv.is_nan() || pv <= tol {
                break;
            }
            if p != k {
                for c in 0..m {
                    g.swap(p, c, k, c);
                }
                for r in 0..m {
                    g.swap(r, p, r, k);
                }
                for c in 0..k {
                    l.swap(p, c, k, c);
                }
                perm.swap(k, p);
            }
            let d = g.get(k, k).sqrt();
            l.set(k, k, d);
            for i in k + 1..m {
                l.set(i, k, g.get(i, k) / d);
            }
            for i in k + 1..m {
                for j in k + 1..m {
                    g.add(i, j, -l.get(i, k) * l.get(j, k));
                }
            }
            rank += 1;
        }
        Self { l, perm, rank }
    }

    /// The solution of `JJᵀ λ = b`, zero on the dropped rows.
    fn solve(&self, b: &[f64]) -> Vec<f64> {
        let (l, rank) = (&self.l, self.rank);
        let mut y: Vec<f64> = self
            .perm
            .iter()
            .map(|&i| b.get(i).copied().unwrap_or(0.0))
            .collect();
        for i in 0..rank {
            let s: f64 = (0..i)
                .map(|c| l.get(i, c) * y.get(c).copied().unwrap_or(0.0))
                .sum();
            if let Some(e) = y.get_mut(i) {
                *e = (*e - s) / l.get(i, i);
            }
        }
        for i in (0..rank).rev() {
            let s: f64 = (i + 1..rank)
                .map(|c| l.get(c, i) * y.get(c).copied().unwrap_or(0.0))
                .sum();
            if let Some(e) = y.get_mut(i) {
                *e = (*e - s) / l.get(i, i);
            }
        }
        let mut lambda = vec![0.0; self.perm.len()];
        for (&pi, yi) in self.perm.iter().zip(&y).take(rank) {
            if let Some(e) = lambda.get_mut(pi) {
                *e = *yi;
            }
        }
        lambda
    }
}

/// Variable `v`'s value in `x` (NaN if out of range).
fn val(x: &[f64], v: Var) -> f64 {
    x.get(v.index()).copied().unwrap_or(f64::NAN)
}

fn set(x: &mut [f64], v: Var, to: f64) {
    if let Some(e) = x.get_mut(v.index()) {
        *e = to;
    }
}

fn norm(v: impl Iterator<Item = f64>) -> f64 {
    v.map(|e| e * e).sum::<f64>().sqrt()
}

/// Moves the part's variables in `x` (a solution within `zone`) to the nearest solution to
/// `x0` the iteration reaches. On a halt the part's variables are left at the best iterate
/// so far (within the zone).
#[allow(clippy::too_many_arguments)]
pub(crate) fn refine(
    system: &System,
    cons: &[usize],
    vars: &[Var],
    x0: &[f64],
    x: &mut [f64],
    zone: f64,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Refinement, Halt> {
    let first = cons
        .first()
        .and_then(|&ci| u32::try_from(ci).ok())
        .unwrap_or(0);
    let rows: usize = cons
        .iter()
        .filter_map(|&ci| system.constraints().get(ci))
        .map(crate::system::Constraint::rows)
        .sum();
    let scale = scales(system, cons, vars);
    let dist = |x: &[f64]| norm(vars.iter().map(|v| val(x, *v) - val(x0, *v)));
    let mut rep = Refinement {
        first: ConstraintId::new(first),
        vars: vars.len(),
        rows,
        iterations: 0,
        trials: 0,
        moved: dist(x),
        end: MotionEnd::TooLarge,
    };
    if rows > ROWS_MAX {
        return Ok(rep);
    }
    let mut best: Vec<f64> = vars.iter().map(|v| val(x, *v)).collect();
    let mut best_d = norm(
        vars.iter()
            .zip(&scale)
            .map(|(v, s)| s * (val(x, *v) - val(x0, *v))),
    );
    let ran = iterate(
        system,
        cons,
        vars,
        &scale,
        x0,
        x,
        zone,
        size,
        budget,
        stop,
        &mut rep,
        &mut best,
        &mut best_d,
    );
    for (v, b) in vars.iter().zip(&best) {
        if let Some(e) = x.get_mut(v.index()) {
            *e = *b;
        }
    }
    rep.moved = dist(x);
    rep.end = ran?;
    Ok(rep)
}

/// The part linearised at a point: the largest residual and the two steps that make the
/// linearisation hold at the least distance from `x0`, in the scaled coordinates.
struct Step {
    /// The largest `|residual|`.
    r: f64,
    /// `-J⁺c`: the shortest move that satisfies the linearised constraints.
    normal: Vec<f64>,
    /// `-(I - J⁺J)(x - x0)`: the move along the linearised constraints that shortens the
    /// distance to `x0` most. Its length is the reduced gradient's.
    tangent: Vec<f64>,
}

impl Step {
    fn len(&self) -> f64 {
        norm(self.normal.iter().zip(&self.tangent).map(|(a, b)| a + b))
    }

    fn gradient(&self) -> f64 {
        norm(self.tangent.iter().copied())
    }
}

#[allow(clippy::too_many_arguments)]
fn iterate(
    system: &System,
    cons: &[usize],
    vars: &[Var],
    scale: &[f64],
    x0: &[f64],
    x: &mut [f64],
    zone: f64,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
    rep: &mut Refinement,
    best: &mut [f64],
    best_d: &mut f64,
) -> Result<MotionEnd, Halt> {
    let n = vars.len();
    let start_d = *best_d;
    // One budget unit per linearisation (each factors the Gram matrix once).
    let mut at = |x: &[f64], rep: &mut Refinement| -> Result<Option<Step>, Halt> {
        stop.check().map_err(|_| Halt::Cancelled)?;
        budget.charge(1).map_err(|_| Halt::Exhausted)?;
        rep.trials += 1;
        let Some(lin) = linearize(system, cons, vars, scale, x) else {
            return Ok(None);
        };
        let e: Vec<f64> = vars
            .iter()
            .zip(scale)
            .map(|(v, s)| s * (val(x, *v) - val(x0, *v)))
            .collect();
        let gram = Gram::new(&lin.rows, n);
        let back = |lambda: &[f64]| {
            let mut out = vec![0.0; n];
            for (row, lam) in lin.rows.iter().zip(lambda) {
                for &(j, v) in row {
                    if let Some(d) = out.get_mut(j) {
                        *d += v * lam;
                    }
                }
            }
            out
        };
        let je: Vec<f64> = lin
            .rows
            .iter()
            .map(|row| {
                row.iter()
                    .map(|&(j, v)| v * e.get(j).copied().unwrap_or(0.0))
                    .sum()
            })
            .collect();
        let normal: Vec<f64> = back(&gram.solve(&lin.c)).iter().map(|v| -v).collect();
        let along = back(&gram.solve(&je));
        let tangent: Vec<f64> = e.iter().zip(&along).map(|(e, a)| a - e).collect();
        let r = lin.c.iter().fold(0.0, |m: f64, c| m.max(c.abs()));
        Ok(Some(Step { r, normal, tangent }))
    };
    let Some(mut cur) = at(x, rep)? else {
        return Ok(MotionEnd::Stalled);
    };
    let mut trial = x.to_vec();
    loop {
        let xn = norm(vars.iter().map(|v| val(x, *v)));
        let floor = STEP_FLOOR * (xn + size);
        if !cur.len().is_finite() {
            return Ok(MotionEnd::Stalled);
        }
        if cur.len() <= floor {
            return Ok(MotionEnd::Converged);
        }
        // The normal step restores the constraints; the tangent step is scaled until the
        // reduced gradient, the part of `x - x0` the constraints' gradients do not span,
        // shrinks. The tangent step ignores the constraints' curvature (it would be
        // exact on a flat solution set), so the full step overshoots when the move is long
        // against the radius of curvature; halving corrects it.
        let mut t = 1.0;
        let mut next = None;
        for _ in 0..=HALVINGS {
            for (k, (v, s)) in vars.iter().zip(scale).enumerate() {
                let n = cur.normal.get(k).copied().unwrap_or(0.0);
                let d = cur.tangent.get(k).copied().unwrap_or(0.0);
                set(&mut trial, *v, val(x, *v) + (n + t * d) / s);
            }
            let Some(st) = at(&trial, rep)? else {
                t *= 0.5;
                continue;
            };
            let step = norm(cur.normal.iter().zip(&cur.tangent).map(|(n, d)| n + t * d));
            let r_t = st.r;
            if r_t.is_finite()
                && r_t <= cur.r.max(0.5 * step)
                && (st.gradient() < cur.gradient() || st.len() <= floor)
            {
                next = Some((st, r_t));
                break;
            }
            t *= 0.5;
        }
        let Some((st, r_t)) = next else {
            return Ok(MotionEnd::Stalled);
        };
        for v in vars {
            set(x, *v, val(&trial, *v));
        }
        cur = st;
        rep.iterations += 1;
        let d = norm(
            vars.iter()
                .zip(scale)
                .map(|(v, s)| s * (val(x, *v) - val(x0, *v))),
        );
        if r_t <= zone && d <= start_d + zone {
            *best_d = d;
            for (b, v) in best.iter_mut().zip(vars) {
                *b = val(x, *v);
            }
        }
    }
}
