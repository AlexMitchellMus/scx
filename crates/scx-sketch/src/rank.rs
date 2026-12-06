// Written for solidcorex. Apache-2.0.
//! Rank and redundancy of a solved sketch (research 79 SK4): the Jacobian's numerical rank at
//! the values, the degrees of freedom it leaves, and the constraints that add nothing
//! (redundant) or add nothing and are not met (conflicting).
//!
//! - **The Jacobian** is `SK3a`'s: the exact [`Grad`](crate::Grad) rows of every constraint over
//!   the free variables, one dense block per component.
//! - **The rank** is the number of singular values above `2E`, the singular values computed
//!   by one-sided Jacobi rotations (deterministic cyclic sweeps), and
//!   `E = |J|_F (64 (m + n + 8) u + zone / size)` with `u = 2^-53`. The first term is an
//!   allowance, a priori and generous, for the rounding of the rotations (Demmel and Veselic
//!   1992) and of the entries (one forward pass each). The second is the first-order change
//!   of the rows when the points move by the resolution's zone, `size` being the component's
//!   largest distance or spread: positions are known only to the zone, so a rank the zone
//!   can change is not a count. (A solve stops about `1e-10` from a conflict's
//!   least-squares point, where the rows are still not exactly dependent.)
//! - **The gap** is reported as a bound or not at all. [`Gap::above`] is a lower bound of
//!   `sigma_rank` and [`Gap::below`] an upper bound of `sigma_rank+1`, each `E` from the
//!   computed value (Weyl). It is `Some` only when `above > below`, that is when the rank
//!   cannot change under any perturbation within `E`, and when the independent rows the
//!   row walk finds are as many as the rank. Otherwise the rank is reported and
//!   [`Analysis::gap`] is `None`: the number is a guess, not a count. A block too large for
//!   the rotations' cost (`SVD_WORK`) gets the row walk's count and no gap.
//! - **Redundant and conflicting rows.** The rows are walked in constraint order,
//!   orthogonalising each against the independent rows before it (twice, for the
//!   orthogonality lost to rounding); a row whose remainder is at most `2E` is dependent, and
//!   a constraint all of whose rows are dependent is [`Redundancy`] of the earlier
//!   constraints whose rows combine to it (a term counts when it exceeds `2E` in length). It
//!   is *redundant* when its residual is within the zone and *conflicting* when it is not
//!   (a conflict is a redundancy that the values do not satisfy; the pin's rule). The walk
//!   is order dependent in which of a dependent set is named, never in how many.
//!
//! What rank cannot show: a conflicting row at a stationary point is either a true conflict
//! or a saddle or local minimum of a feasible system (two distances to fixed points from the
//! collinear start have dependent rows and unmet residuals, and a solution elsewhere); the
//! test is first order. It can show that a point is not stationary (full row rank).

use core::fmt;

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::units::Resolution;

use crate::error::ResidualError;
use crate::solve::{StartError, components, local, worst};
use crate::system::{ConstraintId, System, Var};

/// Unit roundoff `2^-53`.
const U: f64 = f64::EPSILON / 2.0;
/// The largest `min(m, n)² · max(m, n)` the Jacobi sweeps are run on (about 0.13 s: 128
/// unknowns on 213 rows). Past it the rank is the row walk's and the gap is absent.
const SVD_WORK: usize = 4_000_000;
/// The Jacobi sweeps allowed before the singular values are not trusted.
const SWEEPS: usize = 60;

/// A certified separation of the singular values at the reported rank.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Gap {
    /// A lower bound of the rank-th singular value (`INFINITY` when the rank is 0).
    pub above: f64,
    /// An upper bound of the next singular value (0 when the rank is the smaller dimension).
    pub below: f64,
}

/// A constraint whose rows all lie in the span of earlier ones.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Redundancy {
    /// The constraint.
    pub constraint: ConstraintId,
    /// The earlier constraints whose rows combine to its rows, in order (empty when it
    /// reads no free variable).
    pub by: Vec<ConstraintId>,
}

/// One component's rank.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ComponentRank {
    /// The component's first constraint.
    pub first: ConstraintId,
    /// Its unknowns.
    pub unknowns: usize,
    /// Its rows.
    pub rows: usize,
    /// Its numerical rank.
    pub rank: usize,
    /// The certified gap, when there is one.
    pub gap: Option<Gap>,
}

/// The rank analysis of a system at values.
#[derive(Debug, Clone, PartialEq)]
pub struct Analysis {
    /// The free variables (constrained or not).
    pub unknowns: usize,
    /// The residual rows of every constraint.
    pub rows: usize,
    /// The Jacobian's numerical rank (the components' sum).
    pub rank: usize,
    /// Each constrained component, in solve order.
    pub components: Vec<ComponentRank>,
    /// Redundant constraints (dependent and met), by constraint order.
    pub redundant: Vec<Redundancy>,
    /// Conflicting constraints (dependent and not met), by constraint order.
    pub conflicting: Vec<Redundancy>,
    /// The gap when every component has one: the weakest `above` and the largest `below`.
    pub gap: Option<Gap>,
}

impl Analysis {
    /// The degrees of freedom: unknowns the constraints leave free.
    #[must_use]
    pub fn dof(&self) -> usize {
        self.unknowns.saturating_sub(self.rank)
    }

    /// Whether every component's rank is a certified count ([`Analysis::gap`] is `Some`).
    #[must_use]
    pub const fn certified(&self) -> bool {
        self.gap.is_some()
    }
}

/// Why the analysis was not made.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum RankError {
    /// The values are not usable.
    Start(StartError),
    /// A constraint has no derivative at the values (SK1's typed cause).
    Derivative {
        /// The constraint.
        constraint: ConstraintId,
        /// The cause.
        cause: ResidualError,
    },
    /// The budget ran out (one unit a row).
    Exhausted {
        /// The budget's limit.
        limit: u64,
    },
    /// The caller's [`Stop`] was set.
    Cancelled,
}

impl fmt::Display for RankError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Start(_) => f.write_str("the values are not usable"),
            Self::Derivative { constraint, cause } => {
                write!(f, "constraint {}: {cause}", constraint.index())
            }
            Self::Exhausted { limit } => write!(f, "the work budget of {limit} rows ran out"),
            Self::Cancelled => f.write_str("the caller stopped the analysis"),
        }
    }
}

impl core::error::Error for RankError {}

/// Analyses `system` at `values`: rank, degrees of freedom, redundant and conflicting
/// constraints. `resolution`'s zone decides redundant against conflicting.
///
/// # Errors
/// [`RankError::Start`] for unusable values; [`RankError::Derivative`] where a constraint has
/// no derivative; [`RankError::Exhausted`] when `budget` (one unit a row) runs out;
/// [`RankError::Cancelled`] when `stop` is set.
pub fn analyze(
    system: &System,
    values: &[f64],
    resolution: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Analysis, RankError> {
    let sel = vec![true; system.constraints().len()];
    analyze_selected(system, &sel, values, resolution, budget, stop)
}

/// [`analyze`] over the constraints `sel` selects, which are whole parts ([`System::parts`]):
/// the other parts are not read or charged (04, SK-arch). Its `unknowns` stay the system's.
pub(crate) fn analyze_selected(
    system: &System,
    sel: &[bool],
    values: &[f64],
    resolution: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Analysis, RankError> {
    let selected = |ci: usize| sel.get(ci) == Some(&true);
    if values.len() != system.len_vars() {
        return Err(RankError::Start(StartError::Length {
            expected: system.len_vars(),
            given: values.len(),
        }));
    }
    if let Some(i) = values.iter().position(|v| !v.is_finite()) {
        return Err(RankError::Start(StartError::NotFinite {
            var: Var::new(u32::try_from(i).unwrap_or(u32::MAX)),
        }));
    }
    let zone = resolution.zone().mm();
    // A distance the zone cannot tell from zero is coincidence, as in the solve (SK9).
    let snapped = system.snapped(zone);
    let system = snapped.as_ref().unwrap_or(system);
    let cs = system.constraints();
    let id = |i: usize| ConstraintId::new(u32::try_from(i).unwrap_or(u32::MAX));
    let unknowns = (0..system.len_vars())
        .filter(|&v| !system.is_fixed(Var::new(u32::try_from(v).unwrap_or(u32::MAX))))
        .count();
    let rows_total: usize = cs
        .iter()
        .enumerate()
        .filter(|(ci, _)| selected(*ci))
        .map(|(_, c)| c.rows())
        .sum();
    let mut in_component = vec![false; cs.len()];
    let mut comps = Vec::new();
    let mut redundant = Vec::new();
    let mut conflicting = Vec::new();
    let mut col: Vec<Option<usize>> = vec![None; system.len_vars()];
    for (cons, vars) in components(system) {
        if !cons.first().is_some_and(|&ci| selected(ci)) {
            continue;
        }
        stop.check().map_err(|_| RankError::Cancelled)?;
        for &ci in &cons {
            if let Some(e) = in_component.get_mut(ci) {
                *e = true;
            }
        }
        for (k, &v) in vars.iter().enumerate() {
            if let Some(e) = col.get_mut(v) {
                *e = Some(k);
            }
        }
        // The Jacobian, row by row in constraint order, with each row's constraint.
        let n = vars.len();
        let (jac, owner) = jacobian(system, &cons, &col, n, values)?;
        budget
            .charge(jac.len() as u64)
            .map_err(|e| RankError::Exhausted { limit: e.limit })?;
        let size = size_of(system, &cons, values);
        let slack = zone / size;
        let mut done = rank_block(&jac, &owner, slack);
        // A tangency (SK9): one flex and one met dependency, the flex blocked at second order.
        let met = |k: &DependentRow| {
            owner
                .get(k.row)
                .and_then(|&ci| cs.get(ci))
                .is_some_and(|c| worst(c, values).is_ok_and(|w| w <= zone))
        };
        if n == done.rank + 1
            && jac.len() == done.rank + 1
            && let [dep] = done.dependent.as_slice()
            && met(dep)
            && blocked(system, &cons, &col, &vars, values, &jac, dep, zone, size)?
        {
            done = Block {
                rank: done.rank + 1,
                gap: None,
                dependent: Vec::new(),
            };
        }
        let first = cons.first().copied().unwrap_or(0);
        let mut dependent_rows = vec![false; jac.len()];
        for dep in &done.dependent {
            if let Some(e) = dependent_rows.get_mut(dep.row) {
                *e = true;
            }
        }
        // A constraint is dependent when every one of its rows is.
        for &ci in &cons {
            let mine: Vec<usize> = (0..jac.len())
                .filter(|&k| owner.get(k) == Some(&ci))
                .collect();
            if mine.is_empty() || !mine.iter().all(|&k| dependent_rows.get(k) == Some(&true)) {
                continue;
            }
            let mut by: Vec<usize> = done
                .dependent
                .iter()
                .filter(|d| mine.contains(&d.row))
                .flat_map(|d| d.by.iter().copied())
                .filter(|&b| b != ci)
                .collect();
            by.sort_unstable();
            by.dedup();
            let r = Redundancy {
                constraint: id(ci),
                by: by.into_iter().map(id).collect(),
            };
            let w = cs
                .get(ci)
                .map_or(f64::INFINITY, |c| worst(c, values).unwrap_or(f64::INFINITY));
            if w <= zone {
                redundant.push(r);
            } else {
                conflicting.push(r);
            }
        }
        comps.push(ComponentRank {
            first: id(first),
            unknowns: n,
            rows: jac.len(),
            rank: done.rank,
            gap: done.gap,
        });
    }
    // A constraint on fixed variables only has a zero row: dependent on nothing.
    for (ci, c) in cs.iter().enumerate() {
        if in_component.get(ci) == Some(&true) || !selected(ci) {
            continue;
        }
        let w = worst(c, values).unwrap_or(f64::INFINITY);
        let r = Redundancy {
            constraint: id(ci),
            by: Vec::new(),
        };
        if w <= zone {
            redundant.push(r);
        } else {
            conflicting.push(r);
        }
    }
    redundant.sort_by_key(|r| r.constraint);
    conflicting.sort_by_key(|r| r.constraint);
    let rank = comps.iter().map(|c| c.rank).sum();
    let gap = comps.iter().try_fold(
        Gap {
            above: f64::INFINITY,
            below: 0.0,
        },
        |g, c| {
            c.gap.map(|h| Gap {
                above: g.above.min(h.above),
                below: g.below.max(h.below),
            })
        },
    );
    Ok(Analysis {
        unknowns,
        rows: rows_total,
        rank,
        components: comps,
        redundant,
        conflicting,
        gap,
    })
}

/// The Jacobian of constraints `cons` over the columns `col` (`n` of them) at `values`, row
/// by row in constraint order, with each row's constraint.
fn jacobian(
    system: &System,
    cons: &[usize],
    col: &[Option<usize>],
    n: usize,
    values: &[f64],
) -> Result<(Vec<Vec<f64>>, Vec<usize>), RankError> {
    let cs = system.constraints();
    let mut jac: Vec<Vec<f64>> = Vec::new();
    let mut owner: Vec<usize> = Vec::new();
    for &ci in cons {
        let Some(c) = cs.get(ci) else { continue };
        let lin = c
            .linearize(local(c, values))
            .map_err(|cause| RankError::Derivative {
                constraint: ConstraintId::new(u32::try_from(ci).unwrap_or(u32::MAX)),
                cause,
            })?;
        let lc = c.gather(|v| col.get(v.index()).copied().flatten(), None);
        for (_, d) in lin.rows() {
            let mut row = vec![0.0; n];
            for (a, ca) in lc.iter().enumerate() {
                if let (Some(ca), Some(da)) = (ca, d.get(a))
                    && let Some(e) = row.get_mut(*ca)
                {
                    *e += da;
                }
            }
            jac.push(row);
            owner.push(ci);
        }
    }
    Ok((jac, owner))
}

/// Orthonormalises `vecs` (twice-run Gram-Schmidt), dropping those whose remainder is at
/// most `tiny` times their length.
fn orthonormal(vecs: impl Iterator<Item = Vec<f64>>, tiny: f64) -> Vec<Vec<f64>> {
    let mut basis: Vec<Vec<f64>> = Vec::new();
    for mut w in vecs {
        let before = dot(&w, &w).sqrt();
        for _ in 0..2 {
            for q in &basis {
                let k = dot(&w, q);
                for (e, qe) in w.iter_mut().zip(q) {
                    *e -= k * qe;
                }
            }
        }
        let l = dot(&w, &w).sqrt();
        if l > tiny * before && l > 0.0 {
            basis.push(w.iter().map(|e| e / l).collect());
        }
    }
    basis
}

/// Whether the one first-order flex of a block whose rows have one met dependency `dep` is
/// blocked at second order (research 79 SK9: two loci that touch, a double root). With `v`
/// the unit null vector of the independent rows and `h_i = v' H_i v` each row's second
/// derivative along it (a central difference of the exact gradients), a curve
/// `x + t v + t² w / 2` keeps every row to second order only when `J w = -h` has a solution,
/// that is when `h` lies in the range of `J`. That range is the complement of the dependency's
/// left null vector `l` (`l_dep = 1`, `l_j = -a_j` over the rows it combines, so `l' J = 0`
/// within the rank's `2E`), and the part of `h` outside it is `|l' h| / |l|`. The flex is
/// blocked when that part is more than rounding (`1e-6` of `|h|`) and lets the points move
/// less than the block's `size` within the zone (`sqrt(2 zone / |h_perp|) < size`): the
/// solution is isolated, the dependency is not a redundancy, and the rank is one more than
/// first order counts.
///
/// The null vector and the range both come from the rank walk's split into independent rows
/// and the dependency, never from a fresh rounding-level test: a solve stops short of a
/// double root (its convergence is linear there), where the dependent row is off the others
/// by more than rounding but within the rank's `2E`. Read at rounding level, the rows would
/// then span every direction, `h` would lie in the range and the null vector would be noise
/// (PF1306: the pin's `touching_cluster_merges_are_left_to_lm`, dx = 32).
#[allow(clippy::too_many_arguments)]
fn blocked(
    system: &System,
    cons: &[usize],
    col: &[Option<usize>],
    vars: &[usize],
    values: &[f64],
    jac: &[Vec<f64>],
    dep: &DependentRow,
    zone: f64,
    size: f64,
) -> Result<bool, RankError> {
    let n = vars.len();
    let tiny = 1e-9;
    let independent = jac
        .iter()
        .enumerate()
        .filter(|(k, _)| *k != dep.row)
        .map(|(_, r)| r.clone());
    let rows = orthonormal(independent, tiny);
    // The null vector: the standard basis vector with the largest remainder off the rows.
    let mut v: Vec<f64> = Vec::new();
    for j in 0..n {
        let mut w = vec![0.0; n];
        if let Some(x) = w.get_mut(j) {
            *x = 1.0;
        }
        for _ in 0..2 {
            for q in &rows {
                let k = dot(&w, q);
                for (e, qe) in w.iter_mut().zip(q) {
                    *e -= k * qe;
                }
            }
        }
        if dot(&w, &w) > dot(&v, &v) {
            v = w;
        }
    }
    let l = dot(&v, &v).sqrt();
    if l.is_nan() || l <= 0.0 {
        return Ok(false);
    }
    let v: Vec<f64> = v.iter().map(|e| e / l).collect();
    let t = f64::EPSILON.sqrt() * size.max(1.0);
    let shifted = |s: f64| {
        let mut x = values.to_vec();
        for (k, &var) in vars.iter().enumerate() {
            if let (Some(e), Some(d)) = (x.get_mut(var), v.get(k)) {
                *e += s * d;
            }
        }
        x
    };
    let (jp, _) = jacobian(system, cons, col, n, &shifted(t))?;
    let (jm, _) = jacobian(system, cons, col, n, &shifted(-t))?;
    let h: Vec<f64> = jp
        .iter()
        .zip(&jm)
        .map(|(a, b)| (dot(a, &v) - dot(b, &v)) / (2.0 * t))
        .collect();
    // The dependency's left null vector.
    let mut left = vec![0.0; jac.len()];
    if let Some(e) = left.get_mut(dep.row) {
        *e = 1.0;
    }
    for &(k, a) in &dep.combination {
        if let Some(e) = left.get_mut(k) {
            *e -= a;
        }
    }
    let (hn, ln) = (dot(&h, &h).sqrt(), dot(&left, &left).sqrt());
    let pn = dot(&left, &h).abs() / ln;
    Ok(pn.is_finite() && pn > 1e-6 * hn && (2.0 * zone / pn).sqrt() < size)
}

/// A dependent row and the rows (indices into the block) it combines.
struct DependentRow {
    row: usize,
    by: Vec<usize>,
    /// The row as a combination of the independent rows: `(row, coefficient)`.
    combination: Vec<(usize, f64)>,
}

/// One block's rank, gap and dependent rows.
struct Block {
    rank: usize,
    gap: Option<Gap>,
    /// The dependent rows with the constraints (by `owner`) they combine.
    dependent: Vec<DependentRow>,
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// Singular values of the `m × n` matrix `rows`, descending, by one-sided Jacobi rotations on
/// the narrower orientation; `None` when the sweeps did not converge.
fn singular_values(rows: &[Vec<f64>], n: usize) -> Option<Vec<f64>> {
    let m = rows.len();
    // Columns of the matrix whose column count is the smaller dimension.
    let mut cols: Vec<Vec<f64>> = if m >= n {
        (0..n)
            .map(|j| {
                rows.iter()
                    .map(|r| r.get(j).copied().unwrap_or(0.0))
                    .collect()
            })
            .collect()
    } else {
        rows.to_vec()
    };
    let k = cols.len();
    let mut converged = false;
    for _ in 0..SWEEPS {
        let mut rotated = false;
        for j in 1..k {
            for i in 0..j {
                let (lo, hi) = cols.split_at_mut(j);
                let (Some(ai), Some(aj)) = (lo.get_mut(i), hi.first_mut()) else {
                    continue;
                };
                let alpha = dot(ai, ai);
                let beta = dot(aj, aj);
                let gamma = dot(ai, aj);
                if gamma == 0.0 || gamma.abs() <= U * (alpha * beta).sqrt() {
                    continue;
                }
                rotated = true;
                let zeta = (beta - alpha) / (2.0 * gamma);
                let t = zeta.signum() / (zeta.abs() + fmath::hypot(1.0, zeta));
                let c = 1.0 / fmath::hypot(1.0, t);
                let s = c * t;
                for (x, y) in ai.iter_mut().zip(aj.iter_mut()) {
                    let (p, q) = (*x, *y);
                    *x = c * p - s * q;
                    *y = s * p + c * q;
                }
            }
        }
        if !rotated {
            converged = true;
            break;
        }
    }
    if !converged {
        return None;
    }
    let mut sv: Vec<f64> = cols.iter().map(|c| dot(c, c).sqrt()).collect();
    sv.sort_by(|a, b| b.total_cmp(a));
    Some(sv)
}

/// The component's size: its largest distance and its coordinates' spread (the solve's).
fn size_of(system: &System, cons: &[usize], x: &[f64]) -> f64 {
    let mut s: f64 = 0.0;
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for c in cons.iter().filter_map(|&ci| system.constraints().get(ci)) {
        s = s.max(c.target());
        let (vars, k) = c.vars();
        for v in vars.iter().take(k) {
            let e = x.get(v.index()).copied().unwrap_or(0.0);
            lo = lo.min(e);
            hi = hi.max(e);
        }
    }
    if hi >= lo { s.max(hi - lo) } else { s }
}

/// Rank, gap and dependent rows of one component's Jacobian.
fn rank_block(jac: &[Vec<f64>], owner: &[usize], slack: f64) -> Block {
    let m = jac.len();
    let n = jac.first().map_or(0, Vec::len);
    let frob = jac
        .iter()
        .flat_map(|r| r.iter())
        .map(|e| e * e)
        .sum::<f64>()
        .sqrt();
    // Rounding of the rotations and entries, and the first-order change of the rows when the
    // points move by the zone (a point is known only to the resolution).
    let e = frob * (64.0 * (m + n + 8) as f64 * U + if slack.is_finite() { slack } else { 0.0 });
    let small = m.min(n);
    let sv = (small * small * m.max(n) <= SVD_WORK)
        .then(|| singular_values(jac, n))
        .flatten();
    // The row walk, with each independent row's orthonormal direction and its expression as
    // a combination of the independent rows (so a dependent row's support is read off).
    let mut basis: Vec<&Vec<f64>> = Vec::new();
    let mut q: Vec<Vec<f64>> = Vec::new();
    let mut coef: Vec<Vec<f64>> = Vec::new();
    let mut dependent = Vec::new();
    let mut basis_row: Vec<usize> = Vec::new();
    for (k, v) in jac.iter().enumerate() {
        let mut w = v.clone();
        let mut alpha = vec![0.0; q.len()];
        for _ in 0..2 {
            for (i, qi) in q.iter().enumerate() {
                let d = dot(qi, &w);
                for (wk, qk) in w.iter_mut().zip(qi) {
                    *wk -= d * qk;
                }
                if let Some(a) = alpha.get_mut(i) {
                    *a += d;
                }
            }
        }
        let left = dot(&w, &w).sqrt();
        if left > 2.0 * e {
            // q_new = (v - sum alpha_i q_i) / left, over the basis rows including this one.
            let mut c = vec![0.0; basis.len() + 1];
            if let Some(last) = c.last_mut() {
                *last = 1.0;
            }
            for (a, ci) in alpha.iter().zip(&coef) {
                for (x, y) in c.iter_mut().zip(ci) {
                    *x -= a * y;
                }
            }
            for x in &mut c {
                *x /= left;
            }
            q.push(w.iter().map(|x| x / left).collect());
            coef.push(c);
            basis.push(v);
            basis_row.push(k);
        } else {
            // v = sum alpha_i q_i (+ noise) = sum_j a_j b_j.
            let mut a = vec![0.0; basis.len()];
            for (al, ci) in alpha.iter().zip(&coef) {
                for (x, y) in a.iter_mut().zip(ci) {
                    *x += al * y;
                }
            }
            let by: Vec<usize> = a
                .iter()
                .zip(&basis)
                .zip(&basis_row)
                .filter(|((aj, bj), _)| aj.abs() * dot(bj, bj).sqrt() > 2.0 * e)
                .filter_map(|(_, &r)| owner.get(r).copied())
                .collect();
            let combination = basis_row.iter().copied().zip(a.iter().copied()).collect();
            dependent.push(DependentRow {
                row: k,
                by,
                combination,
            });
        }
    }
    let walked = basis.len();
    let (rank, gap) = match sv {
        None => (walked, None),
        Some(sv) => {
            let rank = sv.iter().filter(|s| **s > 2.0 * e).count();
            let above = if rank == 0 {
                f64::INFINITY
            } else {
                sv.get(rank - 1).map_or(0.0, |s| s - e)
            };
            let below = sv.get(rank).map_or(0.0, |s| s + e);
            let g = (above > below && walked == rank).then_some(Gap { above, below });
            (rank, g)
        }
    };
    Block {
        rank,
        gap,
        dependent,
    }
}
