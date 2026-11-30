// Written for solidcorex. Apache-2.0.
//! The 2-D solve (research 79 SK3a): Levenberg-Marquardt over a [`System`]'s residuals
//! with exact [`Grad`](crate::Grad) Jacobians, split into independent components, each
//! solved on a dense or a sparse factorisation chosen by the fill of its normal matrix.
//!
//! - **Components.** Union-find joins the free variables each constraint reads. A component
//!   is a set of constraints and the free variables they share, numbered by its first
//!   constraint; components are solved in that order, columns in variable order, rows in
//!   constraint order. A constraint on fixed variables only is checked, not solved.
//! - **The step.** `(JᵀJ + μI) h = -Jᵀr` (Levenberg's damping by distance moved: of the
//!   steps that fit the residuals equally well it takes the shortest, so what the
//!   constraints leave free moves least). `μ` starts at `τ trace(JᵀJ)/n` with `τ = 1e-3`
//!   and follows the gain ratio `ρ` of Madsen, Nielsen and Tingleff (2004, §3.2; Nielsen
//!   1999): a step is taken when it lowers `F = ½|r|²`; then `μ ← μ max(⅓, 1 - (2ρ - 1)³)`,
//!   else `μ ← μν`, `ν ← 2ν` (research 79 §33.2).
//! - **The end.** The solve stops when `F` is exactly zero, when `Jᵀr` is exactly zero, or
//!   when a step no longer moves the variables beyond rounding (`|h| <= 2^-50 (|x| + s)`,
//!   `s` the component's size). It then judges the residuals against the caller's
//!   [`Resolution`]: every one within the zone is [`Solved`], otherwise
//!   [`SolveError::Inconsistent`] names the constraints left unmet. No tolerance decides
//!   when to stop, only whether what was reached is a solution.
//! - **Budget and Stop.** One unit per trial step (a factorisation and a residual
//!   evaluation), charged before it; [`Stop`] is polled at every trial. Running out is
//!   [`SolveError::Exhausted`] with the best values reached; a set stop is
//!   [`SolveError::Cancelled`].
//! - **Degeneracy.** A residual that refuses in `f64` at the start is
//!   [`SolveError::Degenerate`]. A trial step at which one refuses is rejected. A residual
//!   whose value exists but whose derivative does not (SK1's derivative-only refusals: a
//!   distance's two points coinciding, a point on a circle's axis) contributes its value and
//!   a zero Jacobian row for that iteration, counted in [`Component::dropped`].
//! - **Certificate.** At the end each residual is evaluated over
//!   [`Ivl`](scx_num::interval::Ivl) at the returned values. [`Solved::bound`] is the
//!   certified bound on every exact residual when that bound is within the zone; a wider
//!   enclosure is "not proved" (`None`), never a degeneracy (79 §31.6).

use core::fmt;

use scx_num::budget::{Budget, Stop};
use scx_num::interval::Ivl;
use scx_num::units::{Length, Resolution};

use crate::chol::{Dense, Pattern};
use crate::error::ResidualError;
use crate::system::{Constraint, ConstraintId, MAX_LOCAL, System, Var};

/// The damping's start, a share of the normal matrix's mean diagonal (MNT's `τ` for a start
/// believed near a solution).
const TAU: f64 = 1e-3;
/// A step at most this share of the variables' size (plus the component's) no longer moves
/// them beyond rounding: about 8 units in the last place.
const STEP_FLOOR: f64 = 1.0 / (1u64 << 50) as f64;
/// A component with fewer unknowns than this is solved densely without working out a sparse
/// structure (research 79 §33.4: on rigid lattices the dense solve is as fast at 70 unknowns
/// and 1.6 times slower at 126).
const SPARSE_MIN: usize = 96;
/// The sparse factorisation is chosen when its multiply-adds, times this factor (its
/// indexing overhead), are fewer than the dense one's `n³/6`.
const SPARSE_OVERHEAD: usize = 4;

/// Which factorisation a component's steps used.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Path {
    /// Dense Cholesky of the `n × n` normal matrix.
    Dense,
    /// Sparse Cholesky on a minimum-degree structure.
    Sparse,
}

/// Why a component's iteration ended.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum End {
    /// Every residual is exactly zero.
    Zero,
    /// The gradient `Jᵀr` is exactly zero, or a step no longer moves the variables beyond
    /// rounding: a stationary point of `F`.
    Stationary,
}

/// What solving one component cost and how it ended.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Component {
    /// The component's first constraint (its number).
    pub first: ConstraintId,
    /// Its constraints.
    pub constraints: usize,
    /// Its unknowns (free variables).
    pub unknowns: usize,
    /// Its residual rows.
    pub rows: usize,
    /// The factorisation used.
    pub path: Path,
    /// Entries of the factor (`n(n+1)/2` dense).
    pub fill: usize,
    /// Steps taken (accepted).
    pub iterations: u32,
    /// Jacobian evaluations.
    pub jacobians: u32,
    /// Trial steps (factorisations; each but a refused factorisation evaluates the
    /// residuals once).
    pub trials: u32,
    /// Jacobian rows set to zero for an iteration because the derivative did not exist.
    pub dropped: u32,
    /// Why the iteration ended.
    pub end: End,
}

/// A solution.
#[derive(Debug, Clone, PartialEq)]
pub struct Solved {
    /// Every variable's value (fixed ones as given).
    pub values: Vec<f64>,
    /// The largest `|residual|` in `f64` at `values` (mm).
    pub residual: f64,
    /// A certified bound on every exact residual at `values`, when the interval evaluation
    /// proves it within the zone; `None` when it does not (a wide enclosure is not a proof).
    pub bound: Option<Length>,
    /// The components, in solve order.
    pub components: Vec<Component>,
}

/// What the Jacobian's rank says about the point an inconsistent solve ended at (research 79
/// SK4, [`crate::rank`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Stationarity {
    /// The rank is certified and some rows are dependent: a first-order conflict, a point no
    /// direction improves. Whether it is a conflict of the constraints or a saddle or local
    /// minimum of a feasible system, rank cannot show; [`crate::rank::analyze`] names the
    /// conflicting rows.
    Dependent,
    /// The rank is certified and every row is independent: `Jᵀr = 0` cannot hold with
    /// `r != 0`, so the point is not stationary and the iteration stopped at rounding (an
    /// ill-conditioned step), not at a conflict or a minimum.
    Stalled,
    /// The rank is not a certified count, or the analysis was refused (no derivative, the
    /// budget or the stop).
    Undecided,
}

/// A constraint left unmet.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Unmet {
    /// The constraint.
    pub constraint: ConstraintId,
    /// Its largest `|residual|` (mm).
    pub residual: f64,
}

/// Why the start values were refused.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum StartError {
    /// The start has the wrong number of values.
    Length {
        /// The system's variables.
        expected: usize,
        /// The values given.
        given: usize,
    },
    /// A start value is not finite.
    NotFinite {
        /// The variable.
        var: Var,
    },
}

/// Why a solve did not give a solution.
#[derive(Debug, Clone, PartialEq)]
pub enum SolveError {
    /// The start values are not usable.
    Start(StartError),
    /// A constraint's residual has no value at the start (SK1's typed cause).
    Degenerate {
        /// The constraint.
        constraint: ConstraintId,
        /// The cause.
        cause: ResidualError,
    },
    /// The iteration reached a stationary point at which some residuals are outside the
    /// zone: the constraints conflict there, or the start lies in a local minimum's basin
    /// (`stationarity` says what rank can show of which).
    Inconsistent {
        /// The values reached (the least-squares point).
        best: Vec<f64>,
        /// The largest `|residual|` there (mm).
        residual: f64,
        /// The constraints left outside the zone, in constraint order.
        unmet: Vec<Unmet>,
        /// What the Jacobian's rank at `best` says about the stationary point (SK4).
        stationarity: Stationarity,
    },
    /// The budget ran out.
    Exhausted {
        /// The best values reached: components solved, the current one at its best
        /// iterate, later ones at the start.
        best: Vec<f64>,
        /// The largest `|residual|` at `best` (mm).
        residual: f64,
        /// The budget's limit.
        limit: u64,
    },
    /// The caller's [`Stop`] was set.
    Cancelled,
}

impl fmt::Display for SolveError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Start(StartError::Length { expected, given }) => {
                write!(f, "the start has {given} values for {expected} variables")
            }
            Self::Start(StartError::NotFinite { var }) => {
                write!(
                    f,
                    "the start value of variable {} is not finite",
                    var.index()
                )
            }
            Self::Degenerate { constraint, cause } => {
                write!(f, "constraint {}: {cause}", constraint.index())
            }
            Self::Inconsistent {
                residual, unmet, ..
            } => write!(
                f,
                "{} constraints are unmet at a stationary point (largest residual {residual} mm)",
                unmet.len()
            ),
            Self::Exhausted { limit, .. } => {
                write!(f, "the work budget of {limit} trial steps ran out")
            }
            Self::Cancelled => f.write_str("the caller stopped the solve"),
        }
    }
}

impl core::error::Error for SolveError {}

/// The values of constraint `c`'s variables in `x`.
pub(crate) fn local(c: &Constraint, x: &[f64]) -> [f64; MAX_LOCAL] {
    c.gather(|v| x.get(v.index()).copied().unwrap_or(f64::NAN), 0.0)
}

/// The largest `|residual|` of constraint `c` at `x`.
pub(crate) fn worst(c: &Constraint, x: &[f64]) -> Result<f64, ResidualError> {
    let rows = c.value(local(c, x))?;
    Ok(rows
        .r
        .iter()
        .take(rows.len)
        .fold(0.0, |m: f64, r| m.max(r.abs())))
}

fn find(parent: &mut [usize], mut i: usize) -> usize {
    while let Some(&p) = parent.get(i) {
        if p == i {
            break;
        }
        let gp = parent.get(p).copied().unwrap_or(p);
        if let Some(e) = parent.get_mut(i) {
            *e = gp;
        }
        i = gp;
    }
    i
}

/// The components: each a list of constraints (ascending) and its free variables
/// (ascending), ordered by first constraint.
pub(crate) fn components(system: &System) -> Vec<(Vec<usize>, Vec<usize>)> {
    let n = system.len_vars();
    let mut parent: Vec<usize> = (0..n).collect();
    for c in system.constraints() {
        let (vars, k) = c.vars();
        let mut first: Option<usize> = None;
        for v in vars.iter().take(k).filter(|v| !system.is_fixed(**v)) {
            let rv = find(&mut parent, v.index());
            match first {
                None => first = Some(rv),
                Some(r0) if r0 != rv => {
                    // The lower root wins, so the structure does not depend on the order of
                    // the unions' arguments.
                    let (lo, hi) = (r0.min(rv), r0.max(rv));
                    if let Some(e) = parent.get_mut(hi) {
                        *e = lo;
                    }
                    first = Some(lo);
                }
                Some(_) => {}
            }
        }
    }
    let mut index_of_root: Vec<Option<usize>> = vec![None; n];
    let mut out: Vec<(Vec<usize>, Vec<usize>)> = Vec::new();
    for (ci, c) in system.constraints().iter().enumerate() {
        let (vars, k) = c.vars();
        let Some(v) = vars.iter().take(k).find(|v| !system.is_fixed(**v)) else {
            continue;
        };
        let root = find(&mut parent, v.index());
        let slot = index_of_root.get_mut(root);
        let at = match slot {
            Some(Some(at)) => *at,
            Some(s) => {
                *s = Some(out.len());
                out.push((Vec::new(), Vec::new()));
                out.len() - 1
            }
            None => continue,
        };
        if let Some(comp) = out.get_mut(at) {
            comp.0.push(ci);
        }
    }
    for v in 0..n {
        if system.is_fixed(Var::new(u32::try_from(v).unwrap_or(u32::MAX))) {
            continue;
        }
        let root = find(&mut parent, v);
        if let Some(Some(at)) = index_of_root.get(root)
            && let Some(comp) = out.get_mut(*at)
        {
            comp.1.push(v);
        }
    }
    out
}

/// The normal matrix's storage for one component.
enum Normal {
    Dense(Dense),
    Sparse(Pattern),
}

/// One component's working state.
struct Lm<'a> {
    system: &'a System,
    cons: &'a [usize],
    vars: &'a [usize],
    /// Per constraint (in `cons` order), the column of each local variable.
    local_cols: Vec<[Option<usize>; MAX_LOCAL]>,
    /// Per constraint, the normal matrix's slot of each local pair `(a, b)` with
    /// `col[a] >= col[b]` (sparse only).
    slots: Vec<Vec<(usize, usize, usize)>>,
    normal: Normal,
    report: Component,
}

impl Lm<'_> {
    /// `F = ½|r|²` of the component at `x`, or `None` if a residual refuses.
    fn cost(&self, x: &[f64]) -> Option<f64> {
        let mut s = 0.0;
        for &ci in self.cons {
            let c = self.system.constraints().get(ci)?;
            let rows = c.value(local(c, x)).ok()?;
            for r in rows.r.iter().take(rows.len) {
                s += r * r;
            }
        }
        let f = 0.5 * s;
        f.is_finite().then_some(f)
    }

    /// Assembles `JᵀJ` and `g = Jᵀr` at `x`.
    fn linearize(&mut self, x: &[f64], g: &mut [f64]) {
        g.fill(0.0);
        match &mut self.normal {
            Normal::Dense(d) => d.clear(),
            Normal::Sparse(p) => p.clear(),
        }
        self.report.jacobians += 1;
        for (k, &ci) in self.cons.iter().enumerate() {
            let Some(c) = self.system.constraints().get(ci) else {
                continue;
            };
            let xl = local(c, x);
            let Ok(lin) = c.linearize(xl) else {
                // The value exists (the iterate was accepted) but the derivative does not: a
                // zero row for this iteration.
                self.report.dropped += c.rows() as u32;
                continue;
            };
            let Some(cols) = self.local_cols.get(k) else {
                continue;
            };
            for (r, d) in lin.r.iter().zip(&lin.d).take(lin.len) {
                for (a, ca) in cols.iter().enumerate() {
                    let (Some(ca), Some(&da)) = (ca, d.get(a)) else {
                        continue;
                    };
                    if let Some(e) = g.get_mut(*ca) {
                        *e += da * r;
                    }
                }
                match &mut self.normal {
                    Normal::Dense(m) => {
                        for (a, ca) in cols.iter().enumerate() {
                            let (Some(ca), Some(&da)) = (ca, d.get(a)) else {
                                continue;
                            };
                            for (b, cb) in cols.iter().enumerate() {
                                let (Some(cb), Some(&db)) = (cb, d.get(b)) else {
                                    continue;
                                };
                                if ca >= cb {
                                    m.add(*ca, *cb, da * db);
                                }
                            }
                        }
                    }
                    Normal::Sparse(p) => {
                        if let Some(sl) = self.slots.get(k) {
                            for &(a, b, s) in sl {
                                let (Some(&da), Some(&db)) = (d.get(a), d.get(b)) else {
                                    continue;
                                };
                                p.add(s, da * db);
                            }
                        }
                    }
                }
            }
        }
    }

    fn trace(&self) -> f64 {
        match &self.normal {
            Normal::Dense(d) => d.trace(),
            Normal::Sparse(p) => p.trace(),
        }
    }

    fn step(&mut self, mu: f64, rhs: &[f64]) -> Option<Vec<f64>> {
        match &mut self.normal {
            Normal::Dense(d) => d.solve(mu, rhs),
            Normal::Sparse(p) => p.solve(mu, rhs),
        }
    }

    /// Runs LM on the component, moving `x` (the whole value vector) to the best iterate.
    fn run(&mut self, x: &mut [f64], budget: &mut Budget, stop: &Stop) -> Result<(), Halt> {
        let n = self.vars.len();
        let size = self.size(x);
        let mut f = self.cost(x).ok_or(Halt::Internal)?;
        let mut g = vec![0.0; n];
        let mut mu = 0.0;
        let mut nu = 2.0;
        let mut first = true;
        let mut trial = x.to_vec();
        'outer: loop {
            if f == 0.0 {
                self.report.end = End::Zero;
                return Ok(());
            }
            self.linearize(x, &mut g);
            if g.iter().all(|e| *e == 0.0) {
                self.report.end = End::Stationary;
                return Ok(());
            }
            let trace = self.trace();
            let floor = trace * (f64::EPSILON / 2.0);
            if first {
                mu = TAU * trace / n as f64;
                first = false;
            }
            mu = mu.max(floor);
            let rhs: Vec<f64> = g.iter().map(|e| -e).collect();
            let xnorm = self
                .vars
                .iter()
                .map(|&v| x.get(v).copied().unwrap_or(0.0))
                .map(|e| e * e)
                .sum::<f64>()
                .sqrt();
            loop {
                if !mu.is_finite() {
                    self.report.end = End::Stationary;
                    return Ok(());
                }
                stop.check().map_err(|_| Halt::Cancelled)?;
                budget.charge(1).map_err(|e| Halt::Exhausted(e.limit))?;
                self.report.trials += 1;
                let Some(h) = self.step(mu, &rhs) else {
                    mu *= nu;
                    nu *= 2.0;
                    continue;
                };
                let hnorm = h.iter().map(|e| e * e).sum::<f64>().sqrt();
                if hnorm <= STEP_FLOOR * (xnorm + size) {
                    self.report.end = End::Stationary;
                    return Ok(());
                }
                trial.copy_from_slice(x);
                for (&v, hv) in self.vars.iter().zip(&h) {
                    if let Some(t) = trial.get_mut(v) {
                        *t += hv;
                    }
                }
                match self.cost(&trial) {
                    Some(ft) if ft < f => {
                        // The model's predicted decrease, ½ hᵀ(μh - g) (MNT eq. 3.14).
                        let predicted = 0.5
                            * h.iter()
                                .zip(&g)
                                .map(|(hi, gi)| hi * (mu * hi - gi))
                                .sum::<f64>();
                        let rho = if predicted > 0.0 {
                            (f - ft) / predicted
                        } else {
                            1.0
                        };
                        let t = 2.0 * rho - 1.0;
                        mu *= (1.0 - t * t * t).max(1.0 / 3.0);
                        nu = 2.0;
                        x.copy_from_slice(&trial);
                        f = ft;
                        self.report.iterations += 1;
                        continue 'outer;
                    }
                    _ => {
                        mu *= nu;
                        nu *= 2.0;
                    }
                }
            }
        }
    }

    /// The component's size: the largest distance target and the spread of the coordinates
    /// its constraints read.
    fn size(&self, x: &[f64]) -> f64 {
        let mut s: f64 = 0.0;
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for &ci in self.cons {
            let Some(c) = self.system.constraints().get(ci) else {
                continue;
            };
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
}

enum Halt {
    Cancelled,
    Exhausted(u64),
    /// A residual refused at an accepted iterate (cannot happen: the start was checked and
    /// every accepted trial evaluated).
    Internal,
}

fn new_lm<'a>(
    system: &'a System,
    cons: &'a [usize],
    vars: &'a [usize],
    col: &'a [Option<usize>],
) -> Lm<'a> {
    let n = vars.len();
    let local_cols: Vec<[Option<usize>; MAX_LOCAL]> = cons
        .iter()
        .map(|&ci| {
            system.constraints().get(ci).map_or([None; MAX_LOCAL], |c| {
                c.gather(|v| col.get(v.index()).copied().flatten(), None)
            })
        })
        .collect();
    let rows: usize = cons
        .iter()
        .filter_map(|&ci| system.constraints().get(ci))
        .map(Constraint::rows)
        .sum();
    let dense_fill = n * (n + 1) / 2;
    let mut path = Path::Dense;
    let mut fill = dense_fill;
    let mut normal = None;
    let mut slots = Vec::new();
    if n >= SPARSE_MIN {
        let groups: Vec<Vec<usize>> = local_cols
            .iter()
            .map(|lc| lc.iter().flatten().copied().collect())
            .collect();
        let p = Pattern::new(n, &groups);
        if p.flops().saturating_mul(SPARSE_OVERHEAD) < n * n * n / 6 {
            path = Path::Sparse;
            fill = p.fill();
            slots = local_cols
                .iter()
                .map(|lc| {
                    let mut sl = Vec::new();
                    for (a, ca) in lc.iter().enumerate() {
                        for (b, cb) in lc.iter().enumerate() {
                            if let (Some(ca), Some(cb)) = (ca, cb)
                                && ca >= cb
                                && let Some(s) = p.slot(*ca, *cb)
                            {
                                sl.push((a, b, s));
                            }
                        }
                    }
                    sl
                })
                .collect();
            normal = Some(Normal::Sparse(p));
        }
    }
    let first = cons
        .first()
        .and_then(|&ci| u32::try_from(ci).ok())
        .unwrap_or(0);
    Lm {
        system,
        cons,
        vars,
        local_cols,
        slots,
        normal: normal.unwrap_or_else(|| Normal::Dense(Dense::new(n))),
        report: Component {
            first: ConstraintId::new(first),
            constraints: cons.len(),
            unknowns: n,
            rows,
            path,
            fill,
            iterations: 0,
            jacobians: 0,
            trials: 0,
            dropped: 0,
            end: End::Stationary,
        },
    }
}

/// The largest `|residual|` over the system at `x` (a refusing residual counts as
/// infinite).
fn max_residual(system: &System, x: &[f64]) -> f64 {
    system
        .constraints()
        .iter()
        .map(|c| worst(c, x).unwrap_or(f64::INFINITY))
        .fold(0.0, f64::max)
}

/// The certified bound on every exact residual at `x`, by interval evaluation at the
/// points `x`; `None` when an enclosure refuses or its bound exceeds `zone`.
fn certify(system: &System, x: &[f64], zone: f64) -> Option<Length> {
    let mut bound: f64 = 0.0;
    for c in system.constraints() {
        let xl = c.gather(
            |v| Ivl::from(x.get(v.index()).copied().unwrap_or(f64::NAN)),
            Ivl::from(0.0),
        );
        let rows = c.residual(xl).ok()?;
        for r in rows.r.iter().take(rows.len) {
            if !r.is_finite() {
                return None;
            }
            bound = bound.max(r.mag());
        }
    }
    (bound <= zone).then(|| Length::from_mm(bound))
}

/// Solves `system` from `start` (one value per variable; fixed variables keep theirs).
///
/// # Errors
/// [`SolveError::Start`] for an unusable start; [`SolveError::Degenerate`] when a residual
/// has no value at the start; [`SolveError::Inconsistent`] when the iteration ends at a
/// point where some residual is outside `resolution`'s zone; [`SolveError::Exhausted`] when
/// `budget` runs out (one unit a trial step); [`SolveError::Cancelled`] when `stop` is set.
pub fn solve(
    system: &System,
    start: &[f64],
    resolution: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Solved, SolveError> {
    if start.len() != system.len_vars() {
        return Err(SolveError::Start(StartError::Length {
            expected: system.len_vars(),
            given: start.len(),
        }));
    }
    if let Some(i) = start.iter().position(|v| !v.is_finite()) {
        return Err(SolveError::Start(StartError::NotFinite {
            var: Var::new(u32::try_from(i).unwrap_or(u32::MAX)),
        }));
    }
    for (ci, c) in system.constraints().iter().enumerate() {
        if let Err(cause) = c.value(local(c, start)) {
            return Err(SolveError::Degenerate {
                constraint: ConstraintId::new(u32::try_from(ci).unwrap_or(u32::MAX)),
                cause,
            });
        }
    }
    let zone = resolution.zone().mm();
    let mut x = start.to_vec();
    let mut col: Vec<Option<usize>> = vec![None; system.len_vars()];
    let mut reports = Vec::new();
    for (cons, vars) in components(system) {
        for (k, &v) in vars.iter().enumerate() {
            if let Some(e) = col.get_mut(v) {
                *e = Some(k);
            }
        }
        let mut lm = new_lm(system, &cons, &vars, &col);
        match lm.run(&mut x, budget, stop) {
            Ok(()) => reports.push(lm.report),
            Err(Halt::Cancelled) => return Err(SolveError::Cancelled),
            Err(Halt::Exhausted(limit)) => {
                let residual = max_residual(system, &x);
                return Err(SolveError::Exhausted {
                    best: x,
                    residual,
                    limit,
                });
            }
            Err(Halt::Internal) => {
                return Err(SolveError::Degenerate {
                    constraint: lm.report.first,
                    cause: ResidualError::Unrepresentable,
                });
            }
        }
    }
    let mut unmet = Vec::new();
    let mut residual: f64 = 0.0;
    for (ci, c) in system.constraints().iter().enumerate() {
        let w = worst(c, &x).unwrap_or(f64::INFINITY);
        residual = residual.max(w);
        if w.is_nan() || w > zone {
            unmet.push(Unmet {
                constraint: ConstraintId::new(u32::try_from(ci).unwrap_or(u32::MAX)),
                residual: w,
            });
        }
    }
    if !unmet.is_empty() {
        let stationarity = match crate::rank::analyze(system, &x, resolution, budget, stop) {
            Ok(a) if a.certified() && a.rank < a.components.iter().map(|c| c.rows).sum() => {
                Stationarity::Dependent
            }
            Ok(a) if a.certified() => Stationarity::Stalled,
            _ => Stationarity::Undecided,
        };
        return Err(SolveError::Inconsistent {
            best: x,
            residual,
            unmet,
            stationarity,
        });
    }
    let bound = certify(system, &x, zone);
    Ok(Solved {
        values: x,
        residual,
        bound,
        components: reports,
    })
}
