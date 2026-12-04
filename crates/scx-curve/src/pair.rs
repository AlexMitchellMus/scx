// Written for solidcorex. Apache-2.0.
//! The nearest and the farthest points of two curves (row `PT410`): the one answer of the
//! pin's `Curve::global_curve_solve` for `Minimize`, `Maximize`, `ProjectedMinimize` and
//! `ProjectedMaximize` with `SolutionRequested::Single`.
//!
//! The pin runs its global solver over the two curves' caches: boxes culled against the best
//! answer so far (`CcGlobalSolver::may_contain_answers`), a Newton solve in each pair of leaves
//! (`curve_solve_newton`, `local_curve_solve`), the answers filtered and the best kept. Here
//! the same branch and bound runs over pairs of parameter ranges, one of each curve, with every
//! bound proved: each curve's points over its range are enclosed, so the
//! distances over a pair of ranges lie in an interval. A pair whose interval cannot beat the
//! best answer by more than the tolerance is dropped, and the pair with the most promising
//! bound is halved next, on the curve whose points spread wider. The search ends when no pair
//! left can beat the best answer by more than the tolerance: the answer is then within the
//! tolerance of the true extreme. No Newton step is needed: the best point evaluated is the
//! answer.
//!
//! | pin | here |
//! |---|---|
//! | `Minimize`, `Maximize` with `Single` | [`Curve::pair_extreme`] with [`PairGoal::Nearest`], [`PairGoal::Farthest`] and [`Seen::Whole`] |
//! | `ProjectedMinimize`, `ProjectedMaximize` along `opt_vectors[0]` (`n × d × n`, so scaled by `|n|²`) | [`Seen::Along`] a unit view: the distance square to it |
//! | the caches' boxes and `may_contain_answers` | the enclosures of the two curves over each pair of ranges |
//! | the Newton solve in each pair of leaves, its filter and `projected_minimum_stationary` | the best point evaluated, proved within the tolerance of the extreme |
//! | a projected `Single` maximum's feasible witnesses and corner bounds | the ranges' corners are the first points evaluated; every bound is proved |
//! | `dist_tol` | the tolerance the answer is proved within |
//! | errors of the solve ignored | the range, tolerance, budget and stop as typed causes |

use std::cmp::Ordering;
use std::collections::BinaryHeap;

use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::interval::{Ivl, cmax, cmin};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;

use crate::Curve;
use crate::property::{PropertyError, charge, pieces, tolerance};

type Result<T> = core::result::Result<T, PropertyError>;

/// Which extreme of the distance between two curves [`Curve::pair_extreme`] finds.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PairGoal {
    /// The least distance (the pin's `Minimize`).
    Nearest,
    /// The greatest distance (the pin's `Maximize`).
    Farthest,
}

/// How the distance between two points is seen.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Seen {
    /// In space.
    Whole,
    /// Along a view: the distance square to it, between the points' shadows on a plane
    /// across it (the pin's projected operations).
    Along(UnitVec3),
}

/// The pair of points [`Curve::pair_extreme`] answers.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PairAnswer {
    /// The parameters: the curve asked's, then the other's.
    pub at: [f64; 2],
    /// The points at them.
    pub points: [Point3; 2],
    /// The distance between them, as seen.
    pub distance: f64,
}

impl Curve {
    /// The points of this curve over `over` and of `other` over `other_over` that are nearest
    /// or farthest apart (`goal`), the distance seen as `seen` (module docs): the answer's
    /// distance is within `tol` of the extreme, proved. Where several pairs are as near (or
    /// as far) within `tol`, the first one found is given.
    ///
    /// # Errors
    ///
    /// [`PropertyError::Range`] for a range that is not a finite range of its curve,
    /// [`PropertyError::Breaks`] for one that crosses more breaks than a search takes,
    /// [`PropertyError::Tolerance`] for a `tol` that is not positive and finite or under what
    /// floating point can tell apart there, [`PropertyError::Exhausted`] and
    /// [`PropertyError::Stopped`] (one unit of `budget` for each pair of ranges halved).
    #[allow(clippy::too_many_arguments)]
    pub fn pair_extreme(
        &self,
        over: Extent1d,
        other: &Self,
        other_over: Extent1d,
        goal: PairGoal,
        seen: Seen,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<PairAnswer> {
        let tol = tolerance(tol)?;
        let search = Pair {
            curves: [self, other],
            goal,
            seen,
        };
        let cuts = [pieces(self, over)?, pieces(other, other_over)?];
        let mut best: Option<Best> = None;
        // the corners of the two ranges first: an extreme is often at an end
        for s in [over.min(), over.max()] {
            for t in [other_over.min(), other_over.max()] {
                search.consider([s, t], &mut best);
            }
        }
        let mut heap = BinaryHeap::new();
        for a in cuts[0].windows(2) {
            for b in cuts[1].windows(2) {
                if let ([a0, a1], [b0, b1]) = (a, b) {
                    let cell = search.cell([[*a0, *a1], [*b0, *b1]]);
                    search.consider(cell.mid(), &mut best);
                    heap.push(cell);
                }
            }
        }
        while let Some(cell) = heap.pop() {
            let Some(found) = best else {
                // the corners are always evaluated
                return Err(PropertyError::Tolerance { tol });
            };
            if search.gain(&cell, found.value) <= tol {
                break;
            }
            charge(budget, stop)?;
            let Some(halves) = cell.halves() else {
                // two ranges too short to halve whose bound is wider than the tolerance
                return Err(PropertyError::Tolerance { tol });
            };
            for half in halves {
                let child = search.cell(half);
                search.consider(child.mid(), &mut best);
                if let Some(b) = best
                    && search.gain(&child, b.value) > tol
                {
                    heap.push(child);
                }
            }
        }
        let found = best.ok_or(PropertyError::Tolerance { tol })?;
        let points = [self.point(found.at[0]), other.point(found.at[1])];
        Ok(PairAnswer {
            at: found.at,
            points,
            distance: search.float_distance(points[0], points[1]),
        })
    }
}

/// The best pair so far, with its distance's proved bound on the goal's side: the upper
/// bound for the nearest, the lower for the farthest.
#[derive(Clone, Copy, Debug)]
struct Best {
    at: [f64; 2],
    value: f64,
}

struct Pair<'a> {
    curves: [&'a Curve; 2],
    goal: PairGoal,
    seen: Seen,
}

/// A pair of ranges, one of each curve, each inside one piece of its curve, with the
/// distances over it enclosed and the key the search orders them by.
#[derive(Clone, Copy, Debug)]
struct Cell {
    ranges: [[f64; 2]; 2],
    /// How wide each curve's points spread over its range.
    spread: [f64; 2],
    bound: Ivl,
    /// The bound on the goal's side, larger first: `-lo` for the nearest, `hi` for the
    /// farthest.
    key: f64,
}

impl Cell {
    fn mid(&self) -> [f64; 2] {
        self.ranges.map(|[a, b]| a + (b - a) / 2.0)
    }

    /// The two halves of the curve whose points spread wider (the other when that range
    /// cannot be halved); `None` when neither can.
    fn halves(&self) -> Option<[[[f64; 2]; 2]; 2]> {
        let first = usize::from(self.spread[1] > self.spread[0]);
        for which in [first, 1 - first] {
            let [a, b] = *self.ranges.get(which)?;
            let m = a + (b - a) / 2.0;
            if a < m && m < b {
                let (mut lo, mut hi) = (self.ranges, self.ranges);
                *lo.get_mut(which)? = [a, m];
                *hi.get_mut(which)? = [m, b];
                return Some([lo, hi]);
            }
        }
        None
    }
}

impl PartialEq for Cell {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}

impl Eq for Cell {}

impl PartialOrd for Cell {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Cell {
    fn cmp(&self, other: &Self) -> Ordering {
        self.key.total_cmp(&other.key)
    }
}

impl Pair<'_> {
    /// The pair of ranges `ranges` with its distances enclosed.
    fn cell(&self, ranges: [[f64; 2]; 2]) -> Cell {
        let [[a0, a1], [b0, b1]] = ranges;
        let (ia, ib) = (Ivl::new(a0, a1), Ivl::new(b0, b1));
        let ja = self.curves[0].enclose_derivs_over::<2>(ia);
        let jb = self.curves[1].enclose_derivs_over::<2>(ib);
        let w = self.seen(sub(pt(ja.point), pt(jb.point)));
        let natural = sum_sq(w);
        // `f = |W|²` about the middle, to second order: `f(m) + ∇f(m)·Δ + ΔᵀH(box)Δ / 2`.
        // Near an extreme inside the ranges the gradient vanishes, so the bound closes as the
        // square of the ranges' widths, where the box of the points alone closes as their
        // width.
        let (sm, tm) = (a0 + (a1 - a0) / 2.0, b0 + (b1 - b0) / 2.0);
        let ca = self.curves[0].jet_over::<Ivl, 1>(Ivl::from(sm), Approach::Above);
        let cb = self.curves[1].jet_over::<Ivl, 1>(Ivl::from(tm), Approach::Above);
        let wm = self.seen(sub(pt(ca.point), pt(cb.point)));
        let (am1, bm1) = (self.seen(vc(ca.d[0])), self.seen(vc(cb.d[0])));
        let (a1d, a2d) = (self.seen(vc(ja.d[0])), self.seen(vc(ja.d[1])));
        let (b1d, b2d) = (self.seen(vc(jb.d[0])), self.seen(vc(jb.d[1])));
        // ∂f/∂s = 2 W·A', ∂f/∂t = -2 W·B'
        let gs = dot(wm, am1).times_point(2.0);
        let gt = dot(wm, bm1).times_point(-2.0);
        // f_ss / 2 = A'·A' + W·A'', f_tt / 2 = B'·B' - W·B'', f_st / 2 = -A'·B'
        let hss = sum_sq(a1d).add_ulp(dot(w, a2d));
        let htt = sum_sq(b1d).sub_ulp(dot(w, b2d));
        let hst = dot(a1d, b1d).times_point(-1.0);
        let ds = ia.sub_ulp(Ivl::from(sm));
        let dt = ib.sub_ulp(Ivl::from(tm));
        let taylor = sum_sq(wm)
            .add_ulp(gs.mul_ulp(ds))
            .add_ulp(gt.mul_ulp(dt))
            .add_ulp(hss.mul_ulp(square(ds)))
            .add_ulp(hst.mul_ulp(ds.mul_ulp(dt)).times_point(2.0))
            .add_ulp(htt.mul_ulp(square(dt)));
        let f = meet(natural, taylor);
        let root = Ivl::new(cmax(f.lo, 0.0), f.hi).sqrt();
        let bound = Ivl::outward_ulp(root.lo, root.hi);
        let key = match self.goal {
            PairGoal::Nearest => -bound.lo,
            PairGoal::Farthest => bound.hi,
        };
        Cell {
            ranges,
            spread: [spread(ja.point), spread(jb.point)],
            bound,
            key: if key.is_nan() { f64::INFINITY } else { key },
        }
    }

    /// How much a pair with `cell`'s bound could beat `best` by.
    fn gain(&self, cell: &Cell, best: f64) -> f64 {
        let g = match self.goal {
            PairGoal::Nearest => best - cell.bound.lo,
            PairGoal::Farthest => cell.bound.hi - best,
        };
        if g.is_nan() { f64::INFINITY } else { g }
    }

    /// Evaluates the pair at `at` and keeps it when it is better than `best`.
    fn consider(&self, at: [f64; 2], best: &mut Option<Best>) {
        let p = self.curves[0].point_over(Ivl::from(at[0]));
        let q = self.curves[1].point_over(Ivl::from(at[1]));
        let f = sum_sq(self.seen(sub(pt(p), pt(q))));
        let root = Ivl::new(cmax(f.lo, 0.0), f.hi).sqrt();
        let d = Ivl::outward_ulp(root.lo, root.hi);
        let value = match self.goal {
            PairGoal::Nearest => d.hi,
            PairGoal::Farthest => d.lo,
        };
        if value.is_nan() {
            return;
        }
        let better = match (*best, self.goal) {
            (None, _) => true,
            (Some(b), PairGoal::Nearest) => value < b.value,
            (Some(b), PairGoal::Farthest) => value > b.value,
        };
        if better {
            *best = Some(Best { at, value });
        }
    }

    /// The difference `d` of two points (or a derivative) as seen: square to the view.
    fn seen(&self, d: [Ivl; 3]) -> [Ivl; 3] {
        match self.seen {
            Seen::Whole => d,
            Seen::Along(view) => {
                let v = view.as_vec();
                let n = [Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z)];
                let along = dot(d, n);
                [
                    d[0].sub_ulp(along.mul_ulp(n[0])),
                    d[1].sub_ulp(along.mul_ulp(n[1])),
                    d[2].sub_ulp(along.mul_ulp(n[2])),
                ]
            }
        }
    }

    /// The distance between `p` and `q`, as seen, in floating point.
    fn float_distance(&self, p: Point3, q: Point3) -> f64 {
        let d = p - q;
        match self.seen {
            Seen::Whole => d.length(),
            Seen::Along(view) => {
                let n = view.as_vec();
                (d - n * d.dot(n)).length()
            }
        }
    }
}

fn pt(p: Point3<Ivl>) -> [Ivl; 3] {
    [p.x, p.y, p.z]
}

fn vc(v: Vec3<Ivl>) -> [Ivl; 3] {
    [v.x, v.y, v.z]
}

fn sub(a: [Ivl; 3], b: [Ivl; 3]) -> [Ivl; 3] {
    [a[0].sub_ulp(b[0]), a[1].sub_ulp(b[1]), a[2].sub_ulp(b[2])]
}

fn dot(a: [Ivl; 3], b: [Ivl; 3]) -> Ivl {
    a[0].mul_ulp(b[0])
        .add_ulp(a[1].mul_ulp(b[1]))
        .add_ulp(a[2].mul_ulp(b[2]))
}

/// `|a|²` enclosed, never below zero.
fn sum_sq(a: [Ivl; 3]) -> Ivl {
    square(a[0]).add_ulp(square(a[1])).add_ulp(square(a[2]))
}

/// The common part of two enclosures of one value; the first where they miss each other
/// (which only a NaN can make).
fn meet(a: Ivl, b: Ivl) -> Ivl {
    let (lo, hi) = (cmax(a.lo, b.lo), cmin(a.hi, b.hi));
    if lo <= hi { Ivl::new(lo, hi) } else { a }
}

/// The widest side of an enclosure.
fn spread(p: Point3<Ivl>) -> f64 {
    let w = Vec3::new(p.x.hi - p.x.lo, p.y.hi - p.y.lo, p.z.hi - p.z.lo);
    cmax(cmax(w.x, w.y), w.z)
}

/// `x²` enclosed, never below zero.
fn square(x: Ivl) -> Ivl {
    let m = Ivl::new(x.mig(), x.mag());
    m.mul_ulp(m)
}
