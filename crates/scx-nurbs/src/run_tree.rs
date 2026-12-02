// Written for solidcorex. Apache-2.0.
//! The hull boxes of a polynomial curve's runs of whole knot spans, answered from a cache
//! (research 88 `SD2`).
//!
//! Over whole spans `s0..=s1` a polynomial curve lies in the box of its B-spline control
//! points `P[s0 - p] ..= P[s1]` and its derivative in the box of the hodograph's,
//! `p (P[i+1] - P[i]) / (U[i+p+1] - U[i+1])` (Piegl and Tiller, *The NURBS Book*, §3.3),
//! each step enclosed in [`Ivl`]. Both are joins over a range of indices, and an interval
//! join keeps, at each end, the first of the least (or greatest) values; the joins
//! therefore come out bit for bit the same however a range is grouped. The tree holds the
//! join of every block of [`BLOCK`] steps and of every node of a segment tree over the
//! blocks, each built the first time a query reaches it, so a query over `n` steps reads
//! `O(log n)` nodes and two partial blocks, and the steps of a node are enclosed once per
//! curve. A traced curve has up to 10^5-10^6 spans, and a box search over it asks for its
//! runs at every level of the search.
//!
//! [`NurbsCurve::run_tree`] makes the tree, empty, on first use; every clone of the curve
//! shares it.

use std::sync::{Arc, OnceLock};

use scx_num::interval::Ivl;
use scx_num::trig::Ranged;

use crate::NurbsCurve;

/// The steps a block holds.
pub(crate) const BLOCK: usize = 32;

/// The fewest steps a query takes the tree for: a shorter run is joined step by step (the
/// tree then never builds for a small curve).
pub(crate) const MIN_STEPS: usize = 4 * BLOCK;

/// The joins over a range of steps: step `i` is the point `P[i]` and the hodograph's
/// `p (P[i+1] - P[i]) / (U[i+p+1] - U[i+1])`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Joined<const D: usize> {
    /// The box of the points.
    pub(crate) point: [Ivl; D],
    /// The box of the hodograph's points (of the steps whose knot gap is positive).
    pub(crate) d: [Ivl; D],
    /// A step's knot gap is not positive (a break in the curve).
    pub(crate) gap: bool,
    /// An end of a box is NaN: the joins may then depend on their grouping.
    pub(crate) nan: bool,
}

impl<const D: usize> Joined<D> {
    /// `self` then `next`, each box joined.
    fn then(mut self, next: &Self) -> Self {
        for (x, &y) in self.point.iter_mut().zip(&next.point) {
            *x = x.join(y);
        }
        if self.gap {
            self.d = next.d;
        } else if !next.gap {
            for (x, &y) in self.d.iter_mut().zip(&next.d) {
                *x = x.join(y);
            }
        }
        self.gap |= next.gap;
        self.nan |= next.nan;
        self
    }
}

/// The hull boxes of whole spans of a polynomial curve: the point's and the first
/// derivative's.
pub(crate) type RunBoxes<const D: usize> = ([Ivl; D], [Ivl; D]);

/// What the tree says of a run of whole spans.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Run<const D: usize> {
    /// The boxes of the points and of the hodograph's.
    Boxes(RunBoxes<D>),
    /// A knot gap in the run is not positive: the run has no hull boxes.
    Gap,
    /// Not read from the tree: the caller joins step by step.
    Unread,
}

/// A polynomial curve's step joins by block and by segment-tree node over the blocks, each
/// built on first use ([`NurbsCurve::run_tree`]).
#[derive(Debug)]
pub(crate) struct RunTree<const D: usize> {
    /// Steps `0..steps` (one per control point but the last).
    steps: usize,
    blocks: usize,
    /// Node 1 covers every block; node `n` over blocks `l..r` has halves `2n` (`l..m`) and
    /// `2n + 1` (`m..r`), `m = (l + r) / 2`.
    nodes: Vec<OnceLock<Joined<D>>>,
}

impl<const D: usize> RunTree<D> {
    fn new(points: usize) -> Self {
        let steps = points.saturating_sub(1);
        let blocks = steps.div_ceil(BLOCK);
        Self {
            steps,
            blocks,
            nodes: (0..4 * blocks.max(1)).map(|_| OnceLock::new()).collect(),
        }
    }
}

impl<const D: usize> NurbsCurve<D> {
    /// The curve's [`RunTree`]: made, empty, on the first call, then shared by every clone.
    pub(crate) fn run_tree(&self) -> &Arc<RunTree<D>> {
        self.run_tree_cell()
            .get_or_init(|| Arc::new(RunTree::new(self.points().len())))
    }

    /// Step `i` over `T`: the point `P[i]`, and the hodograph's point between `P[i]` and
    /// `P[i + 1]` or `None` where its knot gap is not positive. `None` outside the curve.
    pub(crate) fn run_step<T: Ranged>(&self, i: usize) -> Option<([f64; D], Option<[T; D]>)> {
        let p = self.degree();
        let points = self.points();
        let knots = self.knots();
        let (c0, c1) = (points.get(i)?, points.get(i + 1)?);
        let gap = T::lift(*knots.get(i + p + 1)?) - T::lift(*knots.get(i + 1)?);
        if gap.ends().0.is_nan() || gap.ends().0 <= 0.0 {
            return Some((*c0, None));
        }
        let k = T::lift(p as f64);
        let mut v = [T::undefined(); D];
        for ((x, &a), &b) in v.iter_mut().zip(c0).zip(c1) {
            *x = (T::lift(b) - T::lift(a)) * k / gap;
        }
        Some((*c0, Some(v)))
    }

    /// The joins of steps `lo..hi` one by one; `None` for an empty range or one outside.
    fn join_steps(&self, lo: usize, hi: usize) -> Option<Joined<D>> {
        let mut all: Option<Joined<D>> = None;
        for i in lo..hi {
            let (c, v) = self.run_step::<Ivl>(i)?;
            let point = c.map(Ivl::from);
            let one = Joined {
                point,
                d: v.unwrap_or(point),
                gap: v.is_none(),
                nan: v.is_some_and(|v| v.iter().any(|x| x.lo.is_nan() || x.hi.is_nan())),
            };
            all = Some(all.map_or(one, |a| a.then(&one)));
        }
        all
    }

    /// The node `n` over blocks `l..r`, built from its halves (a block from its steps) on
    /// first use.
    fn node(&self, tree: &RunTree<D>, n: usize, l: usize, r: usize) -> Option<Joined<D>> {
        let cell = tree.nodes.get(n)?;
        if let Some(j) = cell.get() {
            return Some(*j);
        }
        let j = if r - l == 1 {
            self.join_steps(l * BLOCK, ((l + 1) * BLOCK).min(tree.steps))?
        } else {
            let m = (l + r) / 2;
            self.node(tree, 2 * n, l, m)?
                .then(&self.node(tree, 2 * n + 1, m, r)?)
        };
        Some(*cell.get_or_init(|| j))
    }

    /// The joins of blocks `a..b` under node `n` (over `l..r`), left to right.
    fn blocks(
        &self,
        tree: &RunTree<D>,
        n: usize,
        (l, r): (usize, usize),
        (a, b): (usize, usize),
    ) -> Option<Joined<D>> {
        if a <= l && r <= b {
            return self.node(tree, n, l, r);
        }
        let m = (l + r) / 2;
        let left = (a < m).then(|| self.blocks(tree, 2 * n, (l, m), (a, b)));
        let right = (m < b).then(|| self.blocks(tree, 2 * n + 1, (m, r), (a, b)));
        match (left, right) {
            (Some(x), Some(y)) => Some(x?.then(&y?)),
            (Some(x), None) => x,
            (None, Some(y)) => y,
            (None, None) => None,
        }
    }

    /// The joins of steps `lo..hi`, `lo < hi`, through the tree.
    fn steps_joined(&self, lo: usize, hi: usize) -> Option<Joined<D>> {
        let tree = self.run_tree();
        if hi > tree.steps || lo >= hi {
            return None;
        }
        let (a, b) = (lo.div_ceil(BLOCK), hi / BLOCK);
        if a >= b {
            return self.join_steps(lo, hi);
        }
        let mut all = self.blocks(tree, 1, (0, tree.blocks), (a, b))?;
        if lo < a * BLOCK {
            all = self.join_steps(lo, a * BLOCK)?.then(&all);
        }
        if b * BLOCK < hi {
            all = all.then(&self.join_steps(b * BLOCK, hi)?);
        }
        Some(all)
    }

    /// The hull boxes of whole spans `s0..=s1` of a polynomial curve, `s0 < s1`, through the
    /// tree: the box of `P[s0 - p] ..= P[s1]` and of the hodograph's points between them.
    /// [`Run::Gap`] where a knot gap between them is not positive; [`Run::Unread`] where the
    /// run is outside the curve, shorter than [`MIN_STEPS`], or a box end is NaN.
    pub(crate) fn run_boxes(&self, s0: usize, s1: usize) -> Run<D> {
        self.try_run_boxes(s0, s1).unwrap_or(Run::Unread)
    }

    fn try_run_boxes(&self, s0: usize, s1: usize) -> Option<Run<D>> {
        let first = s0.checked_sub(self.degree())?;
        if s1 < first + MIN_STEPS || self.is_rational() {
            return None;
        }
        let j = self.steps_joined(first, s1)?;
        if j.nan {
            return None;
        }
        if j.gap {
            return Some(Run::Gap);
        }
        let mut point = j.point;
        for (x, &c) in point.iter_mut().zip(self.points().get(s1)?) {
            *x = x.join(Ivl::from(c));
        }
        Some(Run::Boxes((point, j.d)))
    }

    /// The box of the points and of the first derivatives of a polynomial curve over its
    /// whole knot spans `s0..=s1`, `s0 < s1`, from the B-spline control points and the
    /// hodograph's (each step enclosed): the boxes of [`NurbsCurve::jet_over`]'s runs,
    /// answered from a cache shared by the curve's clones. `None` where the curve is
    /// rational, the run is outside it, too short for the cache to pay, or a knot gap in it
    /// is not positive; the caller then joins the steps itself.
    #[must_use]
    pub fn run_hull_boxes(&self, s0: usize, s1: usize) -> Option<([Ivl; D], [Ivl; D])> {
        match self.run_boxes(s0, s1) {
            Run::Boxes(b) => Some(b),
            Run::Gap | Run::Unread => None,
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;
    use crate::KnotVector;

    /// A cubic of `n` points with uneven knots, some repeated, and points of every sign.
    fn curve(n: usize, seed: u64) -> NurbsCurve<3> {
        let mut s = seed;
        let mut next = move || {
            s = s.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            ((s >> 11) as f64 / (1_u64 << 53) as f64) - 0.5
        };
        let p = 3;
        let mut knots = vec![0.0; p + 1];
        let mut t = 0.0;
        for i in 0..n - p - 1 {
            if i % 17 != 5 {
                t += 0.01 + next().abs();
            }
            knots.push(t);
        }
        t += 1.0;
        knots.extend([t; 4]);
        let points = (0..n)
            .map(|i| {
                let z = if i % 23 == 0 { -0.0 } else { next() * 1e3 };
                [next() * 100.0, i as f64 * 0.37, z]
            })
            .collect();
        NurbsCurve::new(KnotVector::new(p, knots).unwrap(), points, None).unwrap()
    }

    /// The step-by-step joins of `run_hull` in [`Ivl`], the reference the tree must match.
    fn by_steps(c: &NurbsCurve<3>, s0: usize, s1: usize) -> Option<RunBoxes<3>> {
        let first = s0 - c.degree();
        let mut point = c.points()[first].map(Ivl::from);
        let mut d: Option<[Ivl; 3]> = None;
        for i in first..s1 {
            let (_, v) = c.run_step::<Ivl>(i).unwrap();
            let v = v?;
            d = Some(d.map_or(v, |a| {
                let mut a = a;
                for (x, y) in a.iter_mut().zip(v) {
                    *x = x.join(y);
                }
                a
            }));
            for (x, &q) in point.iter_mut().zip(&c.points()[i + 1]) {
                *x = x.join(Ivl::from(q));
            }
        }
        Some((point, d?))
    }

    fn bits(b: &RunBoxes<3>) -> Vec<u64> {
        b.0.iter()
            .chain(&b.1)
            .flat_map(|x| [x.lo.to_bits(), x.hi.to_bits()])
            .collect()
    }

    /// Every run, in any order of queries, gives the step-by-step boxes bit for bit (signed
    /// zeros among the points), and a break in the knots gives `Some(None)` as a step does.
    #[test]
    fn the_tree_gives_the_step_by_step_boxes_bit_for_bit() {
        for (n, seed) in [(700, 1), (1000, 7), (MIN_STEPS + 4, 3)] {
            let c = curve(n, seed);
            let p = c.degree();
            let mut s = seed;
            for _ in 0..400 {
                s = s.wrapping_mul(2_862_933_555_777_941_757).wrapping_add(3);
                let s0 = p + (s >> 33) as usize % (n - p);
                let s1 = p + (s >> 13) as usize % (n - p);
                let (s0, s1) = (s0.min(s1), s0.max(s1));
                let got = c.run_boxes(s0, s1);
                if s1 < s0 - p + MIN_STEPS {
                    assert_eq!(got, Run::Unread);
                    continue;
                }
                let want = by_steps(&c, s0, s1);
                let got = match got {
                    Run::Boxes(g) => Some(g),
                    Run::Gap => None,
                    Run::Unread => panic!("{s0}..={s1} unread"),
                };
                assert_eq!(got.map(|g| bits(&g)), want.map(|w| bits(&w)), "{s0}..={s1}");
            }
        }
    }

    /// A clone shares the tree, and a rational curve never takes it.
    #[test]
    fn a_clone_shares_the_tree_and_a_rational_curve_has_none() {
        let c = curve(400, 5);
        let built = Arc::clone(c.run_tree());
        let d = c.clone();
        assert!(Arc::ptr_eq(&built, d.run_tree()));
        let w = vec![1.0; 400];
        let r = NurbsCurve::new(c.knot_vector().clone(), c.points().to_vec(), Some(w)).unwrap();
        assert_eq!(r.run_boxes(3, 399), Run::Unread);
    }
}
