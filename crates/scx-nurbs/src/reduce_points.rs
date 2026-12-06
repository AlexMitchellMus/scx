// Written for solidcorex. Apache-2.0.
//! A clamped polynomial curve with knots taken out until it has at most a given number of
//! control points, within a budget certified against the original
//! ([`NurbsCurve::reduce_to_points`]).
//!
//! Serves SolidCraft's long-spline export (`smlib` `export::long_spline::within_cap`, through
//! the pin's `solidcore_ops::curve_knots::reduce_to_points`): an edge spline with more control
//! points than the portable record holds is brought down to its cap, or refused with the reason.
//!
//! Knots are taken out greedily, the one whose removal moves the curve least first. That is
//! judged by the removal's own bound: the curve with the knot put back again differs from the
//! original only in the control points of the dropped equation of the removal, and the basis
//! functions are non-negative and sum to one, so the curve moves nowhere by more than the
//! largest of those differences. That orders the removals. The budget is held by one comparison,
//! of the result with the original, by [`deviation::distance`] (every rounding counted). Fewer
//! removals are not tried when it is past the budget: they leave more points than the cap, so
//! they cannot reach it either.
//!
//! The knots and points are kept as a linked list of units, the `i`-th knot with the `i`-th
//! control point. A removal is made on the units around its knot (`2 p + 4` on each side, as
//! its own small curve) and changes the bound only of the removals within `3 p + 5` units of it,
//! which are found again. A bound that comes out the same keeps its place in the heap; stale
//! entries are cleared once they outnumber the units. So `n` removals cost a constant number of
//! local bounds and `O(log n)` heap steps each, and the certified comparison `O(n)` spans.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `nurbs::crv_reduce::reduce_to_points`, `Reduction` | [`NurbsCurve::reduce_to_points`], [`PointReduction`] |
//! | `Chain` (`new`, `window`, `bound`, `remove`, `refresh`, `push`, `take`, `curve`), `Key`, `is_corner` | the private `Chain` here |
//! | `curve_knots::reduce_to_points` (the ops wrapper: `PastTolerance`, `TOO_FEW_KNOTS`, the 4096 point record cap) | [`PointReduction::PastBudget`], [`PointReduction::TooFewKnots`]; the cap is the caller's |
//! | `Curve::remove_knot_max_err_of` (the ordering estimate) | the dropped equation's control point difference, computed on the window |

use std::cmp::Reverse;
use std::collections::BinaryHeap;

use crate::deviation::{self, DeviationError};
use crate::removal::Removal;
use crate::{Approach, KnotRemoval, KnotVector, NurbsCurve, NurbsError};

/// The sine of the tangent angle past which the two sides of a joint held `degree` times meet at
/// a corner, not a smooth join a knot may be taken out of (the pin's `CORNER`).
const CORNER: f64 = 1e-3;

const NONE: usize = usize::MAX;

/// What [`NurbsCurve::reduce_to_points`] came to.
#[derive(Debug, Clone, PartialEq)]
pub enum PointReduction<const D: usize> {
    /// The cap is reached within the budget: the curve with at most `cap` control points, the
    /// knot copies removed, and its certified distance from the original
    /// ([`deviation::distance`]; `0` when nothing was removed).
    Reached(KnotRemoval<D>),
    /// The cap is reached, but the curve that reaches it is further from the original than the
    /// budget, by this certified bound.
    PastBudget {
        /// How far the curve with all the removals made is from the original, certified.
        bound: f64,
    },
    /// No knot is left to take out (corners, knots whose removal would move a point held, and
    /// removals that cannot be made) before the cap is reached.
    TooFewKnots {
        /// The control points left when no removal is.
        left: usize,
    },
}

impl<const D: usize> NurbsCurve<D> {
    /// The curve with knots taken out, the one that moves it least first, until it has at most
    /// `cap` control points: [`PointReduction::Reached`] within `budget` of this curve at every
    /// parameter (certified), [`PointReduction::PastBudget`] with the certified distance when
    /// the curve that reaches the cap is further, or [`PointReduction::TooFewKnots`] when no
    /// removal is left first (module docs). A curve with at most `cap` points is reached as it
    /// is.
    ///
    /// A knot is left in where the curve has a corner (held `degree` times with sides that meet
    /// at more than a thousandth of a radian, or held more), and where taking it out would move
    /// the curve at a parameter of `keep`, or at an end of the domain, by more than rounding.
    ///
    /// SolidCraft: `smlib` `export::long_spline::within_cap` (the pin's
    /// `solidcore_ops::curve_knots::reduce_to_points`), an edge spline over the record's 4096
    /// control points.
    ///
    /// # Errors
    ///
    /// [`NurbsError::Tolerance`] (as [`DeviationError::Curve`]) for a `budget` that is negative
    /// or not finite; [`NurbsError::Rational`] for a rational curve; [`NurbsError::Unclamped`]
    /// for one whose end knots are not held `degree + 1` times; those of
    /// [`deviation::distance`].
    pub fn reduce_to_points(
        &self,
        cap: usize,
        budget: f64,
        keep: &[f64],
    ) -> Result<PointReduction<D>, DeviationError> {
        if !(budget.is_finite() && budget >= 0.0) {
            return Err(NurbsError::Tolerance { value: budget }.into());
        }
        if self.weights().is_some() {
            return Err(NurbsError::Rational.into());
        }
        if !self.knot_vector().is_clamped() {
            return Err(NurbsError::Unclamped.into());
        }
        let count = self.points().len();
        let need = count.saturating_sub(cap);
        if need == 0 {
            return Ok(PointReduction::Reached(KnotRemoval {
                curve: self.clone(),
                removed: 0,
                bound: 0.0,
            }));
        }
        let mut chain = Chain::new(self);
        let held: Vec<f64> = keep
            .iter()
            .copied()
            .chain([chain.first, chain.last])
            .filter(|t| *t >= chain.first && *t <= chain.last)
            .collect();
        let mut heap = Heap::new();
        for x in 0..count {
            chain.push(x, &mut heap);
        }
        let mut removed = 0;
        while removed < need {
            let Some((_, Reverse(x), version)) = heap.pop() else {
                break;
            };
            if !chain.take(x, version) {
                continue;
            }
            if let Some(before) = chain.remove(x, &held, budget) {
                removed += 1;
                chain.refresh(before, &mut heap);
            }
        }
        if removed < need {
            return Ok(PointReduction::TooFewKnots {
                left: count - removed,
            });
        }
        let curve = chain.curve()?;
        let bound = deviation::distance(self, &curve)?;
        Ok(if bound <= budget {
            PointReduction::Reached(KnotRemoval {
                curve,
                removed,
                bound,
            })
        } else {
            PointReduction::PastBudget { bound }
        })
    }
}

/// A heap key: the bound, least first.
#[derive(PartialEq)]
struct Key(f64);

impl Eq for Key {}

impl PartialOrd for Key {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Key {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        self.0.total_cmp(&other.0)
    }
}

/// The bound, the unit (the first in order among equal bounds) and its version.
type Heap = BinaryHeap<(Reverse<Key>, Reverse<usize>, u32)>;

/// The units around one, as a small curve's own arrays: `r` is where the unit is in them.
struct Window<const D: usize> {
    points: Vec<[f64; D]>,
    knots: Vec<f64>,
    r: usize,
}

/// The knots and control points of a clamped curve as a list of units, the `i`-th knot with the
/// `i`-th control point (the last `degree + 1` knots, equal to `last`, are not held).
struct Chain<const D: usize> {
    degree: usize,
    first: f64,
    last: f64,
    knot: Vec<f64>,
    point: Vec<[f64; D]>,
    prev: Vec<usize>,
    next: Vec<usize>,
    alive: Vec<bool>,
    version: Vec<u32>,
    /// The bound of the unit's entry in the heap that counts, if one does.
    queued: Vec<Option<f64>>,
}

impl<const D: usize> Chain<D> {
    fn new(c: &NurbsCurve<D>) -> Self {
        let units = c.points().len();
        let (first, last) = c.knot_vector().ends();
        Self {
            degree: c.knot_vector().degree(),
            first,
            last,
            knot: c.knots().iter().take(units).copied().collect(),
            point: c.points().to_vec(),
            prev: (0..units)
                .map(|i| i.checked_sub(1).unwrap_or(NONE))
                .collect(),
            next: (0..units)
                .map(|i| if i + 1 < units { i + 1 } else { NONE })
                .collect(),
            alive: vec![true; units],
            version: vec![0; units],
            queued: vec![None; units],
        }
    }

    /// The units around `x`, `2 degree + 4` before it and as many after it, with the knots past
    /// the last unit `last` (the clamped end).
    fn window(&self, x: usize) -> Option<Window<D>> {
        let p = self.degree;
        let pad = 2 * p + 4;
        let (mut start, mut r) = (x, 0);
        while r < pad && *self.prev.get(start)? != NONE {
            start = *self.prev.get(start)?;
            r += 1;
        }
        let want = r + pad + 1 + p + 1;
        let mut units = Vec::with_capacity(want);
        let mut at = start;
        while at != NONE && units.len() < want {
            units.push(at);
            at = *self.next.get(at)?;
        }
        let kept = if units.len() >= want {
            r + pad + 1
        } else {
            units.len()
        };
        let points = units
            .get(..kept)?
            .iter()
            .map(|u| self.point.get(*u).copied())
            .collect::<Option<Vec<_>>>()?;
        let mut knots = units
            .get(..(kept + p + 1).min(units.len()))?
            .iter()
            .map(|u| self.knot.get(*u).copied())
            .collect::<Option<Vec<_>>>()?;
        knots.resize(points.len() + p + 1, self.last);
        Some(Window { points, knots, r })
    }

    /// The own bound of removing the knot of `x`, one copy, with its multiplicity; `None` when it
    /// is not one to take out: not the last copy of its value, not inside the domain, a corner,
    /// or a removal that cannot be made.
    fn bound(&self, x: usize) -> Option<f64> {
        let p = self.degree;
        let w = self.window(x)?;
        let (&t, &after) = (w.knots.get(w.r)?, w.knots.get(w.r + 1)?);
        if !(t > self.first && t < self.last && t < after) {
            return None;
        }
        let mut s = 1;
        while s <= p && w.r >= s && w.knots.get(w.r - s) == Some(&t) {
            s += 1;
        }
        if s > p || w.r < p + 1 || (s == p && is_corner(&w.points, w.r - p)) {
            return None;
        }
        let kv = KnotVector::new(p, w.knots.clone()).ok()?;
        let (_, plan) = Removal::of(&kv, t).ok()?;
        let new = plan.points(&w.points).ok()?;
        // Put back, the knot gives `a_i N[i] + (1 - a_i) N[i - 1]` for the old `P[i]`, `i` from
        // `r - p` to `r - s`; all but the dropped equation hold by construction.
        let mut most = 0.0_f64;
        for i in w.r - p..=w.r - s {
            let (lo, hi) = (*w.knots.get(i)?, *w.knots.get(i + p + 1)?);
            let a = (t - lo) / (hi - lo);
            let (n0, n1, old) = (new.get(i - 1)?, new.get(i)?, w.points.get(i)?);
            let back: [f64; D] = combine(a, n1, 1.0 - a, n0);
            most = most.max(distance(old, &back));
        }
        most.is_finite().then_some(most)
    }

    /// Takes one copy of the knot of `x` out, on the units around it; the unit before it when
    /// that is done, `None` when it cannot be made or would move the curve at a parameter of
    /// `held` by more than rounding (and a billionth of the budget).
    fn remove(&mut self, x: usize, held: &[f64], budget: f64) -> Option<usize> {
        self.bound(x)?;
        let p = self.degree;
        let w = self.window(x)?;
        let t = *w.knots.get(w.r)?;
        let kv = KnotVector::new(p, w.knots.clone()).ok()?;
        let (fewer, plan) = Removal::of(&kv, t).ok()?;
        let new = plan.points(&w.points).ok()?;
        if !new.iter().flatten().all(|c| c.is_finite()) {
            return None;
        }
        let s = kv.multiplicity(t);
        // The curves differ only between the knots of the points moved.
        let (lo, hi) = (*w.knots.get(w.r - p)?, *w.knots.get(w.r - s + p + 1)?);
        if held.iter().any(|h| *h >= lo && *h <= hi) {
            let before = NurbsCurve::new(kv.clone(), w.points.clone(), None).ok()?;
            let after = NurbsCurve::new(fewer, new.clone(), None).ok()?;
            for &h in held.iter().filter(|h| **h >= lo && **h <= hi) {
                let u = before.point(h, Approach::Below).ok()?;
                let v = after.point(h, Approach::Below).ok()?;
                let size = u.iter().chain(&v).fold(0.0_f64, |m, c| m.max(c.abs()));
                let moved = distance(&u, &v);
                if moved.is_nan() || moved > 1e-9 * budget + 64.0 * f64::EPSILON * size {
                    return None;
                }
            }
        }
        // The units from `r - p` to the one before `x` take the new points there; `x` goes.
        let mut unit = x;
        for i in (w.r - p..w.r).rev() {
            unit = *self.prev.get(unit)?;
            *self.point.get_mut(unit)? = *new.get(i)?;
        }
        let (before, after) = (*self.prev.get(x)?, *self.next.get(x)?);
        *self.alive.get_mut(x)? = false;
        *self.next.get_mut(before)? = after;
        if let Some(b) = self.prev.get_mut(after) {
            *b = before;
        }
        Some(before)
    }

    /// The bounds of the removals near `from` (the unit before one taken out), found again.
    fn refresh(&mut self, from: usize, heap: &mut Heap) {
        let p = self.degree;
        let mut at = from;
        for _ in 0..2 * p + 2 {
            match self.prev.get(at) {
                Some(&b) if b != NONE => at = b,
                _ => break,
            }
        }
        for _ in 0..3 * p + 5 {
            self.push(at, heap);
            match self.next.get(at) {
                Some(&n) if n != NONE => at = n,
                _ => break,
            }
        }
    }

    /// Puts the removal of the knot of `x` in the heap with its bound found again. A bound that
    /// is the same as the one in the heap leaves that entry; any other makes it stale.
    fn push(&mut self, x: usize, heap: &mut Heap) {
        let fresh = self.bound(x);
        let Some(queued) = self.queued.get_mut(x) else {
            return;
        };
        if fresh.map(f64::to_bits) == queued.map(f64::to_bits) {
            return;
        }
        *queued = fresh;
        if let Some(v) = self.version.get_mut(x) {
            *v = v.wrapping_add(1);
            if let Some(b) = fresh {
                heap.push((Reverse(Key(b)), Reverse(x), *v));
            }
        }
        // Stale entries cleared once they outnumber the units: the heap stays within twice
        // the units, and each entry is cleared once.
        if heap.len() > 2 * self.version.len() + 64 {
            heap.retain(|(_, Reverse(x), v)| {
                self.version.get(*x) == Some(v) && self.alive.get(*x) == Some(&true)
            });
        }
    }

    /// Whether the entry of `x` with `version`, just popped, counts; it is no longer queued.
    fn take(&mut self, x: usize, version: u32) -> bool {
        if self.alive.get(x) != Some(&true) || self.version.get(x) != Some(&version) {
            return false;
        }
        if let Some(q) = self.queued.get_mut(x) {
            *q = None;
        }
        true
    }

    /// The curve the units make.
    fn curve(&self) -> Result<NurbsCurve<D>, NurbsError> {
        let (mut points, mut knots) = (Vec::new(), Vec::new());
        let mut at = 0;
        while let (Some(p), Some(k)) = (self.point.get(at), self.knot.get(at)) {
            points.push(*p);
            knots.push(*k);
            at = self.next.get(at).copied().unwrap_or(NONE);
        }
        knots.extend(std::iter::repeat_n(self.last, self.degree + 1));
        NurbsCurve::new(KnotVector::new(self.degree, knots)?, points, None)
    }
}

/// Whether the joint at point `j` (a knot held `degree` times there) is a corner: its two sides
/// are not smooth ([`CORNER`]) or one has no length.
fn is_corner<const D: usize>(pw: &[[f64; D]], j: usize) -> bool {
    let (Some(a), Some(b), Some(c)) = (
        j.checked_sub(1).and_then(|i| pw.get(i)),
        pw.get(j),
        pw.get(j + 1),
    ) else {
        return true;
    };
    let l = combine(1.0, b, -1.0, a);
    let r = combine(1.0, c, -1.0, b);
    let (ll, rr): (f64, f64) = (l.iter().map(|v| v * v).sum(), r.iter().map(|v| v * v).sum());
    let dot: f64 = l.iter().zip(&r).map(|(x, y)| x * y).sum();
    if ll.is_nan() || rr.is_nan() || ll <= 0.0 || rr <= 0.0 {
        return true;
    }
    // The sine from |l x r|^2 = |l|^2 |r|^2 - (l . r)^2, in any dimension.
    let sine = ((ll * rr - dot * dot).max(0.0) / (ll * rr)).sqrt();
    dot <= 0.0 || sine > CORNER
}

/// `alpha a + beta b`.
fn combine<const D: usize>(alpha: f64, a: &[f64; D], beta: f64, b: &[f64; D]) -> [f64; D] {
    let mut out = [0.0; D];
    for ((o, x), y) in out.iter_mut().zip(a).zip(b) {
        *o = alpha * x + beta * y;
    }
    out
}

fn distance<const D: usize>(a: &[f64; D], b: &[f64; D]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(x, y)| (x - y) * (x - y))
        .sum::<f64>()
        .sqrt()
}
