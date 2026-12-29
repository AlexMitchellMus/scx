// Written for solidcorex. Apache-2.0.
//! An edge's enclosures over parameter ranges. A NURBS edge can have thousands of spans, and
//! a search that halves it would read all of them again at every level: here each span is
//! enclosed once, and a range is the hull of a few nodes of a binary tree over the spans
//! and of the two spans it meets in part.
//!
//! Knots, spans and nodes are read in blocks of [`BLOCK`], each paid for before it is read
//! ([`Pay`]).

use std::cell::OnceCell;

use scx_curve::Curve;
use scx_num::interval::Ivl;
use scx_num::jet::CurveJet;
use scx_num::vector3d::{Point3, Vec3};

use crate::error::CheckError;

/// The point and its first `K` derivatives over a range.
type Over<const K: usize> = CurveJet<K, Ivl>;

/// The most knots, spans or nodes read for one unit.
pub(super) const BLOCK: usize = 64;

/// Told how many knots, spans or nodes are read next, no more than [`BLOCK`], takes a unit for them or says
/// why they are not to be read.
pub(super) type Pay<'p> = &'p mut dyn FnMut(usize) -> Result<(), CheckError>;

/// For a caller that counts the spans afterwards.
#[expect(clippy::unnecessary_wraps, reason = "a Pay that never refuses")]
pub(super) const fn unpaid(_: usize) -> Result<(), CheckError> {
    Ok(())
}

/// A curve over an edge's interval.
pub(super) struct Spans<'a> {
    curve: &'a Curve,
    /// The interval's ends and the distinct knots inside it.
    breaks: Vec<f64>,
    /// The knots inside the interval where the derivative may break: those of a run as long as the degree.
    corners: Vec<f64>,
    first: OnceCell<Vec<Over<1>>>,
    second: OnceCell<Vec<Over<2>>>,
}

fn join3(a: Point3<Ivl>, b: Point3<Ivl>) -> Point3<Ivl> {
    Point3::new(a.x.hull(b.x), a.y.hull(b.y), a.z.hull(b.z))
}

fn join<const K: usize>(a: Over<K>, b: &Over<K>) -> Over<K> {
    let mut d = a.d;
    for (x, y) in d.iter_mut().zip(&b.d) {
        *x = Vec3::new(x.x.hull(y.x), x.y.hull(y.y), x.z.hull(y.z));
    }
    CurveJet {
        point: join3(a.point, b.point),
        d,
    }
}

impl<'a> Spans<'a> {
    /// Over `[lo, hi]`, whose knots are found by bisection: the others are not read.
    pub(super) fn new(
        curve: &'a Curve,
        lo: f64,
        hi: f64,
        pay: Pay<'_>,
    ) -> Result<Self, CheckError> {
        let (mut breaks, mut corners) = (vec![lo], Vec::new());
        if let Curve::Nurbs(n) = curve {
            let knots = n.knots();
            let inside = knots.partition_point(|t| *t <= lo)..knots.partition_point(|t| *t < hi);
            let mut run = 0;
            for block in knots.get(inside).unwrap_or_default().chunks(BLOCK) {
                pay(block.len())?;
                for &t in block {
                    if breaks.last() == Some(&t) {
                        run += 1;
                    } else {
                        breaks.push(t);
                        run = 1;
                    }
                    if run == n.degree().max(1) {
                        corners.push(t);
                    }
                }
            }
        }
        breaks.push(hi);
        Ok(Self {
            curve,
            breaks,
            corners,
            first: OnceCell::new(),
            second: OnceCell::new(),
        })
    }

    /// The knots inside the interval where the curve's derivative may break, in order.
    pub(super) fn corners(&self) -> &[f64] {
        &self.corners
    }

    /// Reads every span for [`Self::jet`], and with `second` for [`Self::jet2`] too, which else read them
    /// unpaid when first asked over more than one.
    pub(super) fn index(&self, second: bool, pay: Pay<'_>) -> Result<(), CheckError> {
        if self.count() > 1 && self.first.get().is_none() {
            let tree = self.tree(|a, b| self.curve.enclose_jet_over(a, b), pay)?;
            self.first.get_or_init(|| tree);
        }
        if second && self.count() > 1 && self.second.get().is_none() {
            let read = |a, b| self.curve.enclose_derivs_over::<2>(Ivl::new(a, b));
            let tree = self.tree(read, pay)?;
            self.second.get_or_init(|| tree);
        }
        Ok(())
    }

    /// How many spans there are.
    pub(super) const fn count(&self) -> usize {
        self.breaks.len() - 1
    }

    /// [`Curve::enclose_jet_over`]'s enclosure over `[lo, hi]`.
    pub(super) fn jet(&self, lo: f64, hi: f64) -> Over<1> {
        self.over(
            &self.first,
            |a, b| self.curve.enclose_jet_over(a, b),
            lo,
            hi,
        )
    }

    /// [`Curve::enclose_derivs_over`]'s to the second order over `[lo, hi]`.
    pub(super) fn jet2(&self, lo: f64, hi: f64) -> Over<2> {
        let read = |a, b| self.curve.enclose_derivs_over::<2>(Ivl::new(a, b));
        self.over(&self.second, read, lo, hi)
    }

    /// `tree[n + i]` is span `i`, `tree[k]` the hull of `tree[2 k]` and `tree[2 k + 1]`.
    pub(super) fn tree<const K: usize>(
        &self,
        mut read: impl FnMut(f64, f64) -> Over<K>,
        pay: Pay<'_>,
    ) -> Result<Vec<Over<K>>, CheckError> {
        let n = self.count();
        // From the last leaf down, the nodes in reverse: the hull of each pair below.
        let mut up: Vec<Over<K>> = Vec::new();
        for (k, w) in self.breaks.windows(2).rev().enumerate() {
            if k % BLOCK == 0 {
                pay(BLOCK.min(n - k))?;
            }
            if let [a, b] = *w {
                up.push(read(a, b));
            }
        }
        for k in 0..n - 1 {
            if k % BLOCK == 0 {
                pay(BLOCK.min(n - 1 - k))?;
            }
            if let (Some(r), Some(l)) = (up.get(2 * k).copied(), up.get(2 * k + 1)) {
                up.push(join(r, l));
            }
        }
        // Node 0 is none; it repeats the root.
        up.extend(up.last().copied());
        up.reverse();
        Ok(up)
    }

    /// The hull of `tree`'s nodes that make up `[lo, hi]`.
    fn over<const K: usize>(
        &self,
        tree: &OnceCell<Vec<Over<K>>>,
        read: impl Fn(f64, f64) -> Over<K>,
        lo: f64,
        hi: f64,
    ) -> Over<K> {
        let n = self.count();
        // The whole spans inside: from break `i` to break `j`.
        let i = self.breaks.partition_point(|t| *t < lo);
        let j = self.breaks.partition_point(|t| *t <= hi);
        let (Some(from), Some(to)) = (
            self.breaks.get(i).copied(),
            j.checked_sub(1).and_then(|j| self.breaks.get(j)).copied(),
        ) else {
            return read(lo, hi);
        };
        if n == 1 || from >= to {
            return read(lo, hi);
        }
        // An empty tree, which no unpaid reading gives, would leave the whole range to `read`.
        let tree = tree.get_or_init(|| self.tree(&read, &mut unpaid).unwrap_or_default());
        let (mut l, mut r) = (n + i, n + j - 1);
        let mut all: Option<Over<K>> = None;
        let mut add = |x: &Over<K>| all = Some(all.map_or(*x, |a| join(a, x)));
        while l < r {
            if l % 2 == 1 {
                tree.get(l).into_iter().for_each(&mut add);
                l += 1;
            }
            if r % 2 == 1 {
                r -= 1;
                tree.get(r).into_iter().for_each(&mut add);
            }
            l /= 2;
            r /= 2;
        }
        if lo < from {
            add(&read(lo, from));
        }
        if to < hi {
            add(&read(to, hi));
        }
        all.unwrap_or_else(|| read(lo, hi))
    }
}
