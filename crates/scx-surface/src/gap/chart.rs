// Written for solidcorex. Apache-2.0.
//! A first pass for an exact pcurve on its own analytic surface (research 74 §109).
//!
//! An [`OnChart`](scx_curve::OnChart) pcurve is `p(t) = chart⁻¹(C(t))`, the chart's closed-form
//! inverse of a 3-D curve. When `C` is the edge's own curve, at the edge's parameter, and the
//! chart is the surface's own, `S(p(t))` is the surface's foot of `C(t)`: on a plane the
//! projection along the normal, on a cylinder the radial projection. So the gap
//! `|S(p(t)) - C(t)|` is `|z|` or `|rho - r|` in the surface's frame, with `rho` the distance
//! from the axis. Both are polynomials in `t` over a span of a polynomial B-spline `C` (or
//! square roots of one), so each span's Bernstein coefficients bound them with no search:
//! `z` is linear in `C`'s Bézier points, `rho²` is the degree-`2p` product of them.
//!
//! The Bézier points come from the B-spline by blossoming (Ramshaw; de Boor's recurrence with
//! one argument per level, Piegl-Tiller §5.4 for the knot-insertion view), all in [`Ivl`], so
//! every value is enclosed. A span whose bound misses the target is halved (de Casteljau, in
//! [`Ivl`]) a few times: the Bernstein bound's excess shrinks with the square of the length.
//!
//! The pass gives an upper bound only. The caller returns it when it meets the aim and runs
//! the search otherwise, so a decision is never weaker than the search's.

use scx_curve::{ChartKind, Curve, Curve2, ParamShift};
use scx_num::domain::ParamDomain;
use scx_num::interval::{Ivl, round_up};

use crate::surface::Surface;

/// Halvings of a span whose bound misses the target, at most.
const DEPTH: u32 = 3;

/// Relative pad for the frame's axes being unit and square only to rounding: the surface the
/// chart evaluates and the ideal plane or cylinder differ by a few units in the last place of
/// the coordinates' size.
const AXES: f64 = 64.0 * f64::EPSILON;

/// What the pass reports: the bound and the number of curve spans it read.
pub(super) struct SelfGap {
    pub(super) upper: f64,
    pub(super) spans: u64,
}

/// The spans of `curve` meeting `[lo, hi]`, at most: what [`self_gap`] reads.
pub(super) fn spans_in(curve: &Curve, (lo, hi): (f64, f64)) -> u64 {
    let Curve::Nurbs(c) = curve else {
        return 0;
    };
    let k = c.knots();
    k.windows(2)
        .filter(|w| matches!(w, [a, b] if a < b && *b > lo && *a < hi))
        .count() as u64
}

/// `sup |S(p(t)) - C(t)|` over `[lo, hi]` when `pcurve` is `curve` through `surface`'s own
/// plane or cylinder chart at the same parameter and `curve` is a polynomial B-spline; each
/// span halved while its bound is above `target`, [`DEPTH`] times at most. `None` where
/// the shapes differ (the search decides those) or a value is not finite.
pub(super) fn self_gap(
    surface: &Surface,
    pcurve: &Curve2,
    curve: &Curve,
    (lo, hi): (f64, f64),
    target: f64,
) -> Option<SelfGap> {
    let (Curve2::OnChart(on), Curve::Nurbs(c)) = (pcurve, curve) else {
        return None;
    };
    let chart = surface.chart()?;
    if *on.chart() != chart || on.shift() != ParamShift::NONE {
        return None;
    }
    let same = match on.curve() {
        Curve::Nurbs(d) => std::sync::Arc::ptr_eq(c, d) || **c == **d,
        _ => false,
    };
    if !same || c.weights().is_some() {
        return None;
    }
    let covers = |a: f64, b: f64| a <= lo && hi <= b;
    let dom = c.domain();
    if !covers(dom.min(), dom.max()) {
        return None;
    }
    match pcurve.domain() {
        ParamDomain::Bounded(e) if covers(e.min(), e.max()) => {}
        _ => return None,
    }
    let shape = match chart.kind() {
        ChartKind::Plane => Shape::Plane,
        ChartKind::Cylinder { radius } => Shape::Cylinder(radius.mm()),
        _ => return None,
    };
    let frame = chart.frame();
    let o = frame.origin();
    let z = frame.z().as_vec();
    let lift = |v: [f64; 3]| v.map(Ivl::from);
    let o = lift([o.x, o.y, o.z]);
    let z = lift([z.x, z.y, z.z]);
    let zz = dot(z, z);
    if !zz.is_positive() {
        return None;
    }
    let ctx = Ctx {
        shape,
        o,
        z,
        zn: zz.sqrt(),
        weights: weights(c.degree()),
    };
    let (knots, pts, p) = (c.knots(), c.points(), c.degree());
    let mut upper = 0.0_f64;
    let mut spans = 0_u64;
    let mut scale = 0.0_f64;
    let last = knots.len().saturating_sub(p + 1);
    for (k, w) in knots.windows(2).enumerate().take(last).skip(p) {
        let &[a, b] = w else {
            continue;
        };
        if !(a < b && b > lo && a < hi) {
            continue;
        }
        spans += 1;
        let bez = bezier(knots, pts, p, k)?;
        for q in &bez {
            scale = scale.max(q.iter().map(|x| x.mag()).fold(0.0, f64::max));
        }
        upper = upper.max(ctx.piece(&bez, target, DEPTH)?);
    }
    let pad = match shape {
        Shape::Plane => 0.0,
        Shape::Cylinder(r) => r,
    } + scale
        + o.iter().map(|x| x.mag()).fold(0.0, f64::max);
    let upper = round_up(upper + AXES * pad);
    upper.is_finite().then_some(SelfGap { upper, spans })
}

#[derive(Clone, Copy)]
enum Shape {
    Plane,
    Cylinder(f64),
}

struct Ctx {
    shape: Shape,
    o: [Ivl; 3],
    z: [Ivl; 3],
    zn: Ivl,
    /// `C(p, i) C(p, j) / C(2p, i + j)`, row `i`.
    weights: Vec<Vec<Ivl>>,
}

impl Ctx {
    /// The bound over one Bézier piece, halved while above `target` and `depth` allows.
    fn piece(&self, bez: &[[Ivl; 3]], target: f64, depth: u32) -> Option<f64> {
        let g = self.bound(bez)?;
        if g <= target || depth == 0 {
            return Some(g);
        }
        let (l, r) = halves(bez);
        let gl = self.piece(&l, target, depth - 1)?;
        let gr = self.piece(&r, target, depth - 1)?;
        Some(g.min(gl.max(gr)))
    }

    /// The Bernstein bound of the gap over a Bézier piece.
    fn bound(&self, bez: &[[Ivl; 3]]) -> Option<f64> {
        let q: Vec<[Ivl; 3]> = bez.iter().map(|b| sub(*b, self.o)).collect();
        // The coordinate along the axis or normal, per Bézier point.
        let h: Vec<Ivl> = q.iter().map(|x| dot(*x, self.z) / self.zn).collect();
        let g = match self.shape {
            Shape::Plane => h.iter().map(|x| x.mag()).fold(0.0, f64::max),
            Shape::Cylinder(r) => {
                // rho² = |q|² - h², a degree-2p polynomial: its Bernstein coefficients are the
                // weighted sums of the pairwise products.
                // `C(p, i) C(p, j) / C(2p, i + j)` times the product, summed by `i + j`.
                let mut c = vec![Ivl::from(0.0); 2 * q.len() - 1];
                for (i, ((qi, hi), row)) in q.iter().zip(&h).zip(&self.weights).enumerate() {
                    for (j, ((qj, hj), w)) in q.iter().zip(&h).zip(row).enumerate() {
                        let slot = c.get_mut(i + j)?;
                        *slot = *slot + *w * (dot(*qi, *qj) - *hi * *hj);
                    }
                }
                let hull = c.iter().copied().reduce(Ivl::hull);
                let rho2 = hull?;
                if !rho2.is_positive() {
                    return None;
                }
                (rho2.sqrt() - Ivl::from(r)).mag()
            }
        };
        g.is_finite().then_some(g)
    }
}

/// `C(p, i) C(p, j) / C(2p, i + j)` for `i, j <= p`, enclosed.
fn weights(p: usize) -> Vec<Vec<Ivl>> {
    let binom = |n: usize, k: usize| -> f64 {
        // Exact in f64 for the small degrees B-spline curves have.
        (0..k).fold(1.0, |acc, i| acc * (n - i) as f64 / (i + 1) as f64)
    };
    (0..=p)
        .map(|i| {
            (0..=p)
                .map(|j| Ivl::from(binom(p, i) * binom(p, j)) / Ivl::from(binom(2 * p, i + j)))
                .collect()
        })
        .collect()
}

/// The Bézier points of span `k` (`knots[k] < knots[k + 1]`) of a degree-`p` B-spline, as
/// blossoms `B(a^(p-j) b^j)`, enclosed.
fn bezier(knots: &[f64], pts: &[[f64; 3]], p: usize, k: usize) -> Option<Vec<[Ivl; 3]>> {
    let first = k.checked_sub(p)?;
    let local = pts.get(first..=k)?;
    let (a, b) = (*knots.get(k)?, *knots.get(k + 1)?);
    let mut out = Vec::with_capacity(p + 1);
    let mut d: Vec<[Ivl; 3]> = Vec::with_capacity(p + 1);
    for j in 0..=p {
        d.clear();
        d.extend(local.iter().map(|x| x.map(Ivl::from)));
        for r in 1..=p {
            let t = Ivl::from(if r <= p - j { a } else { b });
            for i in (first + r..=k).rev() {
                let (ui, uj) = (*knots.get(i)?, *knots.get(i + p + 1 - r)?);
                if uj <= ui {
                    return None;
                }
                let al = (t - Ivl::from(ui)) / (Ivl::from(uj) - Ivl::from(ui));
                let one = Ivl::from(1.0) - al;
                let x = *d.get(i - first - 1)?;
                let y = d.get_mut(i - first)?;
                *y = [
                    one * x[0] + al * y[0],
                    one * x[1] + al * y[1],
                    one * x[2] + al * y[2],
                ];
            }
        }
        out.push(*d.get(p)?);
    }
    Some(out)
}

/// A Bézier piece halved at its middle (de Casteljau), enclosed.
fn halves(bez: &[[Ivl; 3]]) -> (Vec<[Ivl; 3]>, Vec<[Ivl; 3]>) {
    let half = Ivl::from(0.5);
    let mut row = bez.to_vec();
    let mut left = Vec::with_capacity(bez.len());
    let mut right = Vec::with_capacity(bez.len());
    while let (Some(first), Some(last)) = (row.first(), row.last()) {
        left.push(*first);
        right.push(*last);
        row = row
            .windows(2)
            .filter_map(|w| match w {
                [x, y] => Some([x[0] + y[0], x[1] + y[1], x[2] + y[2]].map(|v| half * v)),
                _ => None,
            })
            .collect();
    }
    right.reverse();
    (left, right)
}

fn sub(a: [Ivl; 3], b: [Ivl; 3]) -> [Ivl; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot(a: [Ivl; 3], b: [Ivl; 3]) -> Ivl {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
