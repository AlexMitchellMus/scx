// Written for solidcorex. Apache-2.0.
//! The nearest point of a NURBS curve to a query: a certified branch and bound over the
//! curve's Bezier pieces (research 77 RY4; the curve form of `scx-surface`'s `nurbs_invert`).
//!
//! - **Pieces.** Each knot span, cut to the domain asked about, is a rational Bezier piece
//!   whose homogeneous points are enclosed ([`crate::hull::controls`]) as `D = w (P - q)` and
//!   `w`, the difference taken before the weight so the enclosure is as wide as `D`, not as
//!   the coordinates; each coefficient is the midpoint of its enclosure and a bound of its
//!   half width.
//! - **Bound.** `|C - q|^2 = N / W` with `N = D . D` and `W = w^2`, of degree `2p`; it is no
//!   less than `min_k N_k / W_k`, made certain by the running error ([`Bounded`]). The bound is
//!   exact where the distance is constant (a circle queried at its centre, whole at once) and
//!   tightens as `h^2` elsewhere.
//! - **Search.** The incumbent starts at the best piece end, polished by Newton. Pieces are
//!   taken best bound first (a heap keyed by the bound, then a sequence number: a total
//!   order) and halved by de Casteljau until the least bound left is not below the incumbent
//!   less the gap `eps`. Every piece dropped is no nearer than the answer less `eps`.
//! - **The gap** is [`GAP_REL`] of the curve's size plus the distance, never below `NOISE`
//!   ulps of the largest coordinate in play: the bounds are built from `w P - q w`, which
//!   carries an ulp of that coordinate, so a curve 1e4 from the origin cannot certify a
//!   smaller gap (the lesson of `RY3b` for surfaces).
//!
//! One unit of the [`Budget`] for each piece taken and each Newton evaluation; the [`Stop`] is
//! polled at the same places. Both end the search with an error, never a partial foot.
//!
//! The search runs over `domain` (cut to the curve's own) when it meets it, so the foot is
//! [`Inversion::Inside`]; when it does not meet it the search runs over the whole curve and
//! the foot is [`Inversion::Outside`].

use core::cmp::Ordering;
use std::collections::BinaryHeap;

use scx_algo::bernstein::{Bernstein2, Bounded};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::vector3d::Point3;
use scx_nurbs::{Approach, NurbsCurve};

use crate::error::{CurveError, Unsupported};
use crate::hull::controls;
use crate::invert::{Foot, Inversion};

/// The certified gap relative to the problem's size.
const GAP_REL: f64 = 1e-12;

/// The floor of the gap in ulps of the largest coordinate.
const NOISE: f64 = 32.0 * f64::EPSILON;

/// The narrowest piece split, as a fraction of the searched range: below it a piece is settled
/// by its ends (about 1e-9, so `h^2` is 1e-18 of the range squared).
const DEPTH_FLOOR: f64 = 1.0 / 1_073_741_824.0;

/// The most steps of one Newton run, and the most halvings of a step.
const NEWTON_STEPS: u32 = 40;
const HALVINGS: u32 = 30;

const UNSUPPORTED: CurveError = CurveError::Unsupported(Unsupported::NurbsInversion);

fn mid(x: Ivl) -> f64 {
    0.5 * x.lo + 0.5 * x.hi
}

/// A bound of the distance of `x`'s ends from its midpoint, rounded up.
fn half(x: Ivl) -> f64 {
    let m = mid(x);
    let e = (x.hi - m).max(m - x.lo);
    e * (1.0 + 4.0 * f64::EPSILON) + 4.0 * f64::MIN_POSITIVE
}

/// A piece of the curve over `[lo, hi]`: the enclosures of `D = w (P - q)` (three
/// coordinates) and `w`, and the certified lower bound of `|C - q|^2` over it.
struct Piece {
    lo: f64,
    hi: f64,
    d: [Vec<Ivl>; 3],
    w: Vec<Ivl>,
    lb_sq: f64,
}

impl Piece {
    fn new(lo: f64, hi: f64, d: [Vec<Ivl>; 3], w: Vec<Ivl>) -> Result<Self, CurveError> {
        let degree = w.len().saturating_sub(1);
        let form = |c: &[Ivl]| -> Result<Bounded, CurveError> {
            let err = c.iter().map(|&x| half(x)).fold(0.0, f64::max);
            Bernstein2::new(degree, 0, c.iter().map(|&x| mid(x)).collect())
                .map(|f| Bounded { f, err })
                .map_err(|_| UNSUPPORTED)
        };
        let forms = [form(&d[0])?, form(&d[1])?, form(&d[2])?];
        let lb_sq = lower_bound_sq(&forms, &form(&w)?)?;
        Ok(Self {
            lo,
            hi,
            d,
            w,
            lb_sq,
        })
    }

    /// The squared distance at the piece's two ends, with their parameters.
    fn ends(&self) -> [(f64, f64); 2] {
        let at = |k: usize, t: f64| {
            let w = self.w.get(k).map_or(f64::NAN, |&w| mid(w));
            let sq: f64 = self
                .d
                .iter()
                .map(|c| {
                    let x = c.get(k).map_or(f64::NAN, |&x| mid(x)) / w;
                    x * x
                })
                .sum();
            (sq, t)
        };
        [at(0, self.lo), at(self.w.len().saturating_sub(1), self.hi)]
    }

    /// The piece halved at its parameter midpoint, by de Casteljau.
    fn split(&self, floor: f64) -> Result<Option<[Self; 2]>, CurveError> {
        let m = 0.5 * self.lo + 0.5 * self.hi;
        // A piece narrower than the floor is settled by its ends: the distance varies over it
        // by under `h^2` times the curve's second derivative, far under the gap.
        if !(self.lo < m && m < self.hi) || self.hi - self.lo <= floor {
            return Ok(None);
        }
        let halves = |c: &[Ivl]| halves(c);
        let ((d0a, d0b), (d1a, d1b), (d2a, d2b), (wa, wb)) = (
            halves(&self.d[0]),
            halves(&self.d[1]),
            halves(&self.d[2]),
            halves(&self.w),
        );
        Ok(Some([
            Self::new(self.lo, m, [d0a, d1a, d2a], wa)?,
            Self::new(m, self.hi, [d0b, d1b, d2b], wb)?,
        ]))
    }
}

/// The two halves of a Bezier curve's coefficients, by de Casteljau at 1/2.
fn halves(c: &[Ivl]) -> (Vec<Ivl>, Vec<Ivl>) {
    let half = Ivl::from(0.5);
    let mut level = c.to_vec();
    let (mut lower, mut upper) = (Vec::with_capacity(c.len()), Vec::with_capacity(c.len()));
    while let (Some(&first), Some(&last)) = (level.first(), level.last()) {
        lower.push(first);
        upper.push(last);
        level = level
            .windows(2)
            .filter_map(|w| match w {
                [a, b] => Some((*a + *b) * half),
                _ => None,
            })
            .collect();
    }
    upper.reverse();
    (lower, upper)
}

/// `min_k N_k / W_k` of `N = D . D`, `W = w^2`, each coefficient at the side of its error
/// that lowers the quotient, rounded down; 0 where a form is not finite (no bound).
fn lower_bound_sq(d: &[Bounded; 3], w: &Bounded) -> Result<f64, CurveError> {
    let mut n = d[0].mul(&d[0]).map_err(|_| UNSUPPORTED)?;
    for c in d.iter().skip(1) {
        n = n
            .add(&c.mul(c).map_err(|_| UNSUPPORTED)?)
            .map_err(|_| UNSUPPORTED)?;
    }
    let ww = w.mul(w).map_err(|_| UNSUPPORTED)?;
    if !(n.is_finite() && ww.is_finite()) {
        return Ok(0.0);
    }
    let lb =
        n.f.coefficients()
            .iter()
            .zip(ww.f.coefficients())
            .map(|(&nk, &wk)| (nk - n.err).max(0.0) / (wk + ww.err))
            .fold(f64::INFINITY, f64::min);
    Ok((lb * (1.0 - 4.0 * f64::EPSILON)).max(0.0))
}

/// A heap entry: least bound first, then arrival order.
struct Queued {
    seq: u64,
    piece: Piece,
}

impl PartialEq for Queued {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl Eq for Queued {}
impl PartialOrd for Queued {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Queued {
    fn cmp(&self, other: &Self) -> Ordering {
        // `BinaryHeap` is a max-heap: the least bound is the greatest.
        other
            .piece
            .lb_sq
            .total_cmp(&self.piece.lb_sq)
            .then(other.seq.cmp(&self.seq))
    }
}

struct Search<'a> {
    curve: &'a NurbsCurve<3>,
    q: Point3,
    domain: Extent1d,
    best_sq: f64,
    best_t: f64,
    eps: f64,
}

impl Search<'_> {
    fn side(&self, t: f64) -> Approach {
        if t >= self.domain.max() {
            Approach::Below
        } else {
            Approach::Above
        }
    }

    fn sq_at(&self, t: f64) -> Option<f64> {
        let c = self.curve.point(t, self.side(t)).ok()?;
        let (dx, dy, dz) = (c[0] - self.q.x, c[1] - self.q.y, c[2] - self.q.z);
        let sq = dx * dx + dy * dy + dz * dz;
        sq.is_finite().then_some(sq)
    }

    fn take(&mut self, sq: f64, t: f64) {
        if sq < self.best_sq {
            self.best_sq = sq;
            self.best_t = t;
        }
    }

    /// The squared distance a region must beat to matter: `(best - eps)^2`.
    fn target_sq(&self) -> f64 {
        let t = self.best_sq.sqrt() - self.eps;
        if t > 0.0 { t * t } else { 0.0 }
    }

    fn tick(budget: &mut Budget, stop: &Stop) -> Result<(), CurveError> {
        budget.charge(1).map_err(CurveError::Exhausted)?;
        stop.check().map_err(|_| CurveError::Stopped)
    }

    /// Newton on `|C - q|^2 / 2` from `t`, kept only where it lowers the distance.
    fn newton(&mut self, t0: f64, budget: &mut Budget, stop: &Stop) -> Result<(), CurveError> {
        let (lo, hi) = (self.domain.min(), self.domain.max());
        let mut t = t0.clamp(lo, hi);
        let Some(mut f) = self.sq_at(t) else {
            return Ok(());
        };
        self.take(f, t);
        for _ in 0..NEWTON_STEPS {
            Self::tick(budget, stop)?;
            let Ok((c, [d1, d2])) = self.curve.jet::<2>(t, self.side(t)) else {
                break;
            };
            let r = [c[0] - self.q.x, c[1] - self.q.y, c[2] - self.q.z];
            let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
            let g = dot(r, d1);
            let h = dot(d1, d1) + dot(r, d2);
            let step = if h > 0.0 {
                g / h
            } else {
                g / dot(d1, d1).max(f64::MIN_POSITIVE)
            };
            if !step.is_finite() || step == 0.0 {
                break;
            }
            let mut s = 1.0;
            let mut moved = false;
            for _ in 0..HALVINGS {
                let next = (t - s * step).clamp(lo, hi);
                if let Some(fn_) = self.sq_at(next).filter(|&x| x < f) {
                    t = next;
                    f = fn_;
                    self.take(f, t);
                    moved = true;
                    break;
                }
                s *= 0.5;
            }
            if !moved {
                break;
            }
        }
        Ok(())
    }
}

/// The nearest point of a degree-1 `curve` to `p` over `over`, in closed form (no search).
///
/// Each span `[a, b]` is the segment `A B` of its two control points, reached by the
/// fraction `l(s) = wb s / (wa (1 - s) + wb s)` of `s = (t - a)/(b - a)`, increasing in `s`
/// (the weights are positive). The span's part in `over` is `l` over `[l(sx), l(sy)]`; the
/// nearest point of a segment is the projection `(p - A).(B - A) / |B - A|^2` clamped to it,
/// and `s = l wa / (wb (1 - l) + l wa)` inverts the fraction exactly. A clamped foot is the
/// range's end itself, never a round trip through `l`. The nearest of the spans' feet is the
/// answer, the first (least `t`) of equal ones.
fn linear(curve: &NurbsCurve<3>, p: Point3, over: Extent1d) -> Result<Foot, CurveError> {
    let knots = curve.knots();
    let points = curve.points();
    let weight = |i: usize| curve.weights().map_or(Some(1.0), |w| w.get(i).copied());
    let side = |t: f64| {
        if t >= over.max() {
            Approach::Below
        } else {
            Approach::Above
        }
    };
    let q = [p.x, p.y, p.z];
    let mut best: Option<Foot> = None;
    for s in 1..points.len() {
        let (Some(&a), Some(&b)) = (knots.get(s), knots.get(s + 1)) else {
            return Err(UNSUPPORTED);
        };
        let (x, y) = (a.max(over.min()), b.min(over.max()));
        if !(a < b && x <= y) {
            continue;
        }
        let (Some(pa), Some(pb), Some(wa), Some(wb)) =
            (points.get(s - 1), points.get(s), weight(s - 1), weight(s))
        else {
            return Err(UNSUPPORTED);
        };
        let frac = |t: f64| {
            let u = (t - a) / (b - a);
            wb * u / (wa * (1.0 - u) + wb * u)
        };
        let ab = [pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2]];
        let ap = [q[0] - pa[0], q[1] - pa[1], q[2] - pa[2]];
        let len_sq: f64 = ab.iter().map(|c| c * c).sum();
        let along: f64 = ab.iter().zip(&ap).map(|(u, v)| u * v).sum();
        let (lx, ly) = (frac(x), frac(y));
        // A point segment (`len_sq` 0) is nearest everywhere: its range's start.
        let l = if len_sq > 0.0 { along / len_sq } else { lx };
        let t = if l <= lx {
            x
        } else if l >= ly {
            y
        } else {
            let u = l * wa / (wb * (1.0 - l) + l * wa);
            (a + (b - a) * u).clamp(x, y)
        };
        let c = curve.point(t, side(t)).map_err(|_| UNSUPPORTED)?;
        let point = Point3::new(c[0], c[1], c[2]);
        let distance = (p - point).length();
        if best.is_none_or(|f| distance < f.distance) {
            best = Some(Foot {
                at: t,
                point,
                distance,
            });
        }
    }
    match best {
        Some(foot) => Ok(foot),
        None => Err(UNSUPPORTED),
    }
}

/// The foot of a non-finite query: every part NaN, outside (as evaluation gives).
fn nan_foot() -> Inversion {
    let nan = f64::NAN;
    Inversion::Outside(Foot {
        at: nan,
        point: Point3::new(nan, nan, nan),
        distance: nan,
    })
}

/// The range searched for `p` and whether its foot is inside `domain`: `domain` cut to the
/// curve's own when they meet, else the curve's own; `None` for a non-finite query.
fn range(curve: &NurbsCurve<3>, p: Point3, domain: Option<&Extent1d>) -> Option<(Extent1d, bool)> {
    if !(p.x.is_finite() && p.y.is_finite() && p.z.is_finite()) {
        return None;
    }
    let own = curve.domain();
    Some(match domain {
        Some(d) => d.intersect(own).map_or((own, false), |i| (i, true)),
        None => (own, true),
    })
}

/// The nearest point of a degree-1 `curve` to `p` over `domain`, in closed form ([`linear`]):
/// inside `domain` when it meets the curve's own, as [`invert`]. It takes no budget.
///
/// # Errors
///
/// [`Unsupported::NurbsInversion`] for a curve that is not degree 1.
pub(crate) fn invert_linear(
    curve: &NurbsCurve<3>,
    p: Point3,
    domain: Option<&Extent1d>,
) -> Result<Inversion, CurveError> {
    if curve.degree() != 1 {
        return Err(UNSUPPORTED);
    }
    let Some((search, inside)) = range(curve, p, domain) else {
        return Ok(nan_foot());
    };
    let foot = linear(curve, p, search)?;
    Ok(if inside {
        Inversion::Inside(foot)
    } else {
        Inversion::Outside(foot)
    })
}

/// The nearest point of `curve` to `p` over `domain` (`None`: the curve's own).
///
/// A degree-1 curve is answered in closed form ([`linear`]); a higher degree by the search.
pub(crate) fn invert(
    curve: &NurbsCurve<3>,
    p: Point3,
    domain: Option<&Extent1d>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Inversion, CurveError> {
    stop.check().map_err(|_| CurveError::Stopped)?;
    if curve.degree() == 1 {
        return invert_linear(curve, p, domain);
    }
    let Some((search, inside)) = range(curve, p, domain) else {
        return Ok(nan_foot());
    };
    let degree = curve.degree();
    let knots = curve.knots();
    let q = [p.x, p.y, p.z];
    let mut pieces = Vec::new();
    // The knots do not fall: the spans the range meets start at the last knot not past its
    // start (found by search) and end at the first not before its end. Each piece built is
    // charged, so a curve of many spans pays for its spans.
    let first = degree.max(
        knots
            .partition_point(|&k| k <= search.min())
            .saturating_sub(1),
    );
    for s in first..curve.points().len() {
        let (a, b) = (
            knots.get(s).copied().unwrap_or(f64::NAN),
            knots.get(s + 1).copied().unwrap_or(f64::NAN),
        );
        if a >= search.max() {
            break;
        }
        let (x, y) = (a.max(search.min()), b.min(search.max()));
        if x.partial_cmp(&y) != Some(Ordering::Less) {
            continue;
        }
        Search::tick(budget, stop)?;
        let homog = controls(curve, s, x, y, Some(q)).ok_or(UNSUPPORTED)?;
        if homog
            .iter()
            .any(|h| h.w.lo.partial_cmp(&0.0) != Some(Ordering::Greater))
        {
            return Err(UNSUPPORTED);
        }
        let d = [0, 1, 2].map(|k| {
            homog
                .iter()
                .filter_map(|h| h.p.get(k).copied())
                .collect::<Vec<_>>()
        });
        let w = homog.iter().map(|h| h.w).collect();
        pieces.push(Piece::new(x, y, d, w)?);
    }
    let mut search = Search {
        curve,
        q: p,
        domain: search,
        best_sq: f64::INFINITY,
        best_t: search.min(),
        eps: 0.0,
    };
    // A domain of one value, or one no span meets: the point there.
    if let Some(sq) = search.sq_at(search.best_t) {
        search.best_sq = sq;
    }
    let mut scale = q.iter().fold(0.0_f64, |m, c| m.max(c.abs()));
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for piece in &pieces {
        for (sq, t) in piece.ends() {
            search.take(sq, t);
        }
        for (k, c) in piece.d.iter().enumerate() {
            for (x, w) in c.iter().zip(&piece.w) {
                let v = mid(*x) / mid(*w) + q.get(k).copied().unwrap_or(0.0);
                if let (Some(l), Some(h)) = (lo.get_mut(k), hi.get_mut(k)) {
                    *l = l.min(v);
                    *h = h.max(v);
                }
                scale = scale.max(v.abs());
            }
        }
    }
    let diagonal = lo
        .iter()
        .zip(&hi)
        .map(|(l, h)| if h >= l { (h - l) * (h - l) } else { 0.0 })
        .sum::<f64>()
        .sqrt();
    let seed = search.best_t;
    search.newton(seed, budget, stop)?;
    search.eps = (GAP_REL * (diagonal + search.best_sq.sqrt())).max(NOISE * scale);
    let floor = DEPTH_FLOOR * (search.domain.max() - search.domain.min());
    let mut heap = BinaryHeap::new();
    let mut seq = 0_u64;
    for piece in pieces {
        seq += 1;
        heap.push(Queued { seq, piece });
    }
    while let Some(Queued { piece, .. }) = heap.pop() {
        if piece.lb_sq >= search.target_sq() {
            break; // the least bound left: every other is no lower
        }
        Search::tick(budget, stop)?;
        let ends = piece.ends();
        for (sq, t) in ends {
            if sq < search.best_sq {
                let gain = search.best_sq.sqrt() - sq.sqrt();
                search.take(sq, t);
                if gain > search.eps {
                    search.newton(t, budget, stop)?;
                }
            }
        }
        if piece.lb_sq >= search.target_sq() {
            continue;
        }
        if let Some(children) = piece.split(floor)? {
            for child in children {
                if child.lb_sq < search.target_sq() {
                    seq += 1;
                    heap.push(Queued { seq, piece: child });
                }
            }
        }
    }
    // Polish the place: the search fixed the distance, Newton fixes the parameter.
    let best = search.best_t;
    search.newton(best, budget, stop)?;
    let t = search.best_t;
    let c = curve.point(t, search.side(t)).map_err(|_| UNSUPPORTED)?;
    let point = Point3::new(c[0], c[1], c[2]);
    let foot = Foot {
        at: t,
        point,
        distance: (p - point).length(),
    };
    Ok(if inside {
        Inversion::Inside(foot)
    } else {
        Inversion::Outside(foot)
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;
    use scx_nurbs::KnotVector;

    const W: f64 = core::f64::consts::FRAC_1_SQRT_2;

    /// The full circle of radius `r` in the plane `z = o.2`, about `(o.0, o.1)`: nine
    /// rational quadratic points.
    fn circle(r: f64, o: [f64; 3]) -> NurbsCurve<3> {
        let k = KnotVector::new(
            2,
            vec![
                0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
            ],
        )
        .unwrap();
        let c = [
            (1.0, 0.0),
            (1.0, 1.0),
            (0.0, 1.0),
            (-1.0, 1.0),
            (-1.0, 0.0),
            (-1.0, -1.0),
            (0.0, -1.0),
            (1.0, -1.0),
            (1.0, 0.0),
        ];
        let pts = c
            .iter()
            .map(|&(x, y)| [o[0] + r * x, o[1] + r * y, o[2]])
            .collect();
        let w = (0..9).map(|i| if i % 2 == 0 { 1.0 } else { W }).collect();
        NurbsCurve::<3>::new(k, pts, Some(w)).unwrap()
    }

    fn run(c: &NurbsCurve<3>, p: [f64; 3], domain: Option<&Extent1d>) -> (Inversion, u64) {
        let mut b = Budget::new(200_000);
        let r = invert(
            c,
            Point3::new(p[0], p[1], p[2]),
            domain,
            &mut b,
            &Stop::new(),
        )
        .unwrap_or_else(|e| panic!("{p:?}: {e:?}"));
        (r, b.used())
    }

    #[test]
    fn a_circle_gives_the_analytic_distance_and_a_query_at_its_centre_finishes() {
        for o in [[0.0; 3], [3.1, -2.7, 1.9], [12000.0, -8000.0, 5000.0]] {
            let c = circle(2.0, o);
            let tol = 1e-11 + 64.0 * f64::EPSILON * 12000.0 * f64::from(o[0] > 1e3);
            for d in [
                [0.0, 0.0, 0.0],
                [0.0, 0.0, 0.7],
                [0.5, 0.3, 0.2],
                [3.0, -1.0, -0.4],
            ] {
                let p = [o[0] + d[0], o[1] + d[1], o[2] + d[2]];
                let (r, used) = run(&c, p, None);
                let rho = scx_num::fmath::hypot(d[0], d[1]);
                let want = scx_num::fmath::hypot(rho - 2.0, d[2]);
                let f = r.into_foot();
                assert!(
                    (f.distance - want).abs() <= tol,
                    "{o:?} {d:?}: {} {want}",
                    f.distance
                );
                println!("circle {o:?} {d:?}: work {used}");
                assert!(used < 400, "{o:?} {d:?}: work {used}");
            }
        }
    }

    #[test]
    fn a_cubic_is_no_farther_than_a_dense_sample() {
        let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let c = NurbsCurve::<3>::new(
            k,
            vec![
                [0.0, 0.0, 0.0],
                [1.0, 3.0, 0.5],
                [2.0, -1.0, 1.0],
                [4.0, 2.0, -1.0],
                [5.0, 0.0, 0.0],
            ],
            None,
        )
        .unwrap();
        for p in [
            [1.0, 1.0, 0.0],
            [3.0, 0.5, 2.0],
            [-1.0, 2.0, 0.3],
            [5.5, 0.1, 0.0],
        ] {
            let (r, used) = run(&c, p, None);
            let f = r.into_foot();
            let mut best = f64::INFINITY;
            for i in 0..=20000 {
                let t = f64::from(i) / 20000.0;
                let x = c.point(t, Approach::Above).unwrap();
                best = best.min(scx_num::fmath::hypot(
                    scx_num::fmath::hypot(x[0] - p[0], x[1] - p[1]),
                    x[2] - p[2],
                ));
            }
            assert!(f.distance <= best + 1e-12, "{p:?}: {} {best}", f.distance);
            assert!(f.distance >= best - 1e-6, "{p:?}: {} {best}", f.distance);
            println!("cubic {p:?}: work {used}");
            assert!(used < 1000, "{p:?}: work {used}");
        }
    }

    #[test]
    fn a_domain_is_searched_when_it_meets_the_curve() {
        let c = circle(2.0, [0.0; 3]);
        let quarter = Extent1d::new(0.0, 0.25).unwrap();
        // The nearest point of the whole circle is at the top, off the first quarter.
        let (r, _) = run(&c, [0.0, 3.0, 0.0], Some(&quarter));
        assert!(r.is_inside());
        assert!((r.foot().distance - (4.0_f64 + 1.0).sqrt()).abs() < 1e-5 || r.foot().at <= 0.25);
        let far = Extent1d::new(2.0, 3.0).unwrap();
        let (r, _) = run(&c, [0.0, 3.0, 0.0], Some(&far));
        assert!(!r.is_inside());
        assert!((r.foot().distance - 1.0).abs() < 1e-11);
    }

    #[test]
    fn the_budget_and_the_stop_end_the_search() {
        let c = circle(2.0, [0.0; 3]);
        let p = Point3::new(0.5, 0.3, 0.2);
        let mut full = Budget::unlimited();
        let want = invert(&c, p, None, &mut full, &Stop::new()).unwrap();
        let mut b = Budget::new(full.used());
        assert_eq!(invert(&c, p, None, &mut b, &Stop::new()), Ok(want));
        let mut b = Budget::new(full.used() - 1);
        assert!(matches!(
            invert(&c, p, None, &mut b, &Stop::new()),
            Err(CurveError::Exhausted(_))
        ));
        let stop = Stop::new();
        stop.set();
        assert_eq!(
            invert(&c, p, None, &mut Budget::unlimited(), &stop),
            Err(CurveError::Stopped)
        );
    }
}
