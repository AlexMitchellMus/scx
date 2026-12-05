// Written for solidcorex. Apache-2.0.
//! A certified bound of how far apart two NURBS surfaces are at the same parameters, for any
//! two on one domain (the pin's `nurbs::srf_deviation`).
//!
//! Where the lines along one direction pair up (one knot vector across it) the bound is
//! [`NurbsSurface::distance_along`]'s, a convex combination of the lines' distances. Otherwise
//! both surfaces are cut into Bézier patches over the union of their breakpoints in u and in
//! v, each patch raised to the higher degrees, and on a common patch the difference of two
//! patches of one pair of degrees is the patch of the differences of their control points,
//! which lies in their convex hull (Farouki and Rajan 1987; Piegl and Tiller, *The NURBS
//! Book*, 2nd ed., §5.6): at no parameter of the patch are the surfaces farther apart than the
//! largest difference.
//!
//! A patch's control points are read straight off the local control points by the blossom,
//! along v on each of its `p + 1` rows, then along u on each of the `q + 1` columns those give
//! (de Boor's recurrence with the patch's ends as arguments), as `scx_nurbs::deviation` reads a
//! curve's pieces: no knot is inserted into a copy of a surface.
//!
//! # Rounding
//!
//! As the pin counts it (docs/definitions-and-certificates §4.4, restated): both nets are
//! moved into their own frame (minus the first surface's first control point; `gamma_2` of the
//! size `M`, the largest coordinate of the moved nets). A patch point is a chain of `p + q`
//! convex combinations, each adding at most `gamma_12 M`: `gamma_(12 (p + q))` of `2 M`
//! (the pin's `gamma_(12 (I + 1))` for `I` insertions, here only the point's own chain); the
//! elevations `gamma_(8 (q_u + q_v))` of `M` plus that error; each difference's length is
//! rounded up ([`norm_up`]); a coordinate error `e` moves a point by at most
//! `ceil(sqrt(D)) e`; the sum and its product `gamma_2`.
//!
//! **Rational surfaces** (the pin refuses them) are bounded on each common patch through
//! the cross form `S_a - S_b = (P_a w_b - P_b w_a) / (w_a w_b)`, with `P` the homogeneous
//! numerators (moved into the frame, `w (P - o)`) and `w` the weights, all polynomial on the
//! patch. The numerator and the denominator are products of Bézier patches, whose
//! coefficients are the products' (Farouki and Rajan 1988, *Algorithms for polynomials in
//! Bernstein form*): `c_i = sum_k C(q, k) C(q, i - k) / C(2q, i) a_k b_(i-k)` each way. The numerator is
//! no longer than its largest coefficient and the denominator no smaller than its least, so
//! their quotient bounds the patch. The cross form is zero for one surface with its weights
//! scaled and is measured where the surfaces are, so a polynomial refit of a rational surface
//! is bounded near its true gap; dividing the homogeneous gaps by the least weight
//! (`(dP + R dw) / wmin`, [`NurbsSurface::distance_along`]) is not, and is kept only for a
//! patch whose denominator is not proved positive or whose degrees are past
//! [`CROSS_MAX_DEGREE`]. Each product coefficient's rounding is a sum of `n` products of up
//! to ten roundings each, `gamma(n + 10)` of the sum of the terms' sizes; the patches'
//! coordinate errors (above) enter each product as `e_P |w| + e_w |P| + e_P e_w`.
//!
//! | solidcore at the pin (`nurbs::srf_deviation`) | here |
//! |---|---|
//! | `certified_distance` | [`NurbsSurface::distance`] |
//! | `patches` (`insert_knots`, `decompose_to_bez`, `elevate_degree` on copies) | private `patch`: the blossom of each common patch, then `scx_nurbs::bezier::elevate` |
//! | `missing` (the knots one surface lacks) | private `common_spans`: the union of both breakpoints |
//! | `largest_coordinate` | private `size` (the moved nets' largest coordinate) |
//! | `check`: a rational or 2D surface, numbers not finite, degree and knot count, knots not clamped | rational and any `D` taken; the rest are [`NurbsSurface`] invariants; unclamped knots are read through their local points |
//! | `clamped` | none: clamping is not needed (above) |
//! | `InvalidInput` for surfaces on different domains | [`NurbsSurfaceError::Deviation`] over `Domains`, the direction named |
//! | `QueryFailure::BoundOverflows` | [`NurbsSurfaceError::Deviation`] over `BoundOverflows` |

use scx_num::certified::gamma;
use scx_nurbs::deviation::{DeviationError, norm_up};
use scx_nurbs::{Approach, KnotVector, bezier};

use crate::{Net, NurbsSurface, NurbsSurfaceError, ParamAxis, Result};

/// `gamma` terms per convex combination of a blossom (the pin's `gamma_12` per insertion).
const LEVEL_UNITS: usize = 12;
/// `gamma` terms per degree of a Bézier elevation (the pin's `gamma_(8 (q_u + q_v))`).
const ELEVATION_UNITS: usize = 8;
/// `gamma` terms of a coordinate moved into the frame (the pin's `gamma_2`).
const FRAME_UNITS: usize = 2;

const fn defect(why: &'static str) -> NurbsSurfaceError {
    NurbsSurfaceError::Defect { why }
}

const fn overflow() -> NurbsSurfaceError {
    NurbsSurfaceError::Deviation {
        axis: ParamAxis::U,
        cause: DeviationError::BoundOverflows,
    }
}

impl<const D: usize> NurbsSurface<D> {
    /// A bound `d >= |self(u, v) - other(u, v)|` at every parameter of the surfaces' common
    /// domain, every rounding counted (module docs; the pin's
    /// `srf_deviation::certified_distance`). A surface and itself, with knots inserted or
    /// degrees raised, are within rounding.
    ///
    /// # Errors
    ///
    /// [`NurbsSurfaceError::Deviation`] over `Domains` for surfaces on different domains (the
    /// first direction that differs), over `BoundOverflows` for a bound past the floating
    /// range, and the causes [`NurbsSurface::distance_along`] gives for paired lines.
    pub fn distance(&self, other: &Self) -> Result<f64> {
        for axis in [ParamAxis::U, ParamAxis::V] {
            let (a, b) = (
                self.knot_vector(axis).ends(),
                other.knot_vector(axis).ends(),
            );
            if a != b {
                return Err(NurbsSurfaceError::Deviation {
                    axis,
                    cause: DeviationError::Domains {
                        a: [a.0, a.1],
                        b: [b.0, b.1],
                    },
                });
            }
        }
        if (self.is_rational() || other.is_rational())
            && let Some(bound) = cross_gap(self, other)?
        {
            return Ok(bound);
        }
        for axis in [ParamAxis::U, ParamAxis::V] {
            if self.knot_vector(axis.opposite()) == other.knot_vector(axis.opposite()) {
                return self.distance_along(other, axis);
            }
        }
        if !(self.is_rational() || other.is_rational()) {
            return patch_gap(
                Side::of(self, self.points()),
                Side::of(other, other.points()),
            );
        }
        let numerators = |s: &Self| s.weighted_points().unwrap_or_else(|| s.points()).clone();
        let weights = |s: &Self| {
            s.weights()
                .map_or_else(|| s.points().map(|_| [1.0]), |w| w.map(|&x| [x]))
        };
        let (pa, pb) = (numerators(self), numerators(other));
        let dp = patch_gap(Side::of(self, &pa), Side::of(other, &pb))?;
        let (wa, wb) = (weights(self), weights(other));
        let dw = patch_gap(Side::of(self, &wa), Side::of(other, &wb))?;
        self.rational_bound(other, dp, dw).ok_or_else(overflow)
    }
}

/// The highest degree each way the cross form takes: its binomials, up to `C(2q, q)`, are then
/// exact integers in an `f64`.
pub const CROSS_MAX_DEGREE: usize = 24;

/// `C(n, k)` exactly, as an `f64`, for `n <= 2 * CROSS_MAX_DEGREE`.
fn binomial(n: usize, k: usize) -> f64 {
    let k = k.min(n.saturating_sub(k));
    let mut c: u64 = 1;
    for i in 0..k {
        // c * (n - i) / (i + 1) stays an integer and below 2^53 for n <= 48
        c = c.saturating_mul((n - i) as u64) / (i as u64 + 1);
    }
    c as f64
}

/// The weights of a product of two Bézier pieces of degree `q`: `w[i][k] = C(q, k) C(q, i - k)
/// / C(2q, i)` for `k` from `max(0, i - q)` to `min(i, q)`, zero elsewhere.
fn product_weights(q: usize) -> Vec<Vec<f64>> {
    (0..=2 * q)
        .map(|i| {
            (0..=q)
                .map(|k| {
                    if k > i || i - k > q {
                        0.0
                    } else {
                        binomial(q, k) * binomial(q, i - k) / binomial(2 * q, i)
                    }
                })
                .collect()
        })
        .collect()
}

/// A rational surface's (or a polynomial one's) homogeneous net moved into the frame of
/// `origin`, `w (P - origin)`, and its weights.
fn moved_homogeneous<const D: usize>(
    s: &NurbsSurface<D>,
    origin: [f64; D],
) -> (Net<[f64; D]>, Net<[f64; 1]>) {
    match s.weights() {
        Some(w) => {
            let mut k = 0;
            let ws = w.points();
            let moved = s.points().map(|p| {
                let wk = ws.get(k).copied().unwrap_or(1.0);
                k += 1;
                let mut out = [0.0; D];
                for ((o, x), c) in out.iter_mut().zip(p).zip(origin) {
                    *o = wk * (x - c);
                }
                out
            });
            (moved, w.map(|&x| [x]))
        }
        None => (
            s.points().map(|p| sub(*p, origin)),
            s.points().map(|_| [1.0]),
        ),
    }
}

/// The largest coordinate size of nets.
fn largest<const E: usize>(nets: &[&Net<[f64; E]>]) -> f64 {
    nets.iter()
        .flat_map(|n| n.points().iter().flatten())
        .fold(0.0_f64, |m, x| m.max(x.abs()))
}

/// The cross-form bound of two surfaces of which one at least is rational (module docs);
/// `None` where it cannot be taken (degrees past [`CROSS_MAX_DEGREE`], or a patch whose
/// denominator is not proved positive), so the homogeneous bound is taken instead.
#[allow(clippy::too_many_lines)]
fn cross_gap<const D: usize>(a: &NurbsSurface<D>, b: &NurbsSurface<D>) -> Result<Option<f64>> {
    let (qu, qv) = (
        a.degree(ParamAxis::U).max(b.degree(ParamAxis::U)),
        a.degree(ParamAxis::V).max(b.degree(ParamAxis::V)),
    );
    if qu > CROSS_MAX_DEGREE || qv > CROSS_MAX_DEGREE {
        return Ok(None);
    }
    let origin = *a
        .points()
        .points()
        .first()
        .ok_or(defect("a surface has a control point"))?;
    let (pa, wa) = moved_homogeneous(a, origin);
    let (pb, wb) = moved_homogeneous(b, origin);
    let (size_p, size_w) = (largest(&[&pa, &pb]), largest(&[&wa, &wb]));
    let degrees = (qu, qv);
    let (sa, sb) = (Side::of(a, &pa), Side::of(b, &pb));
    let (ta, tb) = (Side::of(a, &wa), Side::of(b, &wb));
    // a coordinate of the moved homogeneous nets rounds twice more than the frame counts
    let e_p = sa.error(degrees, size_p).max(sb.error(degrees, size_p)) + gamma(3) * size_p;
    let e_w = ta.error(degrees, size_w).max(tb.error(degrees, size_w));
    let (cu, cv) = (product_weights(qu), product_weights(qv));
    let terms = (qu + 1) * (qv + 1);
    let g = gamma(terms + 10);
    let rows = qv + 1;
    let mut bound = 0.0_f64;
    for us in common_spans(sa.u, sb.u) {
        for vs in common_spans(sa.v, sb.v) {
            let zero = [0.0; 1];
            let (xa, xb) = (
                sa.patch([0.0; D], us, vs, degrees)?,
                sb.patch([0.0; D], us, vs, degrees)?,
            );
            let (ya, yb) = (
                ta.patch(zero, us, vs, degrees)?,
                tb.patch(zero, us, vs, degrees)?,
            );
            let size = |v: &[[f64; D]]| v.iter().flatten().fold(0.0_f64, |m, x| m.max(x.abs()));
            let wsize = |v: &[[f64; 1]]| v.iter().flatten().fold(0.0_f64, |m, x| m.max(x.abs()));
            let (pm, wm) = (
                size(&xa).max(size(&xb)) + e_p,
                wsize(&ya).max(wsize(&yb)) + e_w,
            );
            // the patches' own errors through the two products of each term
            let input = 2.0 * (e_p * wm + e_w * pm + e_p * e_w) * (1.0 + gamma(8));
            let mut top = 0.0_f64;
            let mut least = f64::INFINITY;
            for i in 0..=2 * qu {
                for j in 0..=2 * qv {
                    let mut n = [0.0_f64; D];
                    let mut mag = [0.0_f64; D];
                    let (mut den, mut den_mag) = (0.0_f64, 0.0_f64);
                    for (k, &fu) in cu.get(i).into_iter().flatten().enumerate() {
                        if fu == 0.0 {
                            continue;
                        }
                        for (m, &fv) in cv.get(j).into_iter().flatten().enumerate() {
                            if fv == 0.0 {
                                continue;
                            }
                            let c = fu * fv;
                            let at = k * rows + m;
                            let other = (i - k) * rows + (j - m);
                            let get = |v: &[[f64; D]], x: usize| {
                                v.get(x).copied().ok_or(defect("a patch holds its points"))
                            };
                            let getw = |v: &[[f64; 1]], x: usize| {
                                v.get(x)
                                    .map(|w| w[0])
                                    .ok_or(defect("a patch holds its weights"))
                            };
                            let (p1, p2) = (get(&xa, at)?, get(&xb, at)?);
                            let (w1, w2) = (getw(&ya, other)?, getw(&yb, other)?);
                            let (v1, v2) = (getw(&ya, at)?, getw(&yb, other)?);
                            for (((nd, md), x), y) in n.iter_mut().zip(&mut mag).zip(p1).zip(p2) {
                                *nd += c * (x * w2 - y * w1);
                                *md += c * (x.abs() * w2.abs() + y.abs() * w1.abs());
                            }
                            let t = c * v1 * v2;
                            den += t;
                            den_mag += t.abs();
                        }
                    }
                    let err = mag
                        .iter()
                        .fold(0.0_f64, |e, s| e.max(g * s * (1.0 + g) + input));
                    let len = norm_up(&n).ok_or_else(overflow)?;
                    let errs = (D as f64).sqrt().ceil() * err * (1.0 + gamma(4));
                    top = top.max(len + errs);
                    let den_err =
                        g * den_mag * (1.0 + g) + (2.0 * e_w * wm + e_w * e_w) * (1.0 + gamma(8));
                    least = least.min(den - den_err);
                }
            }
            if least.is_nan() || least <= 0.0 {
                return Ok(None);
            }
            bound = bound.max(top / least * (1.0 + gamma(2)));
        }
    }
    let bound = bound * (1.0 + gamma(FRAME_UNITS));
    if bound.is_finite() {
        Ok(Some(bound))
    } else {
        Err(overflow())
    }
}

/// One surface's knots and a net on them (its points, its homogeneous points or its
/// weights).
#[derive(Clone, Copy)]
struct Side<'a, const E: usize> {
    u: &'a KnotVector,
    v: &'a KnotVector,
    net: &'a Net<[f64; E]>,
}

impl<'a, const E: usize> Side<'a, E> {
    fn of<const D: usize>(s: &'a NurbsSurface<D>, net: &'a Net<[f64; E]>) -> Self {
        Self {
            u: s.knot_vector(ParamAxis::U),
            v: s.knot_vector(ParamAxis::V),
            net,
        }
    }

    /// The coordinate error of a patch point of this side raised to `(qu, qv)`, moved into
    /// the frame (module docs).
    fn error(&self, (qu, qv): (usize, usize), size: f64) -> f64 {
        let (p, q) = (self.u.degree(), self.v.degree());
        let mut err = gamma(p.saturating_add(q).saturating_mul(LEVEL_UNITS)) * 2.0 * size;
        if qu > p || qv > q {
            err += gamma(qu.saturating_add(qv).saturating_mul(ELEVATION_UNITS)) * (size + err);
        }
        err + gamma(FRAME_UNITS) * size
    }

    /// The Bézier control points of the patch over `[us, ue] × [vs, ve]` (inside one span
    /// each way), moved by `-origin` and raised to `(qu, qv)`: `qu + 1` rows of `qv + 1`, in
    /// one buffer.
    fn patch(
        &self,
        origin: [f64; E],
        [us, ue]: [f64; 2],
        [vs, ve]: [f64; 2],
        (qu, qv): (usize, usize),
    ) -> Result<Vec<[f64; E]>> {
        let (p, q) = (self.u.degree(), self.v.degree());
        let span = |k: &KnotVector, t: f64| {
            k.span(t, Approach::Above)
                .map_err(|_| defect("a common span starts at a finite knot"))
        };
        let (ku, kv) = (span(self.u, us)?, span(self.v, vs)?);
        let (fu, fv) = (
            ku.checked_sub(p)
                .ok_or(defect("a span has its degree of rows before it"))?,
            kv.checked_sub(q)
                .ok_or(defect("a span has its degree of columns before it"))?,
        );
        // along v on each of the p + 1 rows
        let mut grid: Vec<Vec<[f64; E]>> = Vec::with_capacity(p + 1);
        for i in fu..=ku {
            let row = self
                .net
                .row(i)
                .and_then(|r| r.get(fv..=kv))
                .ok_or(defect("a span's rows are inside the net"))?;
            let moved: Vec<[f64; E]> = row.iter().map(|x| sub(*x, origin)).collect();
            grid.push(piece(&moved, self.v.knots(), kv, q, [vs, ve])?);
        }
        // along u on each of the q + 1 columns, raised in u
        let mut columns: Vec<Vec<[f64; E]>> = Vec::with_capacity(q + 1);
        for c in 0..=q {
            let column: Vec<[f64; E]> = grid
                .iter()
                .map(|r| r.get(c).copied())
                .collect::<Option<_>>()
                .ok_or(defect("a row's piece has q + 1 points"))?;
            let along_u = piece(&column, self.u.knots(), ku, p, [us, ue])?;
            columns.push(raise(along_u, qu)?);
        }
        // the rows of the patch, raised in v
        let mut out = Vec::with_capacity((qu + 1) * (qv + 1));
        for r in 0..=qu {
            let row: Vec<[f64; E]> = columns
                .iter()
                .map(|c| c.get(r).copied())
                .collect::<Option<_>>()
                .ok_or(defect("a column's piece has qu + 1 points"))?;
            out.extend(raise(row, qv)?);
        }
        Ok(out)
    }
}

fn sub<const E: usize>(mut x: [f64; E], o: [f64; E]) -> [f64; E] {
    for (a, b) in x.iter_mut().zip(o) {
        *a -= b;
    }
    x
}

/// A Bézier piece's points raised to degree `q` (as they are for `q` its degree).
fn raise<const E: usize>(points: Vec<[f64; E]>, q: usize) -> Result<Vec<[f64; E]>> {
    let p = points.len().saturating_sub(1);
    if q <= p {
        return Ok(points);
    }
    bezier::elevate(&points, q - p).map_err(|_| defect("a Bézier piece raised to at most the cap"))
}

/// The Bézier control points over `[s, e]` of the span `k` of degree `p` on `knots`, whose
/// `p + 1` local points are `local`: the blossom at `s` taken `p - m` times and `e` `m` times.
fn piece<const E: usize>(
    local: &[[f64; E]],
    knots: &[f64],
    k: usize,
    p: usize,
    [s, e]: [f64; 2],
) -> Result<Vec<[f64; E]>> {
    let first = k
        .checked_sub(p)
        .ok_or(defect("a span has its degree of points before it"))?;
    let knot = |i: usize| {
        knots
            .get(i)
            .copied()
            .ok_or(defect("a span's knots are inside the knot vector"))
    };
    let mut out = Vec::with_capacity(p + 1);
    for m in 0..=p {
        let mut buf = local.to_vec();
        for r in 1..=p {
            let x = if r + m <= p { s } else { e };
            for t in 0..=(p - r) {
                let j = first + r + t;
                let (lo, hi) = (knot(j)?, knot(j + p + 1 - r)?);
                if hi <= lo {
                    return Err(defect("a span of non-zero length has distinct end knots"));
                }
                let alpha = ((x - lo) / (hi - lo)).clamp(0.0, 1.0);
                let next = *buf.get(t + 1).ok_or(defect("a level holds its points"))?;
                let cur = buf.get_mut(t).ok_or(defect("a level holds its points"))?;
                for (a, b) in cur.iter_mut().zip(next) {
                    *a = (1.0 - alpha) * *a + alpha * b;
                }
            }
        }
        out.push(*buf.first().ok_or(defect("the recurrence leaves a point"))?);
    }
    Ok(out)
}

/// The common spans of two knot vectors on one domain: the union of their breakpoints, in
/// order, as windows.
fn common_spans(a: &KnotVector, b: &KnotVector) -> Vec<[f64; 2]> {
    let (lo, hi) = a.ends();
    let mut breaks: Vec<f64> = a
        .knots()
        .iter()
        .chain(b.knots())
        .copied()
        .filter(|&t| t > lo && t < hi)
        .collect();
    breaks.push(lo);
    breaks.push(hi);
    breaks.sort_by(f64::total_cmp);
    breaks.dedup();
    breaks
        .windows(2)
        .filter_map(|w| Some([*w.first()?, *w.get(1)?]))
        .collect()
}

/// The polynomial patch form of the module docs for two nets of `E` coordinates on one
/// domain.
fn patch_gap<const E: usize>(a: Side<'_, E>, b: Side<'_, E>) -> Result<f64> {
    let origin = *a
        .net
        .points()
        .first()
        .ok_or(defect("a surface has a control point"))?;
    let size = a
        .net
        .points()
        .iter()
        .chain(b.net.points())
        .flat_map(|x| x.iter().zip(origin).map(|(c, o)| (c - o).abs()))
        .fold(0.0_f64, f64::max);
    let degrees = (
        a.u.degree().max(b.u.degree()),
        a.v.degree().max(b.v.degree()),
    );
    let err = (E as f64).sqrt().ceil() * (a.error(degrees, size) + b.error(degrees, size));
    let mut gap = 0.0_f64;
    let mut diff = [0.0_f64; E];
    for us in common_spans(a.u, b.u) {
        for vs in common_spans(a.v, b.v) {
            let pa = a.patch(origin, us, vs, degrees)?;
            let pb = b.patch(origin, us, vs, degrees)?;
            if pa.len() != pb.len() {
                return Err(defect("two patches raised to one pair of degrees pair up"));
            }
            for (x, y) in pa.iter().zip(&pb) {
                for ((d, s), t) in diff.iter_mut().zip(x).zip(y) {
                    *d = s - t;
                }
                gap = gap.max(norm_up(&diff).ok_or_else(overflow)?);
            }
        }
    }
    let bound = (gap + err) * (1.0 + gamma(FRAME_UNITS));
    if bound.is_finite() {
        Ok(bound)
    } else {
        Err(overflow())
    }
}

#[cfg(test)]
mod tests;
