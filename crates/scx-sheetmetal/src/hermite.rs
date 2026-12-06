// Written for solidcorex. Apache-2.0.
//! Following a curve carried into the flat by cubic pieces, each proved within a distance of it
//! (ported from the pin's `develop/hermite.rs`).
//!
//! A piece runs from the carried curve's point and rate at one end of a step of its parameter to
//! its point and rate at the other (cubic Hermite interpolation), and over a step `h` it lies
//! within `h⁴/384 · max|f⁗|` of the carried curve `f` at the same parameter. The cubic's
//! remainder is `f[t₀, t₀, t₁, t₁, t] (t − t₀)² (t − t₁)²`, the divided difference an average of
//! `f⁗ / 4!` over the step (its weights a B-spline's, never below 0, adding to 1), so the bound
//! holds for the length of a vector as for each coordinate, and `(t − t₀)² (t − t₁)²` is at most
//! `h⁴/16`. `max|f⁗|` is bounded from bounds on the segment's own first four derivatives
//! ([`rates`]) and on the map's that carries it ([`fourth`]), never read off points of the
//! curve; a step whose bound passes the distance asked for is halved ([`nodes`]).
//!
//! Every bound is rounded outward by [`ROUNDING`] of the sizes it is made of.
//!
//! | pin | here |
//! |---|---|
//! | `smooth_pieces(&Curve, span)` over 3-D curves and splines | [`rates`] over a 2-D [`Segment`]; the 3-D form waits for a caller with a 3-D curve |
//! | `nodes` from one step, `None` past `MAX_PIECES` | [`nodes`] from `start` even steps; at [`MAX_PIECES`] it keeps the bound it reached ([`Nodes::bound`]) |
//! | `cubic(..) -> Seg2::Cubic` | [`cubic`] returns a [`Segment::Cubic`] |
//!
//! No recursion: [`nodes`] halves on an explicit stack.

use scx_num::fmath;
use scx_num::vector2d::{Point2, Vec2};

use crate::seg::{Hom, arc_angles, homogeneous};
use scx_planar::Segment;

/// The rounding a bound allows for: 64 units in the last place of the sizes it is made of, more
/// than the rounding of computing them (a few operations each, or a level of de Casteljau's).
pub const ROUNDING: f64 = 64.0 * f64::EPSILON;

/// Most cubic pieces one curve is followed by: far more than a curve of a sheet under 10⁹ mm
/// across needs at any distance it is followed within.
pub const MAX_PIECES: usize = 1 << 14;

/// Bounds on a segment's first four derivatives anywhere on it (its parameter 0 to 1), and how
/// far a point of it, as [`Segment::point_at`] reads it, may lie from the segment it is.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Rates {
    /// At least the length of each of its first four derivatives.
    pub bounds: [f64; 4],
    /// At most how far [`Segment::point_at`] lies from the exact point.
    pub slack: f64,
}

/// The [`Rates`] of `seg`:
///
/// - a line's rate is its length, and it has no more;
/// - an arc's `k`-th derivative is `r · sweepᵏ` long, an ellipse arc's at most its longer
///   semi-axis times `sweepᵏ`;
/// - a hyperbola or a Bézier is bounded from its homogeneous control points (`bezier_rates`), its
///   slack that of de Casteljau's levels.
///
/// `None` where a bound is not finite or a weight is not above 0.
#[must_use]
pub fn rates(seg: &Segment) -> Option<Rates> {
    let out = match *seg {
        Segment::Line { start, end } => {
            let d = (end - start).length();
            Rates {
                bounds: [d * (1.0 + ROUNDING), 0.0, 0.0, 0.0],
                slack: ROUNDING * (start.to_vec().length() + d),
            }
        }
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let [_, _, sweep] = arc_angles(centre, start, end, sense);
            let r = (start - centre).length().max((end - centre).length()) * (1.0 + ROUNDING);
            let s = sweep.abs() * (1.0 + ROUNDING);
            Rates {
                bounds: [r * s, r * s * s, r * s * s * s, r * s * s * s * s],
                slack: ROUNDING * (centre.to_vec().length() + r * (1.0 + s)),
            }
        }
        Segment::Ellipse { .. } | Segment::Circle { .. } => {
            // `c + M cos φ + N sin φ` with `M` and `N` square: its `k`-th derivative is at most
            // `max(|M|, |N|) · sweepᵏ` long, a circle's `r · sweepᵏ`.
            let (centre, a, sweep) =
                if let Some((c, m, n, _, sweep)) = crate::seg::ellipse_frame(seg) {
                    (c, m.length().max(n.length()), sweep)
                } else {
                    let (c, r, _, sweep) = crate::seg::circle_frame(seg)?;
                    (c, r, sweep)
                };
            let r = a * (1.0 + ROUNDING);
            let s = sweep.abs() * (1.0 + ROUNDING);
            Rates {
                bounds: [r * s, r * s * s, r * s * s * s, r * s * s * s * s],
                slack: ROUNDING * (centre.to_vec().length() + r * (1.0 + s)),
            }
        }
        _ => {
            let ctrl = homogeneous(seg)?;
            let (bounds, light, far) = bezier_rates(&ctrl)?;
            let degree = ctrl.len().saturating_sub(1) as f64;
            let long = ctrl.iter().map(|h| h.xy.length()).fold(0.0, f64::max);
            let heavy = ctrl.iter().map(|h| h.w.abs()).fold(0.0, f64::max);
            // De Casteljau's levels each round within a few units of the largest coordinate
            // they combine; the point read is xy / w.
            let slack = 2.0 * degree * ROUNDING * (long + far * heavy) / light * (1.0 + ROUNDING);
            Rates { bounds, slack }
        }
    };
    (out.bounds.iter().all(|b| b.is_finite()) && out.slack.is_finite()).then_some(out)
}

/// Bounds on the lengths of the first four derivatives of the rational Bézier whose homogeneous
/// control points are `ctrl`, over its parameter 0 to 1, with its least weight (rounded down)
/// and the furthest of its points from the origin. About its first point `c`, the curve is
/// `D = A / w`, `A` and `w` polynomials of degree `p`: the `k`-th derivative of each is
/// `p!/(p − k)!` times a Bézier of its control points' `k`-th differences, so no longer than the
/// longest of them. `A = w D`, so `A⁽ᵏ⁾ = Σⱼ C(k, j) w⁽ʲ⁾ D⁽ᵏ⁻ʲ⁾` (Leibniz), and
/// `|D⁽ᵏ⁾| ≤ (|A⁽ᵏ⁾| + Σⱼ₌₁ᵏ C(k, j) |w⁽ʲ⁾| |D⁽ᵏ⁻ʲ⁾|) / min w`, with `|D|` at most the furthest
/// of its points from `c` (every weight above 0, the curve lies in their hull) and `w` at least
/// its least weight. `None` where a weight is not above 0.
fn bezier_rates(ctrl: &[Hom]) -> Option<([f64; 4], f64, f64)> {
    let p = ctrl.len().checked_sub(1)?;
    let first = ctrl.first()?;
    let c = (first.xy / first.w).to_point();
    let points: Vec<Point2> = ctrl.iter().map(|h| (h.xy / h.w).to_point()).collect();
    let weighted: Vec<Vec2> = ctrl.iter().map(|h| h.xy - c.to_vec() * h.w).collect();
    let weights: Vec<f64> = ctrl.iter().map(|h| h.w).collect();
    let cl = c.to_vec().length();
    // The sizes the differences are made of, for their rounding.
    let size = ctrl
        .iter()
        .map(|h| h.xy.length() + cl * h.w.abs())
        .fold(0.0, f64::max);
    let heavy = weights.iter().map(|w| w.abs()).fold(0.0, f64::max);
    let light = weights.iter().copied().fold(f64::INFINITY, f64::min) - ROUNDING * heavy;
    let far = points
        .iter()
        .map(|q| q.to_vec().length())
        .fold(0.0, f64::max);
    let reach = points.iter().map(|q| q.distance(c)).fold(0.0, f64::max) + ROUNDING * (cl + far);
    if !(light > 0.0 && reach.is_finite()) {
        return None;
    }
    // The bounds on the lengths of A's and w's first four derivatives.
    let (mut da, mut dw) = (weighted, weights);
    let (mut rate_a, mut rate_w) = ([0.0; 4], [0.0; 4]);
    let mut falling = 1.0;
    for (k, (ra, rw)) in (1..=4usize).zip(rate_a.iter_mut().zip(rate_w.iter_mut())) {
        // Past the degree, no derivative.
        if da.len() < 2 {
            break;
        }
        da = da
            .iter()
            .zip(da.iter().skip(1))
            .map(|(x, y)| *y - *x)
            .collect();
        dw = dw
            .iter()
            .zip(dw.iter().skip(1))
            .map(|(x, y)| y - x)
            .collect();
        falling *= (p + 1 - k) as f64;
        let spread = f64::from(1u32 << k) * ROUNDING;
        *ra = falling * (da.iter().map(|v| v.length()).fold(0.0, f64::max) + spread * size);
        *rw = falling * (dw.iter().map(|v| v.abs()).fold(0.0, f64::max) + spread * heavy);
    }
    // |D⁽ᵏ⁾| from k = 0, each from those before it.
    let mut d = vec![reach];
    for (k, ra) in (1..=4usize).zip(rate_a) {
        let mut sum = ra;
        for ((j, rw), dj) in (1..=k).zip(rate_w).zip(d.iter().rev()) {
            sum += choose(k, j) * rw * dj;
        }
        d.push(sum / light * (1.0 + ROUNDING));
    }
    let [_, d1, d2, d3, d4] = d.as_slice() else {
        return None;
    };
    let out = [*d1, *d2, *d3, *d4];
    out.iter()
        .all(|x| x.is_finite())
        .then_some((out, light, far))
}

/// The binomial coefficient `C(k, j)`, `j ≤ k`.
fn choose(k: usize, j: usize) -> f64 {
    (0..j).fold(1.0, |c, i| c * (k - i) as f64 / (i + 1) as f64)
}

/// A bound on the length of the fourth derivative of a map `g` of a curve `c`, `g(c(t))`, from
/// bounds `c` on the lengths of the curve's first four derivatives and `g` on the map's (as
/// multilinear maps): `f⁗ = g′[c⁗] + g″(4 [c′, c‴] + 3 [c″, c″]) + 6 g‴[c′, c′, c″] +
/// g⁗[c′, c′, c′, c′]` (Faà di Bruno).
#[must_use]
pub fn fourth(c: [f64; 4], g: [f64; 4]) -> f64 {
    let ([c1, c2, c3, c4], [g1, g2, g3, g4]) = (c, g);
    (g1 * c4
        + g2 * (4.0 * c1 * c3 + 3.0 * c2 * c2)
        + 6.0 * g3 * c1 * c1 * c2
        + g4 * fmath::powi(c1, 4))
        * (1.0 + ROUNDING)
}

/// How far a cubic piece over a step `h` lies at most from the carried curve it follows, where
/// the curve's fourth derivative is at most `fourth` long over the step (module docs).
#[must_use]
pub fn remainder(h: f64, fourth: f64) -> f64 {
    fmath::powi(h, 4) / 384.0 * fourth * (1.0 + ROUNDING)
}

/// The least number of even steps over the parameter 0 to 1 whose pieces [`remainder`] keeps
/// within `aim` of a curve whose fourth derivative is at most `fourth` long: from 1 to
/// [`MAX_PIECES`], 1 where the bound is not finite.
#[must_use]
pub fn even_steps(fourth: f64, aim: f64) -> usize {
    let n = fmath::powf(fourth * (1.0 + ROUNDING) / (384.0 * aim), 0.25).ceil();
    if n.is_finite() && n >= 1.0 {
        // The root's rounding: the next count if this one misses.
        let n = n.min(MAX_PIECES as f64) as usize;
        if n < MAX_PIECES && remainder(1.0 / n as f64, fourth) > aim {
            n + 1
        } else {
            n
        }
    } else {
        1
    }
}

/// The parameters from 0 to 1 between which cubic pieces follow a curve, and the largest proved
/// bound of any piece's distance from it.
#[derive(Debug, Clone, PartialEq)]
pub struct Nodes {
    /// The parameters, in order, from exactly 0 to exactly 1.
    pub params: Vec<f64>,
    /// No piece lies further than this from the curve.
    pub bound: f64,
}

/// The parameters from 0 to 1, in order, between which cubic pieces stand proved within `aim`
/// of the curve they follow, from `start` even steps: `off(t₀, t₁)` is a proven bound on how far
/// the piece from `t₀` to `t₁` lies from it (`None` where none is had over so long a step), and a
/// step whose bound passes `aim` is halved.
///
/// At [`MAX_PIECES`] pieces the steps left are kept with the bounds they have, and
/// [`Nodes::bound`] says how close they came: an operation that cannot meet the distance asked
/// for records the one it reached (04, 11-26). `None` only where a step has no bound and cannot
/// be halved, or is still without one at `MAX_PIECES`.
pub fn nodes(off: impl Fn(f64, f64) -> Option<f64>, start: usize, aim: f64) -> Option<Nodes> {
    let n = start.clamp(1, MAX_PIECES);
    let at = |k: usize| if k == n { 1.0 } else { k as f64 / n as f64 };
    let mut params = vec![0.0];
    let mut bound = 0.0_f64;
    // The last pushed is looked at first: pushing later steps first keeps the output in order.
    let mut todo: Vec<(f64, f64)> = (0..n).rev().map(|k| (at(k), at(k + 1))).collect();
    while let Some((t0, t1)) = todo.pop() {
        let d = off(t0, t1);
        let m = 0.5 * (t0 + t1);
        let full = params.len() + todo.len() >= MAX_PIECES;
        let halves = t0 < m && m < t1;
        match d {
            Some(d) if d <= aim || full || !halves => {
                bound = bound.max(d);
                params.push(t1);
            }
            None if full || !halves => return None,
            _ => {
                todo.push((m, t1));
                todo.push((t0, m));
            }
        }
    }
    Some(Nodes { params, bound })
}

/// The cubic from `p0`, leaving it at the rate `d0`, to `p3`, reaching it at the rate `d3`, over
/// a step `h` of the parameter: at `u` of the way along it stands for the curve at `t₀ + u h`.
#[must_use]
pub fn cubic(p0: Point2, d0: Vec2, p3: Point2, d3: Vec2, h: f64) -> Segment {
    let third = h / 3.0;
    Segment::cubic(p0, p0 + d0 * third, p3 - d3 * third, p3)
}
