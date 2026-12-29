// Written for solidcorex. Apache-2.0.
//! Spline spans too short for their floats: which are read on a count of their own.
//!
//! A rule's place on a span rounds to a float of the parameter. On a span a few floats long that
//! is another place than the rule weighs, and it may be the span's end, where the next span is
//! read. The curve can run any distance there: a block of 5200 was measured as 5270.83, and a wire
//! of 6.4 mm as 0.000244 with its three places all on the axis it leaves.
//!
//! So what a span can lose is bounded, never sampled ([`Loss`]):
//! - The coordinates of a spline with positive weights turn no more often than those of its
//!   control polygon (variation diminishing), so on a span it runs no farther than the polygon of
//!   the span's own `p + 1` points, `V`. The span's Bezier points come from those by cutting
//!   corners, so its derivative times the span's length is at most `p V` and its second derivative
//!   times the length squared at most `p (p - 1) V`. With weights, the greatest `R` times the
//!   least, `2 p R^2 V` and `8 p (p - 1) R^3 V` hold both.
//! - A place is off by at most two roundings of the parameter's size: a part `m` of the span. What
//!   is read there is off by the change of the derivative and of the place, `p^2 m V` in all, and
//!   by twice the derivative at most, `2 p V`; with weights by `min(4 p R^2, 8 p^2 R^3 m) V`.
//! - Through a chart the derivative enclosed over the piece, times its length, stands for `V`. The
//!   chart's own bend is not in the second bound, so there it is an estimate.
//!
//! Where that is within the piece's share of the accuracy the span is read as it is, and the loss
//! is stated. Not where a place is off by no more than [`FINE`] of the span: the rule states its
//! places' rounding itself, by the slopes at its nodes, and the bound, never more than the share,
//! would state it twice. Elsewhere it is cut out and its parameter counted from its start
//! ([`NurbsCurve::piece_from`]). A chart with a moved parameter has its knots between the floats
//! and cannot be cut there: the loss is estimated from its 3-D curve's polygon, a span between two
//! floats' reach of the piece's ends counted with it, and stated however large.
//!
//! Every step is paid before it is made.

use scx_curve::{Curve, Curve2, OnChart, ParamShift};
use scx_num::vector2d::Vec2;
use scx_nurbs::{Approach, NurbsCurve};

use crate::kronrod::{Fail, Meter};
use crate::rounding::{U, larger};

/// The control points looked at for one unit of work: a node's evaluation reads each of its span's
/// `p` times.
const POINTS_PER_UNIT: usize = 16;
/// The work of a chart's derivative enclosed over a piece, or read at three places of it.
const ENCLOSURE_WORK: u64 = 4;
/// How far a place may be off, in parts of its span, where the rule's own rounding term states it.
const FINE: f64 = 1.0 / 1_073_741_824.0;

/// How a piece is read.
pub(crate) enum Reading<C> {
    /// At its own parameter: what that may lose, in parts of the extent.
    AsIs(f64),
    /// By the span's own curve, its parameter counted from the piece's start.
    Counted(C),
}

impl<C> Reading<C> {
    /// The part of the whole's size that the piece is held to: `share`, what it has by its length,
    /// and one counted from its start no less than `part`, one of all the pieces. By its length a
    /// piece of a few floats would be held far below its points' own rounding, which halving on a
    /// parameter with room for it never ends at.
    pub(crate) fn floor(&self, share: f64, part: f64) -> f64 {
        match self {
            Self::AsIs(_) => share,
            Self::Counted(_) => larger(share, part),
        }
    }
}

/// What reading a span at its own parameter may lose, for each unit the curve runs on it.
struct Loss {
    /// The least of the two bounds, of `V`.
    part: f64,
    /// The polygon's length, by the caller's measure.
    run: f64,
    /// Whether the places are off by no more than [`FINE`].
    fine: bool,
}

/// The span of `n` that starts at or before `a`, no farther out than its first and its last.
fn span_at<const D: usize>(n: &NurbsCurve<D>, a: f64) -> usize {
    let (p, last) = (n.degree(), n.points().len().saturating_sub(1));
    let s = n.knots().partition_point(|&k| k <= a).saturating_sub(1);
    s.clamp(p, last.max(p))
}

/// The [`Loss`] on the span `s` of `n` where a place is off by `off`, its polygon measured by
/// `step`; `None` for a span of no length.
fn loss<const D: usize>(
    n: &NurbsCurve<D>,
    s: usize,
    off: f64,
    step: impl Fn([f64; D], [f64; D]) -> f64,
) -> Option<Loss> {
    let p = n.degree();
    let long = n.knots().get(s + 1)? - n.knots().get(s)?;
    if long <= 0.0 {
        return None;
    }
    let own = s.checked_sub(p)?..=s;
    let run = n
        .points()
        .get(own.clone())?
        .windows(2)
        .map(|w| if let [p, q] = *w { step(p, q) } else { 0.0 })
        .sum();
    let (p, moved) = (p as f64, off / long);
    let part = match n.weights().and_then(|w| w.get(own)) {
        None => (2.0 * p).min(p * p * moved),
        Some(w) => {
            let least = w.iter().copied().fold(f64::INFINITY, f64::min);
            let most = w.iter().copied().fold(0.0, f64::max);
            // no bound where a weight is not positive
            let r = if least > 0.0 {
                most / least
            } else {
                f64::INFINITY
            };
            (4.0 * p * r * r).min(8.0 * p * p * r * r * r * moved)
        }
    };
    Some(Loss {
        part,
        run,
        fine: moved <= FINE,
    })
}

/// How far a place between `a` and `b` is off where it is rounded: its middle once, the place once.
fn rounded(a: f64, b: f64) -> f64 {
    2.0 * U * larger(a.abs(), b.abs())
}

/// What a piece `[a, b]` of a chart whose curve `n` has a moved parameter may lose of `extent`: an
/// estimate, the uv's speed over the curve's read at the piece's ends and middle.
fn moved_loss(c: &OnChart, n: &NurbsCurve<3>, (a, b): (f64, f64), extent: Vec2) -> f64 {
    let (shift, m) = (c.shift(), 0.5 * (a + b));
    let speed = [a, m, b.next_down()].into_iter().fold(0.0, |most, t| {
        let [d] = c.jet::<1>(t, Approach::Above).d;
        let [e] = c.curve().jet::<1>(shift.unapply(t), Approach::Above).d;
        let along = e.length() * shift.stretch();
        let part = larger(of(d.x, extent.x), of(d.y, extent.y));
        if along > 0.0 && part.is_finite() {
            larger(most, part / along)
        } else {
            most
        }
    });
    let off = rounded(a, b) * shift.stretch() + 2.0 * U * shift.by().abs();
    let step = |p: [f64; 3], q: [f64; 3]| length(p, q, 1.0);
    let of_span = |s: usize| loss(n, s, off, step).map_or(0.0, |l| lost(l.part, l.run * speed));
    let own = span_at(n, shift.unapply(m));
    let (from, to) = (shift.unapply(a) - off, shift.unapply(b) + off);
    let knots = n.knots();
    let first = knots.partition_point(|&k| k < from);
    let last = knots.partition_point(|&k| k <= to);
    let others = (first..last.saturating_sub(1)).filter(|&s| s != own);
    of_span(own) + others.map(of_span).sum::<f64>()
}

/// The distance from `p` to `q` as a part of `size`.
fn length(p: [f64; 3], q: [f64; 3], size: f64) -> f64 {
    let ([a, b, c], [d, e, f]) = (p, q);
    let [x, y, z] = [d - a, e - b, f - c].map(|v| of(v, size));
    (x * x + y * y + z * z).sqrt()
}

/// `part` of a run, zero for no run however large the part.
fn lost(part: f64, run: f64) -> f64 {
    if run == 0.0 { 0.0 } else { part * run }
}

/// `d` as a part of `extent`; nothing of nothing is nothing.
fn of(d: f64, extent: f64) -> f64 {
    if d == 0.0 { 0.0 } else { (d / extent).abs() }
}

/// A piece read as it is, what it may lose within its share: stated but where the rule does.
const fn within<C>(lost: f64, fine: bool) -> Reading<C> {
    Reading::AsIs(if fine { 0.0 } else { lost })
}

/// Pays for the look at each of `pieces` pieces of a spline of degree `p`: before the first.
fn pay_looks(p: usize, pieces: usize, meter: &mut Meter<'_>) -> Result<(), Fail> {
    let points = pieces.saturating_mul(p + 1);
    meter.charge_aside(points.div_ceil(POINTS_PER_UNIT) as u64)
}

/// Pays for the looks [`edge`] takes at a curve cut in `pieces`.
pub(crate) fn pay_edge(curve: &Curve, pieces: usize, meter: &mut Meter<'_>) -> Result<(), Fail> {
    match curve {
        Curve::Nurbs(n) => pay_looks(n.degree(), pieces, meter),
        _ => Ok(()),
    }
}

/// Pays for the looks [`trim`] takes at a curve cut in `pieces`.
pub(crate) fn pay_trim(curve: &Curve2, pieces: usize, meter: &mut Meter<'_>) -> Result<(), Fail> {
    match curve {
        Curve2::Nurbs(n) => pay_looks(n.degree(), pieces, meter),
        Curve2::OnChart(c) => pay_edge(c.curve(), pieces, meter),
        _ => Ok(()),
    }
}

/// How `curve` is read over `[a, b]`, a piece between two neighbouring knots at most, so that no
/// more than `share` of `size` is lost.
pub(crate) fn edge(
    curve: &Curve,
    (a, b): (f64, f64),
    (size, share): (f64, f64),
    meter: &mut Meter<'_>,
) -> Result<Reading<Curve>, Fail> {
    let Curve::Nurbs(n) = curve else {
        return Ok(Reading::AsIs(0.0));
    };
    let l = loss(n, span_at(n, a), rounded(a, b), |p, q| length(p, q, size));
    let (lost, fine) = l.map_or((0.0, true), |l| (lost(l.part, l.run), l.fine));
    if lost <= share {
        return Ok(within(lost, fine));
    }
    meter.charge_aside(1)?;
    Ok(curve
        .piece_from(a, b)
        .map_or(Reading::AsIs(lost), Reading::Counted))
}

/// As [`edge`], for a trim on a face of `extent` in uv.
pub(crate) fn trim(
    curve: &Curve2,
    (a, b): (f64, f64),
    (extent, share): (Vec2, f64),
    meter: &mut Meter<'_>,
) -> Result<Reading<Curve2>, Fail> {
    let (lost, fine) = match curve {
        Curve2::Nurbs(n) => {
            let step = |p: [f64; 2], q: [f64; 2]| {
                larger(of(q[0] - p[0], extent.x), of(q[1] - p[1], extent.y))
            };
            loss(n, span_at(n, a), rounded(a, b), step)
                .map_or((0.0, true), |l| (lost(l.part, l.run), l.fine))
        }
        Curve2::OnChart(c) => {
            let Curve::Nurbs(n) = c.curve() else {
                return Ok(Reading::AsIs(0.0));
            };
            if c.shift() != ParamShift::NONE {
                let spans = c.spans_over(a, b);
                pay_looks(n.degree(), spans, meter)?;
                meter.charge_aside(ENCLOSURE_WORK)?;
                return Ok(Reading::AsIs(moved_loss(c, n, (a, b), extent)));
            }
            let l = loss(n, span_at(n, a), rounded(a, b), |_, _| 0.0);
            let (part, fine) = l.map_or((0.0, true), |l| (l.part, l.fine));
            if part <= share {
                return Ok(within(part, fine));
            }
            meter.charge_aside(ENCLOSURE_WORK)?;
            let [d] = c.enclose_jet_over(a, b).d;
            let far = |x: scx_num::interval::Ivl| larger(x.lo.abs(), x.hi.abs()) * (b - a);
            let run = larger(of(far(d.x), extent.x), of(far(d.y), extent.y));
            // past a chart's pole its derivative has no bound: the whole face's extent stands there
            (lost(part, if run.is_finite() { run } else { 1.0 }), fine)
        }
        _ => (0.0, true),
    };
    if lost <= share {
        return Ok(within(lost, fine));
    }
    meter.charge_aside(1)?;
    Ok(curve
        .piece_from(a, b)
        .map_or(Reading::AsIs(lost), Reading::Counted))
}
