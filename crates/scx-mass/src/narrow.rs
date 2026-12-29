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
//! and cannot be cut there. Every span that a rounded place can fall on is found on the curve's own
//! knots, those reached past the piece's ends too, and the loss of each is added up and stated
//! however large ([`moved_loss`]).
//!
//! Every step is paid before it is made, a walk over many spans in blocks.

use scx_curve::{ChartKind, Curve, Curve2, OnChart, ParamShift};
use scx_num::interval::Ivl;
use scx_num::jet::CurveJet;
use scx_num::vector2d::Vec2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};

use crate::kronrod::{Fail, Meter};
use crate::rounding::{U, larger};

/// The control points looked at for one unit of work: a node's evaluation reads each of its span's
/// `p` times.
const POINTS_PER_UNIT: usize = 16;
/// The most control points looked at between two payments, where the stop flag is heard too.
const POINTS_A_BLOCK: usize = 4096;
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

/// What a piece `[a, b]` of a chart whose curve `n` has a moved parameter may lose of `extent`, and
/// whether the rule's own rounding states it on every span.
///
/// A place is rounded on the moved parameter and again on the way back to the curve's own, whose
/// spans can lie many between two floats of the moved one. So each span that a place of the piece
/// can come to is counted, one reached in part at either end as a whole one: the curve runs there
/// by no more than the place is off (the second bound of [`Loss`]).
///
/// What the uv runs on a span is no more than its polygon's length times what the chart stretches a
/// step by, at most, over the box of its points ([`stretched`]); on a plane the polygon's own image,
/// each step of it taken before it is turned into the plane: far from the plane's origin the images
/// of two points can round to one.
/// So a curve that stands still where it is read is not taken for one that stands still. Where the
/// box holds a pole or an axis there is no such bound, and the whole face's extent stands for it.
///
/// `pay` is asked before each block of spans, whatever is found on them, and before each enclosure.
fn moved_loss(
    c: &OnChart,
    n: &NurbsCurve<3>,
    (a, b): (f64, f64),
    extent: Vec2,
    mut pay: impl FnMut(u64) -> Result<(), Fail>,
) -> Result<(f64, bool), Fail> {
    let (shift, p) = (c.shift(), n.degree());
    let off = 2.0 * (rounded(a, b) * shift.stretch() + U * shift.by().abs());
    let first = span_at(n, shift.unapply(a) - off);
    let last = span_at(n, shift.unapply(b) + off);
    let plane = matches!(c.chart().kind(), ChartKind::Plane);
    let frame = c.chart().frame();
    let axes = [frame.x(), frame.y()].map(|a| [a.x, a.y, a.z]);
    let block = (POINTS_A_BLOCK / (p + 1)).max(1);
    let (mut sum, mut fine) = (0.0, true);
    let mut from = first;
    while from <= last {
        let to = last.min(from + (block - 1));
        pay_points((to - from + 1).saturating_mul(p + 1), &mut pay)?;
        for s in from..=to {
            let l = if plane {
                loss(n, s, off, |p, q| {
                    let [du, dv] = axes.map(|a| along(p, q, a));
                    larger(of(du, extent.x), of(dv, extent.y))
                })
            } else {
                loss(n, s, off, |p, q| length(p, q, 1.0))
            };
            let Some(mut l) = l else { continue };
            if !plane && l.run > 0.0 {
                pay(ENCLOSURE_WORK)?;
                let run = l.run * stretched(c, n, s, (a, b), extent);
                l.run = if run.is_finite() { run } else { 1.0 };
            }
            sum += lost(l.part, l.run);
            fine &= l.fine;
        }
        from = to + 1;
    }
    Ok((sum, fine))
}

/// The most the chart of `c` stretches a step of the curve's, in parts of `extent`, over the box of
/// the points of the span `s` of `n`; not finite where the box holds a pole or an axis.
fn stretched(c: &OnChart, n: &NurbsCurve<3>, s: usize, (a, b): (f64, f64), extent: Vec2) -> f64 {
    let own = n.points().get(s.saturating_sub(n.degree())..=s);
    let Some((&first, rest)) = own.and_then(<[_]>::split_first) else {
        return f64::INFINITY;
    };
    let [x, y, z] = rest
        .iter()
        .fold(first.map(Ivl::from), |[x, y, z], &[i, j, k]| {
            [
                x.hull(Ivl::from(i)),
                y.hull(Ivl::from(j)),
                z.hull(Ivl::from(k)),
            ]
        });
    let point = Point3::new(x, y, z);
    let one = |on: bool| Ivl::from(if on { 1.0 } else { 0.0 });
    let (mut du, mut dv) = (0.0, 0.0);
    for axis in 0..3 {
        let e = Vec3::new(one(axis == 0), one(axis == 1), one(axis == 2));
        let [d] = c
            .jet_through::<Ivl, 1>(Ivl::new(a, b), Approach::Above, |_| CurveJet {
                point,
                d: [e],
            })
            .d;
        du += d.x.mag() * d.x.mag();
        dv += d.y.mag() * d.y.mag();
    }
    // the chart's jet is along the moved parameter: the step is as many times longer there
    let k = c.shift().stretch();
    let (u, v) = (of(du.sqrt() / k, extent.x), of(dv.sqrt() / k, extent.y));
    if u.is_nan() || v.is_nan() {
        return f64::INFINITY;
    }
    larger(u, v)
}

/// The most that the step from `p` to `q` can run along `axis`, its roundings with it; no step runs nowhere.
fn along(p: [f64; 3], q: [f64; 3], axis: [f64; 3]) -> f64 {
    if p == q {
        return 0.0;
    }
    let ([a, b, c], [d, e, f], [x, y, z]) = (p, q, axis);
    let step = |from: f64, to: f64, k: f64| (Ivl::from(to) - Ivl::from(from)) * Ivl::from(k);
    (step(a, d, x) + step(b, e, y) + step(c, f, z)).mag()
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

/// A piece read as it is and what it may lose: stated but where that is within its share and the
/// rule states it.
const fn within<C>(lost: f64, fine: bool) -> Reading<C> {
    Reading::AsIs(if fine { 0.0 } else { lost })
}

/// Pays for the look at each of `pieces` pieces of a spline of degree `p`: before the first.
fn pay_looks(p: usize, pieces: usize, meter: &mut Meter<'_>) -> Result<(), Fail> {
    pay_points(pieces.saturating_mul(p + 1), |work| {
        meter.charge_aside(work)
    })
}

/// Pays for a look at `points` control points.
fn pay_points(points: usize, pay: impl FnOnce(u64) -> Result<(), Fail>) -> Result<(), Fail> {
    pay(points.div_ceil(POINTS_PER_UNIT) as u64)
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
                let pay = |work| meter.charge_aside(work);
                let (lost, fine) = moved_loss(c, n, (a, b), extent, pay)?;
                return Ok(within(lost, fine && lost <= share));
            }
            let l = loss(n, span_at(n, a), rounded(a, b), |_, _| 0.0);
            let (part, fine) = l.map_or((0.0, true), |l| (l.part, l.fine));
            if part <= share {
                return Ok(within(part, fine));
            }
            meter.charge_aside(ENCLOSURE_WORK)?;
            let [d] = c.enclose_jet_over(a, b).d;
            let far = |x: Ivl| larger(x.lo.abs(), x.hi.abs()) * (b - a);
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

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
mod tests {
    use std::sync::Arc;

    use scx_curve::Chart;
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_nurbs::KnotVector;

    use super::*;

    const E: f64 = f64::EPSILON;
    /// Two neighbouring floats of the moved parameter.
    const PIECE: (f64, f64) = (1.0, 1.0 + E);

    /// The spline of degree 3 over `[0, long]` with these points, its parameter moved by 1.
    fn moved(kind: ChartKind, long: f64, inner: &[f64], points: Vec<[f64; 3]>) -> OnChart {
        moved_in(Frame::WORLD, kind, long, inner, points)
    }

    /// [`moved`] on a chart in `frame`.
    fn moved_in(
        frame: Frame,
        kind: ChartKind,
        long: f64,
        inner: &[f64],
        points: Vec<[f64; 3]>,
    ) -> OnChart {
        let knots = [&[0.0; 4][..], inner, &[long; 4]].concat();
        let n = NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap();
        let chart = Chart::new(frame, Sense::Forward, kind).unwrap();
        let curve = Curve::Nurbs(Arc::new(n));
        let range = Extent1d::new(0.0, long).unwrap();
        let ends = [0.0, long].map(|t| chart.inverse(curve.point(t)));
        OnChart::new(curve, chart, range, ends)
            .unwrap()
            .reparametrized(ParamShift::try_affine(1.0, 1.0).unwrap())
            .unwrap()
    }

    /// Along `x`, with `count` knots from 2.6 floats of the moved parameter on, a fifth of one in all:
    /// past every float that the piece's ends come back to unrounded.
    fn crowded(count: usize) -> OnChart {
        let inner: Vec<f64> = (0..count)
            .map(|i| (2.6 + 0.2 * i as f64 / count as f64) * E)
            .collect();
        let last = (count + 3) as f64;
        let points = (0..count + 4).map(|i| [i as f64 / last, 0.0, 0.0]);
        moved(ChartKind::Plane, 4.0 * E, &inner, points.collect())
    }

    fn read(c: &OnChart, budget: &mut Budget, stop: &Stop) -> Result<f64, Fail> {
        let c = Curve2::OnChart(Arc::new(c.clone()));
        let ask = (Vec2::new(1.0, 1.0), 1e-12);
        match trim(&c, PIECE, ask, &mut Meter::new(budget, stop))? {
            Reading::AsIs(lost) => Ok(lost),
            Reading::Counted(_) => panic!("a moved chart is not cut"),
        }
    }

    /// Knots past the piece that a place's rounding comes to are each looked at and paid for, though
    /// all are one float of the moved parameter (t2 1388T: 5 units for 9,999 spans).
    #[test]
    fn every_span_looked_at_on_a_moved_chart_is_paid() {
        let (c, none) = (crowded(10_000), crowded(0));
        let stop = Stop::new();
        let mut all = Budget::unlimited();
        assert!(read(&c, &mut all, &stop).unwrap() > 0.0);
        // four points a span
        assert!(all.used() >= 10_000 * 4 / 16, "{}", all.used());
        let mut empty = Budget::unlimited();
        assert!(read(&none, &mut empty, &stop).unwrap() > 0.0);
        assert!(empty.used() <= 2, "{}", empty.used());
        for limit in (0..all.used()).step_by(97).chain([all.used() - 1]) {
            let r = read(&c, &mut Budget::new(limit), &stop);
            assert!(matches!(r, Err(Fail::Exhausted(_))), "{limit}: {r:?}");
        }
        read(&c, &mut Budget::new(all.used()), &stop).unwrap();
    }

    /// A stop set while the knots are walked is heard at the next block.
    #[test]
    fn a_late_stop_ends_the_walk() {
        let c = crowded(10_000);
        let Curve::Nurbs(n) = c.curve() else {
            panic!("a spline");
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut meter = Meter::new(&mut budget, &stop);
        let mut asked = 0;
        let r = moved_loss(&c, n, PIECE, Vec2::new(1.0, 1.0), |work| {
            assert!(work <= (POINTS_A_BLOCK / POINTS_PER_UNIT) as u64);
            asked += 1;
            if asked == 3 {
                stop.set();
            }
            meter.charge_aside(work)
        });
        assert!(matches!(r, Err(Fail::Cancelled)), "{r:?}");
        assert_eq!(asked, 3);
    }

    /// Between two floats the curve goes the whole way, and stands still at every place that is read
    /// (t2 1388T: a loss of 0). On a plane, on a cylinder, and across a cylinder's axis.
    #[test]
    fn a_curve_that_stands_still_where_it_is_read_is_not_lost() {
        let turned = ChartKind::Cylinder {
            radius: Length::from_mm(1.0),
        };
        for (kind, from, to) in [
            (ChartKind::Plane, [0.0, 0.0, 0.0], [1.0, 0.0, 0.0]),
            (turned, [1.0, 0.0, 0.0], [1.0, 0.0, 1.0]),
            (turned, [1.0, 0.0, 0.0], [0.5, 1.0, 0.0]),
            (turned, [1.0, 0.5, 0.0], [-1.0, 0.5, 0.0]),
        ] {
            let c = moved(kind, E, &[], vec![from, from, to, to]);
            let lost = read(&c, &mut Budget::unlimited(), &Stop::new()).unwrap();
            assert!((1.0..100.0).contains(&lost), "{from:?} to {to:?}: {lost}");
        }
    }

    /// Far from a plane's origin the images of two points round to one, and the run between them is
    /// still counted (t2 1389X: a loss of 0 for a run of 2e-5): six times the run, `2 p` of it, along
    /// the axis it runs on, in a plane along the world's axes and in turned ones.
    #[test]
    fn a_short_run_far_from_a_plane_s_origin_is_not_lost() {
        let far = -274_877_906_944.0;
        let turned = |x: [f64; 3], z: [f64; 3]| {
            let v = |[a, b, c]: [f64; 3]| Vec3::new(a, b, c);
            Frame::new(Point3::new(far, 0.0, 0.0), v(z), v(x)).unwrap()
        };
        for frame in [
            turned([1.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
            turned([2.0, 2.0, -1.0], [2.0, -1.0, 2.0]),
            turned([0.6, 0.8, 0.0], [0.0, 0.0, -1.0]),
        ] {
            for axis in [frame.x(), frame.y()] {
                for run in [1e-9, 2e-5, 4e-5, 1.0] {
                    let to = [axis.x * run, axis.y * run, axis.z * run];
                    let points = vec![[0.0; 3], [0.0; 3], to, to];
                    let c = moved_in(frame, ChartKind::Plane, E, &[], points);
                    let lost = read(&c, &mut Budget::unlimited(), &Stop::new()).unwrap();
                    assert!(
                        (lost - 6.0 * run).abs() <= 1e-12 * run,
                        "{axis:?} {run}: {lost}"
                    );
                }
            }
        }
    }

    /// A span that a piece's end reaches only by its rounding is counted by the part reached: next to
    /// nothing of a long one, and a short one whole.
    #[test]
    fn a_span_reached_at_an_end_is_counted_by_its_part() {
        let still = [0.0; 3];
        let on = [1.0, 0.0, 0.0];
        // flat over the first unit, all of the way after it
        let after = |inner: f64, long: f64| {
            let points = vec![still, still, still, still, on, on, on];
            moved(ChartKind::Plane, long, &[inner; 3], points)
        };
        let piece = |c: &OnChart, end: f64| {
            let Curve::Nurbs(n) = c.curve() else {
                panic!("a spline");
            };
            let ask = Vec2::new(1.0, 1.0);
            moved_loss(c, n, (1.0, end), ask, |_| Ok(())).unwrap().0
        };
        let long = piece(&after(1.0, 2.0), 2.0);
        assert!(long > 0.0 && long < 1e-13, "{long}");
        let short = piece(&after(1.0, 1.0 + E), 2.0);
        assert!(short >= 1.0, "{short}");
        assert_eq!(piece(&after(1.0, 2.0), 1.5), 0.0);
    }
}
