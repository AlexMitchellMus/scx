// Written for solidcorex. Apache-2.0.
//! The way of an edge in its face's parameters, also where its pcurve is at rest.

use scx_curve::Curve2;
use scx_num::interval::Ivl;
use scx_num::rational::Rational;
use scx_num::vector2d::Point2;
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

use crate::EndOrder;

use super::error::{SheetBlendError, SheetBlendRefusal, refused};

/// The way `curve`, a pcurve on `surface`, runs at `t` (its point `uv`) in rising parameters, read
/// on the span on the side `inside` of `t`: its derivative, however short, or where that is zero
/// (a curve at rest at its end) the first higher term that is not ([`way_of`]).
///
/// # Errors
///
/// As [`told`].
pub(super) fn way(
    curve: &Curve2,
    t: f64,
    inside: Approach,
    surface: &Surface,
    uv: Point2,
    order: EndOrder,
) -> Result<[f64; 2], SheetBlendError> {
    let way = match curve {
        Curve2::Nurbs(nurbs) => way_of(nurbs, t, inside),
        _ => Some(curve.jet::<1>(t, inside).d[0].to_array()).filter(|d| *d != [0.0; 2]),
    };
    told(way, surface, uv, order)
}

/// `way`, or where none is known no way, and that only where nothing hangs on it: every term that
/// `order` holds is the same on every side of `uv`.
///
/// # Errors
///
/// [`SheetBlendRefusal::NoWay`] where `uv` lies on a knot of the surface past which it is another
/// in such a term: which side the face is on there is not determined, and none is taken for it.
fn told(
    way: Option<[f64; 2]>,
    surface: &Surface,
    uv: Point2,
    order: EndOrder,
) -> Result<[f64; 2], SheetBlendError> {
    if let Some(way) = way {
        return Ok(way);
    }
    let most = order.conditions() - 1;
    if smooth_by_knots(surface, uv, most) {
        return Ok([0.0; 2]);
    }
    let read = |sides: [Approach; 2]| {
        let j = surface.jet::<3>(uv, sides);
        let orders = (0..=most).flat_map(|i| (0..=most - i).map(move |k| (i, k)));
        orders.map(|(i, k)| j.get(i, k)).collect::<Vec<_>>()
    };
    let (up, down) = (Approach::Above, Approach::Below);
    let above = read([up, up]);
    let same = [[up, down], [down, up], [down, down]]
        .into_iter()
        .all(|sides| read(sides) == above);
    if same {
        Ok([0.0; 2])
    } else {
        Err(refused(SheetBlendRefusal::NoWay))
    }
}

/// Whether the knots of `surface` alone prove its partials up to the order `most` the same on every
/// side of `uv`: across a knot met `m` times a surface of degree `p` has `p - m` of them. The knot
/// is looked for where the surface itself reads `uv`, which along a direction with a period is in
/// its domain. Where its two sides are read at two ends (the period's cut) no one knot tells.
fn smooth_by_knots(surface: &Surface, uv: Point2, most: usize) -> bool {
    let Surface::Nurbs(s) = surface else {
        return false;
    };
    [(ParamAxis::U, uv.x), (ParamAxis::V, uv.y)]
        .into_iter()
        .all(|(axis, at)| {
            let [above, below] =
                [Approach::Above, Approach::Below].map(|side| s.home(axis, at, side).0);
            #[allow(clippy::float_cmp)] // on the knot, as a jet's side is chosen
            let times = s.knots(axis).iter().filter(|k| **k == above).count();
            #[allow(clippy::float_cmp)] // one place, to the bit
            let one = above == below;
            one && (times == 0 || times + most <= s.degree(axis))
        })
}

/// [`way`] of a NURBS curve: the first term of its displacement from its point at `t` that is not
/// zero, however short beside the later ones, as it outweighs them near enough to `t`.
///
/// With `H / w` the curve on that span, its displacement is `H(s) w(t) - H(t) w(s)` over two
/// weights of one sign. The first of that polynomial's Bernstein coefficients from `t` on
/// that is not zero is that term, but for a positive factor. They are read in exact rationals from
/// the curve as stored (its numerators and weights, or its poles where it has no weights), so
/// whether one is zero is not left to rounding. At a clamped end they are the end's control
/// against the next ones in turn, as cross products with the weights. Past the knots the end span
/// goes on, as the curve's point there does.
///
/// `None` for a curve that stands still on the span, a weight of zero at `t`, and numbers past
/// the rationals' size.
fn way_of(curve: &NurbsCurve<2>, t: f64, inside: Approach) -> Option<[f64; 2]> {
    // perf: a derivative no coordinate of which can be zero, proved in intervals, is the first
    // term already
    if !curve.is_rational() {
        let (_, [d]) = curve.jet_over::<Ivl, 1>(Ivl::from(t), inside);
        if d.iter().all(|x| x.lo > 0.0 || x.hi < 0.0) {
            return Some(d.map(Ivl::mid));
        }
    }
    let knots = curve.knots();
    let span = curve.knot_vector().span(t, inside).ok()?;
    let (&a, &b) = (knots.get(span)?, knots.get(span + 1)?);
    // the terms run from `t` to the span's further end; past the knots the end span goes on
    let onward = t - a <= b - t;
    let [near, far] = [t, if onward { b } else { a }].map(|x| Rational::from_f64(x).ok());
    let (near, far) = (near?, far?);
    // de Boor's points with 0, 1, ... of the arguments `t`
    let mut levels = vec![stored(curve, span)?];
    for _ in 0..curve.degree() {
        levels.push(step(levels.last()?, knots, span, &near)?);
    }
    let [x0, y0, w0] = levels.pop()?.pop()?;
    for order in 1..=curve.degree() {
        // the blossom of `order` arguments at the far end and the others at `t`
        let mut at = levels.pop()?;
        for _ in 0..order {
            at = step(&at, knots, span, &far)?;
        }
        let [x, y, w] = at.pop()?;
        let cross = |p: &Rational, p0: &Rational| {
            let c = p.checked_mul(&w0)?.checked_sub(&p0.checked_mul(&w)?)?;
            // as a length in the parameters
            c.checked_div(&w0)?.checked_div(&w0)
        };
        let term = [cross(&x, &x0)?, cross(&y, &y0)?];
        if term.iter().all(Rational::is_zero) {
            continue;
        }
        // to rising parameters: back from `t` the even terms run against the parameter
        let back = if order % 2 == 1 {
            !onward
        } else {
            inside == Approach::Below
        };
        let sign = if back { -1.0 } else { 1.0 };
        return Some(term.map(|c| sign * c.to_f64_approx())).filter(|d| *d != [0.0; 2]);
    }
    None
}

/// A homogeneous point: the two weighted coordinates and the weight.
type Exact = [Rational; 3];

/// The controls of `curve`'s span `span`, as they are stored.
fn stored(curve: &NurbsCurve<2>, span: usize) -> Option<Vec<Exact>> {
    let over = span.checked_sub(curve.degree())?..=span;
    let (points, weights) = match curve.weighted_points().zip(curve.weights()) {
        Some((h, w)) => (h, Some(w)),
        None => (curve.points(), None),
    };
    over.map(|k| {
        let &[x, y] = points.get(k)?;
        let w = weights.map_or(Some(1.0), |w| w.get(k).copied())?;
        let [x, y, w] = [x, y, w].map(|c| Rational::from_f64(c).ok());
        Some([x?, y?, w?])
    })
    .collect()
}

/// One step of de Boor's recurrence at `x` on the points `from` of the span `span`, one fewer
/// each step.
fn step(from: &[Exact], knots: &[f64], span: usize, x: &Rational) -> Option<Vec<Exact>> {
    let knot = |i: usize| Rational::from_f64(*knots.get(i)?).ok();
    let first = (span + 1).checked_sub(from.len())? + 1;
    from.iter()
        .zip(from.iter().skip(1))
        .enumerate()
        .map(|(i, (p, q))| {
            let lo = knot(first + i)?;
            let wide = knot(span + 1 + i)?.checked_sub(&lo)?;
            let part = x.checked_sub(&lo)?.checked_div(&wide)?;
            if part.is_zero() {
                return Some(p.clone());
            }
            let on =
                |p: &Rational, q: &Rational| p.checked_add(&q.checked_sub(p)?.checked_mul(&part)?);
            let ([a, b, c], [d, e, f]) = (p, q);
            Some([on(a, d)?, on(b, e)?, on(c, f)?])
        })
        .collect()
}

#[cfg(test)]
mod tests;
