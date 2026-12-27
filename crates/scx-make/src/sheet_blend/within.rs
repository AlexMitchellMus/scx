// Written for solidcorex. Apache-2.0.
//! The way of an edge in its face's parameters, also where its pcurve is at rest.

use scx_curve::{Curve2, bezier_controls};
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::{Approach, NurbsCurve};
use scx_surface::Surface;

use super::frames::PART;

/// The way `curve`, a pcurve on `surface`, runs at `t` (its point `uv`) in rising parameters, read
/// on the span on the side `inside` of `t`: its derivative, however short, or where that is none
/// (a curve at rest at its end) the first higher term that is some ([`way_of`]). None (zero)
/// where rounding leaves it open.
pub(super) fn way(
    curve: &Curve2,
    t: f64,
    inside: Approach,
    surface: &Surface,
    uv: Point2,
) -> [f64; 2] {
    let Curve2::Nurbs(nurbs) = curve else {
        return curve.jet::<1>(t, inside).d[0].to_array();
    };
    let first = surface.jet::<1>(uv, [Approach::Above; 2]);
    let speed = [(1, 0), (0, 1)].map(|(i, k)| first.get(i, k).map_or(0.0, Vec3::length));
    way_of(nurbs, t, inside, speed).unwrap_or([0.0; 2])
}

/// A homogeneous point about a fixed one, enclosed.
type Control = ([Ivl; 2], Ivl);

/// [`way`] of a NURBS curve, `speed` the lengths of the surface's derivatives: the first term of
/// its displacement from its point at `t` that is not zero.
///
/// With `H / w` the curve on that span, its displacement is `H(t + h) w(t) - H(t) w(t + h)` over
/// two weights of one sign, so the first term of that polynomial gives the way whatever the
/// weights are: the derivatives of the quotient mix the weights' own changes into it. The terms
/// are read from the stored numerators, each coordinate enclosed with its cancellation:
///
/// - a term some coordinate of which is not zero is the way, however short beside the later
///   ones. A coordinate of it that may be zero is taken as zero;
/// - a term both coordinates of which may be zero is passed over.
///
/// What was taken as zero has to be under [`PART`] of the way, as lengths in space (neither
/// parameter's scale has a say). `None` where it is not, and for a curve that stands still.
fn way_of(curve: &NurbsCurve<2>, t: f64, inside: Approach, speed: [f64; 2]) -> Option<[f64; 2]> {
    let span = curve.knot_vector().span(t, inside).ok()?;
    let (&a, &b) = (curve.knots().get(span)?, curve.knots().get(span + 1)?);
    let near = if inside == Approach::Above {
        span.checked_sub(curve.degree())?
    } else {
        span
    };
    let mut points = bezier_controls(curve, span, *curve.points().get(near)?)?;
    // the span's part from `t` to its further end, from `t` on
    let onward = t - a <= b - t;
    if !onward {
        points.reverse();
    }
    let from = Ivl::from(if onward { a } else { b });
    let part = (Ivl::from(t.clamp(a, b)) - from) / (Ivl::from(if onward { b } else { a }) - from);
    if part.hi > 0.0 {
        points = beyond(points, part);
    }
    let &(p0, w0) = points.first()?;
    if w0.lo <= 0.0 && w0.hi >= 0.0 {
        return None;
    }
    let degree = points.len() - 1;
    let (mut passed, mut choose) = (0.0, 1.0);
    for order in 1..=degree {
        // the differences of this order: the first, as often as `order` can be chosen of the
        // degree, is the term over the part
        #[allow(clippy::cast_precision_loss)] // small counts
        let grows = (degree + 1 - order) as f64 / order as f64;
        choose *= grows;
        points = points
            .iter()
            .zip(points.iter().skip(1))
            .map(|(&(p, w), &(q, v))| ([q[0] - p[0], q[1] - p[1]], v - w))
            .collect();
        let &(p, w) = points.first()?;
        let term = [p[0] - p0[0] * w / w0, p[1] - p0[1] * w / w0];
        let open = term.map(|x| x.lo <= 0.0 && x.hi >= 0.0);
        let size = |of: bool| {
            let length = |i: usize| {
                let some = open.get(i) == Some(&of);
                let x = term.get(i).map_or(0.0, |x| x.mag());
                if some {
                    x * speed.get(i).copied().unwrap_or(0.0)
                } else {
                    0.0
                }
            };
            fmath::hypot(length(0), length(1))
        };
        passed = f64::max(passed, size(true) * choose);
        if open == [true; 2] {
            continue;
        }
        if passed > PART * size(false) * choose {
            return None;
        }
        // to rising parameters: back from `t` the even terms run against the parameter
        let odd = order % 2 == 1;
        let back = if odd {
            !onward
        } else {
            inside == Approach::Below
        };
        let sign = if back { -1.0 } else { 1.0 };
        let [x, y] = [0, 1].map(|i| match (open.get(i), term.get(i)) {
            (Some(false), Some(x)) => sign * x.mid(),
            _ => 0.0,
        });
        return Some([x, y]);
    }
    None
}

/// The Bezier points of a piece past `part` of it, from there on (de Casteljau).
fn beyond(mut points: Vec<Control>, part: Ivl) -> Vec<Control> {
    let rest = Ivl::from(1.0) - part;
    for last in (1..points.len()).rev() {
        for i in 0..last {
            if let Some(&[(p, w), (q, v)]) = points.get(i..i + 2)
                && let Some(x) = points.get_mut(i)
            {
                let on = |a: Ivl, b: Ivl| a * rest + b * part;
                *x = ([on(p[0], q[0]), on(p[1], q[1])], on(w, v));
            }
        }
    }
    points
}

#[cfg(test)]
mod tests;
