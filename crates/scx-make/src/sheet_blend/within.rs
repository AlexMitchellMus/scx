// Written for solidcorex. Apache-2.0.
//! The way of an edge in its face's parameters, also where its pcurve is at rest.

use scx_curve::Curve2;
use scx_num::fmath;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::frames::PART;

/// The way `curve`, a pcurve on `surface`, runs at `t` (its point `uv`) in rising parameters, read
/// on the span on the side `inside` of `t`: its derivative, or where that is none (a curve at rest
/// at its end) the first higher term that is some.
///
/// The terms are those of the curve's Taylor series over that span, compared as lengths in space:
/// one under [`PART`] of the longest is rounding. So neither a parameter's scale, their order nor
/// the length of the span's neighbours has a say. A curve at rest to the third order has no way.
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
    let knots = nurbs.knot_vector();
    let over = knots
        .span(t, inside)
        .ok()
        .and_then(|i| Some(knots.knots().get(i + 1)? - knots.knots().get(i)?))
        .unwrap_or(1.0);
    first_term(
        curve.jet::<3>(t, inside).d.map(Vec2::to_array),
        inside,
        over,
        speed,
    )
}

/// The first of a curve's derivatives `d` that is some over a span `over` long, turned to rising
/// parameters, `speed` the lengths of the surface's derivatives ([`way`]).
fn first_term(d: [[f64; 2]; 3], inside: Approach, over: f64, speed: [f64; 2]) -> [f64; 2] {
    // back from `t` the even terms run against the parameter
    let back = match inside {
        Approach::Above => 1.0,
        Approach::Below => -1.0,
    };
    let [one, two, three] = d;
    let terms = [
        one,
        two.map(|x| x * (back * over / 2.0)),
        three.map(|x| x * (over * over / 6.0)),
    ];
    let length = |t: &[f64; 2]| fmath::hypot(t[0] * speed[0], t[1] * speed[1]);
    let least = PART * terms.iter().map(length).fold(0.0, f64::max);
    terms.into_iter().find(|t| length(t) > least).unwrap_or(one)
}

#[cfg(test)]
mod tests;
