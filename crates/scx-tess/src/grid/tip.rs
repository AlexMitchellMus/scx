// Written for solidcorex. Apache-2.0.
//! Turning at a pole where the section opens quadratically (#700).
//!
//! Write u across the pole and v along it. At a clamped point row `S_v` is zero.
//! If the next row is also a point or lies on one line through the tip,
//! `S_u` there runs along that line, even with unequal weights. Its v derivative
//! is parallel to it. Thus `n = S_u × S_v` and `n_u` both vanish on the side.
//! With t the signed distance in parameter from that side,
//!
//!   `2 n / t² = 2 ∫₀¹ (1 − s) n_uu(s t, v) ds`.
//!
//! This vector has the same direction as n on either end. Its enclosure is
//! `n_uu` on the box grown to the side. Its u derivative lies in `n_uuu / 3`
//! (the extra factor s in the integral), its v derivative in `n_uuv`. As for
//! [`super::pole_turn`], a box that cannot exclude zero has no such bound.

use std::sync::Arc;

use scx_num::eft::two_prod;

use super::{About, Ivl, NurbsSurface, ParamAxis, Point2, cross, hypot, norm, sqrt};

type Vector = [Ivl; 3];

fn sum<const N: usize>(terms: [(f64, Vector); N]) -> Vector {
    let mut total = [Ivl::from(0.0); 3];
    for (k, v) in terms {
        for (sum, component) in total.iter_mut().zip(v) {
            *sum = *sum + component.times_point(k);
        }
    }
    total
}

/// A clamped point row and the point row next to it on the face's own net.
/// A circular section stores H = fl(w P). Reading H / w can put one column
/// a rounding off the row, even when the maker wrote just one point P.
/// The error surface E has the same weights and numerators w P - H in
/// those two rows, zero elsewhere. S + E has two point rows *exactly*.
/// Its gap is at most the largest control error divided by its weight,
/// by convexity. The grid charges the gap and we enclose the derivatives
/// of E too: a position bound alone gives no bound on a normal at a pole.
#[derive(Clone, Debug, PartialEq)]
pub(super) struct Tip {
    span: (f64, f64),
    error: Option<Arc<NurbsSurface<3>>>,
    pub(super) gap: f64,
}

impl Tip {
    pub(super) fn of(net: &NurbsSurface<3>, at: f64) -> Option<Self> {
        let kv = net.knot_vector(ParamAxis::U);
        let last = net.points().nrows() - 1;
        if kv.degree() < 2 {
            return None;
        }
        let (rows, span) = if at == net.domain().max().x {
            ([last, last - 1], (*kv.knots().get(last)?, at))
        } else if at == net.domain().min().x {
            ([0, 1], (at, *kv.knots().get(kv.degree() + 1)?))
        } else {
            return None;
        };
        let mut gap = 0.0_f64;
        let homogeneous = net.weighted_points().unwrap_or_else(|| net.points());
        let mut errors = net.points().map(|_| [0.0; 3]);
        for i in rows {
            let first = *net.points().get(i, 0)?;
            for (j, error) in errors.row_mut(i)?.iter_mut().enumerate() {
                let w = match net.weights() {
                    Some(weights) => *weights.get(i, j)?,
                    None => 1.0,
                };
                let h = homogeneous.get(i, j)?;
                for ((e, x), &stored) in error.iter_mut().zip(first).zip(h) {
                    let (product, residual) = two_prod(x, w);
                    // Same exact-product range as NurbsSurface::rows_rounding.
                    if product != stored || (x != 0.0 && !(1e-280..=1e280).contains(&product.abs()))
                    {
                        return None;
                    }
                    *e = residual;
                }
                if *error != [0.0; 3] {
                    let distance = scx_num::interval::norm3_upper(*error);
                    gap = gap.max((Ivl::from(distance) / Ivl::from(w)).hi);
                }
            }
        }
        let error = if gap > 0.0 {
            Some(Arc::new(
                NurbsSurface::from_homogeneous(
                    kv.clone(),
                    net.knot_vector(ParamAxis::V).clone(),
                    errors,
                    net.weights()?.clone(),
                )
                .ok()?,
            ))
        } else {
            None
        };
        Some(Self { span, error, gap })
    }

    /// Only integrate within the first span. Across a knot a jump in
    /// derivatives would be missing from the integral.
    pub(super) fn turn(
        &self,
        net: &NurbsSurface<3>,
        lo: Point2,
        hi: Point2,
        scale: (f64, f64),
    ) -> Option<(f64, [f64; 2], f64)> {
        if lo.x < self.span.0 || hi.x > self.span.1 {
            return None;
        }
        let uv = [Ivl::new(lo.x, hi.x), Ivl::new(lo.y, hi.y)];
        let mut jet = net.partials_over::<4>(uv, 0, About::Middle).ok()?;
        if let Some(error) = &self.error {
            for ((i, j), e) in error.partials_over::<4>(uv, 0, About::Middle).ok()?.iter() {
                for (value, add) in jet.get_mut(i, j)?.iter_mut().zip(e) {
                    *value = *value + add;
                }
            }
        }
        let d = |i, j| jet.get(i, j);
        let (u, v) = (d(1, 0)?, d(0, 1)?);
        let (uu, uv, vv) = (d(2, 0)?, d(1, 1)?, d(0, 2)?);
        let (uuu, uuv, uvv) = (d(3, 0)?, d(2, 1)?, d(1, 2)?);
        let n2 = sum([
            (1.0, cross(uuu, v)),
            (2.0, cross(uu, uv)),
            (1.0, cross(u, uuv)),
        ]);
        let least = sqrt(n2.iter().map(|x| x.mig() * x.mig()).sum());
        if least <= 0.0 || !least.is_finite() {
            return None;
        }
        let n3 = sum([
            (1.0, cross(d(4, 0)?, v)),
            (3.0, cross(uuu, uv)),
            (3.0, cross(uu, uuv)),
            (1.0, cross(u, d(3, 1)?)),
        ]);
        let n2v = sum([
            (1.0, cross(d(3, 1)?, v)),
            (1.0, cross(uuu, vv)),
            (1.0, cross(uuv, uv)),
            (2.0, cross(uu, uvv)),
            (1.0, cross(u, d(2, 2)?)),
        ]);
        let up = (1.0 + 16.0 * f64::EPSILON) / least;
        let rates = [norm(n3) * up / 3.0 / scale.0, norm(n2v) * up / scale.1];
        let rate = hypot(rates[0], rates[1]);
        rate.is_finite().then_some((rate, rates, 0.0))
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    /// One product of 100 and a circular weight divides back to 100 minus one
    /// ulp. A real width below the snap zone in either row must still fail.
    #[test]
    fn rounded_products_are_not_a_license_to_close_a_narrow_section() {
        let w = core::f64::consts::FRAC_1_SQRT_2.next_down();
        for (end, beside) in [(0.0, 0.0), (1e-12, 0.0), (0.0, 1e-12)] {
            let mut points = Vec::new();
            for (x, r) in [(0.0, 1.0), (100.0 / 3.0, 1.0)] {
                points.extend([[x, r, 0.0], [x * w, 0.0, 0.0], [x, 0.0, r]]);
            }
            for (x, gap) in [(200.0 / 3.0, beside), (100.0, end)] {
                points.extend([[x, 0.0, 0.0], [x * w, gap, 0.0], [x, 0.0, 0.0]]);
            }
            let net = NurbsSurface::from_homogeneous(
                KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
                KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
                Net::new(4, 3, points).unwrap(),
                Net::new(4, 3, [1.0, w, 1.0].repeat(4)).unwrap(),
            )
            .unwrap();
            let (lo, hi) = (Point2::new(0.0, 0.0), Point2::new(1.0, 1.0));
            assert!(super::super::poles_of(&net, lo, hi).is_empty());
            let snapped = super::super::snap_poles(&net, lo, hi, 1e-5).unwrap();
            assert_eq!(super::super::poles_of(&snapped, lo, hi).len(), 1);
            let tip = Tip::of(&net, 1.0);
            if end != 0.0 || beside != 0.0 {
                assert!(tip.is_none());
                continue;
            }
            let tip = tip.unwrap();
            assert!(tip.gap > 0.0 && tip.gap < 1e-12);
            assert_eq!(net.weighted_points(), snapped.weighted_points());
            let a = Point2::new(0.99, 0.0);
            let b = Point2::new(1.0, 0.01);
            let (_, [_, along], _) = tip.turn(&snapped, a, b, (100.0, 1.0)).unwrap();
            assert!(along >= 2.0 * w);
        }
    }

    /// S = (3u, r v, r v²), a flat tip at u = 0. At v = 0 the limiting
    /// normal is parallel to (0, −2v, 1) to first order, so its turn rate
    /// there is 2. A second zero inside the span must still defeat the bound.
    #[test]
    fn a_quadratic_tip_has_a_turn_bound_but_an_interior_pinch_does_not() {
        let net = |third| {
            let points = [0.0, 0.0, third, 3.0]
                .into_iter()
                .enumerate()
                .flat_map(|(i, r)| {
                    let x = i as f64;
                    [[x, 0.0, 0.0], [x, 0.5 * r, 0.0], [x, r, r]]
                })
                .collect();
            NurbsSurface::new(
                KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
                KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
                Net::new(4, 3, points).unwrap(),
                None,
            )
            .unwrap()
        };
        let rates = |net: &NurbsSurface<3>, hi| {
            Tip::of(net, 0.0).unwrap().turn(
                net,
                Point2::new(0.0, 0.0),
                Point2::new(hi, 0.0625),
                (3.0, 1.0),
            )
        };
        let (_, [_, along], _) = rates(&net(1.0), 0.0625).unwrap();
        assert!(along >= 2.0);
        assert!(rates(&net(-1.0), 0.75).is_none());
    }
}
