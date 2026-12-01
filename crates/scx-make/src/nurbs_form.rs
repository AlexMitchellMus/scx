// Written for solidcorex. Apache-2.0.
//! The exact NURBS form of a curve over an interval, shared by the constructors that build
//! NURBS surfaces from given curves (`ruled`, `coons`, `n_sided`).

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve, NurbsError};

/// Why a curve has no exact NURBS form here.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum FormFault {
    /// The form's knots or points were refused.
    Nurbs(NurbsError),
    /// A parabola or another kind with no exact form here.
    Unsupported,
    /// The interval is not inside a NURBS curve's domain.
    Interval,
    /// The constructor's own fault.
    Defect(&'static str),
}

/// The exact NURBS form of `curve` over `interval`, on the curve's own parameter at the
/// ends: a line's degree-1 form, a circle's or an ellipse's rational quadratic arcs (at most
/// a quarter turn each, end weights 1), a hyperbola's (at most 2 of its parameter each), a
/// NURBS curve restricted. Other kinds are
/// [`FormFault::Unsupported`].
pub(crate) fn exact_form(curve: &Curve, interval: Extent1d) -> Result<NurbsCurve<3>, FormFault> {
    let (t0, t1) = (interval.min(), interval.max());
    match curve {
        Curve::Line(_) => {
            let (p, q) = (curve.point(t0), curve.point(t1));
            let k = KnotVector::new(1, vec![t0, t0, t1, t1]).map_err(FormFault::Nurbs)?;
            NurbsCurve::new(k, vec![p.to_array(), q.to_array()], None).map_err(FormFault::Nurbs)
        }
        Curve::Circle(_) => arcs(curve, interval, CIRCULAR, |pa, pb, a, _, w| {
            let ta = curve
                .jet::<1>(a, Approach::Above)
                .d
                .first()
                .and_then(|d| Vec3::from(d.to_array()).normalized())
                .ok_or(FormFault::Defect("an arc's tangent"))?;
            Ok(pa + Vec3::from(ta) * (pa.distance(pb) / (2.0 * w)))
        }),
        // An ellipse on its angle is the affine image of a circle on its angle, and NURBS
        // forms are affine invariant: the circle's arcs mapped, the same knots and weights,
        // each middle point the image of the circle's, `c + (E(m) - c) / w` at the middle
        // angle `m` (where the end tangents meet).
        Curve::Ellipse(e) => {
            let c = e.frame().origin();
            arcs(curve, interval, CIRCULAR, |_, _, a, b, w| {
                Ok(c + (curve.point(0.5 * (a + b)) - c) / w)
            })
        }
        // A hyperbola's branch on its parameter is the affine image of `(cosh t, sinh t)`,
        // whose arc over `[-h, h]` is the rational quadratic with middle point `(1 / cosh h,
        // 0)` and middle weight `cosh h` (its tangents meet there; the arc's middle point
        // `(P0 + 2 w P1 + P2) / (2 + 2 w)` is `(1, 0)`); a hyperbolic turn and the affine map
        // carry that to each arc: middle point `c + (H(m) - c) / w` at the middle parameter.
        Curve::Hyperbola(h) => {
            let c = h.frame().origin();
            arcs(curve, interval, HYPERBOLIC, |_, _, a, b, w| {
                Ok(c + (curve.point(0.5 * (a + b)) - c) / w)
            })
        }
        Curve::Nurbs(_) => match curve.restrict(interval) {
            Ok(Curve::Nurbs(n)) => Ok(Arc::unwrap_or_clone(n)),
            _ => Err(FormFault::Interval),
        },
        _ => Err(FormFault::Unsupported),
    }
}

/// How a conic's arcs are cut and weighted: the longest arc of its parameter, and the
/// middle weight of an arc from its half sweep.
#[derive(Clone, Copy)]
struct Arcs {
    longest: f64,
    weight: fn(f64) -> f64,
}

/// A circle's or an ellipse's: at most a quarter turn of its angle, weight `cos`.
const CIRCULAR: Arcs = Arcs {
    longest: core::f64::consts::FRAC_PI_2,
    weight: scx_num::fmath::cos,
};

/// A hyperbola's: at most 2 of its parameter, weight `cosh` (at most `cosh 1`).
const HYPERBOLIC: Arcs = Arcs {
    longest: 2.0,
    weight: scx_num::fmath::cosh,
};

/// The rational quadratic arcs of a conic over `interval`, each at most `cut.longest` of its
/// parameter, end weights 1 and middle weights `cut.weight` of the half sweep; `middle`
/// gives an arc's middle point from its end points, its end parameters and that weight.
fn arcs(
    curve: &Curve,
    interval: Extent1d,
    cut: Arcs,
    middle: impl Fn(Point3, Point3, f64, f64, f64) -> Result<Point3, FormFault>,
) -> Result<NurbsCurve<3>, FormFault> {
    let (t0, t1) = (interval.min(), interval.max());
    let span = t1 - t0;
    let pieces = ((span / cut.longest).ceil() as usize).max(1);
    let at = |k: usize| t0 + span * (k as f64 / pieces as f64);
    let w = (cut.weight)(0.5 * span / pieces as f64);
    let mut knots = vec![t0, t0, t0];
    let mut points = vec![curve.point(t0).to_array()];
    let mut weights = vec![1.0];
    for k in 0..pieces {
        let (a, b) = (at(k), at(k + 1));
        let (pa, pb) = (curve.point(a), curve.point(b));
        points.push(middle(pa, pb, a, b, w)?.to_array());
        weights.push(w);
        points.push(pb.to_array());
        weights.push(1.0);
        if k + 1 < pieces {
            knots.extend([b, b]);
        }
    }
    knots.extend([t1, t1, t1]);
    let k = KnotVector::new(2, knots).map_err(FormFault::Nurbs)?;
    NurbsCurve::new(k, points, Some(weights)).map_err(FormFault::Nurbs)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use scx_curve::Hyperbola;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;

    use super::*;

    /// A hyperbola's form over a span cut into arcs lies on the branch: every station of the
    /// form is within rounding of `(x / a)^2 - (y / b)^2 = 1` with `x > 0`, and its ends are
    /// the branch's at the interval's ends.
    #[test]
    fn a_hyperbola_s_form_lies_on_its_branch() {
        let frame = Frame::new(
            Point3::new(1.0, -2.0, 3.0),
            Vec3::new(0.3, 0.4, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let (a, b) = (2.0, 0.5);
        let h = Hyperbola::new(
            frame,
            Length::from_mm(a),
            Length::from_mm(b),
            Sense::Forward,
        )
        .unwrap();
        let curve = Curve::Hyperbola(h);
        for (t0, t1) in [(-0.4, 0.9), (-2.5, 3.0)] {
            let over = Extent1d::new(t0, t1).unwrap();
            let form = exact_form(&curve, over).unwrap();
            let at = |u: f64| {
                let [x, y, z] = form.point(u, Approach::Above).unwrap();
                Point3::new(x, y, z)
            };
            // the form's knots run on the curve's parameter at the ends
            let (k0, k1) = (t0, t1);
            for (k, t) in [(k0, t0), (k1, t1)] {
                let p = at(k);
                assert!(p.distance(curve.point(t)) <= 1e-12, "end {t}");
            }
            for i in 0..=64 {
                let u = k0 + (k1 - k0) * f64::from(i) / 64.0;
                let p = at(u) - frame.origin();
                let (x, y) = (p.dot(frame.x().as_vec()), p.dot(frame.y().as_vec()));
                assert!(
                    p.dot(frame.z().as_vec()).abs() <= 1e-12,
                    "off the plane at {u}"
                );
                let (xa, yb) = (x / a, y / b);
                let g = xa * xa - yb * yb - 1.0;
                assert!(x > 0.0 && g.abs() <= 1e-12, "{g} at {u} over [{t0}, {t1}]");
            }
        }
    }
}
