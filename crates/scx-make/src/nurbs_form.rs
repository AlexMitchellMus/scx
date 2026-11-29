// Written for solidcorex. Apache-2.0.
//! The exact NURBS form of a curve over an interval, shared by the constructors that build
//! NURBS surfaces from given curves (`ruled`, `coons`, `n_sided`).

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Vec3;
use scx_nurbs::{Approach, KnotVector, NurbsCurve, NurbsError};

/// Why a curve has no exact NURBS form here.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum FormFault {
    /// The form's knots or points were refused.
    Nurbs(NurbsError),
    /// An ellipse, a parabola, a hyperbola or another kind with no exact form here.
    Unsupported,
    /// The interval is not inside a NURBS curve's domain.
    Interval,
    /// The constructor's own fault.
    Defect(&'static str),
}

/// The exact NURBS form of `curve` over `interval`, on the curve's own parameter at the
/// ends: a line's degree-1 form, a circle's rational quadratic arcs (at most a quarter turn
/// each, end weights 1), a NURBS curve restricted. Other kinds are
/// [`FormFault::Unsupported`].
pub(crate) fn exact_form(curve: &Curve, interval: Extent1d) -> Result<NurbsCurve<3>, FormFault> {
    let (t0, t1) = (interval.min(), interval.max());
    match curve {
        Curve::Line(_) => {
            let (p, q) = (curve.point(t0), curve.point(t1));
            let k = KnotVector::new(1, vec![t0, t0, t1, t1]).map_err(FormFault::Nurbs)?;
            NurbsCurve::new(k, vec![p.to_array(), q.to_array()], None).map_err(FormFault::Nurbs)
        }
        Curve::Circle(_) => {
            let quarter = core::f64::consts::FRAC_PI_2;
            let span = t1 - t0;
            let pieces = ((span / quarter).ceil() as usize).max(1);
            let at = |k: usize| t0 + span * (k as f64 / pieces as f64);
            let w = scx_num::fmath::cos(0.5 * span / pieces as f64);
            let mut knots = vec![t0, t0, t0];
            let mut points = vec![curve.point(t0).to_array()];
            let mut weights = vec![1.0];
            for k in 0..pieces {
                let (a, b) = (at(k), at(k + 1));
                let (pa, pb) = (curve.point(a), curve.point(b));
                let ta = curve
                    .jet::<1>(a, Approach::Above)
                    .d
                    .first()
                    .and_then(|d| Vec3::from(d.to_array()).normalized())
                    .ok_or(FormFault::Defect("an arc's tangent"))?;
                let m = pa + Vec3::from(ta) * (pa.distance(pb) / (2.0 * w));
                points.push(m.to_array());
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
        Curve::Nurbs(_) => match curve.restrict(interval) {
            Ok(Curve::Nurbs(n)) => Ok(Arc::unwrap_or_clone(n)),
            _ => Err(FormFault::Interval),
        },
        _ => Err(FormFault::Unsupported),
    }
}
