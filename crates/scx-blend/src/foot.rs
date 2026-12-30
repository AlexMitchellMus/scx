// Written for solidcorex. Apache-2.0.
//! A foot read by inversion, its refusals typed (row `PF1555`): the pin's drops answer
//! `None` only where the drop was unsuccessful and pass every other error up (`?`, e.g.
//! `strip_below_resolution`, `trim_at_creases.rs`). scx's inversions find the global foot or
//! fail, so a failure is not "no foot": only [`SurfaceError::Undecided`] (a box nothing
//! proved, which the caller reads as unclean) and [`SurfaceError::NotReached`] are taken as
//! none; the budget and `stop` are themselves, and the rest is [`Unread`], a typed refusal
//! (or defect, as its cause says) of the caller's step.

use core::fmt;

use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Point3;
use scx_surface::SurfaceError;

use crate::flat::{Halt, pay};

/// Whether the edge along `curve` over `interval` passes within `tol` of `q`, by its own nearest point:
/// `None` where that point is not read.
///
/// The nearest point of an open conic's whole curve may lie past the edge, and then neither end need be
/// the edge's nearest: a branch that nearly closes on itself comes back beside `q` between them. Its form
/// over the edge, exact but for rounding, is searched there as a spline is. A foot past an edge of any
/// other kind is the nearer end's, or an ellipse's second one ([`Curve::foot_within_metered`]).
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped. A spline is searched by an index over all
/// its spans, built whole at its first use and kept: a unit a pole is paid, and the stop asked, before
/// the search asks for it, the same whether or not it was built before.
pub(crate) fn near_edge(
    curve: &Curve,
    interval: Extent1d,
    q: Point3,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, Halt> {
    match distance(curve, interval, q, tol, budget, stop) {
        Ok(d) => Ok((!d.is_nan()).then_some(d <= tol)),
        Err(CurveError::Exhausted(x)) => Err(Halt::Exhausted(x)),
        Err(CurveError::Stopped) => Err(Halt::Stopped),
        Err(_) => Ok(None),
    }
}

/// The distance [`near_edge`] compares: the edge's own, or for an open conic one it is no less than and
/// that is over `tol`.
fn distance(
    curve: &Curve,
    interval: Extent1d,
    q: Point3,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, CurveError> {
    index_paid(curve, budget, stop)?;
    let whole = curve.invert_within(q, Some(&interval), budget, stop)?;
    let open = matches!(curve, Curve::Parabola(_) | Curve::Hyperbola(_));
    // the whole curve's nearest point is the edge's, or farther than asked
    if open && !whole.is_inside() && whole.foot().distance <= tol {
        let form = Curve::Nurbs(curve.nurbs_form(interval)?.curve);
        index_paid(&form, budget, stop)?;
        return Ok(form.invert_within(q, None, budget, stop)?.foot().distance);
    }
    if open {
        return Ok(whole.foot().distance);
    }
    Ok(curve
        .foot_within_metered(&interval, q, whole, budget, stop)?
        .distance)
}

/// Pays for the index of a spline's spans before it is asked for ([`near_edge`]).
fn index_paid(curve: &Curve, budget: &mut Budget, stop: &Stop) -> Result<(), CurveError> {
    match curve {
        Curve::Nurbs(n) if n.degree() > 1 => {
            pay(n.points().len() as u64, budget, stop).map_err(|halt| match halt {
                Halt::Exhausted(x) => CurveError::Exhausted(x),
                Halt::Stopped => CurveError::Stopped,
            })
        }
        _ => Ok(()),
    }
}

/// Why an inversion gave no foot, other than the budget or `stop`: its cause.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Unread {
    /// A surface's inversion.
    Surface(SurfaceError),
    /// A curve's inversion.
    Curve(CurveError),
}

impl Unread {
    /// The cause's kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Surface(e) => e.kind(),
            Self::Curve(e) => e.kind(),
        }
    }
}

impl fmt::Display for Unread {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Surface(e) => write!(f, "a foot on a surface was not read: {e}"),
            Self::Curve(e) => write!(f, "a foot on a curve was not read: {e}"),
        }
    }
}

/// An inversion that gave no foot and is not taken as none.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Footless {
    /// The budget ran out.
    Exhausted(Exhausted),
    /// `stop` was set.
    Stopped,
    /// Anything else (module docs).
    Unread(Unread),
}

/// The foot of a surface's inversion: `None` for an undecided or unreached one (module docs).
pub(crate) fn on_surface<T>(r: Result<T, SurfaceError>) -> Result<Option<T>, Footless> {
    match r {
        Ok(v) => Ok(Some(v)),
        Err(SurfaceError::Undecided { .. } | SurfaceError::NotReached { .. }) => Ok(None),
        Err(SurfaceError::Exhausted(x)) => Err(Footless::Exhausted(x)),
        Err(SurfaceError::Stopped) => Err(Footless::Stopped),
        Err(e) => Err(Footless::Unread(Unread::Surface(e))),
    }
}

/// The foot of a curve's inversion: a curve's inversion has no undecided answer, so only the
/// budget and `stop` are not [`Unread`].
pub(crate) fn on_curve<T>(r: Result<T, CurveError>) -> Result<T, Footless> {
    match r {
        Ok(v) => Ok(v),
        Err(CurveError::Exhausted(x)) => Err(Footless::Exhausted(x)),
        Err(CurveError::Stopped) => Err(Footless::Stopped),
        Err(e) => Err(Footless::Unread(Unread::Curve(e))),
    }
}

impl From<Footless> for crate::InsertError {
    fn from(e: Footless) -> Self {
        match e {
            Footless::Exhausted(x) => Self::Exhausted(x),
            Footless::Stopped => Self::Stopped,
            Footless::Unread(u) => Self::Foot(u),
        }
    }
}

impl From<Footless> for crate::PlanError {
    fn from(e: Footless) -> Self {
        match e {
            Footless::Exhausted(x) => Self::Exhausted(x),
            Footless::Stopped => Self::Stopped,
            Footless::Unread(u) => Self::Foot(u),
        }
    }
}

impl From<Footless> for crate::TraceError {
    fn from(e: Footless) -> Self {
        match e {
            Footless::Exhausted(x) => Self::Exhausted(x),
            Footless::Stopped => Self::Stopped,
            Footless::Unread(u) => Self::Foot(u),
        }
    }
}

impl From<Footless> for crate::GeomError {
    fn from(e: Footless) -> Self {
        match e {
            Footless::Exhausted(x) => Self::Exhausted(x),
            Footless::Stopped => Self::Stopped,
            Footless::Unread(u) => Self::Foot(u),
        }
    }
}

impl From<Footless> for crate::CornerError {
    fn from(e: Footless) -> Self {
        match e {
            Footless::Exhausted(x) => Self::Exhausted(x),
            Footless::Stopped => Self::Stopped,
            Footless::Unread(u) => Self::Foot(u),
        }
    }
}

impl From<Footless> for crate::runout::Missed {
    fn from(e: Footless) -> Self {
        match e {
            Footless::Exhausted(x) => Self::Exhausted(x),
            Footless::Stopped => Self::Stopped,
            Footless::Unread(_) => Self::Unread,
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use std::sync::Arc;

    use super::*;
    use crate::InsertError;
    use scx_curve::{Hyperbola, Parabola, Unsupported};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;
    use scx_nurbs::{KnotVector, NurbsCurve};

    /// An undecided foot is none; a spent budget and a stop are themselves; any other
    /// failure is a typed refusal or defect of the step, never "no foot" (row `PF1555`).
    #[test]
    fn only_an_undecided_foot_is_none() {
        let exhausted = Exhausted { limit: 7 };
        let undecided = on_surface::<()>(Err(SurfaceError::Undecided { t: 0.5 }));
        assert_eq!(undecided, Ok(None));
        assert_eq!(on_surface(Ok(1)), Ok(Some(1)));
        assert_eq!(
            on_surface::<()>(Err(SurfaceError::Exhausted(exhausted))),
            Err(Footless::Exhausted(exhausted))
        );
        assert_eq!(
            on_surface::<()>(Err(SurfaceError::Stopped)),
            Err(Footless::Stopped)
        );
        let defect = SurfaceError::Defect {
            reason: "a box lost",
        };
        assert_eq!(
            on_surface::<()>(Err(defect)),
            Err(Footless::Unread(Unread::Surface(defect)))
        );
        let refused = CurveError::Unsupported(Unsupported::NurbsInversion);
        assert_eq!(
            on_curve::<()>(Err(refused)),
            Err(Footless::Unread(Unread::Curve(refused)))
        );
        assert_eq!(
            on_curve::<()>(Err(CurveError::Stopped)),
            Err(Footless::Stopped)
        );
        // the blend's refusal keeps the inversion's cause and its kind
        let err = InsertError::from(Footless::Unread(Unread::Curve(refused)));
        assert_eq!(err, InsertError::Foot(Unread::Curve(refused)));
        assert_eq!(err.kind(), refused.kind());
        assert_eq!(err.name(), "blend_foot");
    }

    fn near(curve: &Curve, [a, b]: [f64; 2], q: Point3) -> Option<bool> {
        let over = Extent1d::new(a, b).unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        near_edge(curve, over, q, 5e-6, &mut budget, &stop).unwrap()
    }

    /// A parabola that nearly closes on itself, 4e-6 between its branches at 200, and a hyperbola
    /// 4.7e-6 between them at 1: a point of the branch beside is near the edge between its ends,
    /// though the whole curve's nearest point is the point itself, past the edge. Farther out the
    /// branches part, and there the point is a miss, as it is beside an edge that stops short of it.
    #[test]
    fn an_open_conics_edge_is_searched_between_its_ends() {
        let mm = Length::from_mm;
        let (at, sense) = (Frame::WORLD, Sense::Forward);
        let parabola = Curve::Parabola(Parabola::new(at, mm(5e-9), sense).unwrap());
        let hyperbola = Curve::Hyperbola(Hyperbola::new(at, mm(1.0), mm(2e-6), sense).unwrap());
        for (curve, over, t, short, far) in [
            (&parabola, [150.0, 250.0], 200.0, [150.0, 160.0], 1000.0),
            (&hyperbola, [0.75, 1.25], 1.0, [0.75, 0.8], 2.0),
        ] {
            let (own, beside) = (curve.point(t), curve.point(-t));
            assert!((own - beside).length() < 5e-6);
            assert_eq!(near(curve, over, own), Some(true));
            assert_eq!(near(curve, over, beside), Some(true), "{curve:?}");
            assert_eq!(near(curve, short, beside), Some(false));
            assert_eq!(near(curve, over, curve.point(-far)), Some(false));
            assert_eq!(near(curve, over, curve.point(-over[0])), Some(true));
            // off the curve altogether
            assert_eq!(near(curve, over, own + Vec3::Z), Some(false));
        }
    }

    /// The index over a spline's spans is built whole at its first use, so it is paid for and the stop
    /// asked before: a grant that does not cover it, or a stop, leaves it unbuilt, however small the
    /// part of the curve asked. The sum is the same once it is built.
    #[test]
    fn a_splines_index_is_paid_for_before_it_is_built() {
        for spans in [64_u32, 10_000] {
            let fresh = || {
                let n = f64::from(spans);
                let mut knots = vec![0.0; 3];
                knots.extend((1..spans).map(f64::from));
                knots.extend([n; 3]);
                let poles = (0..spans + 2)
                    .map(|k| [f64::from(k), f64::from(k % 3), 0.0])
                    .collect();
                let knots = KnotVector::new(2, knots).unwrap();
                Arc::new(NurbsCurve::<3>::new(knots, poles, None).unwrap())
            };
            // two clones share the index only where it was built before the second was made
            let built = |n: &NurbsCurve<3>| {
                let again = n.clone();
                Arc::ptr_eq(n.span_tree(), again.span_tree())
            };
            assert!(!built(&fresh()));
            let poles = u64::from(spans) + 2;
            let ask = |n: &Arc<NurbsCurve<3>>, budget: &mut Budget, stop: &Stop| {
                let (first, q) = (Extent1d::new(0.0, 1.0).unwrap(), Point3::new(9.0, 9.0, 9.0));
                near_edge(&Curve::Nurbs(Arc::clone(n)), first, q, 5e-6, budget, stop)
            };
            for grant in [0, 1, poles - 1] {
                let n = fresh();
                let got = ask(&n, &mut Budget::new(grant), &Stop::new());
                assert!(matches!(got, Err(Halt::Exhausted(_))), "{spans} {grant}");
                assert!(!built(&n), "{spans} {grant}");
            }
            let (n, stop) = (fresh(), Stop::new());
            stop.set();
            assert_eq!(ask(&n, &mut Budget::unlimited(), &stop), Err(Halt::Stopped));
            assert!(!built(&n));
            let n = fresh();
            let [mut cold, mut warm] = [Budget::unlimited(), Budget::unlimited()];
            assert_eq!(ask(&n, &mut cold, &Stop::new()), Ok(Some(false)));
            assert!(built(&n));
            assert_eq!(ask(&n, &mut warm, &Stop::new()), Ok(Some(false)));
            assert_eq!(cold.used(), warm.used());
            assert!(cold.used() > poles);
        }
    }
}
