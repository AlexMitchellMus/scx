// Written for solidcorex. Apache-2.0.
//! Whether a free-form path bends tighter than a profile square to it reaches (PF1091): the
//! skinned route's rule ([`crate::sweep_point_path`]), decided up front before any station is
//! placed.
//!
//! A section square to the path turns, as it moves along, about the path's centre of
//! curvature: a profile point `d` off the path in the section moves at `1 - κ (d · N)` times
//! the path's speed (the rotation-minimising frame, `N` the principal normal). Where `d · N`
//! reaches the radius of curvature `1 / κ`, the walls stop and fold back. The exact sweep
//! refuses an arc whose radius is not more than the zone beyond the profile's reach
//! (`scx_make`'s `clear_of_axes`, [`Refusal::TightArc`]); here each piece of the path is held
//! to the same rule:
//!
//! - **a line** never bends;
//! - **an arc** by its radius, exactly as the exact sweep reads it;
//! - **a free-form span** by its greatest curvature, a certified branch and bound
//!   ([`scx_curve::Curve::greatest`] with [`Measure::Curvature`]): the search gives a value met
//!   on the span and proves no curvature above it by more than its gap. The span is clear
//!   only when that proof puts every radius of curvature more than the zone beyond the reach;
//!   otherwise it is [`Refusal::TightArc`], its `radius` the least radius of curvature met.
//!   The gap is a quarter of the zone, read as a radius at the limit, so a span refused
//!   without being proved tight reaches within a quarter of the zone of the limit, a tie at
//!   the resolution. No sample decides: the answer is certified, and owes nothing.
//!
//! The reach is the profile's farthest point from the path at its largest scale, the same
//! isotropic reach the exact sweep reads (a twist or a turning frame may point it any way).
//! The pin has no such check: its curve sweep skins the stations whatever the bend (beyond
//! the pin, 04 12-06).

use scx_curve::{Curve, Measure};
use scx_make::{MakeError, Refusal};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_nurbs::{KnotVector, NurbsCurve};
use std::sync::Arc;

use crate::path_sweep::PathSweepCause;
use crate::point_path::PathCause;
use crate::space_path::{PathSeg, SpaceBezier};

/// Every piece of `segs` bends about a radius more than `zone` beyond `reach` (module docs).
///
/// # Errors
///
/// [`Refusal::TightArc`] (`piece` the segment), or [`PathSweepCause::Bend`] when the search
/// for a span's greatest curvature gives no answer (its budget, a stop, a span that stops).
pub(crate) fn clear_of_bends(
    segs: &[PathSeg],
    reach: f64,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), PathSweepCause> {
    // a curvature at or above this reaches within the zone of the centre of curvature
    let limit = 1.0 / (reach + zone);
    let tight = |piece: usize, radius: f64| {
        PathSweepCause::Make(MakeError::Refused(Refusal::TightArc {
            piece,
            radius,
            reach,
        }))
    };
    for (i, seg) in segs.iter().enumerate() {
        match *seg {
            PathSeg::Line { .. } => {}
            PathSeg::Arc {
                a, centre, axis, ..
            } => {
                let d = a - centre;
                let radius = match axis.normalized() {
                    Some(k) => (d - k.as_vec() * k.as_vec().dot(d)).length(),
                    None => f64::NAN,
                };
                if radius.is_nan() || radius - reach <= zone {
                    return Err(tight(i, radius));
                }
            }
            PathSeg::Bezier(b) => {
                let curve = curve_of(&b).ok_or(PathCause::Interval)?;
                // a quarter of the zone, as a radius at the limit
                let gap = 0.25 * zone * limit * limit;
                let over = Extent1d::new(0.0, 1.0).ok_or(PathSweepCause::Station)?;
                let most = curve
                    .greatest(over, Measure::Curvature, gap, budget, stop)
                    .map_err(PathSweepCause::Bend)?;
                if most.value.is_nan() || most.value + gap >= limit {
                    return Err(tight(i, 1.0 / most.value));
                }
            }
        }
    }
    Ok(())
}

/// The span as a curve on `[0, 1]`: one Bezier piece of its degree, rational with its weights.
fn curve_of(b: &SpaceBezier) -> Option<Curve> {
    let n = b.degree();
    let knots: Vec<f64> = core::iter::repeat_n(0.0, n + 1)
        .chain(core::iter::repeat_n(1.0, n + 1))
        .collect();
    let knots = KnotVector::new(n, knots).ok()?;
    let weighted = b.ctrl().iter().map(|&[x, y, z, _]| [x, y, z]).collect();
    let weights = b.ctrl().iter().map(|&[.., w]| w).collect();
    let c = NurbsCurve::from_homogeneous(knots, weighted, weights).ok()?;
    Some(Curve::Nurbs(Arc::new(c)))
}
