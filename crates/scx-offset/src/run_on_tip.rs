// Written for solidcorex. Apache-2.0.
//! Where a net's run-on is cut back before it narrows to a point (#3728).
//!
//! A join sizes a face's continuation by more than its meets need ([`crate::margin`]). Where a net goes on
//! Ruled and draws in to the side it leaves, the straight lines it goes on along come together past that
//! side: a turned side's at the tip of its cone. A run-on that reaches the tip has no normal there, so it
//! has no offset, and goes on past it the other way up. Only the net is too long then, not the wall: what
//! meets short of the tip is as it would be on a shorter one.
//!
//! The offset's own lines come together elsewhere, on the narrowing side of the wall before the base's do.
//! What lies past that is no part of a wall either, and a net made over it lies over itself behind the
//! face, where the Full check, which reads what stands beside the face's edge, may settle nothing. So the
//! offset stops short of its own tip too.
//!
//! Both are places to stop at and prove nothing: the offset is asked again whether it is defined over what
//! is left, and the join is made of that and gated as any other. Where it isn't built, the wall may need
//! the run-on past the point, and it is refused as it was with the whole of it.

use std::sync::Arc;

use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis, coons};
use scx_surface::{Surface, ruled_short_of_crossing};

use crate::surface::{clamped, implicit};

/// `grown`, the net `own` continued Ruled, short of where its lines come together, and of the box `over` of
/// it what lies short of where those of its offset by `along` do. `None` where the net itself loses nothing
/// of `over`, or a place to stop is not found.
///
/// perf: the end rows of the two nets, and an offset point for each of `own`'s control points
pub(crate) fn short_of_tip(
    grown: &Surface,
    own: &NurbsSurface<3>,
    along: Length,
    over: Extent2d,
) -> Option<(Surface, Extent2d)> {
    let Surface::Nurbs(grown) = grown else {
        return None;
    };
    let cut = ruled_short_of_crossing(Arc::clone(grown), own.domain())?;
    let cut = Surface::Nurbs(cut);
    let left = clamped(over, &cut.domain())?;
    if left == over {
        return None;
    }
    let moved = offset_short_of_tip(&cut, own, along, left)?;
    Some((cut, moved))
}

/// The part of the box `over` of `base`, which continues the net `own`, that lies short of where the lines
/// of the offset by `along` come together past `own`: [`ruled_short_of_crossing`] of the net through the
/// offset's points, one for each control point of `own` and one more each side for the run-on.
fn offset_short_of_tip(
    base: &Surface,
    own: &NurbsSurface<3>,
    along: Length,
    over: Extent2d,
) -> Option<Extent2d> {
    let held = own.domain().intersect(over)?;
    let offset = implicit(base, along, over).ok()?;
    let places = |axis, held: Extent1d, over: Extent1d| -> Option<Vec<f64>> {
        let inner = coons::greville(own.knot_vector(axis)).ok()?;
        let inner = inner
            .into_iter()
            .filter(|&t| held.min() < t && t < held.max());
        let mut at = vec![over.min(), held.min()];
        at.extend(inner);
        at.extend([held.max(), over.max()]);
        at.dedup();
        Some(at)
    };
    let us = places(ParamAxis::U, held.x_interval(), over.x_interval())?;
    let vs = places(ParamAxis::V, held.y_interval(), over.y_interval())?;
    let points = us
        .iter()
        .flat_map(|&u| vs.iter().map(move |&v| Point2::new(u, v)))
        .map(|uv| offset.point(uv).to_array())
        .collect();
    let net = Net::new(us.len(), vs.len(), points).ok()?;
    let lines = |at: Vec<f64>| {
        let ends = (at.first().copied()?, at.last().copied()?);
        KnotVector::new(1, [vec![ends.0], at, vec![ends.1]].concat()).ok()
    };
    let through = NurbsSurface::new(lines(us)?, lines(vs)?, net, None).ok()?;
    Some(ruled_short_of_crossing(Arc::new(through), held)?.domain())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_num::budget::{Budget, Stop};

    use super::*;

    /// A quarter of a cone's side, of radius 10 at the height 0 and 5 at the height 10, where `v` is 0
    /// and 1: its tip is at `v = 2`.
    fn cone() -> NurbsSurface<3> {
        let knots = |degree, at: Vec<f64>| KnotVector::new(degree, at).unwrap();
        let ring = |[x, y]: [f64; 2]| [[x, y, 0.0], [0.5 * x, 0.5 * y, 10.0]];
        let points = [[10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
        let w = 0.5_f64.sqrt();
        NurbsSurface::new(
            knots(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
            knots(1, vec![0.0, 0.0, 1.0, 1.0]),
            Net::new(3, 2, points.into_iter().flat_map(ring).collect()).unwrap(),
            Some(Net::new(3, 2, vec![1.0, 1.0, w, w, 1.0, 1.0]).unwrap()),
        )
        .unwrap()
    }

    /// Where the net's `v` ends and how far of it is left for the offset by `along`, the cone continued
    /// Ruled by `margin`.
    fn stops(margin: f64, along: f64) -> Option<[f64; 2]> {
        let own = cone();
        let s = Surface::from(own.clone());
        let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
        let (grown, to, _) =
            scx_surface::extend_ruled_by_margin(&s, own.domain(), margin, budget, &stop);
        let over = clamped(to, &grown.domain()).unwrap();
        let (net, left) = short_of_tip(&grown, &own, Length::from_mm(along), over)?;
        let Surface::Nurbs(net) = net else {
            return None;
        };
        assert_eq!(left.y_min(), over.y_min(), "the wide end keeps its run-on");
        assert_eq!(left.x_interval(), over.x_interval(), "so do the sides");
        Some([net.domain().y_max(), left.y_max()])
    }

    /// A thousandth of the way short of the tip, the net of its own and the offset of the offset's: moved
    /// in by 1 the radius is `10 - 5 v - 2 / √5`, none at `v = 1.821_115`; moved out the offset's tip lies
    /// past the net's. A run-on that ends before the tip is left as it is.
    #[test]
    fn a_run_on_stops_before_the_tip_of_the_net_and_of_its_offset() {
        let near = |got: Option<[f64; 2]>, by_hand: [f64; 2]| {
            let got = got.unwrap();
            let off = got.iter().zip(by_hand).map(|(a, b)| (a - b).abs());
            assert!(
                off.fold(0.0, f64::max) < 1e-6,
                "{got:?} by hand {by_hand:?}"
            );
        };
        near(stops(20.0, -1.0), [1.999, 1.820_293]);
        near(stops(20.0, 1.0), [1.999, 1.999]);
        assert_eq!(stops(5.0, -1.0), None);
    }
}
