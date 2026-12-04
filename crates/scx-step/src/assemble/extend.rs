// Written for solidcorex. Apache-2.0.
//! A spline patch continued a little past its knot range to a face's edges that run past it
//! (the pin's `assembly/extend.rs`, `extended` and its limits).
//!
//! A producer that holds a face on a patch bigger than the one it writes may leave the face's
//! edges a little past the written patch's end, where the patch has no points: they are off
//! the face, and with no fit of an off-surface edge they wait. The patch is continued instead,
//! each end it needs by its own end piece's polynomial ([`scx_surface::extend`]: the same
//! surface on the old range, the same parameters), and kept where every edge of the face that
//! was off it is then on it within the zone, as the gap pass proves.
//!
//! The pin's limits are kept: an end is continued by at most [`MAX_EXTENSION`] of its end span
//! as given, none of a direction the patch closes in (a trim past that end wraps round), and
//! none where a continued weight would not be positive. Unlike the pin, which continues each
//! end to the box of the face's pcurves, an end is continued by that whole allowance, and only
//! the ends some off edge needs are kept: each is dropped in turn where the edges stay on
//! without it. The face is bounded by its loops, so the farther end changes no face.

use scx_brep::EdgeId;
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Surface, extend};

use super::{Assembler, Result};
use crate::GapKind;
use scx_brep::OnSurface;

/// The farthest an end is continued, as a share of its end span as given (the pin's
/// `MAX_EXTENSION`).
pub(super) const MAX_EXTENSION: f64 = 0.05;

/// An edge of a face that the gap pass found off it: its entity, id, curve and interval.
pub(super) type Off = (u64, EdgeId, Curve, Extent1d);

/// The lengths of the first and last spans of `axis`'s knots: the distance from the domain's
/// start to the next knot, and from the knot before the end to the end.
fn end_spans(n: &NurbsSurface<3>, axis: ParamAxis) -> Option<(f64, f64)> {
    let breaks: Vec<f64> = n.knot_vector(axis).breakpoints().map(|(t, _)| t).collect();
    let d = n.domain();
    let e = match axis {
        ParamAxis::U => d.x_interval(),
        ParamAxis::V => d.y_interval(),
    };
    let after = breaks.iter().copied().find(|&t| t > e.min())?;
    let before = breaks.iter().copied().rev().find(|&t| t < e.max())?;
    Some((after - e.min(), e.max() - before))
}

impl Assembler<'_> {
    /// The surface of face `fi` continued past the ends of its knot range that `off`, its
    /// edges found off it, need, where each of them is then on it within the zone; `None` to
    /// leave the face as it is (module notes).
    pub(super) fn continued_patch(
        &self,
        fi: usize,
        off: &[Off],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Surface>> {
        let Some(Surface::Nurbs(n)) = self.faces.get(fi).map(|f| &f.surface) else {
            return Ok(None);
        };
        let d = n.domain();
        // The four ends, each as (axis, high end, how far past it may be continued).
        let mut ends: Vec<(ParamAxis, bool, f64)> = Vec::new();
        for axis in [ParamAxis::U, ParamAxis::V] {
            if n.period(axis).is_some() {
                continue;
            }
            let Some((low, high)) = end_spans(n, axis) else {
                continue;
            };
            ends.push((axis, false, MAX_EXTENSION * low));
            ends.push((axis, true, MAX_EXTENSION * high));
        }
        let boxed = |kept: &[bool]| {
            let (mut u, mut v) = (d.x_interval(), d.y_interval());
            for (&(axis, high, by), _) in ends.iter().zip(kept).filter(|(_, k)| **k) {
                let e = if axis == ParamAxis::U { &mut u } else { &mut v };
                *e = if high {
                    Extent1d::new(e.min(), e.max() + by)
                } else {
                    Extent1d::new(e.min() - by, e.max())
                }
                .unwrap_or(*e);
            }
            Extent2d::from_intervals(u, v)
        };
        let surface = Surface::Nurbs(n.clone());
        let zone = self.doc.resolution().zone().mm();
        let on = |s: &Surface, budget: &mut Budget| -> Result<bool> {
            for (entity, id, curve, interval) in off {
                let g = Self::gap(zone, *entity, GapKind::EdgeToFace, |aim| {
                    OnSurface::prove(*id, curve, interval, s, aim, budget, stop).map(|(b, _)| b)
                })?;
                if g.is_some() {
                    return Ok(false);
                }
            }
            Ok(true)
        };
        let mut kept = vec![true; ends.len()];
        let Ok(all) = extend(&surface, boxed(&kept)) else {
            return Ok(None);
        };
        if ends.is_empty() || !on(&all.surface, budget)? {
            return Ok(None);
        }
        let mut best = all.surface;
        for k in 0..kept.len() {
            if let Some(slot) = kept.get_mut(k) {
                *slot = false;
            }
            let fewer = if kept.iter().any(|&x| x) {
                extend(&surface, boxed(&kept)).ok().map(|x| x.surface)
            } else {
                None
            };
            match fewer {
                Some(s) if on(&s, budget)? => best = s,
                _ => {
                    if let Some(slot) = kept.get_mut(k) {
                        *slot = true;
                    }
                }
            }
        }
        Ok(Some(best))
    }
}
