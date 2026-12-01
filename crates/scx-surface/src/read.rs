// Written for solidcorex. Apache-2.0.
//! The surface a query reads a face as: a procedural face through its certified net when the
//! net is close enough, else the surface itself (BO32, `BO32c`, `BO32f`). One rule for every
//! caller (the Boolean's face-face stage and contact, the body query's ray cast and pick).

use std::borrow::Cow;
use std::sync::Arc;

use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;

use crate::Surface;

/// `uv` with each periodic direction it spans a whole period or more of replaced by the
/// surface's own period, `[base, base + period]`. A face's box is a rounded-out enclosure,
/// so a face that closes around the surface (a whole cylinder wall) has one a few ulps wider
/// than the period, which the surface's NURBS image refuses. A face covers each point of
/// its surface once, so the period covers it whole; the general intersector's answer is in
/// 3D, so nothing downstream reads which window it was traced in.
///
/// A bounded direction is cut back to the domain the same way: a NURBS surface has no
/// points past its knots and a sphere none past its poles, and the few ulps a rounded box
/// pokes past them left the patch enclosure and the NURBS image nothing to read (BO23).
#[must_use]
pub fn one_period(s: &Surface, uv: Extent2d) -> Extent2d {
    let d = s.domain();
    let axis = |dom: ParamDomain, e: Extent1d| match dom {
        ParamDomain::Periodic { period, base, .. } if e.length() >= period => {
            Extent1d::new(base, base + period).unwrap_or(e)
        }
        ParamDomain::Bounded(b) => e.intersect(b).unwrap_or(e),
        _ => e,
    };
    let (u, v) = (axis(d.u, uv.x_interval()), axis(d.v, uv.y_interval()));
    Extent2d::from_bounds(u.min(), v.min(), u.max(), v.max()).unwrap_or(uv)
}

/// The surface a curve or another face is intersected with for `surface` over `uv`, and the
/// gap that adds. A procedural face is read through its net, as the pin reads its screw
/// walls (they are their nets there): the net and the definition share their `uv`, and the
/// net's bound holds where its knots' box covers `uv`. Its certificate is the net's
/// ([`Procedural::net_over`](crate::Procedural::net_over): certified, or a fit's
/// conservative upper bound), and the read is taken only when it lies within `zone`, so the
/// face's points stay one with the net's; the caller widens its reach by the gap. Any
/// other surface, or a net past `zone` or short of `uv`, is read as itself with no gap (a
/// procedural one is then refused by the intersector's own name). The net is asked of `uv`
/// as the intersector reads it, each direction cut to one period or the domain
/// ([`one_period`]): a face that closes around a screw wall's profile has a box a few ulps
/// past the net's knots, and the net covers the period whole (CO33).
#[must_use]
pub fn read_as<'s>(surface: &'s Surface, uv: &Extent2d, zone: f64) -> (Cow<'s, Surface>, f64) {
    if let Surface::Procedural(p) = surface
        && let Some((net, bound)) = p.net_over(&one_period(surface, *uv))
        && bound <= zone
    {
        return (Cow::Owned(Surface::Nurbs(Arc::new(net.clone()))), bound);
    }
    (Cow::Borrowed(surface), 0.0)
}
