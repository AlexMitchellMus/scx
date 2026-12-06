// Written for solidcorex. Apache-2.0.
//! A line parallel to the sweep direction of an extruded NURBS patch, answered in the
//! patch's cross-section (`PF1282`).

use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use crate::error::SurfaceError;
use crate::intersect::CurveSurfaceHit;

/// Where the straight curve `c` over `ce`, parallel to the sweep direction of `n`
/// ([`NurbsSurface::extrusion_axis`]), lies on `n` over `clip`: one
/// [`CurveSurfaceHit::Overlap`] over the stretch beside the patch's ruling the line runs on,
/// or no hit where the line passes the patch by more than `tol`. `None` where the line is
/// not such a line or the distance does not decide (left to [`Search`](super::Search)).
///
/// The patch over `clip` is `S(s, w) = C(w) + s D`, `s` in `[0, 1]` linear in the sweep
/// parameter: `C` its first row (the net is degree 1 with two rows across the sweep, each pair
/// of one weight, one translation `D` for every pair). A line `L` whose two ends differ by a
/// vector within `drift` of a multiple of `D` (across it) is, at every point, within `drift`
/// in the plane across `D` of its start's projection `p`. The distance from a point to the
/// infinite cylinder `C(w) + s D` (any `s`) is the distance, in that plane, from its projection
/// to the projected profile `C'` (an affine map of `C`'s points, weights kept: exact for a
/// rational net), so:
///
/// - with `p` farther than `tol + drift` from `C'` (the certified foot,
///   [`Curve::invert_within`]), no point of the line is within `tol` of the patch: no hit;
/// - with `p` within `tol - drift` of `C'` at `w*`, every point of the line whose height along
///   `D` lies within the ruling `C(w*) + s D`, `s` in `[0, 1]`, is within `tol` of the patch: an
///   overlap over that stretch, read back onto `ce` by the line's height ([`at_height`]); none
///   where the stretch misses `ce`.
///
/// The ruling's heights are those of the profile at `w*` and `D` past it. Every point of the
/// profile is required at one height (its control points, which hold it in their hull, within
/// `tol` of one plane across `D`), so no other ruling reaches farther along the line than
/// `tol` past that stretch: the stretch's ends are good to the tolerance, as any overlap's
/// ends are.
///
/// An exact read up front, not a retry: the steps below the search take a line lying on a
/// patch's straight side only over all of `ce` ([`super::along_linear_boundary`]), and the
/// search grazes to the floor where such a line leaves the patch at its corner.
pub(super) fn along_extrusion(
    c: &Curve,
    ce: &Extent1d,
    n: &NurbsSurface<3>,
    clip: &Extent2d,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<CurveSurfaceHit>>, SurfaceError> {
    if c.as_line().is_none() || !(ce.min().is_finite() && ce.max().is_finite()) {
        return Ok(None);
    }
    let Some(axis) = n.extrusion_axis() else {
        return Ok(None);
    };
    // Parallel to the sweep first: two evaluations decide most lines.
    let (p0, p1) = (c.point(ce.min()), c.point(ce.max()));
    let height = |q: Point3| q.to_vec().dot(axis);
    let across = |v: Vec3| v - axis * v.dot(axis);
    let drift = across(p1 - p0).length();
    if !(drift.is_finite() && drift < tol) {
        return Ok(None);
    }
    // The sweep runs along the parameter with two rows of points (`ruling_pairs`).
    let sweep = if n.degree(ParamAxis::U) == 1 && n.points().nrows() == 2 {
        ParamAxis::U
    } else {
        ParamAxis::V
    };
    let Ok(patch) = n.restrict(clip) else {
        return Ok(None);
    };
    let ends = patch.domain();
    let (s0, s1) = match sweep {
        ParamAxis::U => (ends.x_min(), ends.x_max()),
        ParamAxis::V => (ends.y_min(), ends.y_max()),
    };
    let (Ok(base), Ok(top)) = (patch.iso(sweep, s0), patch.iso(sweep, s1)) else {
        return Ok(None);
    };
    // One height for the whole profile, within `tol`.
    let heights = base
        .points()
        .iter()
        .map(|&[x, y, z]| height(Point3::new(x, y, z)));
    let (lo, hi) = heights.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), h| {
        (lo.min(h), hi.max(h))
    });
    if hi - lo > tol || (hi - lo).is_nan() {
        return Ok(None);
    }
    // The profile projected along the axis onto the plane through `p0` across it.
    let flat: Vec<[f64; 3]> = base
        .points()
        .iter()
        .map(|&[x, y, z]| {
            let q = p0 + across(Point3::new(x, y, z) - p0);
            [q.x, q.y, q.z]
        })
        .collect();
    let Ok(profile) = NurbsCurve::new(
        base.knot_vector().clone(),
        flat,
        base.weights().map(<[f64]>::to_vec),
    ) else {
        return Ok(None);
    };
    let profile = Curve::Nurbs(profile.into());
    let foot = match profile.invert_within(p0, None, budget, stop) {
        Ok(inv) => inv.into_foot(),
        Err(CurveError::Exhausted(x)) => return Err(SurfaceError::Exhausted(x)),
        Err(CurveError::Stopped) => return Err(SurfaceError::Stopped),
        // A weight the search does not take: left to the search below.
        Err(_) => return Ok(None),
    };
    if foot.distance > tol + drift {
        return Ok(Some(Vec::new()));
    }
    if foot.distance > tol - drift {
        return Ok(None);
    }
    let (a, b) = (
        height(Curve::Nurbs(base.into()).point(foot.at)),
        height(Curve::Nurbs(top.into()).point(foot.at)),
    );
    let (h0, h1) = (a.min(b), a.max(b));
    let along = |t: f64| height(c.point(t));
    let (lo_t, hi_t) = (at_height(ce, h0, along), at_height(ce, h1, along));
    let Some(over) = Extent1d::new(lo_t.min(hi_t), lo_t.max(hi_t)).and_then(|x| x.intersect(*ce))
    else {
        return Ok(Some(Vec::new()));
    };
    Ok(Some(vec![CurveSurfaceHit::Overlap { t: over }]))
}

/// The parameter in `ce` where `height`, monotone over `ce` (a straight curve's height along
/// its own direction), reaches `h`, clamped to `ce`'s ends: by bisection to the last bit.
fn at_height(ce: &Extent1d, h: f64, height: impl Fn(f64) -> f64) -> f64 {
    let rising = height(ce.max()) >= height(ce.min());
    let below = |t: f64| if rising { height(t) < h } else { height(t) > h };
    if !below(ce.min()) {
        return ce.min();
    }
    if below(ce.max()) {
        return ce.max();
    }
    let (mut a, mut b) = (ce.min(), ce.max());
    for _ in 0..f64::MANTISSA_DIGITS {
        let m = 0.5 * (a + b);
        if m == a || m == b {
            break;
        }
        if below(m) {
            a = m;
        } else {
            b = m;
        }
    }
    b
}
