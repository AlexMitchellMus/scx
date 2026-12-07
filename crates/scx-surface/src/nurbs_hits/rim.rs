// Written for solidcorex. Apache-2.0.
//! A line lying along a straight stretch of a clamped side of a NURBS patch of any degree,
//! over part of the line (`PF1856`, the pin's #25935: a block edge along a shelled loft
//! wall's straight rim and past its corner).

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::{V3, clamped_at, cross, dot, sub};

/// The stretches of `ce` over which the line `c` lies within `tol` of a clamped side of `n`
/// inside `clip`, sorted and apart; empty where there is none or `c` is not a
/// [`Curve::Line`]. Decided before any search, which cuts such a line to
/// [`ALONG_PIECES`](super::ALONG_PIECES) where it runs along the side and leaves it
/// undecided; the rest of `ce` is left to the search.
///
/// A side whose knots across it are clamped is the net's first or last row (or column), a
/// NURBS curve `R` along the side. Over a span of `R` whose `p + 1` control points (weights
/// positive) are each within `tol` of the line, `R` lies in their convex hull, so within the
/// convex tube of radius `tol` about the line. Over a run `[a, b]` of such spans, cut to
/// `clip`, the foot `s(u)` on the line of `R(u)` is continuous, so it takes every value
/// between `s(a)` and `s(b)`, and the line's point at each is within `tol` of `R` at a
/// parameter in `clip`. The stretch is bounded inside the interval enclosures of `s(a)` and
/// `s(b)` (`R` at the ends evaluated over intervals, [`NurbsSurface::point_over`]), so it is
/// certified to its ends, no point rounded.
pub(super) fn along_straight_side(
    c: &Curve,
    ce: &Extent1d,
    n: &NurbsSurface<3>,
    clip: &Extent2d,
    tol: f64,
) -> Vec<Extent1d> {
    let Curve::Line(l) = c else {
        return Vec::new();
    };
    if !(ce.min().is_finite() && ce.max().is_finite()) {
        return Vec::new();
    }
    let o = l.point_over(Ivl::from(0.0));
    let o: V3 = [o.x, o.y, o.z];
    let e = l.point_over(Ivl::from(1.0));
    let d = sub([e.x, e.y, e.z], o);
    let dd = dot(d, d);
    if !(dd.is_finite() && dd.lo > 0.0) {
        return Vec::new();
    }
    let tol2 = tol * tol * (1.0 - 4.0 * f64::EPSILON);
    let near = |p: V3| {
        let x = cross(sub(p, o), d);
        let q = dot(x, x) / dd;
        q.is_finite() && q.hi <= tol2
    };
    let foot = |p: V3| dot(sub(p, o), d) / dd;
    let net = n.points();
    let point = |i: usize, j: usize| -> Option<V3> {
        match (n.weighted_points(), n.weights()) {
            (Some(wp), Some(w)) => {
                let w = *w.get(i, j)?;
                if w.is_nan() || w <= 0.0 {
                    return None;
                }
                let (wp, w) = (wp.get(i, j)?, Ivl::from(w));
                Some(wp.map(|x| Ivl::from(x) / w))
            }
            _ => net.get(i, j).map(|p| p.map(Ivl::from)),
        }
    };
    let mut found = Vec::new();
    for (across, at_max) in [
        (ParamAxis::U, false),
        (ParamAxis::U, true),
        (ParamAxis::V, false),
        (ParamAxis::V, true),
    ] {
        if !clamped_at(n.knots(across), n.degree(across), at_max) {
            continue;
        }
        let (along, domain, reach, run) = match across {
            ParamAxis::U => (
                ParamAxis::V,
                n.domain().x_interval(),
                clip.x_interval(),
                clip.y_interval(),
            ),
            ParamAxis::V => (
                ParamAxis::U,
                n.domain().y_interval(),
                clip.y_interval(),
                clip.x_interval(),
            ),
        };
        let reaches = if at_max {
            reach.max() >= domain.max()
        } else {
            reach.min() <= domain.min()
        };
        if !reaches {
            continue;
        }
        let (side, side_from) = if at_max {
            (domain.max(), Approach::Below)
        } else {
            (domain.min(), Approach::Above)
        };
        let (rows, cols) = (net.nrows(), net.ncols());
        let (count, line) = match across {
            ParamAxis::U => (cols, if at_max { rows - 1 } else { 0 }),
            ParamAxis::V => (rows, if at_max { cols - 1 } else { 0 }),
        };
        let control = |k: usize| match across {
            ParamAxis::U => point(line, k),
            ParamAxis::V => point(k, line),
        };
        // `R` at `w` along the side, on the piece `from` picks.
        let rim = |w: f64, from: Approach| -> V3 {
            match across {
                ParamAxis::U => n.point_over([Ivl::from(side), Ivl::from(w)], [side_from, from]),
                ParamAxis::V => n.point_over([Ivl::from(w), Ivl::from(side)], [from, side_from]),
            }
        };
        let stretch = |a: f64, b: f64| -> Option<Extent1d> {
            let (sa, sb) = (foot(rim(a, Approach::Above)), foot(rim(b, Approach::Below)));
            if !(sa.is_finite() && sb.is_finite()) {
                return None;
            }
            let (lo, hi) = if sa.hi < sb.lo {
                (sa.hi, sb.lo)
            } else if sb.hi < sa.lo {
                (sb.hi, sa.lo)
            } else {
                return None;
            };
            Extent1d::new(lo, hi)?
                .intersect(*ce)
                .filter(|s| s.length() > 0.0)
        };
        let p = n.degree(along);
        let knots = n.knots(along);
        let mut open: Option<(f64, f64)> = None;
        for j in p..count {
            let (Some(&k0), Some(&k1)) = (knots.get(j), knots.get(j + 1)) else {
                break;
            };
            let (a, b) = (k0.max(run.min()), k1.min(run.max()));
            if a >= b {
                continue;
            }
            if (j - p..=j).all(|k| control(k).is_some_and(near)) {
                open = Some(open.map_or((a, b), |(start, _)| (start, b)));
            } else if let Some((start, end)) = open.take() {
                found.extend(stretch(start, end));
            }
        }
        if let Some((start, end)) = open {
            found.extend(stretch(start, end));
        }
    }
    found.sort_by(|x, y| x.min().total_cmp(&y.min()));
    let mut apart: Vec<Extent1d> = Vec::new();
    for s in found {
        match apart.last_mut() {
            Some(last) if s.min() <= last.max() => {
                if s.max() > last.max() {
                    *last = Extent1d::new(last.min(), s.max()).unwrap_or(*last);
                }
            }
            _ => apart.push(s),
        }
    }
    apart
}
