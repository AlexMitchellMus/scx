// Written for solidcorex. Apache-2.0.
//! The small closed forms the three steps share: coincidence, a face's foot, an edge's
//! foot, the ray against a box, the surface a ray is cast against.

use std::borrow::Cow;
use std::sync::Arc;

use scx_brep::{Brep, Edge, EdgeShape, Entity, Face, UvSide};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Recorded;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::{round_down, round_up};
use scx_num::units::{Accuracy, coincident};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_surface::Surface;

use crate::error::{BodyqDefect, BodyqError, BodyqUnsupported};

/// The pieces an analytic normal is read from: every analytic kind's is the same on both.
pub(crate) const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

/// The coincidence distance of an entity with accuracy `acc` on `body`, in mm.
pub(crate) fn coincidence(body: &Brep, acc: Option<Accuracy>) -> f64 {
    coincident(
        body.resolution(),
        acc.unwrap_or(Accuracy::ZERO),
        Accuracy::ZERO,
    )
    .mm()
}

/// The surface a ray is cast against for a face on `surface` over its uv box `uv`, and the
/// gap that adds (`BO32c`). A procedural face is read through its net, as the Boolean's
/// face-face stage reads it (BO32) and as the pin reads its screw walls (they are their
/// nets there, for every caller whose tolerance is at or above the bound): the net and the
/// definition share their `uv`, and the net's bound holds where its knots' box covers `uv`.
/// The read is taken only when the bound is within `zone`, so wherever the ray comes within
/// the face's own coincidence of the definition it comes within `zone` of the net, which
/// the net's search reports (a crossing, or a touch the ray reads as unclean). Any other
/// surface, or a net past `zone` or short of `uv`, is read as itself with no gap (a
/// procedural one is then refused by the intersector's own name).
pub(crate) fn cast_as<'s>(
    surface: &'s Surface,
    uv: &Extent2d,
    zone: f64,
) -> (Cow<'s, Surface>, f64) {
    if let Surface::Procedural(p) = surface
        && let Some((net, bound)) = p.net_over(uv)
        && bound <= zone
    {
        return (Cow::Owned(Surface::Nurbs(Arc::new(net.clone()))), bound);
    }
    (Cow::Borrowed(surface), 0.0)
}

/// The accuracy of a recorded bound.
pub(crate) fn recorded(r: Option<&Recorded>) -> Option<Accuracy> {
    r.map(|r| r.acc)
}

/// The nearest point of a face's surface to `p`, with its uv placed in the face's uv box,
/// and where that uv lies against the face (`None` when the face's test cannot tell).
pub(crate) struct FaceFoot {
    /// The uv.
    pub(crate) uv: Point2,
    /// The point.
    pub(crate) point: Point3,
    /// The distance from `p`.
    pub(crate) distance: f64,
    /// Where the uv lies against the face.
    pub(crate) side: Option<UvSide>,
}

/// The face's foot of `p` (see [`FaceFoot`]): a closed form on every analytic kind, one
/// unit of work.
pub(crate) fn face_foot(
    face: Face<'_>,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<FaceFoot, BodyqError> {
    budget.charge(1)?;
    let uv_box = face
        .uv_box()
        .ok_or_else(|| BodyqError::Defect(BodyqDefect::NoUvBox { face: face.id() }))?;
    let foot = face
        .surface()
        .invert(p, None, Some(&uv_box), budget, stop)
        .map_err(|e| BodyqError::of_surface(e, face.id()))?
        .into_foot();
    Ok(FaceFoot {
        uv: foot.at,
        point: foot.point,
        distance: foot.distance,
        side: face.contains_uv(foot.at),
    })
}

/// The edge's foot of `p` inside its interval: its parameter, point and distance; `None`
/// for a collapsed edge or a foot outside the interval (the nearest point is then an end).
/// One unit of work, and for a NURBS edge one more for each span the interval meets plus
/// the search's own.
pub(crate) fn edge_foot(
    edge: Edge<'_>,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, Point3, f64)>, BodyqError> {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(None);
    };
    // A NURBS edge's foot is a certified search charged to `budget` (RY4) for each piece it
    // takes, after it has enclosed every span the interval meets: those are charged here,
    // one unit each. An analytic edge's foot is a closed form and takes neither.
    let spans = match curve {
        Curve::Nurbs(n) => spans_meeting(n, interval),
        _ => 0,
    };
    budget.charge(1 + spans)?;
    let inv = curve
        .invert_within(p, Some(interval), budget, stop)
        .map_err(|e| match e {
            CurveError::Exhausted(x) => BodyqError::of_budget(x),
            CurveError::Stopped => BodyqError::Cancelled,
            _ => BodyqError::Unsupported(BodyqUnsupported::Nurbs {
                at: Entity::Edge(edge.id()),
            }),
        })?;
    Ok(inv.is_inside().then(|| {
        let f = inv.foot();
        (f.at, f.point, f.distance)
    }))
}

/// Where the ray `p + t d`, `t` in `[0, len]`, is inside `b`: `[t_in, t_out]`, or `None`
/// when it misses. A component of `d` that is zero keeps the ray in or out of that slab.
pub(crate) fn slab(b: &Extent3d, p: Point3, d: Vec3, len: f64) -> Option<(f64, f64)> {
    let (mut lo, mut hi) = (0.0_f64, len);
    for (min, max, o, k) in [
        (b.x_min(), b.x_max(), p.x, d.x),
        (b.y_min(), b.y_max(), p.y, d.y),
        (b.z_min(), b.z_max(), p.z, d.z),
    ] {
        if k == 0.0 {
            if o < min || o > max {
                return None;
            }
            continue;
        }
        let (a, z) = ((min - o) / k, (max - o) / k);
        let (a, z) = if a <= z { (a, z) } else { (z, a) };
        lo = lo.max(a);
        hi = hi.min(z);
    }
    (lo <= hi).then_some((lo, hi))
}

/// The distance from `q` to the segment `p + t d`, `t` in `[0, len]` (`d` unit), and the
/// `t` of its nearest point.
pub(crate) fn segment_distance(p: Point3, d: Vec3, len: f64, q: Point3) -> (f64, f64) {
    let t = (q - p).dot(d).clamp(0.0, len);
    ((p + d * t).distance(q), t)
}

/// Spans [`may_reach`] scans for one unit of work: a span's box is a few comparisons, about
/// a thirtieth of an inversion.
const SPANS_PER_UNIT: u64 = 32;

/// Whether `curve` over `interval` may come within `reach` of what `near` accepts: `false`
/// only when the curve is NURBS, `interval` lies in its domain, and `near` rejects the control-point box, grown by `reach`, of every knot span the
/// interval meets. Such a span's piece lies in the convex hull of its control points, so it
/// keeps more than `reach` from anything `near` accepts (a NURBS curve's weights are
/// positive by construction). Any other curve may reach (`true`): the caller asks the exact
/// question.
///
/// The boxes are built from the stored points by `min`/`max` and grown with outward
/// rounding, so they hold the exact grown hull; `near` must accept every box that holds a
/// point it is after. One unit of work for each [`SPANS_PER_UNIT`] spans scanned, at least
/// one for a NURBS curve; nothing for any other.
///
/// # Errors
///
/// [`BodyqError::Exhausted`] when `budget` runs out.
pub(crate) fn may_reach(
    curve: &Curve,
    interval: &Extent1d,
    reach: f64,
    budget: &mut Budget,
    near: impl Fn(&Extent3d) -> bool,
) -> Result<bool, BodyqError> {
    let Curve::Nurbs(n) = curve else {
        return Ok(true);
    };
    // Past the domain the end pieces run on outside their hulls.
    let dom = n.domain();
    if interval.min() < dom.min() || interval.max() > dom.max() {
        return Ok(true);
    }
    let (p, knots, points) = (n.degree(), n.knots(), n.points());
    let grow = round_up(reach.max(0.0));
    let mut scanned = 0_u64;
    let mut hit = false;
    for s in p..points.len() {
        let (Some(&a), Some(&b), Some(ctrl)) =
            (knots.get(s), knots.get(s + 1), points.get(s - p..=s))
        else {
            hit = true;
            break;
        };
        // A span meets the interval where their closures meet: a knot at the interval's
        // end keeps both spans beside it.
        if a >= b || b < interval.min() || a > interval.max() {
            continue;
        }
        scanned += 1;
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for c in ctrl {
            for ((l, h), &x) in lo.iter_mut().zip(hi.iter_mut()).zip(c) {
                *l = l.min(x);
                *h = h.max(x);
            }
        }
        let bx = Extent3d::from_bounds(
            round_down(lo[0] - grow),
            round_down(lo[1] - grow),
            round_down(lo[2] - grow),
            round_up(hi[0] + grow),
            round_up(hi[1] + grow),
            round_up(hi[2] + grow),
        );
        if bx.is_none_or(|b| near(&b)) {
            hit = true;
            break;
        }
    }
    budget
        .charge(scanned.div_ceil(SPANS_PER_UNIT).max(1))
        .map_err(BodyqError::of_budget)?;
    Ok(hit)
}

/// `b` grown so a slab test against the segment from `p` of length `len` cannot miss it
/// by rounding: by a billionth of the largest coordinate or length in play (the test's
/// quotients carry a few ulps of those).
pub(crate) fn loose(b: &Extent3d, p: Point3, len: f64) -> Extent3d {
    let (lo, hi) = (b.min(), b.max());
    let scale = [lo.x, lo.y, lo.z, hi.x, hi.y, hi.z, p.x, p.y, p.z, len]
        .iter()
        .fold(1.0_f64, |m, x| m.max(x.abs()));
    let g = 1e-9 * scale;
    Extent3d::from_bounds(lo.x - g, lo.y - g, lo.z - g, hi.x + g, hi.y + g, hi.z + g).unwrap_or(*b)
}

/// How many knot spans of `n` of positive length meet `interval`.
fn spans_meeting(n: &NurbsCurve<3>, interval: &Extent1d) -> u64 {
    n.knots()
        .windows(2)
        .filter(|k| matches!(k, [a, b] if a < b && *b > interval.min() && *a < interval.max()))
        .count() as u64
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_curve::Line;
    use scx_nurbs::KnotVector;

    use super::*;

    /// A degree-1 NURBS polyline along x through `n + 1` points, `y` and `z` zero, its
    /// knots `0..=n` with clamped ends.
    fn polyline(n: usize) -> Curve {
        let mut knots = vec![0.0];
        knots.extend((0..=n).map(|i| i as f64));
        knots.push(n as f64);
        let k = KnotVector::new(1, knots).unwrap();
        let points = (0..=n).map(|i| [i as f64, 0.0, 0.0]).collect();
        Curve::Nurbs(Arc::new(NurbsCurve::new(k, points, None).unwrap()))
    }

    fn reach(c: &Curve, iv: (f64, f64), r: f64, q: Point3) -> (bool, u64) {
        let mut b = Budget::new(1_000);
        let iv = Extent1d::new(iv.0, iv.1).unwrap();
        let hit = may_reach(c, &iv, r, &mut b, |bx| bx.contains_point(q, 0.0)).unwrap();
        (hit, b.used())
    }

    #[test]
    fn far_spans_are_ruled_out_near_ones_kept() {
        let c = polyline(100);
        // 1.5 off the line: out of reach 1, in reach 2.
        let q = Point3::new(50.5, 1.5, 0.0);
        assert_eq!(reach(&c, (0.0, 100.0), 1.0, q), (false, 4));
        assert!(reach(&c, (0.0, 100.0), 2.0, q).0);
        // Over a part of the interval that stays away from q.
        assert!(!reach(&c, (0.0, 40.0), 5.0, q).0);
        assert!(reach(&c, (0.0, 40.0), 5.0, Point3::new(40.0, 4.0, 0.0)).0);
    }

    #[test]
    fn a_knot_at_the_interval_end_keeps_both_spans() {
        let c = polyline(4);
        // The interval ends at knot 2; the point is by the span after it.
        assert!(reach(&c, (0.0, 2.0), 0.1, Point3::new(2.05, 0.05, 0.0)).0);
    }

    #[test]
    fn unprovable_curves_may_reach() {
        let q = Point3::new(0.0, 100.0, 0.0);
        assert!(reach(&polyline(4), (-1.0, 4.0), 0.1, q).0);
        let line =
            Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap());
        assert_eq!(reach(&line, (0.0, 4.0), 0.1, q), (true, 0));
    }

    #[test]
    fn edge_spans_count_the_open_overlap() {
        let Curve::Nurbs(n) = polyline(10) else {
            unreachable!()
        };
        assert_eq!(spans_meeting(&n, &Extent1d::new(0.0, 10.0).unwrap()), 10);
        assert_eq!(spans_meeting(&n, &Extent1d::new(2.0, 4.0).unwrap()), 2);
        assert_eq!(spans_meeting(&n, &Extent1d::new(2.5, 2.5).unwrap()), 1);
    }
}
