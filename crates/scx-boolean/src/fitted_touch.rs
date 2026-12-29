// Written for solidcorex. Apache-2.0.
//! Where a fitted edge touches a face that one of the edge's own walls touches along a line: two holes
//! side by side through a post, the first one's rim against the second one's wall.
//!
//! The rim is a NURBS curve within its recorded accuracy of the two walls' true section, so its nearest
//! place to the other wall is known across the touch as well as the curve is, and along it far worse: by
//! `sqrt(2 e / k)` at most for an error `e` and a curvature `k` between them, 3e-5 mm for a rim 5e-6 off.
//! The walls' own touch is a line in closed form, and stage 4 answers the pair with it. A vertex at the
//! rim's nearest place stands beside that line: the pieces of the rim about it lie past each other in the
//! new wall, and the body is refused, or is built with the corner out of place.
//!
//! The three surfaces meet in one place, where the walls' line crosses the edge's other wall. That place is
//! the touch, and the edge's is its foot there.

use scx_brep::{Edge, Face};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_ssi::analytic::{self, Intersection, IntersectionCurve, Rims};
use scx_surface::Closed;

use crate::contact::{Touched, pair_accuracy};
use crate::error::BooleanError;
use crate::geom::{EdgeFoot, Operands, Side, edge_foot, recorded, surface_foot};
use crate::returning::proved;

/// The most steps the line's crossing with the other wall is solved in: from a start beside it each
/// squares the error.
const STEPS: usize = 8;

/// The share of the reach a step is the last one within: the error it leaves is of its square.
const NEAR: f64 = 1e-4;

/// A touch placed by the three surfaces: the place, and its foot on the edge.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Placed {
    /// Where the walls' line of touch crosses the edge's other wall.
    pub(crate) at: Point3,
    /// Its foot on the touched face.
    pub(crate) uv: Point2,
    /// Its foot on the edge.
    pub(crate) foot: EdgeFoot,
}

/// Where the fitted edge `ed` of `side`, read as touching the face `other` at `t`, touches it by the
/// surfaces (see the module). `None` for an exact edge, where no wall of the edge touches `other` along a
/// curve in closed form, and where that place is none of this touch's: off the edge, or with a place
/// between the two farther than `reach` from `other`. The touch then stays where it was found.
///
/// # Errors
///
/// [`pair_accuracy`]'s and the feet's.
// perf: per tangent hit of a fitted edge, the closed form of `other` with each of the edge's two walls,
// and a few feet where one of them touches it.
pub(crate) fn placed(
    (ops, side, touched): (Operands<'_>, Side, &Touched),
    ed: Edge<'_>,
    other: Face<'_>,
    (curve, t): (&Curve, f64),
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Placed>, BooleanError> {
    if !matches!(curve, Curve::Nurbs(_))
        || recorded(ed.accuracy()).is_none_or(|a| a.length().mm() <= 0.0)
    {
        return Ok(None);
    }
    let mut fins = ed.fins();
    let (Some(p), Some(q), None) = (fins.next(), fins.next(), fins.next()) else {
        return Ok(None);
    };
    let (Some(p), Some(q)) = (ops.of(side).face(p.face), ops.of(side).face(q.face)) else {
        return Ok(None);
    };
    let from = curve.point(t);
    for (own, third) in [(p, q), (q, p)] {
        let Some(line) = touch_of((ops, side, touched), own, other, from, budget, stop)? else {
            continue;
        };
        let Some(at) = crossing((&line, from), (third, side), reach, budget, stop)? else {
            continue;
        };
        let Some(foot) = edge_foot(ed, side, at, reach, budget, stop)? else {
            continue;
        };
        // One touch: the edge stays by the wall from the one place to the other.
        let one = match Extent1d::new(t.min(foot.t), t.max(foot.t)) {
            Some(run) => proved(curve, run, other.surface(), reach, budget, stop)?,
            None => foot.t == t,
        };
        if one {
            let (uv, ..) = surface_foot(other, side.other(), at, budget, stop)?;
            return Ok(Some(Placed { at, uv, foot }));
        }
    }
    Ok(None)
}

/// The curve the faces `own` of `side` and `other` touch along, the nearest to `from` of several, as
/// stage 4 reads the pair.
fn touch_of(
    (ops, side, touched): (Operands<'_>, Side, &Touched),
    own: Face<'_>,
    other: Face<'_>,
    from: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Curve>, BooleanError> {
    // A face stage 2 does not hold is in no pair of stage 4's.
    let (Some(mine), Some(theirs)) = (
        touched.parts(side, own.id()),
        touched.parts(side.other(), other.id()),
    ) else {
        return Ok(None);
    };
    let faces = match side {
        Side::A => [(own, mine), (other, theirs)],
        Side::B => [(other, theirs), (own, mine)],
    };
    let [(a, _), (b, _)] = faces;
    let (Some(ae), Some(be)) = (a.uv_box(), b.uv_box()) else {
        return Ok(None);
    };
    budget.charge(1)?;
    let [pa, pb] = pair_accuracy(ops, faces, budget, stop)?;
    let met = ops.closed_form(
        [a.surface(), b.surface()],
        [&ae, &be],
        pa,
        pb,
        Rims::default(),
    )?;
    let Closed::Solved(Intersection::Pieces { curves, .. }) = met else {
        return Ok(None);
    };
    let mut best: Option<(f64, Curve)> = None;
    for IntersectionCurve { curve, contact, .. } in curves {
        if contact != analytic::Contact::Tangent {
            continue;
        }
        let Some(s) = nearest(&curve, from, budget, stop) else {
            continue;
        };
        let d = curve.point(s).distance(from);
        if best.as_ref().is_none_or(|(e, _)| d < *e) {
            best = Some((d, curve));
        }
    }
    Ok(best.map(|(_, c)| c))
}

/// The parameter of the foot of `p` on the whole of `c`.
fn nearest(c: &Curve, p: Point3, budget: &mut Budget, stop: &Stop) -> Option<f64> {
    Some(c.invert_within(p, None, budget, stop).ok()?.foot().at)
}

/// Where `line` crosses the wall of `third`, beside `from`.
fn crossing(
    (line, from): (&Curve, Point3),
    (third, side): (Face<'_>, Side),
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point3>, BooleanError> {
    let Some(mut s) = nearest(line, from, budget, stop) else {
        return Ok(None);
    };
    for _ in 0..STEPS {
        let j = line.jet::<1>(s, Approach::Above);
        let (uv, foot, off) = surface_foot(third, side, j.point, budget, stop)?;
        let Some(n) = third.surface().normal(uv, [Approach::Above; 2]) else {
            return Ok(None);
        };
        let step = (foot - j.point).dot(n.as_vec()) / j.d[0].dot(n.as_vec());
        if !step.is_finite() {
            return Ok(None);
        }
        let next = s + step;
        if (step * j.d[0].length()).abs() <= reach * NEAR {
            return Ok((off <= reach).then(|| line.point(next)));
        }
        s = next;
    }
    Ok(None)
}
