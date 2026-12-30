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
//! the touch, and the edge's is its foot there. The surfaces know nothing of the face's trim: the touch is
//! moved only where the whole way there is proved to lie on one patch of the face ([`one_patch`]).
//!
//! Walls with no such line in closed form are left as they are read: of two holes, a cylinder beside one
//! stored as a net is such a pair.

use std::cmp::Ordering;

use scx_brep::{Edge, EdgeShape, Face};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::interval::round_up;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_ssi::analytic::{self, Intersection, IntersectionCurve, Rims};
use scx_surface::{Closed, Surface};

use crate::contact::{Parts, Scanned, Touched, pair_accuracy};
use crate::error::{BooleanDefect, BooleanError};
use crate::faceface::top_speed;
use crate::geom::{EdgeFoot, Operands, Side, edge_foot_by_span, pay, recorded, surface_foot};
use crate::returning::{beyond, proved, rims_clear};

/// The most steps the line's crossing with the other wall is solved in: from a start beside it each
/// squares the error.
const STEPS: usize = 8;

/// The share of the reach a step is the last one within: the error it leaves is of its square. Places
/// nearer than that are one, and distances that near each other are equal.
pub(crate) const NEAR: f64 = 1e-4;

/// The least cosine between the normals of two walls beside a line they touch along. Beside it they
/// turn by some `sqrt(2 e k)`, so walls 60 degrees apart there touch along no line this near unless the
/// hole is of the reach's own size.
const LEVEL: f64 = 0.5;

/// A touch placed by the three surfaces: the place, and its foot on the edge.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Placed {
    /// The edge's parameter the touch was found at.
    pub(crate) from: f64,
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
/// between the two farther than `reach` from `other`. Nor where both walls touch `other` and give two
/// places, or one touches it along lines as near that do: nothing here says which is meant. The touch then
/// stays where it was found.
///
/// Placed here or left, under either proof mode, the touch is a contact on a curved NURBS edge and the pieces
/// of that edge owe [`Owed::NurbsEdgeFoot`](scx_num::cert::Owed::NurbsEdgeFoot): a touch left where it was
/// found is a debt on the body, never a silent answer.
///
/// # Errors
///
/// [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`]; [`pair_accuracy`]'s and the feet's.
// perf: per tangent hit of a fitted edge up to four feet; the closed form of `other` with each of the edge's
// two walls that is level with it there, and a few feet more where they touch.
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
    let mut found: Option<Placed> = None;
    for (own, third) in [(p, q), (q, p)] {
        let lines = touch_of(
            (ops, side, touched),
            own,
            other,
            (from, reach * NEAR),
            budget,
            stop,
        )?;
        let Some(at) = one_crossing((&lines, from), (third, side), reach, budget, stop)? else {
            continue;
        };
        let Some(foot) = edge_foot_by_span(ed, side, at, reach, budget, stop)? else {
            continue;
        };
        // One touch: the edge stays by the wall from the one place to the other.
        let one = match Extent1d::new(t.min(foot.t), t.max(foot.t)) {
            Some(run) => proved(curve, run, other.surface(), reach, budget, stop)?,
            None => foot.t == t,
        };
        if !one {
            continue;
        }
        if let Some(x) = found {
            return Ok((x.at.distance(at) <= reach * NEAR).then_some(x));
        }
        let (uv, ..) = surface_foot(other, side.other(), at, budget, stop)?;
        let from = t;
        found = Some(Placed { from, at, uv, foot });
    }
    Ok(found)
}

/// Whether the fitted edge `ed` comes from where the touch `x` was found to where it is placed on one patch
/// of the face `other`: within `reach` of its surface all the way, with no edge that ends the face and no
/// vertex of it, a seam's end or a pole, in the ball about the way. A place no more than `reach` off the
/// way, as the seam's is, lies in that ball. One left open is a no. A way that lies in a window whole is on
/// one patch as well: the face test at the end of it leaves the touch out, as it would have at its start.
///
/// The surfaces place a touch without the face's trim: past a window in the face, or in one, it would be
/// lost with the touch it was found as.
///
/// # Errors
///
/// [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`].
// perf: per touch placed so, one gap search and one distance from each edge that ends the face.
pub(crate) fn one_patch(
    (ops, side, touched): (Operands<'_>, Side, &Touched),
    ed: Edge<'_>,
    other: Face<'_>,
    x: &Placed,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let EdgeShape::Curve { curve, .. } = ed.shape() else {
        return Ok(false);
    };
    let Some(run) = Extent1d::new(x.from.min(x.foot.t), x.from.max(x.foot.t)) else {
        return Ok(false);
    };
    pay(1, budget, stop)?;
    let ball = round_up(round_up(top_speed(curve, run) * round_up(run.length())) + reach);
    if !ball.is_finite() {
        return Ok(false);
    }
    let (p, fside) = (curve.point(x.from), side.other());
    let mut scanned = Scanned::default();
    if let Some(parts) = touched.parts(fside, other.id()) {
        for v in &parts.vertices {
            stop.check()?;
            scanned.pass(1, budget)?;
            let clear = ops.of(fside).vertex(*v).is_some_and(|v| {
                let own = recorded(v.accuracy()).map_or(0.0, |a| a.length().mm());
                beyond(v.point(), p, round_up(ball + own))
            });
            if !clear {
                return Ok(false);
            }
        }
    }
    Ok(rims_clear(
        ops,
        (fside, other),
        None,
        (p, ball),
        &mut scanned,
        budget,
        stop,
    )? && proved(curve, run, other.surface(), reach, budget, stop)?)
}

/// The curve the faces `own` of `side` and `other` touch along, the nearest to `from` of several, as
/// stage 4 reads the pair, with those as near at the same place ([`nearest_ones`]). Empty where two are
/// as near at two places.
fn touch_of(
    (ops, side, touched): (Operands<'_>, Side, &Touched),
    own: Face<'_>,
    other: Face<'_>,
    (from, apart): (Point3, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Curve>, BooleanError> {
    // A face stage 2 does not hold is in no pair of stage 4's.
    let (Some(mine), Some(theirs)) = (
        touched.parts(side, own.id()),
        touched.parts(side.other(), other.id()),
    ) else {
        return Ok(Vec::new());
    };
    let faces = match side {
        Side::A => [(own, mine), (other, theirs)],
        Side::B => [(other, theirs), (own, mine)],
    };
    let [(a, _), (b, _)] = faces;
    let (Some(ae), Some(be)) = (a.uv_box(), b.uv_box()) else {
        return Ok(Vec::new());
    };
    if !level([(own, side), (other, side.other())], from, budget, stop)? {
        return Ok(Vec::new());
    }
    pay(price([a.surface(), b.surface()]), budget, stop)?;
    pay(records([mine, theirs]), budget, stop)?;
    let [pa, pb] = pair_accuracy(ops, faces, budget, stop)?;
    let met = ops.closed_form(
        [a.surface(), b.surface()],
        [&ae, &be],
        pa,
        pb,
        Rims::default(),
    )?;
    let Closed::Solved(Intersection::Pieces { curves, .. }) = met else {
        return Ok(Vec::new());
    };
    let mut feet: Vec<(f64, Point3, Curve)> = Vec::new();
    for IntersectionCurve { curve, contact, .. } in curves {
        if contact != analytic::Contact::Tangent {
            continue;
        }
        let Some(s) = nearest(&curve, from, budget, stop)? else {
            continue;
        };
        let foot = curve.point(s);
        feet.push((foot.distance(from), foot, curve));
    }
    Ok(nearest_ones(feet, apart))
}

/// The curves of `feet`, each a distance, its place and the curve, that are no more than `apart` farther than
/// the nearest: that one first. Empty where the places of these span more than `apart`: nothing says which is
/// meant. Every one is held against the rest, so the order they are read in decides nothing.
fn nearest_ones(mut feet: Vec<(f64, Point3, Curve)>, apart: f64) -> Vec<Curve> {
    let key = |x: &(f64, Point3, Curve)| [x.0, x.1.x, x.1.y, x.1.z];
    feet.sort_by(|a, b| {
        let by = key(a).into_iter().zip(key(b)).map(|(a, b)| a.total_cmp(&b));
        by.fold(Ordering::Equal, Ordering::then)
    });
    let Some(least) = feet.first().map(|x| x.0) else {
        return Vec::new();
    };
    feet.retain(|x| x.0 - least <= apart);
    if !within(feet.iter().map(|x| x.1), apart) {
        return Vec::new();
    }
    feet.into_iter().map(|x| x.2).collect()
}

/// Whether `places` lie in a box whose diagonal is no more than `apart`: no two are farther from each other,
/// whatever their order.
fn within(places: impl Iterator<Item = Point3>, apart: f64) -> bool {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for p in places {
        for ((lo, hi), x) in lo.iter_mut().zip(&mut hi).zip([p.x, p.y, p.z]) {
            *lo = lo.min(x);
            *hi = hi.max(x);
        }
    }
    let [lo, hi] = [lo, hi].map(|[x, y, z]| Point3::new(x, y, z));
    lo.distance(hi) <= apart
}

/// Whether two walls stand level at `p`, nearly enough to touch beside it ([`LEVEL`]). Where one has no
/// normal the walls themselves are asked.
fn level(
    walls: [(Face<'_>, Side); 2],
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let mut normals = [None; 2];
    for (n, (face, side)) in normals.iter_mut().zip(walls) {
        stop.check()?;
        let (uv, ..) = surface_foot(face, side, p, budget, stop)?;
        *n = face.surface().normal(uv, [Approach::Above; 2]);
    }
    let [Some(m), Some(n)] = normals else {
        return Ok(true);
    };
    Ok(m.as_vec().dot(n.as_vec()).abs() >= LEVEL)
}

/// What the closed form of two walls is paid: a unit, one a pole of a wall stored as a net, and for two
/// nets one a pair of poles, as their profiles are crossed piece by piece.
fn price(walls: [&Surface; 2]) -> u64 {
    let [a, b] = walls.map(|s| s.net().map_or(0, |n| n.points().points().len() as u64));
    (1 + a).saturating_mul(1 + b)
}

/// What [`pair_accuracy`] reads of two faces: each wide vertex of one beside each wide edge of the
/// other, 64 a unit.
fn records([a, b]: [&Parts; 2]) -> u64 {
    let read = |x: &Parts, y: &Parts| {
        x.wide_edges.len() as u64 + x.wide.len() as u64 * (1 + y.wide_edges.len() as u64)
    };
    (read(a, b) + read(b, a)) / 64
}

/// The parameter of the foot of `p` on the whole of `c`; `None` where the curve gives none.
///
/// # Errors
///
/// [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`].
fn nearest(
    c: &Curve,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, BooleanError> {
    pay(1, budget, stop)?;
    match c.invert_within(p, None, budget, stop) {
        Ok(inv) => Ok(Some(inv.foot().at)),
        Err(CurveError::Exhausted(x)) => Err(BooleanError::of_budget(x)),
        Err(CurveError::Stopped) => Err(BooleanError::Cancelled),
        Err(_) => Ok(None),
    }
}

/// Where `lines`, all as near to `from` at one place, cross the wall of `third` beside it. That place is off the
/// wall by as much as the edge is, so lines that lean from each other there can cross it apart: `None` then,
/// and where one of them does not cross it.
fn one_crossing(
    (lines, from): (&[Curve], Point3),
    (third, side): (Face<'_>, Side),
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point3>, BooleanError> {
    let mut places = Vec::with_capacity(lines.len());
    for line in lines {
        let Some(at) = crossing((line, from), (third, side), reach, budget, stop)? else {
            return Ok(None);
        };
        places.push(at);
    }
    let one = within(places.iter().copied(), reach * NEAR);
    Ok(places.first().copied().filter(|_| one))
}

/// Where `line` crosses the wall of `third`, beside `from`.
fn crossing(
    (line, from): (&Curve, Point3),
    (third, side): (Face<'_>, Side),
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point3>, BooleanError> {
    let Some(mut s) = nearest(line, from, budget, stop)? else {
        return Ok(None);
    };
    // The one wall here no earlier step need have read: paid for alike, read before or not.
    (third.read_region_within(budget, stop)).map_err(|e| match e {
        CurveError::Exhausted(x) => BooleanError::of_budget(x),
        CurveError::Stopped => BooleanError::Cancelled,
        _ => BooleanError::Defect(BooleanDefect::NoUvBox {
            operand: side.operand(),
            face: third.id(),
        }),
    })?;
    for _ in 0..STEPS {
        pay(1, budget, stop)?;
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

#[cfg(test)]
#[path = "fitted_touch_tests.rs"]
mod tests;
