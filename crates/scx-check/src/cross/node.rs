// Written for solidcorex. Apache-2.0.
//! What faces share about the point where a ball and a cylinder nearly touch inside it (row
//! `PF10173`).
//!
//! **The question.** A turn of a body leaves such a pair a rounding `g` off touching.
//! [`analytic::near_node`](scx_ssi::analytic::near_node) then gives where the walls cross but for a
//! ball about the touch, up to `sqrt(2 R g)` and more in radius. The walls stand within the
//! tolerance of each other in it, and yet they cross there, along a stretch as long as the ball is
//! wide: two sheets trimmed to that stretch cross inside both, deeper than the allowance. So the
//! reading is taken only where no point of the ball is inside both faces.
//!
//! **The proof.** Seen along the walls' normal at the touch, each face in the ball lies over the
//! tangent plane in one layer: its surface is one of the pair's two, a ball or a cylinder of at
//! least [`FLAT`] times the ball's radius with nearly that normal. Take the pair and every face that
//! an edge in the ball joins to one already taken. Let `n(x)` be how many of them lie over the
//! point `x` of the plane. Where every edge in the ball has two uses, by faces taken, that
//! lie on opposite sides of it, `n` is the same on both sides of each edge, so it is one number all
//! over the ball. One point where it is proved to be at most 1 then proves it everywhere: no two of
//! the faces lie over one another.
//!
//! The two uses of an edge are trims, each within a proved bound of the edge's curve and not on it,
//! and two edges' curves end near their vertex and not at it: `n` may be off by such an edge. So each
//! edge in the ball is asked to be a boundary of one of the pair, and no seam, and the trim's gap and
//! twice the end's, `d` together, to be no more than the pair's allowance once seen on the walls. A
//! point `x` of both faces where `n` is off lies over a point `p` of the segment between the two
//! trims at one parameter, which is within `d` of the curve there. Both surfaces pass `x`, and each
//! trim lies on one of the two, so with `s` their slope in the ball `x` is within `d sqrt(1 + s^2)`
//! of that boundary: no deeper in both faces than the allowance. What the gaps check proves of a
//! trim is asked first, and the trim is measured ([`trim_bound_charged`]) where that is too much. The
//! point where `n` is read stands clear of every edge.
//!
//! Which edges are in the ball is asked of the trims, not of the curves alone: an edge is passed over
//! only where its curve stands clear of the ball by as much as any of its uses, of whichever face,
//! may stand off the curve by what is stated of it, and by its ends' gaps, over which the loops
//! step. A collapsed edge is its point with the same allowance, and one in the ball proves nothing.
//!
//! What is proved is that no two of the faces cross in the ball. How near two that share a corner
//! alone come to each other beside it is another question, scored by another rule (`super`, "A
//! shared vertex"): the caller doesn't ask here for such a pair where it asks for contact.
//!
//! The common part of a ball and a rod is the case: its edges are the section's four arms out of
//! the touch, the ball's caps on one side of each and the rod's wall on the other. An edge with one
//! use (a sheet), two that lie on one side, a seam or a face of a third surface proves nothing, and
//! the pair is asked as before.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Face, FaceId, Use, UvSide};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3};
use scx_ssi::analytic::NearNode;
use scx_surface::Surface;

use super::balls::stated;
use super::{Halt, box_lower};
use crate::gaps::{allowance, trim_bound_charged};

/// How many times the ball's radius the faces' own radii are at least.
const FLAT: f64 = 8.0;
/// How many boxes an edge's curve is cut into at most to prove it far from a point.
const BOXES: u32 = 256;
/// How many points about the touch the faces are counted at, at most.
const AROUND: u32 = 16;

/// Whether the faces of the pair are proved to have no point inside both, by more than `allowed`, in
/// the ball about the touch that `near` leaves out (module doc). `Ok(false)` where that is not
/// proved.
///
/// # Errors
///
/// [`Halt::Exhausted`] where `budget` runs out first, [`Halt::Cancelled`] where `stop` is set.
// perf: a few boxes per edge of the faces that meet at the touch and up to sixteen points against
// them, only on a pair `near_node` answers, in place of the general search. The uses of each face
// that has one of those edges are read once ([`Fins`]).
pub(super) fn side_by_side(
    body: &Brep,
    [a, b]: [Face<'_>; 2],
    near: &NearNode,
    (allowed, zone): (f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    let (touch, radius) = (near.touch, near.within.mm());
    let Some((_, up, _)) = over(a, touch, radius) else {
        return Ok(false);
    };
    // The faces' layers over the plane's disc of `radius` lie in this ball.
    let ball = 1.25 * radius;
    // The walls' slopes against the plane in it, and what a length grows by on them.
    let slopes = [a, b].map(|f| slope(f, touch, radius, ball + allowed, up));
    let [Some(one), Some(other)] = slopes else {
        return Ok(false);
    };
    let steep = one.max(other);
    let grown = (1.0 + steep * steep).sqrt() * (1.0 + 8.0 * f64::EPSILON);
    let mut faces = vec![a, b];
    let mut taken = BTreeSet::from([a.id(), b.id()]);
    let mut fins = Fins::new(body);
    let mut inside: Vec<(&Curve, Extent1d)> = Vec::new();
    let mut seen: BTreeSet<EdgeId> = BTreeSet::new();
    let mut next = 0;
    while let Some(&face) = faces.get(next) {
        next += 1;
        if [a, b].iter().all(|f| f.surface() != face.surface()) {
            return Ok(false);
        }
        for u in face.uses() {
            turn(budget, stop)?;
            let e = u.edge();
            if !seen.insert(e.id()) {
                continue;
            }
            // How far any trim of the edge may stand from its curve.
            let uses = fins.uses(e, budget, stop)?;
            let off = uses.iter().fold(0.0f64, |m, &u| m.max(stated(u, zone)));
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                if e.start().point().distance(touch) > ball + off {
                    continue;
                }
                return Ok(false);
            };
            let ends = [(interval.min(), e.start()), (interval.max(), e.end())]
                .map(|(t, v)| curve.point(t).distance(v.point()));
            let ends = 2.0 * ends[0].max(ends[1]);
            if clear(curve, *interval, touch, ball + off + ends, budget, stop)? {
                continue;
            }
            let [x, y] = *uses.as_slice() else {
                return Ok(false);
            };
            let sides = [x, y].map(|u| left(u, touch, radius, up));
            let [Some(p), Some(q)] = sides else {
                return Ok(false);
            };
            let ids = [x, y].map(|u| u.face().id());
            let of_pair = ids.contains(&a.id()) || ids.contains(&b.id());
            if p == q || ids[0] == ids[1] || !of_pair {
                return Ok(false);
            }
            for u in [x, y] {
                if (allowance(u, zone) + ends) * grown <= allowed {
                    continue;
                }
                let records = [u.bound(), u.edge().accuracy()];
                let measured = trim_bound_charged(u, records, zone, budget);
                // The lift is charged when it is done: one cut short leaves the budget run out.
                budget.charge(0).map_err(|_| Halt::Exhausted)?;
                match measured {
                    Some(off) if (off + ends) * grown <= allowed => {}
                    _ => return Ok(false),
                }
            }
            for f in [x.face(), y.face()] {
                if taken.insert(f.id()) {
                    faces.push(f);
                }
            }
            inside.push((curve, *interval));
        }
    }
    let x = up.any_perp().as_vec();
    let y = up.as_vec().cross(x);
    for k in 0..AROUND {
        let angle = std::f64::consts::TAU * f64::from(k) / f64::from(AROUND);
        let q = touch + (x * fmath::cos(angle) + y * fmath::sin(angle)) * (0.75 * radius);
        // Four allowances: one for the trims, and how far the walls stand from the plane there.
        let mut free = true;
        for &(c, i) in &inside {
            free = free && clear(c, i, q, 4.0 * allowed, budget, stop)?;
        }
        if !free {
            continue;
        }
        // Which side a point lies on is read from all of a face's trims.
        for _ in faces.iter().flat_map(|f| f.uses()) {
            turn(budget, stop)?;
        }
        let sides = faces
            .iter()
            .map(|&f| f.contains_uv(over(f, q, radius)?.0))
            .collect::<Option<Vec<_>>>();
        if let Some(sides) = sides
            && sides.iter().all(|s| *s != UvSide::Near)
        {
            return Ok(sides.iter().filter(|s| **s == UvSide::Inside).count() <= 1);
        }
    }
    Ok(false)
}

/// The uses behind edges' fins, as [`Edge::uses`] gives them. That looks through the face's loops
/// anew for each fin, which over a rim of many edges is the square of their number; here a face's
/// uses are read once, when the first of its edges is asked for.
struct Fins<'a> {
    body: &'a Brep,
    read: BTreeSet<FaceId>,
    /// The first use of the edge in the face that runs forward (`true`) or against it.
    first: BTreeMap<(FaceId, EdgeId, bool), Use<'a>>,
}

impl<'a> Fins<'a> {
    const fn new(body: &'a Brep) -> Self {
        Self {
            body,
            read: BTreeSet::new(),
            first: BTreeMap::new(),
        }
    }

    /// The uses of `e`, one for each fin in their order: a unit and a look at `stop` for each fin,
    /// and for each use of a face not read before.
    fn uses(
        &mut self,
        e: Edge<'a>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Use<'a>>, Halt> {
        let mut uses = Vec::new();
        for fin in e.fins() {
            turn(budget, stop)?;
            if !self.read.contains(&fin.face) {
                let face = self.body.face(fin.face).ok_or(Halt::Enclosure)?;
                for u in face.uses() {
                    turn(budget, stop)?;
                    let key = (fin.face, u.edge().id(), u.sense() == Sense::Forward);
                    self.first.entry(key).or_insert(u);
                }
                self.read.insert(fin.face);
            }
            // A finished body has a use for every fin.
            let key = (fin.face, e.id(), fin.sense == Sense::Forward);
            uses.push(*self.first.get(&key).ok_or(Halt::Enclosure)?);
        }
        Ok(uses)
    }
}

/// One unit of work, and a look at `stop`.
fn turn(budget: &mut Budget, stop: &Stop) -> Result<(), Halt> {
    stop.check().map_err(|_| Halt::Cancelled)?;
    budget.charge(1).map_err(|_| Halt::Exhausted)
}

/// The foot of `p` on `f`'s surface, the normal along `S_u x S_v` there and the surface's radius:
/// only for a ball or a cylinder at least [`FLAT`] times `radius` round that `p` lies near.
fn over(f: Face<'_>, p: Point3, radius: f64) -> Option<(Point2, UnitVec3, f64)> {
    let (at, n, round, off) = match f.surface() {
        Surface::Sphere(s) => {
            let foot = *s.invert(p, None).foot();
            (
                foot.at,
                s.normal(foot.at),
                s.radius(),
                foot.point.distance(p),
            )
        }
        Surface::Cylinder(c) => {
            let foot = *c.invert(p, None).foot();
            (
                foot.at,
                c.normal(foot.at),
                c.radius(),
                foot.point.distance(p),
            )
        }
        _ => return None,
    };
    (round.mm() >= FLAT * radius && off <= 0.125 * radius).then_some((at, n, round.mm()))
}

/// How steep `f` stands at most against the plane square to `up`, within `reach` of the touch.
fn slope(f: Face<'_>, touch: Point3, radius: f64, reach: f64, up: UnitVec3) -> Option<f64> {
    let (_, n, round) = over(f, touch, radius)?;
    let sine = n.as_vec().cross(up.as_vec()).length() + reach / round;
    (sine < 0.5).then(|| sine / (1.0 - sine * sine).sqrt())
}

/// Whether the face of use `u` lies on the left of its edge's curve seen against `up`: a forward use
/// has its face on the left, seen from the side `S_u x S_v` points to.
fn left(u: Use<'_>, touch: Point3, radius: f64, up: UnitVec3) -> Option<bool> {
    let (_, n, _) = over(u.face(), touch, radius)?;
    Some((u.sense() == Sense::Forward) == (n.dot(up.as_vec()) > 0.0))
}

/// Whether the curve is proved farther than `d` from `p` all along `over`.
fn clear(
    c: &Curve,
    over: Extent1d,
    p: Point3,
    d: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    let mut parts = vec![[over.min(), over.max()]];
    for _ in 0..BOXES {
        let Some([a, b]) = parts.pop() else {
            return Ok(true);
        };
        turn(budget, stop)?;
        let q = c.enclose_over(a, b);
        if box_lower(p, &[q.x, q.y, q.z]) > d {
            continue;
        }
        let m = 0.5 * (a + b);
        if [a, m, b].iter().any(|&t| c.point(t).distance(p) <= d) || !(a < m && m < b) {
            return Ok(false);
        }
        parts.extend([[a, m], [m, b]]);
    }
    Ok(parts.is_empty())
}

#[cfg(test)]
mod tests;
