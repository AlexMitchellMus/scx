// Written for solidcorex. Apache-2.0.
//! [`pick_by_points`]: the faces, edges or vertices an application names by points near them
//! (a click, a saved design's pick points), chosen by the pin's rule on top of
//! [`pick_at`](crate::pick_at)'s candidates.
//!
//! **The rule** (the pin's ops `pick::nearest`, `pick::edges`, `pick::vertices`,
//! `pick::faces`). A point picks the entity of the kind asked for that is nearest it, the
//! distance to the entity as the body holds it (a face's as it is trimmed). It picks none
//! ([`BodyqRefusal::PickNone`]) when no entity is within the tolerance. It is ambiguous
//! ([`BodyqRefusal::PickAmbiguous`]) when a second entity is within the tolerance too and
//! farther than the nearest by no more than the two entities' coincidence: two entities the
//! body itself holds as one place (a point at a cube's corner is as near three edges). The
//! points are taken in order and the first that misses ends the pick, naming its index.
//!
//! **The caller's rule** ([`PickRule`]). [`Tie::Ambiguous`] is the pin's ops rule above.
//! [`Tie::First`] takes the nearest and the lower id of two as near, as SolidCraft's blend picks
//! (`blend_smlib::resolve`) and its trims' `nearest_within` took the first of equal ones.
//! [`PickRule::smooth`] (edges only, SolidCraft's blend picks) passes over an edge proved
//! smooth to within that angle ([`tangent_all_along`]; a seam is smooth) while an edge as near
//! as it (within the two edges' coincidence) is not proved smooth: a pick at the vertex where a
//! cylinder's seam meets its rim takes the rim. A smooth edge clearly nearest is still the pick.
//! Only the edges as near as the nearest are asked, so the test costs nothing off a tie.
//!
//! **Each once, first point wins** (SolidCraft's `each_once` over the pin's per-point answer).
//! An entity two points pick is listed once, in the order of the first point that picked it;
//! [`PointPicks::place`] gives each point's entity among them.
//!
//! The candidates and their distances are [`pick_at`](crate::pick_at)'s: each within the
//! tolerance plus the entity's coincidence, sorted by (distance, id), so the nearest is the
//! first; two at one distance are always ambiguous (the coincidence is never below the
//! resolution).

use scx_brep::{Brep, Entity, EntityKind};
use scx_num::budget::{Budget, Stop};
use scx_num::units::{Accuracy, Length, coincident};
use scx_num::vector3d::Point3;

use crate::edge_end::MAX_PICK_TOLERANCE;
use crate::error::{BodyqError, BodyqRefusal};
use crate::pick_at::{Picked, pick_at};
use crate::tangent::{Tangency, tangent_all_along};

/// What a pick by points chose: the entities picked, each once in the order its first point
/// picked it, and for each point its entity's place among them.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct PointPicks {
    /// The entities picked, each once, in the order of the first point that picked each.
    pub entities: Vec<Entity>,
    /// For each of [`entities`](Self::entities), the index of the first point that picked it.
    pub first: Vec<usize>,
    /// For each point, the index into [`entities`](Self::entities) of the entity it picked.
    pub place: Vec<usize>,
}

impl PointPicks {
    /// The entity point `point` picked; `None` for an index past the points.
    #[must_use]
    pub fn entity_of(&self, point: usize) -> Option<Entity> {
        self.place
            .get(point)
            .and_then(|&at| self.entities.get(at).copied())
    }

    fn push(&mut self, point: usize, e: Entity) {
        let at = if let Some(at) = self.entities.iter().position(|&x| x == e) {
            at
        } else {
            self.entities.push(e);
            self.first.push(point);
            self.entities.len() - 1
        };
        self.place.push(at);
    }
}

/// How two candidates as near as each other are told apart (the module docs).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Tie {
    /// The pin's ops rule: two as near are [`BodyqRefusal::PickAmbiguous`].
    #[default]
    Ambiguous,
    /// The nearest, the lower id of two at one distance (SolidCraft's blend picks and trim
    /// `nearest_within`: the first of equal ones).
    First,
}

/// The choice rule of a [`pick_by_points`] (the module docs). The default is the pin's ops rule.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct PickRule {
    /// Two as near as each other.
    pub tie: Tie,
    /// For an edge pick: pass over an edge proved smooth to within this angle (radians) while
    /// an edge as near is not (SolidCraft's blend picks, at its half a degree); `None` takes
    /// every edge alike.
    pub smooth: Option<f64>,
}

/// For each of `points` in order, the entity of kind `want` (a face, edge or vertex) of `body`
/// nearest it within `tolerance`, chosen by `rule` (the module docs); each entity listed once,
/// the first point that picks it placing it.
///
/// No points pick nothing (an empty answer). Work is [`pick_at`]'s for each point up to the
/// first miss: one window of the body's box tree per point, so a body's far entities are never
/// measured (the pin measured every entity of the kind from every point), plus, with
/// [`PickRule::smooth`], [`tangent_all_along`] on each edge tied with the nearest.
///
/// # Errors
///
/// - [`BodyqError::Refused`]: [`PickNone`](BodyqRefusal::PickNone) or
///   [`PickAmbiguous`](BodyqRefusal::PickAmbiguous) naming the kind and the first point that
///   misses; a tolerance not finite, above zero and below [`MAX_PICK_TOLERANCE`] (the pin's
///   ops `pick::MAX_TOLERANCE`), or a smooth angle not finite, positive and below pi
///   ([`Tolerance`](BodyqRefusal::Tolerance)); and those of [`pick_at`] (a coordinate not
///   finite, a kind with no place).
/// - The rest of [`pick_at`]'s and, with [`PickRule::smooth`], of [`tangent_all_along`] on a
///   tied edge (an edge of one face is never smooth).
pub fn pick_by_points(
    body: &Brep,
    points: &[Point3],
    want: EntityKind,
    tolerance: Length,
    rule: PickRule,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<PointPicks, BodyqError> {
    let tol = tolerance.mm();
    let angle_ok = rule
        .smooth
        .is_none_or(|a| a.is_finite() && a > 0.0 && a < core::f64::consts::PI);
    if !(tol.is_finite() && tol > 0.0 && tol < MAX_PICK_TOLERANCE && angle_ok) {
        return Err(BodyqError::Refused(BodyqRefusal::Tolerance));
    }
    if points
        .iter()
        .any(|p| !(p.x.is_finite() && p.y.is_finite() && p.z.is_finite()))
    {
        return Err(BodyqError::Refused(BodyqRefusal::NotFinite));
    }
    let mut picks = PointPicks {
        place: Vec::with_capacity(points.len()),
        ..PointPicks::default()
    };
    for (i, p) in points.iter().enumerate() {
        let near = pick_at(
            body,
            core::slice::from_ref(p),
            want,
            tolerance,
            budget,
            stop,
        )?;
        let row = near.first().map_or(&[][..], Vec::as_slice);
        let smooth = rule.smooth.filter(|_| want == EntityKind::Edge);
        let row = sharp_first(body, row, smooth, budget, stop)?;
        picks.push(i, chosen(body, &row, rule.tie, want, i)?);
    }
    Ok(picks)
}

/// `row` with the edges tied with its nearest that are proved smooth to within `smooth`
/// left out, when one tied with them is not (the module docs).
fn sharp_first(
    body: &Brep,
    row: &[Picked],
    smooth: Option<f64>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Picked>, BodyqError> {
    let (Some(angle), Some(nearest)) = (smooth, row.first()) else {
        return Ok(row.to_vec());
    };
    let tied = row
        .iter()
        .take_while(|p| p.distance - nearest.distance <= apart(body, nearest.entity, p.entity))
        .count();
    if tied < 2 {
        return Ok(row.to_vec());
    }
    let mut proved = Vec::with_capacity(tied);
    for p in row.iter().take(tied) {
        let Entity::Edge(e) = p.entity else {
            proved.push(false);
            continue;
        };
        let smooth = match tangent_all_along(body, e, angle, budget, stop) {
            Ok(Tangency::Tangent { .. }) => true,
            Ok(_) | Err(BodyqError::Refused(BodyqRefusal::OneSided { .. })) => false,
            Err(e) => return Err(e),
        };
        proved.push(smooth);
    }
    if proved.iter().all(|&s| s) {
        return Ok(row.to_vec());
    }
    Ok(row
        .iter()
        .enumerate()
        .filter(|&(k, _)| !proved.get(k).copied().unwrap_or(false))
        .map(|(_, p)| *p)
        .collect())
}

/// The rule on one point's candidates, sorted by (distance, id).
fn chosen(
    body: &Brep,
    row: &[Picked],
    tie: Tie,
    kind: EntityKind,
    point: usize,
) -> Result<Entity, BodyqError> {
    let Some(nearest) = row.first() else {
        return Err(BodyqError::Refused(BodyqRefusal::PickNone { kind, point }));
    };
    if let (Tie::Ambiguous, Some(second)) = (tie, row.get(1))
        && second.distance - nearest.distance <= apart(body, nearest.entity, second.entity)
    {
        return Err(BodyqError::Refused(BodyqRefusal::PickAmbiguous {
            kind,
            point,
        }));
    }
    Ok(nearest.entity)
}

/// How far apart two entities' distances may be and still be one place: their coincidence.
fn apart(body: &Brep, a: Entity, b: Entity) -> f64 {
    coincident(body.resolution(), accuracy(body, a), accuracy(body, b)).mm()
}

/// The accuracy the body records for `e` (zero where it records none).
fn accuracy(body: &Brep, e: Entity) -> Accuracy {
    match e {
        Entity::Face(f) => body.face(f).and_then(scx_brep::Face::accuracy),
        Entity::Edge(id) => body
            .edge(id)
            .and_then(scx_brep::Edge::accuracy)
            .map(|r| r.acc),
        Entity::Vertex(id) => body
            .vertex(id)
            .and_then(scx_brep::Vertex::accuracy)
            .map(|r| r.acc),
        _ => None,
    }
    .unwrap_or(Accuracy::ZERO)
}
