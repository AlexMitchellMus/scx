// Written for solidcorex. Apache-2.0.
//! The rounds that go with a flat face moved straight (row PF11620): a rib's wall or the floor
//! beside it takes the round at the rib's foot along, both ways, as the pin's `transform_face`
//! does (`moved_with_fillets`, #37981 and #42585) and as an offset of the same face does.
//!
//! The pin takes the round off, moves the face and rolls the round again. A round between the moved
//! flat face and a wall that stays is the same round slid along that wall, so here it is moved,
//! not made again: one translation puts the face on its new plane and leaves every such wall on
//! its own surface ([`Foot::by`]). The replacement then carries the round with both its tangent
//! edges ([`Carry::still`](crate::replace::Carry)).
//!
//! A round goes along where all of this holds:
//! - it is on the outer side of the moved plane, in an inside corner. A round on an outside edge
//!   stays, and the face meets it or steps off it (`beside_round`, PF1430), as the pin's stays;
//! - it is tangent to the moved face along a rail of its own, and to another face, its wall, along
//!   another. One that rests on a sharp edge, or whose other side is parallel to the moved
//!   face (a slot's round end) or a curved wall along the round (a drawn profile's next arc) is no round
//!   between two walls, and is met as before.
//!
//! What a round runs into goes along too where it is tangent to it and the map would move it off
//! its own surface: the ball in a corner, the round of the next edge.
//!
//! Where no one translation does it (walls that lean differently on both sides of the face, a wall
//! that is a cone or a ball), the round would have to be rolled again, which this crate does not do:
//! [`MoveRefusal::TouchesBlend`](super::MoveRefusal::TouchesBlend) names it.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, Tangency, tangent_all_along};
use scx_boolean::{BooleanError, with_analytics};
use scx_brep::op::Cx;
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, FaceId, Use};
use scx_curve::CurveError;
use scx_num::budget::Budget;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Surface, same_surface};

use super::{MoveRefusal, MoveUnsupported, TANGENT_ANGLE};
use crate::blend::{is_rail, stored_supports};
use crate::draft::out_side;
use crate::error::{LocalDefect, LocalError};
use crate::replace::absent;

/// The most the normals may differ across a smooth edge of a net that is no plane, cylinder, cone
/// or ball, radians: its edges are fitted, so they are tangent to that, not to [`TANGENT_ANGLE`]. It only
/// refuses a round, never carries one.
const NET_ANGLE: f64 = 1.0e-4;

/// The least sine between a new condition on the translation and those before it for it to be one of
/// its own: nearer than that the walls are parallel to the moved face, or say the same.
const APART: f64 = 1.0e-6;

/// The rounds that go with the faces moved, and the one translation that takes them.
pub(super) struct Foot {
    /// The rounds, and what they run into, none of them asked for.
    pub(super) rounds: BTreeSet<FaceId>,
    /// The faces beside them that the translation leaves on their own surfaces.
    pub(super) still: BTreeSet<FaceId>,
    /// The translation: each moved plane goes where it was asked to.
    pub(super) by: Vec3,
    /// The body with its nets read as the planes and cylinders they are, where it has such nets.
    pub(super) read: Option<Brep>,
}

/// The rounds in the inside corners of the flat faces among `moved` that go with them when they
/// move by `t` (module docs); `None` where there is none.
///
/// perf: the tangency of each edge between a moved plane and a curved face beside it. A body with a
/// net there, or beside that face, is read as its planes and cylinders first, for the answer alone.
///
/// # Errors
///
/// [`MoveRefusal::TouchesBlend`] for a round that would have to be made again;
/// [`MoveUnsupported::TangencyUndecided`]; the budget's end and a stop.
pub(super) fn foot(
    body: &Brep,
    moved: &BTreeSet<FaceId>,
    t: Vec3,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Foot>, LocalError> {
    // The edges between a moved face and one that stays, neither of them known to be a plane beside a plane.
    let flat = |f: FaceId| {
        matches!(
            body.face(f).map(scx_brep::Face::surface),
            Some(Surface::Plane(_))
        )
    };
    let net = |f: FaceId| {
        matches!(
            body.face(f).map(scx_brep::Face::surface),
            Some(Surface::Nurbs(_))
        )
    };
    let mut beside: BTreeMap<EdgeId, (FaceId, FaceId)> = BTreeMap::new();
    for &m in moved.iter().filter(|&&m| flat(m) || net(m)) {
        for u in body.face(m).ok_or_else(|| absent(m.into()))?.uses() {
            if let [a, b] = fins(&u.edge())[..] {
                let r = if a == m { b } else { a };
                if !(moved.contains(&r) || flat(m) && flat(r)) {
                    beside.insert(u.edge().id(), (m, r));
                }
            }
        }
    }
    if beside.is_empty() {
        return Ok(None);
    }
    // The wall a round rests on may be a net too, beside a moved plane that is none.
    let mut nets = beside.values().any(|&(m, r)| net(m) || net(r));
    for &(_, r) in beside.values() {
        if !nets && !flat(r) {
            let mut uses = body.face(r).ok_or_else(|| absent(r.into()))?.uses();
            nets = uses.any(|u| fins(&u.edge()).into_iter().any(net));
        }
    }
    let read = if nets {
        with_analytics(body, cx.doc, cx.settings.proofs, budget, cx.stop).map_err(|e| match e {
            BooleanError::Cancelled => LocalError::Stopped,
            e => LocalError::Boolean(e),
        })?
    } else {
        None
    };
    let mut at = Reading {
        body: read.as_ref().unwrap_or(body),
        budget,
        cx,
    };
    let zone = body.resolution().zone().mm();

    let mut asks = Asks::default();
    let mut rounds = BTreeSet::new();
    for (&e, &(m, r)) in &beside {
        let Surface::Plane(p) = at.surface(m)? else {
            continue;
        };
        // A stored blend's rail is its definition's to say ([`super::touches_blend`]).
        if matches!(at.surface(r)?, Surface::Plane(_)) || stored_supports(body, r).is_some() {
            continue;
        }
        let Some(out) = out_side(at.body, m)? else {
            continue;
        };
        let n = p.frame().z().as_vec() * out;
        if n.dot(t).abs() <= zone || !above(at.body, r, p.frame().origin(), n)? || !at.tangent(e)? {
            continue;
        }
        match at.wall(r, e, m, n)? {
            Wall::None => {}
            Wall::Rolled => return Err(torn(BTreeSet::from([r]))),
            Wall::Plane(s) => {
                asks.walls.push((s, 0.0));
                rounds.insert(r);
            }
            Wall::Along(x, y) => {
                asks.walls.extend([(x, 0.0), (y, 0.0)]);
                rounds.insert(r);
            }
        }
    }
    if rounds.is_empty() {
        return Ok(None);
    }
    for &m in moved {
        match at.surface(m)? {
            Surface::Plane(p) => {
                let n = p.frame().z().as_vec();
                asks.moved.push((n, n.dot(t)));
            }
            _ => asks.whole = true,
        }
    }
    let Some(by) = asks.translation(t, zone) else {
        return Err(torn(rounds));
    };
    let (rounds, still) = at.taken(moved, rounds, by)?;
    Ok(Some(Foot {
        rounds,
        still,
        by,
        read,
    }))
}

/// Whether face `m` is the floor of a pocket: every face beside it rises from it on its outer side.
/// Moved out through the far side it leaves a through hole, and its rounds a ledge round that
/// (#36367), as the pin's.
pub(super) fn is_floor(body: &Brep, m: FaceId) -> Result<bool, LocalError> {
    let face = body.face(m).ok_or_else(|| absent(m.into()))?;
    let (Surface::Plane(p), Some(out)) = (face.surface(), out_side(body, m)?) else {
        return Ok(false);
    };
    let n = p.frame().z().as_vec() * out;
    for u in face.uses() {
        for r in fins(&u.edge()) {
            if r != m && !above(body, r, p.frame().origin(), n)? {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// Whether face `r`, beside the plane through `at` with the outer normal `n`, goes farthest from it on
/// that side, read at the ends and middles of its edges: a round tangent to the plane is all on
/// one side of it.
fn above(body: &Brep, r: FaceId, at: Point3, n: Vec3) -> Result<bool, LocalError> {
    let mut far = 0.0_f64;
    for u in body.face(r).ok_or_else(|| absent(r.into()))?.uses() {
        for p in [Some(u.start().point()), u.edge().middle()]
            .into_iter()
            .flatten()
        {
            let h = (p - at).dot(n);
            if h.abs() > far.abs() {
                far = h;
            }
        }
    }
    Ok(far > body.resolution().zone().mm())
}

fn torn(rounds: BTreeSet<FaceId>) -> LocalError {
    MoveRefusal::TouchesBlend {
        faces: rounds.into_iter().collect(),
    }
    .into()
}

fn fins(e: &Edge<'_>) -> Vec<FaceId> {
    e.fins().map(|f| f.face).collect()
}

/// What the translation is held to: how far it goes along each direction.
#[derive(Default)]
struct Asks {
    /// The walls' normals: it goes along none of them.
    walls: Vec<(Vec3, f64)>,
    /// The moved planes' normals, and how far each was asked to go.
    moved: Vec<(Vec3, f64)>,
    /// A moved face is no plane: it is the translation asked for, or none.
    whole: bool,
}

impl Asks {
    /// The translation asked for, `t`, where it does all this; else the shortest one that does,
    /// each within `zone`.
    fn translation(&self, t: Vec3, zone: f64) -> Option<Vec3> {
        let all = || self.walls.iter().chain(&self.moved);
        let holds = |v: Vec3| all().all(|&(n, d)| (n.dot(v) - d).abs() <= zone);
        // The rounding of a wall's normal, over the move: a wall `t` leans off by more is slid along.
        let exact = |v: Vec3| all().all(|&(n, d)| (n.dot(v) - d).abs() <= 1.0e-12 * v.length());
        if exact(t) {
            return Some(t);
        }
        if self.whole {
            return None;
        }
        let mut basis: Vec<(Vec3, f64)> = Vec::new();
        for &(n, d) in all() {
            let mut rest = n;
            for &(b, _) in &basis {
                rest = rest - b * b.dot(rest);
            }
            let far = d - basis.iter().map(|&(b, c)| b.dot(n) * c).sum::<f64>();
            let size = rest.length();
            if size > APART {
                basis.push((rest * (1.0 / size), far / size));
            }
        }
        let v = basis.iter().fold(Vec3::ZERO, |v, &(b, c)| v + b * c);
        (v.is_finite() && holds(v)).then_some(v)
    }
}

/// The face a round rests on beside the moved one.
enum Wall {
    /// None, or one that makes no corner with the moved face.
    None,
    /// A plane with this normal.
    Plane(Vec3),
    /// A cylinder about a direction square to these two.
    Along(Vec3, Vec3),
    /// One the round cannot slide along.
    Rolled,
}

/// The body as its planes and cylinders, for the reads above.
struct Reading<'a, 'b, 'c> {
    body: &'a Brep,
    budget: &'b mut Budget,
    cx: &'b Cx<'c>,
}

impl<'a> Reading<'a, '_, '_> {
    fn surface(&self, f: FaceId) -> Result<&'a Surface, LocalError> {
        let face = self.body.face(f).ok_or_else(|| absent(f.into()))?;
        Ok(face.surface())
    }

    /// Whether the two faces across `e` are tangent all along it. One not decided counts as tangent, as
    /// it does for the faces a move would tear: a corner's patch has a pole where its normal is
    /// read as a limit.
    fn tangent(&mut self, e: EdgeId) -> Result<bool, LocalError> {
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let net = |f: FaceId| {
            let s = self.body.face(f).map(scx_brep::Face::surface);
            matches!(s, Some(Surface::Nurbs(_)))
        };
        let angle = if fins(&edge).into_iter().any(net) {
            NET_ANGLE
        } else {
            TANGENT_ANGLE
        };
        match tangent_all_along(self.body, e, angle, self.budget, self.cx.stop) {
            Ok(Tangency::NotTangent { .. })
            | Err(BodyqError::Refused(_) | BodyqError::Unsupported(_)) => Ok(false),
            Ok(_) => Ok(true),
            Err(BodyqError::Cancelled) => Err(LocalError::Stopped),
            Err(BodyqError::Exhausted { .. }) => {
                Err(MoveUnsupported::TangencyUndecided { edge: e }.into())
            }
            Err(other) => Err(LocalDefect::Tangency(other).into()),
        }
    }

    /// The wall of round `r` across from its rail `rail` on the moved plane `m`, normal `n`.
    fn wall(&mut self, r: FaceId, rail: EdgeId, m: FaceId, n: Vec3) -> Result<Wall, LocalError> {
        let zone = self.body.resolution().zone().mm();
        let on = self.surface(r)?;
        let along = |e: &Edge<'_>| match (on, e.shape()) {
            // A net that is no plane, cylinder, cone or ball: any of its smooth edges may be its rail.
            (Surface::Nurbs(_), _) => true,
            (on, EdgeShape::Curve { curve, .. }) => is_rail(on, curve, zone),
            _ => false,
        };
        let face = self.body.face(r).ok_or_else(|| absent(r.into()))?;
        let edges: Vec<Edge<'a>> = face.uses().map(Use::edge).collect();
        if !edges.iter().any(|e| e.id() == rail && along(e)) {
            return Ok(Wall::None);
        }
        let mut found = Wall::None;
        for e in edges.iter().filter(|e| e.id() != rail && along(e)) {
            let [a, b] = fins(e)[..] else { continue };
            let s = if a == r { b } else { a };
            if s == r || s == m || !self.tangent(e.id())? {
                continue;
            }
            found = match self.surface(s)? {
                _ if matches!(on, Surface::Nurbs(_)) => Wall::Rolled,
                Surface::Plane(p) => {
                    let w = p.frame().z().as_vec();
                    if w.cross(n).length() <= APART {
                        continue;
                    }
                    Wall::Plane(w)
                }
                Surface::Cylinder(c) => {
                    let f = c.frame();
                    if f.z().as_vec().dot(n).abs() <= APART {
                        continue;
                    }
                    Wall::Along(f.x().as_vec(), f.y().as_vec())
                }
                _ => Wall::Rolled,
            };
            break;
        }
        Ok(found)
    }

    /// `rounds` and what they run into, moved by `by`, and the faces beside them, across an edge or
    /// at a corner, that it leaves in place.
    fn taken(
        &mut self,
        moved: &BTreeSet<FaceId>,
        mut rounds: BTreeSet<FaceId>,
        by: Vec3,
    ) -> Result<(BTreeSet<FaceId>, BTreeSet<FaceId>), LocalError> {
        let map = Affine::translation(by);
        let over = self.body.bounding_box();
        let stays = |s: &Surface| -> Result<bool, LocalError> {
            let to = s.transformed(&map)?.0;
            Ok(over.is_some_and(|o| same_surface(s, &to, &o, self.cx.doc.resolution())))
        };
        let mut still = BTreeSet::new();
        let mut next: Vec<FaceId> = rounds.iter().copied().collect();
        while let Some(r) = next.pop() {
            let face = self.body.face(r).ok_or_else(|| absent(r.into()))?;
            for u in face.uses() {
                let e = u.edge();
                for g in fins(&e) {
                    if moved.contains(&g) || rounds.contains(&g) || still.contains(&g) {
                        continue;
                    }
                    self.budget.charge(1).map_err(CurveError::Exhausted)?;
                    let s = self.surface(g)?;
                    if stays(s)? {
                        still.insert(g);
                    } else if self.tangent(e.id())? {
                        if matches!(s, Surface::Plane(_)) || !s.is_analytic() {
                            return Err(torn(BTreeSet::from([r])));
                        }
                        rounds.insert(g);
                        next.push(g);
                    }
                }
            }
        }
        for &r in &rounds {
            let face = self.body.face(r).ok_or_else(|| absent(r.into()))?;
            for v in face.uses().flat_map(|u| u.edge().ends()) {
                let vertex = self.body.vertex(v).ok_or_else(|| absent(v.into()))?;
                for g in vertex.edges().flat_map(|e| fins(&e)) {
                    if moved.contains(&g) || rounds.contains(&g) || still.contains(&g) {
                        continue;
                    }
                    self.budget.charge(1).map_err(CurveError::Exhausted)?;
                    if stays(self.surface(g)?)? {
                        still.insert(g);
                    }
                }
            }
        }
        Ok((rounds, still))
    }
}
