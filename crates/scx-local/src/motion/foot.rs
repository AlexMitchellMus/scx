// Written for solidcorex. Apache-2.0.
//! The rounds that go with a flat face moved straight (row PF11620): a rib's wall or the floor
//! beside it takes the round at the rib's foot along, both ways, as the pin's `transform_face`
//! does (`moved_with_fillets`, #37981 and #42585) and as an offset of the same face does.
//!
//! The pin takes the round off, moves the face and rolls the round again. A round between the moved
//! flat face and a wall that stays is the same round slid along that wall, so here it is moved,
//! not made again: one translation puts the face on its new plane and leaves every such wall on
//! its own surface ([`Slid::by`]). The replacement then carries the round with both its tangent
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
//! Tangent is always shown, never taken for granted ([`Joint`]): where it can't be told whether a face
//! belongs to the round, the move is refused by name, for one answer tears the round and the other
//! moves a face nobody asked for.
//!
//! Where no one translation does it (walls that lean differently on both sides of the face, a wall
//! that is a cone or a ball), the round would have to be rolled again, which this crate does not do:
//! [`MoveRefusal::TouchesBlend`](super::MoveRefusal::TouchesBlend) names it.

use std::collections::{BTreeMap, BTreeSet};
use std::rc::Rc;

use scx_bodyq::{BodyqError, Tangency, tangent_all_along, tangent_as_stored};
use scx_boolean::{BooleanError, with_analytics};
use scx_brep::op::Cx;
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, FaceId};
use scx_curve::{Circle, Curve, CurveError};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::math::{Affine, EFF_ZERO_RAD};
use scx_num::tol::rounding_of_copies;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Surface, same_surface};

use super::TANGENT_ANGLE;
use super::unread::pay;
use crate::blend::{is_rail, stored_supports};
use crate::draft::out_side;
use crate::error::{LocalDefect, LocalError};
use crate::replace::absent;

/// The most the normals may differ across a smooth edge of a net that is no plane, cylinder, cone
/// or ball, radians: its edges are fitted, so they are tangent to that, not to [`TANGENT_ANGLE`]. A
/// break of a thousandth in ten is within it, so it only refuses a round, never carries one ([`Joint::Open`]).
const NET_ANGLE: f64 = 1.0e-4;

/// The least sine between a new condition on the translation and those before it for it to be one of
/// its own: nearer than that the walls are parallel to the moved face, or say the same.
const APART: f64 = 1.0e-6;

/// The rounds in the inside corners of the faces moved, and how they go with them.
pub(super) struct Foot {
    /// The rounds, and what they run into, none of them asked for.
    pub(super) rounds: BTreeSet<FaceId>,
    /// `None` where a round would have to be made again, or is not shown to be one: the move is refused
    /// ([`MoveRefusal::TouchesBlend`](super::MoveRefusal::TouchesBlend)) unless the faces pass or close on the way so that no round goes along.
    pub(super) slid: Option<Slid>,
    /// The body with its nets read as the planes and cylinders they are, where it has such nets.
    pub(super) read: Option<Brep>,
}

/// The one translation that takes the faces moved and their rounds.
pub(super) struct Slid {
    /// The faces beside the rounds that the translation leaves on their own surfaces.
    pub(super) still: BTreeSet<FaceId>,
    /// The translation: each moved plane goes where it was asked to.
    pub(super) by: Vec3,
}

/// The rounds in the inside corners of the flat faces among `moved` that go with them when they
/// move by `t` (module docs); `None` where there is none.
///
/// A round is taken along only where both its rails are shown to be tangent ([`Joint::Smooth`]).
///
/// perf: one unit for each use of a moved flat face and each fin across it, and where a curved face
/// is among them for each edge of its outline; then the tangency of each edge between the two. A body
/// with a net there, or beside that face, is read as its planes and cylinders first, for the answer
/// alone.
///
/// # Errors
///
/// The budget's end and a stop; a surface that can't be read or moved.
pub(super) fn foot(
    body: &Brep,
    moved: &BTreeSet<FaceId>,
    t: Vec3,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Foot>, LocalError> {
    let flat = |f: FaceId| matches!(kind(body, f), Some(Surface::Plane(_)));
    let net = |f: FaceId| matches!(kind(body, f), Some(Surface::Nurbs(_)));
    // The edges between a moved face and one that stays, neither of them known to be a plane beside a plane.
    let mut beside: BTreeMap<(FaceId, FaceId), BTreeSet<EdgeId>> = BTreeMap::new();
    for &m in moved.iter().filter(|&&m| flat(m) || net(m)) {
        for u in body.face(m).ok_or_else(|| absent(m.into()))?.uses() {
            pay(budget, cx.stop)?;
            let e = u.edge();
            if let [a, b] = fins(&e, budget, cx.stop)?[..] {
                let r = if a == m { b } else { a };
                if !(moved.contains(&r) || flat(m) && flat(r)) {
                    beside.entry((m, r)).or_default().insert(e.id());
                }
            }
        }
    }
    if beside.is_empty() {
        return Ok(None);
    }
    // The wall a round rests on may be a net too, beside a moved plane that is none.
    let mut nets = beside.keys().any(|&(m, r)| net(m) || net(r));
    let curved: BTreeSet<FaceId> = beside.keys().map(|k| k.1).filter(|&r| !flat(r)).collect();
    for r in curved {
        for u in body.face(r).ok_or_else(|| absent(r.into()))?.uses() {
            if nets {
                break;
            }
            pay(budget, cx.stop)?;
            nets = fins(&u.edge(), budget, cx.stop)?.into_iter().any(net);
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
    let mut at = Reading::new(read.as_ref().unwrap_or(body), budget, cx);
    let zone = body.resolution().zone().mm();

    let mut asks = Asks::default();
    let mut rounds = BTreeSet::new();
    let mut slides = true;
    for (&(m, r), rails) in &beside {
        pay(at.budget, cx.stop)?;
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
        if n.dot(t).abs() <= zone || !at.above(r, p.frame().origin(), n)? {
            continue;
        }
        let Some(rail) = at.rail(r, rails)? else {
            continue;
        };
        let Some((wall, across)) = at.wall(r, m, n)? else {
            continue;
        };
        slides = slides && rail && across;
        match wall {
            Wall::Rolled => slides = false,
            Wall::Plane(s) => asks.walls.push((s, 0.0)),
            Wall::Along(x, y) => asks.walls.extend([(x, 0.0), (y, 0.0)]),
        }
        rounds.insert(r);
    }
    if rounds.is_empty() {
        return Ok(None);
    }
    for &m in moved {
        pay(at.budget, cx.stop)?;
        match at.surface(m)? {
            Surface::Plane(p) => {
                let n = p.frame().z().as_vec();
                asks.moved.push((n, n.dot(t)));
            }
            _ => asks.whole = true,
        }
    }
    let by = asks.translation(t, zone).filter(|_| slides);
    let still = match by {
        Some(by) => at.taken(moved, &mut rounds, by)?,
        None => None,
    };
    Ok(Some(Foot {
        rounds,
        slid: by.zip(still).map(|(by, still)| Slid { still, by }),
        read,
    }))
}

/// Whether every face of `faces` is the floor of a pocket: each face beside it rises from it on its outer
/// side. Moved out through the far side it leaves a through hole, and its rounds a ledge round that
/// (#36367), as the pin's.
pub(super) fn are_floors(
    body: &Brep,
    faces: &[FaceId],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, LocalError> {
    let mut at = Reading::new(body, budget, cx);
    for &m in faces {
        pay(at.budget, cx.stop)?;
        let (Surface::Plane(p), Some(out)) = (at.surface(m)?, out_side(body, m)?) else {
            return Ok(false);
        };
        let n = p.frame().z().as_vec() * out;
        let outline = at.outline(m)?;
        let mut asked = BTreeSet::from([m]);
        for &r in outline.sides.iter().flat_map(|s| &s.fins) {
            pay(at.budget, cx.stop)?;
            if asked.insert(r) && !at.above(r, p.frame().origin(), n)? {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

fn kind(body: &Brep, f: FaceId) -> Option<&Surface> {
    body.face(f).map(scx_brep::Face::surface)
}

/// The faces across `e`, a unit each.
fn fins(e: &Edge<'_>, budget: &mut Budget, stop: &Stop) -> Result<Vec<FaceId>, LocalError> {
    let mut across = Vec::with_capacity(2);
    for f in e.fins() {
        pay(budget, stop)?;
        across.push(f.face);
    }
    Ok(across)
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
        // However long the move, no wall is left by more than the zone.
        let exact = |v: Vec3| {
            let off = (1.0e-12 * v.length()).min(zone);
            all().all(|&(n, d)| (n.dot(v) - d).abs() <= off)
        };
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
    /// A plane with this normal.
    Plane(Vec3),
    /// A cylinder about a direction square to these two.
    Along(Vec3, Vec3),
    /// One the round cannot slide along.
    Rolled,
}

/// How two faces meet across an edge.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Joint {
    /// Shown to be tangent all along it: only this takes a face along.
    Smooth,
    /// Not told, or a net tangent within [`NET_ANGLE`] only: that takes nothing along, and leaves
    /// nothing behind unsaid either.
    Open,
    /// Shown not to be tangent, or with no two faces to compare.
    Sharp,
}

/// An edge of a face's outline, and the faces across it.
struct Side<'a> {
    edge: Edge<'a>,
    fins: Vec<FaceId>,
}

/// A face's outline, each edge once, and the ends and middles of its edges.
struct Outline<'a> {
    sides: Vec<Side<'a>>,
    points: Vec<Point3>,
}

/// The body as its planes and cylinders, for the reads above: each outline and each edge's joint is
/// read once.
struct Reading<'a, 'b, 'c> {
    body: &'a Brep,
    budget: &'b mut Budget,
    cx: &'b Cx<'c>,
    outlines: BTreeMap<FaceId, Rc<Outline<'a>>>,
    joints: BTreeMap<EdgeId, Joint>,
}

impl<'a, 'b, 'c> Reading<'a, 'b, 'c> {
    const fn new(body: &'a Brep, budget: &'b mut Budget, cx: &'b Cx<'c>) -> Self {
        Self {
            body,
            budget,
            cx,
            outlines: BTreeMap::new(),
            joints: BTreeMap::new(),
        }
    }

    fn surface(&self, f: FaceId) -> Result<&'a Surface, LocalError> {
        kind(self.body, f).ok_or_else(|| absent(f.into()))
    }

    fn outline(&mut self, f: FaceId) -> Result<Rc<Outline<'a>>, LocalError> {
        if let Some(read) = self.outlines.get(&f) {
            return Ok(Rc::clone(read));
        }
        let mut read = Outline {
            sides: Vec::new(),
            points: Vec::new(),
        };
        let mut seen = BTreeSet::new();
        for u in self.body.face(f).ok_or_else(|| absent(f.into()))?.uses() {
            pay(self.budget, self.cx.stop)?;
            let edge = u.edge();
            if !seen.insert(edge.id()) {
                continue;
            }
            let fins = fins(&edge, self.budget, self.cx.stop)?;
            read.points
                .extend([edge.start().point(), edge.end().point()]);
            read.points.extend(edge.middle());
            read.sides.push(Side { edge, fins });
        }
        let read = Rc::new(read);
        self.outlines.insert(f, Rc::clone(&read));
        Ok(read)
    }

    /// Whether face `r`, beside the plane through `at` with the outer normal `n`, goes farthest from it on
    /// that side, read at the ends and middles of its edges: a round tangent to the plane is all on
    /// one side of it.
    fn above(&mut self, r: FaceId, at: Point3, n: Vec3) -> Result<bool, LocalError> {
        let outline = self.outline(r)?;
        let mut far = 0.0_f64;
        for &p in &outline.points {
            pay(self.budget, self.cx.stop)?;
            let h = (p - at).dot(n);
            if h.abs() > far.abs() {
                far = h;
            }
        }
        Ok(far > self.body.resolution().zone().mm())
    }

    /// How the two faces across `e` meet.
    fn joint(&mut self, e: EdgeId) -> Result<Joint, LocalError> {
        if let Some(&told) = self.joints.get(&e) {
            return Ok(told);
        }
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let across = fins(&edge, self.budget, self.cx.stop)?;
        let stop = self.cx.stop;
        let net = |&f: &FaceId| matches!(kind(self.body, f), Some(Surface::Nurbs(_)));
        let nets = across.iter().any(net);
        let read = if nets {
            tangent_all_along(self.body, e, NET_ANGLE, self.budget, stop)
        } else {
            tangent_as_stored(self.body, e, TANGENT_ANGLE, self.budget, stop)
        };
        let told = match read {
            Ok(Tangency::NotTangent { .. }) | Err(BodyqError::Refused(_)) => Joint::Sharp,
            Ok(Tangency::Tangent { .. }) if !nets => Joint::Smooth,
            Ok(Tangency::Undecided { .. }) if self.rolled(&edge, &across)? => Joint::Smooth,
            Ok(_) | Err(BodyqError::Unsupported(_)) => Joint::Open,
            Err(BodyqError::Cancelled) => return Err(LocalError::Stopped),
            Err(BodyqError::Exhausted { limit }) => {
                return Err(CurveError::Exhausted(Exhausted { limit }).into());
            }
            Err(other) => return Err(LocalDefect::Tangency(other).into()),
        };
        self.joints.insert(e, told);
        Ok(told)
    }

    /// Whether `e` is the circle of one ball that both faces across it are rolled by: the normal of each along
    /// it is then the direction from the circle's centre, at a horn torus's pole too, where the
    /// surface alone has none and its normal along this circle goes to that direction.
    fn rolled(&self, e: &Edge<'_>, across: &[FaceId]) -> Result<bool, LocalError> {
        let (
            &[a, b],
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            },
        ) = (across, e.shape())
        else {
            return Ok(false);
        };
        let from = |f: FaceId| -> Result<Option<f64>, LocalError> {
            let side = out_side(self.body, f)?;
            Ok(side.zip(ball_of(self.surface(f)?, c)).map(|(o, s)| o * s))
        };
        Ok(matches!((from(a)?, from(b)?), (Some(x), Some(y)) if x == y))
    }

    /// Whether one of `rails`, the edges between round `r` and a moved plane, runs along the round and is
    /// tangent: `Some(true)` where that is shown, `Some(false)` where it is open.
    fn rail(&mut self, r: FaceId, rails: &BTreeSet<EdgeId>) -> Result<Option<bool>, LocalError> {
        let zone = self.body.resolution().zone().mm();
        let on = self.surface(r)?;
        let mut open = None;
        for &e in rails {
            pay(self.budget, self.cx.stop)?;
            let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
            if !along(on, &edge, zone) {
                continue;
            }
            match self.joint(e)? {
                Joint::Smooth => return Ok(Some(true)),
                Joint::Open => open = Some(false),
                Joint::Sharp => {}
            }
        }
        Ok(open)
    }

    /// The wall of round `r` across from its rail on the moved plane `m`, normal `n`, and whether
    /// it is shown to be tangent there. `None` where there is none, or one that makes no corner with `m`.
    fn wall(&mut self, r: FaceId, m: FaceId, n: Vec3) -> Result<Option<(Wall, bool)>, LocalError> {
        let zone = self.body.resolution().zone().mm();
        let on = self.surface(r)?;
        let outline = self.outline(r)?;
        let mut open = None;
        for side in &outline.sides {
            pay(self.budget, self.cx.stop)?;
            let [a, b] = side.fins[..] else { continue };
            let s = if a == r { b } else { a };
            if s == r || s == m || !along(on, &side.edge, zone) {
                continue;
            }
            let wall = match self.surface(s)? {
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
            match self.joint(side.edge.id())? {
                Joint::Smooth => return Ok(Some((wall, true))),
                Joint::Open => open = Some((wall, false)),
                Joint::Sharp => {}
            }
        }
        Ok(open)
    }

    /// Adds to `rounds`, moved by `by`, what they run into. Gives the faces beside them, across an edge or
    /// at a corner, that it leaves in place; `None` where a round runs into one that can't go along,
    /// or that is not shown to belong to it or not.
    fn taken(
        &mut self,
        moved: &BTreeSet<FaceId>,
        rounds: &mut BTreeSet<FaceId>,
        by: Vec3,
    ) -> Result<Option<BTreeSet<FaceId>>, LocalError> {
        let (map, cx) = (Affine::translation(by), self.cx);
        let over = self.body.bounding_box();
        let stays = |s: &Surface| -> Result<bool, LocalError> {
            let to = s.transformed(&map)?.0;
            Ok(over.is_some_and(|o| same_surface(s, &to, &o, cx.doc.resolution())))
        };
        let mut still = BTreeSet::new();
        // The faces the translation would take off their own surfaces.
        let mut off = BTreeSet::new();
        let mut next: Vec<FaceId> = rounds.iter().copied().collect();
        while let Some(r) = next.pop() {
            let outline = self.outline(r)?;
            for side in &outline.sides {
                for &g in &side.fins {
                    pay(self.budget, self.cx.stop)?;
                    if moved.contains(&g) || rounds.contains(&g) || still.contains(&g) {
                        continue;
                    }
                    let s = self.surface(g)?;
                    if !off.contains(&g) {
                        if stays(s)? {
                            still.insert(g);
                            continue;
                        }
                        off.insert(g);
                    }
                    match self.joint(side.edge.id())? {
                        Joint::Sharp => {}
                        Joint::Smooth if s.is_analytic() && !matches!(s, Surface::Plane(_)) => {
                            rounds.insert(g);
                            next.push(g);
                        }
                        Joint::Smooth | Joint::Open => return Ok(None),
                    }
                }
            }
        }
        let mut corners = BTreeSet::new();
        for &r in rounds.iter() {
            let outline = self.outline(r)?;
            for v in outline.sides.iter().flat_map(|s| s.edge.ends()) {
                pay(self.budget, self.cx.stop)?;
                if !corners.insert(v) {
                    continue;
                }
                let vertex = self.body.vertex(v).ok_or_else(|| absent(v.into()))?;
                for e in vertex.edges() {
                    pay(self.budget, self.cx.stop)?;
                    for g in fins(&e, self.budget, self.cx.stop)? {
                        if moved.contains(&g)
                            || rounds.contains(&g)
                            || still.contains(&g)
                            || off.contains(&g)
                        {
                            continue;
                        }
                        if stays(self.surface(g)?)? {
                            still.insert(g);
                        } else {
                            off.insert(g);
                        }
                    }
                }
            }
        }
        Ok(Some(still))
    }
}

/// Whether `e` runs along the round `on`. A net that is no plane, cylinder, cone or ball: any of its
/// smooth edges may be its rail.
fn along(on: &Surface, e: &Edge<'_>, zone: f64) -> bool {
    match (on, e.shape()) {
        (Surface::Nurbs(_), _) => true,
        (on, EdgeShape::Curve { curve, .. }) => is_rail(on, curve, zone),
        _ => false,
    }
}

/// The sign of `s`'s own normal against the direction from the centre of `c`, where `c` is the circle of a
/// ball that `s` is rolled by: a great circle of a ball, a cross-section of a cylinder, the tube's circle of a
/// torus whose tube does not cross its axis. `None` where it is not that to half of [`TANGENT_ANGLE`]
/// and the rounding of the stored places, or where that rounding alone could hide a crease.
fn ball_of(s: &Surface, c: &Circle) -> Option<f64> {
    let (at, z) = (c.frame().origin(), c.frame().z().as_vec());
    let r = c.radius().mm();
    let size = [at.x, at.y, at.z]
        .into_iter()
        .fold(r, |m, x| m.max(x.abs()));
    let rounding = rounding_of_copies(size).mm() / r;
    if rounding.is_nan() || rounding > EFF_ZERO_RAD {
        return None;
    }
    let turn = TANGENT_ANGLE / 2.0 + rounding;
    // How far the circle's centre and radius are from the ball's, and how far its plane is turned.
    let (off, more, tilt, sense) = match s {
        Surface::Sphere(b) => (
            (at - b.frame().origin()).length(),
            b.radius().mm() - r,
            0.0,
            b.sense(),
        ),
        Surface::Cylinder(b) => {
            let (d, w) = (b.frame().z().as_vec(), at - b.frame().origin());
            let off = (w - d * w.dot(d)).length();
            (off, b.radius().mm() - r, d.cross(z).length(), b.sense())
        }
        Surface::Torus(b) if b.major() >= b.minor() => {
            let (d, w) = (b.frame().z().as_vec(), at - b.frame().origin());
            let up = w.dot(d);
            let flat = w - d * up;
            let out = flat.length();
            let off = up.abs() + (out - b.major().mm()).abs();
            let tilt = z.dot(d).abs() + (z.dot(flat) / out).abs();
            (off, b.minor().mm() - r, tilt, b.sense())
        }
        _ => return None,
    };
    let within = off + more.abs() <= turn * r && tilt <= turn;
    within.then_some(sense.sign())
}

#[cfg(test)]
mod tests;
