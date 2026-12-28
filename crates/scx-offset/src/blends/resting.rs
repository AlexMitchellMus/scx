// Written for solidcorex. Apache-2.0.
//! Rounds that rest on a sharp edge (row `PF11200`, the pin's #42682).
//!
//! At the foot of a wall, on a ledge narrower than the ball, the ball touches the wall and rests on
//! the ledge's far edge. The round covers the whole ledge: it is tangent to the wall alone and ends on
//! the edge in a crease, so it is no round between two faces and nothing reads it as one. Left out,
//! it stayed where it was while the wall beside it moved.
//!
//! **What is made.** The ledge is put back in the round's place, the edit is made on that body, and
//! the wall's new foot is rounded at the old radius: the body whose round was made after the edit. The
//! ball rests on the edge again, or lies on the ledge where that has become wide enough.
//!
//! **The ledge** is read, never guessed: a plane face of the body that the edge lies in, the part of
//! the floor on the other side of a slot say, over which the ball rests ([`ledge`]). A round that lay on
//! a floor and was cut off beside it later has the same faces, and then the floor is another. Where no
//! plane tells, or two do, a move of the wall is refused by name ([`BlendWhy::Unread`]), and the face
//! past the edge moves as any other face. The pin refuses all of these moves.

use std::collections::BTreeSet;

use scx_blend::{BlendAsk, BlendOptions, EdgeOverflow, SurfaceExtension, Voids, blend_step};
use scx_bodyq::{BodyqError, ConvexAlong, convex_along};
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, EdgeId, FaceId};
use scx_local::{Offsetting, Replaced, TANGENT_ANGLE};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::units::Length;
use scx_num::vector2d::Vec2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use super::feet::pay;
use super::{
    AskSize, BlendWhy, Carried, OffsetError, Relied, Route, charged, restore, rules, unsupported,
    went_to,
};
use crate::extinct::plane_of;
use crate::join::gate_as;
use crate::margin::outward_sign;

/// A round that rests on an edge.
#[derive(Debug, Clone)]
pub(super) struct Rest {
    pub(super) round: FaceId,
    /// The one face it is tangent to.
    pub(super) wall: FaceId,
    /// The edge it rests on, in its pieces, and the faces past it.
    pub(super) edges: Vec<EdgeId>,
    pub(super) past: BTreeSet<FaceId>,
    radius: Length,
    /// The plane of the ledge it covers, and its outward normal; `None` where the body does not tell.
    pub(super) ledge: Option<(Surface, Vec3)>,
    /// Whether it ends on flats alone, which close on the ledge as they did on the round.
    ends_flat: bool,
}

impl Rest {
    /// The edges of `done`, the edit made with the ledge in the round's place, where the wall stands on
    /// the ledge. Empty where the ledge has closed under the wall, which meets the face past it in the
    /// ledge's plane: there is no foot left to round. `None` where the wall went past the ledge, and
    /// hangs over.
    fn feet<K>(
        &self,
        done: &Done<K>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<BTreeSet<EdgeId>>, OffsetError> {
        let Some((plane, up)) = &self.ledge else {
            return Ok(None);
        };
        let on = |f: FaceId| went_to(&done.body, &done.changes, f);
        let (walls, ledges) = (on(self.wall), on(self.round));
        let past: Vec<FaceId> = self.past.iter().flat_map(|&f| on(f)).collect();
        if walls.is_empty() {
            return Ok(None);
        }
        let rises = |&f: &FaceId| plane_of(&done.body, f).is_some_and(|p| p.outward.dot(*up) > 0.0);
        if !ledges.iter().all(rises) {
            return Ok(None);
        }
        let zone = done.body.resolution().zone().mm();
        let level = |p: Point3| match plane {
            Surface::Plane(s) => (p - s.frame().origin()).dot(s.frame().z().as_vec()).abs() <= zone,
            _ => false,
        };
        let mut feet = BTreeSet::new();
        let mut closed = walls.iter().any(|w| past.contains(w));
        for u in walls
            .iter()
            .filter_map(|&w| done.body.face(w))
            .flat_map(scx_brep::Face::uses)
        {
            pay((&mut *budget, stop))?;
            let e = u.edge();
            if e.fins().any(|n| ledges.contains(&n.face)) {
                feet.insert(e.id());
            }
            closed |= e.fins().any(|n| past.contains(&n.face))
                && [e.start(), e.end()].into_iter().all(|v| level(v.point()));
        }
        Ok((!feet.is_empty() || (ledges.is_empty() && closed)).then_some(feet))
    }
}

/// The section of a round: a circle about the origin.
struct Across<'s>(&'s Surface);

impl Across<'_> {
    /// Where `p` lies in the section through it, from the ball's centre.
    fn place(&self, p: Point3) -> Option<Vec2> {
        match self.0 {
            Surface::Cylinder(c) => {
                let v = p - c.frame().origin();
                let (x, y) = (c.frame().x().as_vec(), c.frame().y().as_vec());
                Some(Vec2::new(v.dot(x), v.dot(y)))
            }
            Surface::Torus(t) => {
                let v = p - t.frame().origin();
                let up = v.dot(t.frame().z().as_vec());
                let out = (v - t.frame().z().as_vec() * up).length();
                Some(Vec2::new(out - t.major().mm(), up))
            }
            _ => None,
        }
    }

    /// The normal `n` of a plane in every section alike; `None` for a plane that lies otherwise.
    fn normal(&self, n: Vec3) -> Option<Vec2> {
        match self.0 {
            Surface::Cylinder(c) => {
                let (x, y) = (c.frame().x().as_vec(), c.frame().y().as_vec());
                (n.dot(c.frame().z().as_vec()).abs() <= TANGENT_ANGLE)
                    .then(|| Vec2::new(n.dot(x), n.dot(y)))
            }
            Surface::Torus(t) => {
                let z = t.frame().z().as_vec();
                (n.cross(z).length() <= TANGENT_ANGLE).then(|| Vec2::new(0.0, n.dot(z).signum()))
            }
            _ => None,
        }
    }

    fn radius(&self) -> Option<Length> {
        match self.0 {
            Surface::Cylinder(c) => Some(c.radius()),
            Surface::Torus(t) => Some(t.minor()),
            _ => None,
        }
    }
}

/// How `round` rests on an edge by its shape: a hollow cylinder or torus, tangent along itself to
/// one face, that ends along itself in one sharp convex edge. `None` for any other face.
///
/// **Cost.** A unit an edge of the round, the proofs of those along it, and a unit a face of the body and an edge rested on
/// there, for a round that has both contacts.
///
/// # Errors
///
/// Stopped or exhausted.
pub(super) fn read(
    body: &Brep,
    round: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Rest>, OffsetError> {
    let Some(face) = body.face(round) else {
        return Ok(None);
    };
    let across = Across(face.surface());
    let Some(radius) = across.radius() else {
        return Ok(None);
    };
    // hollow: its material lies outside the ball
    let sense = match face.surface() {
        Surface::Cylinder(c) => c.sense().sign(),
        Surface::Torus(t) => t.sense().sign(),
        _ => return Ok(None),
    };
    if sense * outward_sign(face) > 0.0 {
        return Ok(None);
    }
    let mut walls: BTreeSet<FaceId> = BTreeSet::new();
    let (mut past, mut edges, mut ends_flat) = (BTreeSet::new(), Vec::new(), true);
    let mut rail = None;
    for u in face.uses() {
        pay((&mut *budget, stop))?;
        let e = u.edge();
        let mut others = e.fins().map(|n| n.face).filter(|g| *g != round);
        let g = match (others.next(), others.next()) {
            (Some(g), None) => g,
            // its own seam, where it goes all round
            (None, _) => continue,
            _ => return Ok(None),
        };
        if !rules(face.surface(), e.shape()) {
            ends_flat &= plane_of(body, g).is_some();
        } else if crate::standing::tangent_within(body, e.id(), budget, stop)? {
            walls.insert(g);
            rail = across.place(e.start().point());
        } else {
            past.insert(g);
            edges.push(e.id());
        }
    }
    let mut walls = walls.into_iter();
    let (Some(wall), None, Some(rail)) = (walls.next(), walls.next(), rail) else {
        return Ok(None);
    };
    if past.contains(&wall) {
        return Ok(None);
    }
    // one line or circle, all of it convex
    let zone = body.resolution().zone().mm();
    let mut at: Vec<Point3> = Vec::new();
    for &e in &edges {
        match convex_along(body, e, TANGENT_ANGLE, budget, stop) {
            Ok(ConvexAlong::Convex) => {}
            Err(BodyqError::Cancelled) => return Err(OffsetError::Stopped),
            Err(BodyqError::Exhausted { .. }) => return Err(OffsetError::Exhausted),
            _ => return Ok(None),
        }
        let ends = body.edge(e).into_iter().flat_map(scx_brep::Edge::ends);
        at.extend(ends.filter_map(|v| Some(body.vertex(v)?.point())));
    }
    let Some(rest) = at.first().and_then(|&p| across.place(p)) else {
        return Ok(None);
    };
    if !at
        .iter()
        .all(|&p| across.place(p).is_some_and(|q| (q - rest).length() <= zone))
    {
        return Ok(None);
    }
    let ledge = ledge(body, (&across, rail, rest), (&at, &past), budget, stop)?;
    Ok(Some(Rest {
        round,
        wall,
        edges,
        past,
        radius,
        ledge,
        ends_flat,
    }))
}

/// The plane of the ledge under a round whose section `across` touches its wall in `rail` and rests in
/// `rest`: that of a plane face of the body which all of the edge, `at` its ends, lies in, and over
/// which the ball rests on the edge:
///
/// - its centre is on the open side of the plane, and past the edge as seen from the wall, so that it
///   clears the ledge;
/// - the wall rises from the ledge: the contact on it is over the plane, and the edge before the wall.
///
/// The faces `past` the edge lie in it too, and a face in the plane of one of them is none. `None`
/// where no face or faces of two planes answer.
fn ledge(
    body: &Brep,
    (across, rail, rest): (&Across<'_>, Vec2, Vec2),
    (at, past): (&[Point3], &BTreeSet<FaceId>),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Surface, Vec3)>, OffsetError> {
    let zone = body.resolution().zone().mm();
    let one = |a: Vec3, b: Vec3| a.dot(b) > 0.0 && a.cross(b).length() <= TANGENT_ANGLE;
    let mut beyond = Vec::new();
    for &g in past {
        pay((&mut *budget, stop))?;
        beyond.extend(plane_of(body, g).map(|p| p.outward));
    }
    // out of the wall, towards the ball
    let out = -rail;
    let mut found: Option<(Surface, Vec3)> = None;
    for face in body.faces() {
        pay((&mut *budget, stop))?;
        let Some(plane) = plane_of(body, face.id()) else {
            continue;
        };
        let Some(up) = across.normal(plane.outward) else {
            continue;
        };
        let mut on = true;
        for &p in at {
            pay((&mut *budget, stop))?;
            on &= (p - plane.origin).dot(plane.outward).abs() <= zone;
        }
        if !on || beyond.iter().any(|&n| one(n, plane.outward)) {
            continue;
        }
        // along the plane, away from the wall
        let side = Vec2::new(up.y, -up.x);
        let side = side * out.dot(side).signum();
        let rests = -rest.dot(up) > 0.0
            && -rest.dot(side) >= -zone
            && (rail - rest).dot(up) > 0.0
            && (rest - rail).dot(out) > 0.0;
        if !rests {
            continue;
        }
        match &found {
            Some((_, n)) if !one(*n, plane.outward) => return Ok(None),
            Some(_) => {}
            None => found = Some((face.surface().clone(), plane.outward)),
        }
    }
    Ok(found)
}

/// The cylinders and tori beside `sides` that are not `named`: one look at each edge of `sides`, the
/// stop polled at each side. As in [`left_behind`](super::turn::left_behind) that look is not charged,
/// so that a body without such a round pays nothing: it is no longer than the edges the offset is
/// about to move. What is read of a round is charged ([`read`]).
fn near(
    body: &Brep,
    sides: &BTreeSet<FaceId>,
    named: &BTreeSet<FaceId>,
    stop: &Stop,
) -> Result<BTreeSet<FaceId>, OffsetError> {
    let round = |f: FaceId| {
        body.face(f)
            .is_some_and(|f| matches!(f.surface(), Surface::Cylinder(_) | Surface::Torus(_)))
    };
    let mut out = BTreeSet::new();
    for side in sides.iter().filter_map(|&s| body.face(s)) {
        stop.check().map_err(|_| OffsetError::Stopped)?;
        let beside = side.uses().flat_map(|u| u.edge().fins()).map(|n| n.face);
        out.extend(beside.filter(|&f| round(f) && !named.contains(&f)));
    }
    Ok(out)
}

/// The rounds that rest on an edge beside an offset, off it, each with its ledge in its place.
pub(super) struct Resting {
    rests: Vec<Rest>,
    laid: Done<Replaced>,
}

impl Resting {
    /// Those of `body` whose wall, or a face past whose edge, `asks` moves; `None` where there are
    /// none. One on a ledge the body does not tell is left for
    /// [`uncarried`](super::turn::uncarried) to refuse where its wall moves.
    ///
    /// # Errors
    ///
    /// [`BlendWhy::Unread`] naming the round where its ledge does not close in its place.
    pub(super) fn off(
        body: &Brep,
        asks: &[(FaceId, Length)],
        cx: &mut Cx<'_>,
    ) -> Result<Option<Self>, OffsetError> {
        let named: BTreeSet<FaceId> = asks.iter().map(|a| a.0).collect();
        let moved: BTreeSet<FaceId> = asks
            .iter()
            .filter(|a| a.1.mm() != 0.0)
            .map(|a| a.0)
            .collect();
        let mut budget = cx.budget();
        let rests = charged(cx, &mut budget, |budget, stop| {
            let mut rests = Vec::new();
            for round in near(body, &moved, &named, stop)? {
                if let Some(rest) = read(body, round, budget, stop)?
                    && rest.ledge.is_some()
                    && (moved.contains(&rest.wall) || !moved.is_disjoint(&rest.past))
                {
                    rests.push(rest);
                }
            }
            Ok(rests)
        })?;
        let Some(first) = rests.first().map(|r| r.round) else {
            return Ok(None);
        };
        if let Some(r) = rests.iter().find(|r| !r.ends_flat) {
            return Err(unsupported(r.round, BlendWhy::Unread));
        }
        let with: Vec<(FaceId, Surface)> = rests
            .iter()
            .filter_map(|r| Some((r.round, r.ledge.as_ref()?.0.clone())))
            .collect();
        let laid = cx
            .metered(&mut budget, |cx| {
                scx_local::replace_faces(body, &with, cx).map_err(OffsetError::Local)
            })
            .map_err(|e| named_after(first, e))?;
        Ok(Some(Self { rests, laid }))
    }

    /// The body with the ledges.
    pub(super) const fn body(&self) -> &Brep {
        &self.laid.body
    }

    /// [`Relied::hold_whole`] of `done`, the finished edit of [`Self::back`], for what was relied on in
    /// the body with the ledges.
    ///
    /// # Errors
    ///
    /// As [`Relied::hold`].
    pub(super) fn hold<K>(
        &self,
        relied: Vec<Relied>,
        noted: &mut Vec<Relied>,
        done: Done<K>,
        cx: &mut Cx<'_>,
    ) -> Result<Done<K>, OffsetError> {
        Relied::hold_whole(relied, &self.laid.changes.faces, noted, done, cx)
    }

    /// `done`, the offset of [`Self::body`], with the rounds made again on the walls' feet: the
    /// whole edit of `body`.
    ///
    /// perf: a surface replaced and a blend made for each such round; nothing without one.
    ///
    /// # Errors
    ///
    /// [`BlendWhy::NoEdge`] where a wall has no foot on its ledge any more, [`BlendWhy::Unread`] where
    /// the foot is not rounded.
    pub(super) fn back<K>(
        &self,
        body: &Brep,
        done: Done<K>,
        offsetting: Offsetting<'_>,
        cx: &mut Cx<'_>,
    ) -> Result<Done<K>, OffsetError> {
        let (mut asks, mut whose) = (Vec::new(), Vec::new());
        let mut budget = cx.budget();
        for r in &self.rests {
            let feet = charged(cx, &mut budget, |budget, stop| r.feet(&done, budget, stop))?;
            match feet {
                Some(feet) if feet.is_empty() => {}
                Some(feet) => {
                    whose.push(r.round);
                    asks.push(BlendAsk {
                        edges: feet.into_iter().collect(),
                        size: AskSize::Radius(r.radius),
                        section: Section::Circle,
                    });
                }
                None => return Err(unsupported(r.round, BlendWhy::NoEdge)),
            }
        }
        if asks.is_empty() {
            return Ok(self.laid.clone().kind().then(done));
        }
        // as any round an offset puts back
        let opts = BlendOptions {
            edge_overflow: EdgeOverflow::RollPast,
            voids: Voids::Keep,
            surface_extension: SurfaceExtension::Follow,
            ..BlendOptions::default()
        };
        let first = self.rests.first().map(|r| r.round);
        let made = crate::direct::stage(
            cx,
            &mut budget,
            |cx| blend_step(&done.body, &asks, &opts, cx).map_err(OffsetError::Reblend),
            |m| Some(&m.done.report),
        )
        .map_err(|e| first.map_or_else(|| e.clone(), |f| named_after(f, e.clone())))?;
        let mut new: Vec<(FaceId, Vec<FaceId>)> = Vec::new();
        for m in &made.made {
            new.push((m.face(), whose.get(m.ask()).copied().into_iter().collect()));
        }
        let mut last = made.done;
        cx.metered(&mut budget, |cx| gate_as(&mut last.body, offsetting, cx))?;
        let mut out = self.laid.clone().kind().then(done).then(last.kind());
        let carried: Vec<Carried> = self
            .rests
            .iter()
            .map(|r| {
                // on the ledge where it shows again, else on the edge
                let shows = !went_to(&out.body, &out.changes, r.round)
                    .iter()
                    .all(|f| new.iter().any(|n| n.0 == *f));
                let on = r.past.first().filter(|_| !shows).copied();
                Carried {
                    face: r.round,
                    supports: [r.wall, on.unwrap_or(r.round)],
                    size: AskSize::Radius(r.radius),
                    section: Section::Circle,
                    route: Route::Reblend,
                    linked: false,
                    picked: false,
                    stretches: None,
                }
            })
            .collect();
        restore(body, &carried, (&new, &BTreeSet::new()), &mut out);
        Ok(out)
    }
}

/// The refusal `e` of a step on a body the caller never sees, named after the round it is made for. A
/// defect, a stop and a spent budget stand.
fn named_after(round: FaceId, e: OffsetError) -> OffsetError {
    match e.kind() {
        ErrorKind::Refused | ErrorKind::Unsupported => unsupported(round, BlendWhy::Unread),
        _ => e,
    }
}
