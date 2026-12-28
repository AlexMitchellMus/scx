// Written for solidcorex. Apache-2.0.
//! A flat face that two others, at least one of them moved with it, close over on the way of a
//! move (row `PF10121`).
//!
//! The tread and the riser of a step moved out together, the riser's other end on a slant: the
//! tread climbs the riser faster than the slant runs away from it, and at some part of the move
//! the riser has no width left. Moved past there in one go, its two rails have changed sides, and
//! the riser stands turned round, a notch under the tread that nothing of the body asks for. The
//! outline crosses itself nowhere, so neither the gate nor the winding rule sees anything wrong.
//!
//! `crate::passes` takes a face that closes beside one moved plane out of the body as given. Where
//! its neighbours move too, or stop short, that place is none of the body as given: the tread run
//! on at its old height may miss the slant.
//!
//! **The event.** Every corner of three planes goes evenly on a straight line, so the length of an
//! edge between two of them is linear in the part of the move made. The face closes where every
//! edge of its loop but two that share no corner has come to nothing at one place, to the zone:
//! those two are the rails, and there the faces across them meet. The reading picks the way the move
//! is made and no more: the deletion and the offsets of the steps are built and gated as any other.
//!
//! **The move** is one walk from closing to closing, in order of distance, with the next closing read
//! anew on the body each step leaves:
//! - nearly as far as the closing by the offset's own routes, then the face taken out there, where
//!   the faces across its rails have only a sliver to run on ([`scx_local::delete_faces`]);
//! - or, where a wall runs into another face of the body before the closing ([`parted`], [`clear`]),
//!   past the closing in one step by the winding route of a body of planes, which leaves out what
//!   the wall cut off;
//! - a piece that has run down to an edge, or a hole that has, taken out whole ([`emptied`]);
//! - and the rest of the way from the last one.
//!
//! Faces that close at one distance go together. A moved face with nothing left of it goes as any
//! other does, and the rest of the move is that of the faces left. Which way is taken is read off
//! the corners and planes before the step is built: no step is made, looked at and made again.
//!
//! What cannot be taken out is refused by the name the caller has for the face. So, once
//! another closing has brought the move here, is a moved face that closes between two planes facing one
//! way ([`Closings::turns`]): neither runs on over it. Alone it brings nothing here, and the routes for the
//! body as given answer: the offset builds the body and says what was left standing, the direct move refuses.
//!
//! All of it, the reading, each step and each deletion, is on one budget, which the report says.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Closure, Cx, Done, Mm, Report, UsedUp};
use scx_brep::{
    Brep, Changes, Edge, EdgeId, EdgeShape, Entity, Face, FaceId, FaceSide, KeptIndex, Origin,
    RegionId, Vertex, VertexId,
};
use scx_curve::Curve;
use scx_local::{GapCause, LocalDefect, LocalError, Offsetting};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

use crate::error::{OffsetError, OffsetUnsupported, TopologyCause};
use crate::join::{Offset, counted, extend_resolved, resolve, settled};
use crate::read_nets::OwnSurfaces;
use crate::used_up::{farthest, one_distance};

/// The part of the way to the closing that is left when the face is taken out: little, so that
/// the faces across its rails run on by little, and enough to stand clear of the resolution.
const LEFT: f64 = 1.0 / 64.0;
/// And no less than this many zones, which `planar::stages` leaves on either side of a split.
const APART: f64 = 16.0;

/// A face that closes, and the part of the move at which it does.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Shut {
    face: FaceId,
    at: f64,
    rails: [EdgeId; 2],
    /// The faces across the rails, which meet over it.
    met: [FaceId; 2],
}

/// The faces across the edges of `f`, one for each edge.
fn across(f: Face<'_>) -> impl Iterator<Item = FaceId> + '_ {
    let id = f.id();
    f.uses()
        .filter_map(move |u| u.edge().fins().map(|x| x.face).find(|&g| g != id))
}

/// What the move of a body closes first.
#[derive(Debug, Default)]
pub(crate) struct Closings {
    /// The faces two others are left to meet over, all at one place within the zone.
    pub(crate) shut: Vec<Shut>,
    /// The faces that close with every side of their piece, or of their hole, no later than that.
    whole: Vec<Shut>,
    /// A face, moved itself, that closes on the way between two facing one way: past there it would
    /// stand turned round between them.
    turns: Option<FaceId>,
    /// All that close on the way, in no order.
    all: Vec<Shut>,
}

impl Closings {
    /// Whether the move of `asks` on `body` is one for the walk: something closes, and not all of it
    /// is made on the body as given. Two kinds are. A face beside a moved plane, its other neighbours
    /// staying, is taken out of that body (`crate::passes`) where those two meet over it there
    /// ([`meets_there`]), if the move ends where it closes or the body has curved faces. And one
    /// between two that already meet where it closes, a side of a throat or of a post, leaves
    /// nothing to run on, so that the winding route takes it.
    pub(crate) fn walked(
        &self,
        body: &Brep,
        asks: &[(FaceId, Length)],
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<bool, OffsetError> {
        if self.shut.is_empty() {
            return Ok(false);
        }
        read(budget, body.faces().len(), cx.stop)?;
        let by: BTreeMap<FaceId, f64> = asks.iter().map(|&(f, d)| (f, d.mm())).collect();
        let mut goes = Goes::new(body, &by);
        let (far, zone) = (farthest(asks), body.resolution().zone().mm());
        // Before the end of a move the walk goes on from each closing where the body is all flat. The
        // routes for the body as given follow what a curved face leaves there, and the walk does not.
        let flat = body
            .faces()
            .all(|f| scx_local::flat_face(f, zone).is_some());
        let last = |s: &Shut| !flat || (1.0 - s.at) * far <= zone;
        for s in &self.all {
            let sides = body.face(s.met[0]).map_or(0, |f| f.uses().count());
            read(budget, asks.len() + sides, cx.stop)?;
            let given = body
                .edge(s.rails[0])
                .is_some_and(|rail| goes.pinched(s.met, rail, s.at))
                || last(s)
                    && crate::passes::closes(body, asks, s.face, cx.stop)
                    && meets_there(body, s, budget, cx)?;
            if !given {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// The faces that the move of `asks` closes first ([the module](self)); none where nothing closes
/// so.
///
/// perf: every move of flat faces reads the corners of the moved faces and of those beside them,
/// up to 3% of moving one side of a part of 304 faces, and 16% of moving its end, beside 302 of them,
/// by `direct::move_faces` (2% by the offset). That reading is polled, and charged to `budget` only
/// where something closes, so that no other move's work changes.
pub(crate) fn first(
    body: &Brep,
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Closings, OffsetError> {
    let moved: BTreeMap<FaceId, f64> = asks
        .iter()
        .map(|&(f, d)| (f, d.mm()))
        .filter(|a| a.1 != 0.0)
        .collect();
    let far = farthest(asks);
    let mut near: BTreeSet<FaceId> = BTreeSet::new();
    for &f in moved.keys() {
        let Some(face) = body.face(f) else {
            return Ok(Closings::default());
        };
        near.insert(f);
        near.extend(across(face));
    }
    let mut goes = Goes::new(body, &moved);
    let zone = body.resolution().zone().mm();
    let together = |a: f64, b: f64| (a - b).abs() * far <= zone;
    let (mut shut, mut turns) = (Vec::new(), None);
    let mut seen = 0;
    for f in near.into_iter().filter_map(|f| body.face(f)) {
        stop.check().map_err(|_| OffsetError::Stopped)?;
        if f.loops().len() != 1 || goes.plane(f.id()).is_none() {
            continue;
        }
        let edges: BTreeMap<EdgeId, Option<f64>> = f
            .uses()
            .map(|u| (u.edge().id(), goes.gone(u.edge())))
            .collect();
        seen += edges.len();
        let Some(at) = edges.values().flatten().copied().min_by(f64::total_cmp) else {
            continue;
        };
        if at > 1.0 && !together(at, 1.0) {
            continue;
        }
        let left = edges
            .iter()
            .filter(|e| !e.1.is_some_and(|t| together(t, at)))
            .filter_map(|e| body.edge(*e.0));
        let left: Vec<_> = left.collect();
        let [a, b] = left[..] else { continue };
        let ends = |e: Edge<'_>| [e.start().id(), e.end().id()];
        if ends(a).iter().any(|v| ends(b).contains(v)) {
            continue;
        }
        // Two that face one way or against each other do not meet over it: one lands on the other,
        // or a wall between them has gone. The offset's own routes make those.
        let across = |e: Edge<'_>| e.fins().map(|x| x.face).find(|&g| g != f.id());
        let (Some(p), Some(q)) = (across(a), across(b)) else {
            continue;
        };
        let (Some(n), Some(m)) = (goes.plane(p), goes.plane(q)) else {
            continue;
        };
        if n.cross(m).length() <= scx_local::TANGENT_ANGLE {
            if n.dot(m) > 0.0 && moved.contains_key(&f.id()) && at < 1.0 && !together(at, 1.0) {
                turns = turns.or_else(|| Some(f.id()));
            }
            continue;
        }
        shut.push(Shut {
            face: f.id(),
            at,
            rails: [a.id(), b.id()],
            met: [p, q],
        });
    }
    if !shut.is_empty() || turns.is_some() {
        read(budget, seen, stop)?;
    }
    // The earliest that something is left of to meet over.
    let all = shut.clone();
    let mut whole = Vec::new();
    // In the order of their places, those at one place in the order read.
    let mut placed: Vec<(usize, Shut)> = shut.into_iter().enumerate().collect();
    placed.sort_by(|a, b| a.1.at.total_cmp(&b.1.at));
    let mut left = placed.as_slice();
    while let Some(&(_, Shut { at, .. })) = left.first() {
        let here = left.partition_point(|s| together(s.1.at, at)).max(1);
        let (now, later) = left.split_at(here);
        let mut now = now.to_vec();
        now.sort_by_key(|s| s.0);
        let now: Vec<Shut> = now.into_iter().map(|s| s.1).collect();
        let (now, gone) = outlived(&now, &mut goes, budget, stop)?;
        whole.extend(gone);
        if !now.is_empty() {
            return Ok(Closings {
                shut: now,
                whole,
                turns,
                all,
            });
        }
        left = later;
    }
    Ok(Closings {
        shut: Vec::new(),
        whole,
        turns,
        all,
    })
}

/// `n` more things read of the body: charged, and the stop polled.
pub(crate) fn read(budget: &mut Budget, n: usize, stop: &Stop) -> Result<(), OffsetError> {
    stop.check().map_err(|_| OffsetError::Stopped)?;
    budget.charge(n as u64).map_err(|_| OffsetError::Exhausted)
}

/// Those of `now`, which close at one place, that two faces are left to meet over, then the others:
/// where all the sides of a piece close together (a wedge cut off on the way, run down to its edge)
/// the piece is gone, and no neighbours meet ([`emptied`]). In neither where all that is left is
/// planes facing one way or against each other: two walls that land on each other, and what stood
/// between them with them. The offset's own routes make those.
///
/// Those that meet one another over their rails are one group with one answer, read once.
fn outlived(
    now: &[Shut],
    goes: &mut Goes<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<Shut>, Vec<Shut>), OffsetError> {
    let closing: BTreeSet<FaceId> = now.iter().map(|s| s.face).collect();
    let mut beside: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
    for s in now {
        for g in s.met {
            beside.entry(s.face).or_default().push(g);
            if closing.contains(&g) {
                beside.entry(g).or_default().push(s.face);
            }
        }
    }
    // Whether each has gone whole, `None` where it is in neither.
    let mut fate: BTreeMap<FaceId, Option<bool>> = BTreeMap::new();
    for s in now {
        if fate.contains_key(&s.face) {
            continue;
        }
        let mut group = BTreeSet::from([s.face]);
        let mut next = vec![s.face];
        let mut left: BTreeSet<FaceId> = BTreeSet::new();
        while let Some(f) = next.pop() {
            let round = beside.get(&f).map_or(&[][..], Vec::as_slice);
            read(budget, 1 + round.len(), stop)?;
            for &g in round {
                if !closing.contains(&g) {
                    left.insert(g);
                } else if group.insert(g) {
                    next.push(g);
                }
            }
        }
        let mut on = left.iter().filter_map(|&f| goes.plane(f));
        let first = on.next();
        let is = if left.len() < 2 {
            Some(true)
        } else {
            on.any(|n| first.is_some_and(|m| n.cross(m).length() > scx_local::TANGENT_ANGLE))
                .then_some(false)
        };
        fate.extend(group.into_iter().map(|f| (f, is)));
    }
    let of = |whole| {
        let is = |s: &&Shut| fate.get(&s.face) == Some(&Some(whole));
        now.iter().filter(is).copied().collect()
    };
    Ok((of(false), of(true)))
}

/// How the corners of a body of flat faces go with a move, each read once.
struct Goes<'a> {
    body: &'a Brep,
    asks: &'a BTreeMap<FaceId, f64>,
    planes: BTreeMap<FaceId, Option<Vec3>>,
    corners: BTreeMap<VertexId, Option<Vec3>>,
}

impl<'a> Goes<'a> {
    const fn new(body: &'a Brep, asks: &'a BTreeMap<FaceId, f64>) -> Self {
        Self {
            body,
            asks,
            planes: BTreeMap::new(),
            corners: BTreeMap::new(),
        }
    }

    /// The outward normal of a face on a plane, or on a net within the zone of one.
    fn plane(&mut self, f: FaceId) -> Option<Vec3> {
        let zone = self.body.resolution().zone().mm();
        let read = || Some(scx_local::flat_face(self.body.face(f)?, zone)?.1);
        *self.planes.entry(f).or_insert_with(read)
    }

    /// How far the corner `v` goes by the whole move, the meet of its three planes; `None` for a
    /// corner of any others that moves. The planes all pass through it, so no origin is needed.
    fn corner(&mut self, v: Vertex<'_>) -> Option<Vec3> {
        if let Some(&by) = self.corners.get(&v.id()) {
            return by;
        }
        let by = self.solve(v);
        self.corners.insert(v.id(), by);
        by
    }

    fn solve(&mut self, v: Vertex<'_>) -> Option<Vec3> {
        let met: BTreeSet<FaceId> = v.edges().flat_map(|e| e.fins().map(|x| x.face)).collect();
        if met.iter().all(|f| !self.asks.contains_key(f)) {
            return Some(Vec3::ZERO);
        }
        let mut planes = Vec::with_capacity(3);
        for f in met {
            planes.push((self.plane(f)?, self.asks.get(&f).copied().unwrap_or(0.0)));
        }
        let [(a, x), (b, y), (c, z)] = planes[..] else {
            return None;
        };
        let by = (b.cross(c) * x + c.cross(a) * y + a.cross(b) * z) / a.dot(b.cross(c));
        by.is_finite().then_some(by)
    }

    /// Whether the faces `met` share an edge that the `rail` between them runs into with the part
    /// `at` of the move made.
    fn pinched(&mut self, met: [FaceId; 2], rail: Edge<'_>, at: f64) -> bool {
        let body = self.body;
        let zone = body.resolution().zone().mm();
        let [p, q] = met;
        let mut there = |v: Vertex<'_>| Some(v.point().to_vec() + self.corner(v)? * at);
        let (Some(a), Some(b)) = (there(rail.start()), there(rail.end())) else {
            return false;
        };
        let mut shared = body
            .face(p)
            .into_iter()
            .flat_map(Face::uses)
            .map(scx_brep::Use::edge)
            .filter(|e| e.fins().any(|x| x.face == q));
        shared.any(|e| {
            let (Some(c), Some(d)) = (there(e.start()), there(e.end())) else {
                return false;
            };
            let (long, along) = ((d - c).length(), d - c);
            let on = |x: Vec3| {
                let t = (x - c).dot(along) / (long * long);
                (x - c - along * t).length() <= zone
                    && t * long >= -zone
                    && (t - 1.0) * long <= zone
            };
            on(a) && on(b)
        })
    }

    /// The part of the move, or of more than it, at which the straight edge `e` has no length.
    fn gone(&mut self, e: Edge<'_>) -> Option<f64> {
        let straight = matches!(
            e.shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        );
        if !straight
            && !matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Nurbs(_),
                    ..
                }
            )
        {
            return None;
        }
        let along = e.end().point() - e.start().point();
        let by = self.corner(e.end())? - self.corner(e.start())?;
        let at = -along.dot(along) / along.dot(by);
        (at.is_finite() && at > 0.0).then_some(at)
    }
}

/// The refusal of a move of `asks` that `face` closes on the way of and cannot be taken out, or of
/// what is left of it past the closings.
fn closes(face: Option<FaceId>, asks: &[(FaceId, Length)]) -> OffsetError {
    let mut faces: Vec<FaceId> = face.into_iter().collect();
    faces.extend(asks.iter().map(|a| a.0).filter(|&f| Some(f) != face));
    OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
        faces,
        cause: face.map(|face| TopologyCause::Gap(GapCause::FaceCloses { face })),
    })
}

/// Where the faces across the rails of `shut` meet when it closes, midway along the edge they meet
/// at.
fn place(body: &Brep, shut: &Shut, asks: &BTreeMap<FaceId, f64>) -> Option<Vec3> {
    let mut goes = Goes::new(body, asks);
    let mut at = |v: Vertex<'_>| Some(v.point().to_vec() + goes.corner(v)? * shut.at);
    let e = body.edge(shut.rails[0])?;
    Some((at(e.start())? + at(e.end())?) * 0.5)
}

/// Where the faces across the rails of `shut` meet with the part `t` of the move of `asks` made,
/// midway between the ends, and whether each runs on over its rail to there, or back over itself.
fn meeting(
    body: &Brep,
    shut: &Shut,
    asks: &BTreeMap<FaceId, f64>,
    t: f64,
) -> Option<(Vec3, [bool; 2])> {
    let zone = body.resolution().zone().mm();
    let plane = |f: FaceId| {
        let (o, n) = scx_local::flat_face(body.face(f)?, zone)?;
        let by = asks.get(&f).copied().unwrap_or(0.0);
        Some((n, o.to_vec().dot(n) + by * t))
    };
    let [(n, a), (m, b)] = [plane(shut.met[0])?, plane(shut.met[1])?];
    let rail = body.edge(shut.rails[0])?;
    let at = |v: Vertex<'_>| {
        let mut faces = v.edges().flat_map(|e| e.fins().map(|x| x.face));
        let end = faces.find(|f| *f != shut.face && !shut.met.contains(f))?;
        let (k, c) = plane(end)?;
        let x = (m.cross(k) * a + k.cross(n) * b + n.cross(m) * c) / n.dot(m.cross(k));
        x.is_finite().then_some(x)
    };
    let meet = (at(rail.start())? + at(rail.end())?) * 0.5;
    let mut goes = Goes::new(body, asks);
    let mut over = |met: FaceId, rail: EdgeId| {
        let face = body.face(met)?;
        let u = face.uses().find(|u| u.edge().id() == rail)?;
        let (s, e) = (u.start(), u.end());
        // The face lies left of its loop, seen against its surface's normal.
        let (_, out) = scx_local::flat_face(face, zone)?;
        let front = face.shell(FaceSide::Front).region().is_solid();
        let normal = if front { -out } else { out };
        let into = normal.cross(e.point() - s.point());
        let from = s.point().to_vec() + goes.corner(s)? * t;
        Some((meet - from).dot(into) < 0.0)
    };
    let ([p, q], [a, b]) = (shut.met, shut.rails);
    Some((meet, [over(p, a)?, over(q, b)?]))
}

/// Whether neither face across the rails of `shut` runs on to where they meet, just short of the
/// closing: they run together at their other end, past which one has cut the other off, so that the
/// face goes with a piece that is parted from the body before.
fn parted(body: &Brep, shut: &Shut, asks: &BTreeMap<FaceId, f64>, t: f64) -> bool {
    meeting(body, shut, asks, t).is_some_and(|(_, over)| over == [false, false])
}

/// What of `body` is at `p`, asked for the closing `shut`.
fn at_place(
    body: &Brep,
    shut: &Shut,
    p: Vec3,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<scx_bodyq::PointClass, OffsetError> {
    let at = scx_bodyq::classify_point_under(
        body,
        Point3::ORIGIN + p,
        cx.settings.proofs,
        budget,
        cx.stop,
    );
    at.map_err(|e| unread(&e, shut))
}

/// What a question about `shut` that `scx_bodyq` did not answer ends the move with: the refusal
/// naming the face for one it does not take, and a stop, a spent budget or a defect as it is.
fn unread(e: &scx_bodyq::BodyqError, shut: &Shut) -> OffsetError {
    match e {
        scx_bodyq::BodyqError::Exhausted { .. } => OffsetError::Exhausted,
        scx_bodyq::BodyqError::Cancelled => OffsetError::Stopped,
        scx_bodyq::BodyqError::Defect(_) => {
            OffsetError::Local(LocalError::Defect(LocalDefect::Query(*e)))
        }
        _ => closes(Some(shut.face), &[]),
    }
}

/// Whether the faces across the rails of `shut` can run on to where they meet: that place is in the
/// material where they run into it, in the open where they build it on, or on
/// one of them. Where it is not, a wall has another face of the body to run into before the closing.
fn clear(body: &Brep, shut: &Shut, budget: &mut Budget, cx: &Cx<'_>) -> Result<bool, OffsetError> {
    let zone = body.resolution().zone().mm();
    let flat = body
        .face(shut.face)
        .and_then(|f| scx_local::flat_face(f, zone));
    let still = meeting(body, shut, &BTreeMap::new(), 0.0);
    let (Some((p, _)), Some((o, n))) = (still, flat) else {
        return Ok(true);
    };
    let into = (p - o.to_vec()).dot(n) < 0.0;
    Ok(match at_place(body, shut, p, budget, cx)? {
        scx_bodyq::PointClass::In(r) => {
            body.region(r).is_some_and(scx_brep::Region::is_solid) == into
        }
        // One of the two may run back over itself, the other on to it.
        scx_bodyq::PointClass::On(Entity::Face(f)) => shut.met.contains(&f),
        _ => false,
    })
}

/// Whether the faces across the rails of `shut` meet over it on the body as given: each that runs on
/// to there has no other face of the body in its way, and one that runs back over itself reaches
/// as far.
///
/// Read along the line midway between the ends, which by itself says nothing of the rest of the
/// strip. [`Closings::walked`] asks it only of a closing that `crate::passes` makes on that body, at
/// the end of the move or on a body with curved faces, and that route checks its own result.
fn meets_there(
    body: &Brep,
    shut: &Shut,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, OffsetError> {
    let Some((p, over)) = meeting(body, shut, &BTreeMap::new(), 0.0) else {
        return Ok(false);
    };
    if over == [false, false] || !clear(body, shut, budget, cx)? {
        return Ok(false);
    }
    let zone = body.resolution().zone().mm();
    let on = match at_place(body, shut, p, budget, cx)? {
        scx_bodyq::PointClass::On(Entity::Face(f)) => Some(f),
        _ => None,
    };
    for ((met, rail), over) in shut.met.into_iter().zip(shut.rails).zip(over) {
        if !over {
            if on != Some(met) {
                return Ok(false);
            }
            continue;
        }
        let Some(e) = body.edge(rail) else {
            return Ok(false);
        };
        let from = (e.start().point().to_vec() + e.end().point().to_vec()) * 0.5;
        let way = p - from;
        let long = way.length();
        if long <= zone {
            continue;
        }
        for f in body.faces().map(Face::id) {
            if f == shut.face || shut.met.contains(&f) {
                continue;
            }
            read(budget, 1, cx.stop)?;
            let from = Point3::ORIGIN + from;
            let hits = scx_bodyq::face_line_hits(body, f, from, way, budget, cx.stop);
            let hits = hits.map_err(|e| unread(&e, shut))?;
            if hits.iter().any(|h| h.t > zone && h.t < long - zone) {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// `body` without the pieces and holes whose sides `whole` are, which have no width left before the
/// move ends: the pieces go with their ends, in one edit, and the holes are filled. The report says
/// all that it cost, and where it fails that is noted as unreported.
///
/// # Errors
///
/// [`OffsetError::NoSolid`] where nothing is left; the refusal naming the face where its piece does
/// not go with it, or its hole cannot be filled; [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
fn emptied(
    by: &Makes<'_>,
    body: &Brep,
    whole: &[Shut],
    moved: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    cx.own_budget(|budget, cx| {
        let done = emptied_on(by, body, whole, moved, budget, cx)?;
        settled(done, budget)
    })
}

/// [`emptied`], its work on `budget`.
fn emptied_on(
    by: &Makes<'_>,
    body: &Brep,
    whole: &[Shut],
    moved: &[FaceId],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    read(budget, whole.len(), cx.stop)?;
    let sides: BTreeSet<FaceId> = whole.iter().map(|s| s.face).collect();
    let refuse = || {
        whole
            .first()
            .map_or(OffsetError::NoSolid, |s| closes(Some(s.face), &[]))
    };
    // The faces of each solid that one of the sides bounds, and whether it goes whole: its other
    // faces are ends then, each bounded by sides that close alone.
    let mut pieces: BTreeMap<RegionId, (BTreeSet<FaceId>, bool)> =
        crate::direct::shoulder::lumps(body, &sides)
            .into_iter()
            .map(|lump| (lump, (BTreeSet::new(), true)))
            .collect();
    for f in body.faces() {
        read(budget, 1 + f.uses().count(), cx.stop)?;
        let piece = crate::direct::shoulder::lump(f).and_then(|lump| pieces.get_mut(&lump));
        let Some((own, all)) = piece else { continue };
        own.insert(f.id());
        *all &= sides.contains(&f.id()) || across(f).all(|g| sides.contains(&g));
    }
    let gone: BTreeMap<RegionId, BTreeSet<FaceId>> = pieces
        .into_iter()
        .filter_map(|(lump, (own, all))| all.then_some((lump, own)))
        .collect();
    let mut holes = sides;
    for f in gone.values().flatten() {
        holes.remove(f);
    }
    let mut done: Option<Done<Offset>> = None;
    if !gone.is_empty() {
        if body.lumps().count() == gone.len() {
            return Err(OffsetError::NoSolid);
        }
        let (made, changes) = (by.without)(body, &gone, budget, cx)?.ok_or_else(refuse)?;
        done = Some(Done::new(made, changes, Report::empty(0)));
    }
    if !holes.is_empty() {
        let cur = done.as_ref().map_or(body, |d| &d.body);
        let holes: Vec<FaceId> = holes.into_iter().collect();
        let filled = |cx: &mut Cx<'_>| (by.deleted)(cur, &holes, moved, cx);
        let made = counted(budget, cx, filled, |d| Some(&d.report))??;
        done = Some(match done {
            Some(before) => before.then(made),
            None => made,
        });
    }
    done.ok_or_else(refuse)
}

/// `shut` as the report states it: where its rails meet, and which faces do there.
fn used(body: &Brep, shut: &Shut, asks: &BTreeMap<FaceId, f64>, asked: Option<f64>) -> UsedUp {
    let fallback = || {
        body.edge(shut.rails[0])
            .map_or(Point3::ORIGIN, |e| e.start().point())
            .to_vec()
    };
    let at = place(body, shut, asks).unwrap_or_else(fallback);
    UsedUp {
        face: shut.face,
        at: [at.x, at.y, at.z].map(Mm::new),
        met: shut.met.to_vec(),
        asked: asked.map(Mm::new),
    }
}

/// Whether `e` says that the geometry does not take a step: a refusal or a case not made, of its
/// own or of the local operation in it. A stop, a spent budget and a defect say nothing of the face
/// that closes, however deep they are wrapped.
fn refuses(e: &OffsetError) -> bool {
    match e {
        // A limit of the search's own is an answer; a share of the caller's budget is none.
        OffsetError::FacesUndecided { why, .. } => *why != scx_check::Why::Exhausted,
        OffsetError::Local(e) => matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported),
        e => e.changes_topology(),
    }
}

/// What the walk makes a body with: `crate::passes::deleted`, and on the budget given
/// `crate::by_shell::without_lumps` and [`step`].
struct Makes<'a> {
    without: &'a Removes<'a>,
    deleted: &'a Deletes<'a>,
    step: &'a Steps<'a>,
}

type Removes<'a> = dyn Fn(
        &Brep,
        &BTreeMap<RegionId, BTreeSet<FaceId>>,
        &mut Budget,
        &Cx<'_>,
    ) -> Result<Option<(Brep, Changes)>, OffsetError>
    + 'a;
type Deletes<'a> =
    dyn Fn(&Brep, &[FaceId], &[FaceId], &mut Cx<'_>) -> Result<Done<Offset>, OffsetError> + 'a;
type Steps<'a> = dyn Fn(
        &Brep,
        &OwnSurfaces,
        &[(FaceId, Length)],
        &mut Budget,
        &mut Cx<'_>,
    ) -> Result<Done<Offset>, OffsetError>
    + 'a;

/// The move of `asks` in steps, each face that closes between moved ones taken out where it does
/// ([the module](self)); `None` where none closes so. `own` is what the faces read as nets lay on.
///
/// # Errors
///
/// [`crate::OffsetUnsupported::TopologyChanges`] naming the face that closes where it cannot be
/// taken out; the refusals of a step's own offset; [`OffsetError::Exhausted`] where all of it, the
/// reading too, passes `budget`, on which the work of what is made stands.
// perf: two offsets and a deletion for each closing, where a move in one go would be wrong.
pub(crate) fn staged(
    body: &Brep,
    own: &OwnSurfaces,
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let by = Makes {
        without: &crate::by_shell::without_lumps,
        deleted: &crate::passes::deleted,
        step: &step,
    };
    staged_by(&by, body, own, asks, budget, cx)
}

/// [`staged`], each body made by `by`.
fn staged_by(
    by: &Makes<'_>,
    body: &Brep,
    own: &OwnSurfaces,
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let mut next = first(body, asks, budget, cx.stop)?;
    if !next.walked(body, asks, budget, cx)? {
        return Ok(None);
    }
    // Nets that lie on planes are read as those, where they may be: the steps cut walls that run into
    // each other on planes only.
    let read = |cx: &mut Cx<'_>| crate::direct::pull::read(body, asks, cx);
    let analytic = counted(budget, cx, read, |_| None::<&Report<Offset>>)??;
    let body = analytic.as_ref().unwrap_or(body);
    let far = farthest(asks);
    let way = Way::of(body, asks);
    let (zone, stop) = (body.resolution().zone().mm(), cx.stop);
    // A step names faces the caller does not have: the refusal names the one that closes, and the
    // faces asked, as the body given has them.
    let given = |done: &Option<Done<Offset>>, faces: &[FaceId], budget: &mut Budget| match done {
        Some(d) => first_given(body, d, faces, budget, stop),
        None => Ok(faces.first().copied()),
    };
    let refuse = |done: &Option<Done<Offset>>, face: Option<FaceId>, budget: &mut Budget| {
        given(done, face.as_slice(), budget).map_or_else(|e| e, |face| closes(face, asks))
    };
    let named = |done: &Option<Done<Offset>>, face, e: OffsetError, budget: &mut Budget| {
        if refuses(&e) {
            refuse(done, face, budget)
        } else {
            e
        }
    };
    let mut done: Option<Done<Offset>> = None;
    // The face the body given has that closed last.
    let mut last: Option<FaceId> = None;
    let mut left = asks.to_vec();
    // The part of the whole move still to be made.
    let mut rest = 1.0_f64;
    // Whether the body stands just short of the next closing.
    let mut near = false;
    // Every round takes a face out, or goes most of the way to the next.
    for _ in 0..4 * body.faces().len() {
        if let Some(face) = next.turns {
            return Err(refuse(&done, Some(face), budget));
        }
        let cur = done.as_ref().map_or(body, |d| &d.body);
        let moved: Vec<FaceId> = left.iter().map(|a| a.0).collect();
        let (mut cut, shut) = if !next.whole.is_empty() {
            let whole = core::mem::take(&mut next.whole);
            let face = whole.first().map(|s| s.face);
            let made = counted(
                budget,
                cx,
                |cx| emptied(by, cur, &whole, &moved, cx),
                |d| Some(&d.report),
            )?
            .map_err(|e| named(&done, face, e, budget))?;
            (made, whole)
        } else if let Some(&Shut { face, at, .. }) = next.shut.first() {
            // Nearly to the closing.
            let least = APART * zone / (far * rest);
            let short = (at * LEFT).max(least);
            let paces: BTreeMap<FaceId, f64> = left.iter().map(|&(f, d)| (f, d.mm())).collect();
            let mut open = true;
            for s in next.shut.iter().filter(|_| near) {
                open = open
                    && !parted(cur, s, &paces, (at - short).max(0.0))
                    && clear(cur, s, budget, cx)
                        .map_err(|e| named(&done, Some(face), e, budget))?;
            }
            if at - short > 0.0 && !near || !open {
                // Where a wall runs into another face first, what it cuts off is gone past the
                // closing, and the winding route makes that step as a whole.
                let part = if open {
                    at - short
                } else {
                    (at + short).min(1.0)
                };
                let now = share(&left, part);
                let mut made = if open || !crate::planar::takes(cur, &now) {
                    (by.step)(cur, own, &now, budget, cx)
                } else {
                    let refused = closes(Some(face), &left);
                    let wound = |cx: &mut Cx<'_>| {
                        cx.own_budget(|budget, cx| resolve(cur, &now, refused, budget, cx))
                    };
                    counted(budget, cx, wound, |d| Some(&d.report))?
                }
                .map_err(|e| named(&done, Some(face), e, budget))?;
                way.later(&mut made, rest);
                if !open {
                    let gone: Vec<FaceId> = next.shut.iter().map(|s| s.face).collect();
                    last = given(&done, &gone, budget)?.or(last);
                    let gone = way.events(cur, &next.shut, &left, rest);
                    made.report.closed.extend(gone);
                }
                let kept = made
                    .changes
                    .faces
                    .kept_index(|n| self::read(budget, n, stop))?;
                let pieces: Vec<FaceId> = kept.of(face).collect();
                let go = still(cur, &made, &kept, &left, part, budget, stop)?
                    .ok_or_else(|| refuse(&done, Some(face), budget))?;
                done = Some(match done {
                    Some(before) => before.then(made),
                    None => made,
                });
                left = if part < 1.0 { go } else { Vec::new() };
                rest *= 1.0 - part;
                let cur = done.as_ref().map_or(body, |d| &d.body);
                next = first(cur, &left, budget, cx.stop)?;
                // Where walls that ran into each other took it, or cut it off with a piece that
                // goes whole, it is no more there to meet over.
                let here = |s: &[Shut]| s.iter().any(|s| pieces.contains(&s.face));
                if !pieces.is_empty() && (!open || !here(&next.shut) && !here(&next.whole)) {
                    return Err(refuse(&done, Some(face), budget));
                }
                near = open && here(&next.shut);
                continue;
            }
            near = false;
            let shut = core::mem::take(&mut next.shut);
            let faces: Vec<FaceId> = shut.iter().map(|s| s.face).collect();
            let deleted = |cx: &mut Cx<'_>| (by.deleted)(cur, &faces, &moved, cx);
            let cut = counted(budget, cx, deleted, |d| Some(&d.report))?
                .map_err(|e| named(&done, Some(face), e, budget))?;
            (cut, shut)
        } else {
            break;
        };
        cut.report.closed = way.events(cur, &shut, &left, rest);
        let gone: Vec<FaceId> = shut.iter().map(|s| s.face).collect();
        last = given(&done, &gone, budget)?.or(last);
        let kept = cut
            .changes
            .faces
            .kept_index(|n| self::read(budget, n, stop))?;
        left = match (
            still(cur, &cut, &kept, &left, 0.0, budget, stop)?,
            shut.first(),
        ) {
            (Some(go), _) => go,
            (None, Some(s)) => return Err(refuse(&done, Some(s.face), budget)),
            (None, None) => break,
        };
        done = Some(match done {
            Some(before) => before.then(cut),
            None => cut,
        });
        let cur = done.as_ref().map_or(body, |d| &d.body);
        next = first(cur, &left, budget, cx.stop)?;
    }
    if let Some(face) = next.turns.or_else(|| next.shut.first().map(|s| s.face)) {
        return Err(refuse(&done, Some(face), budget));
    }
    let Some(done) = done else { return Ok(None) };
    if left.is_empty() {
        return Ok(Some(done));
    }
    let mut made = match (by.step)(&done.body, own, &left, budget, cx) {
        Ok(made) => made,
        // What closes on the way has gone, and the move past it is not made: the last says where.
        Err(e) => {
            return Err(match named(&None, None, e, budget) {
                OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { .. }) => {
                    closes(last, asks)
                }
                other => other,
            });
        }
    };
    way.later(&mut made, rest);
    Ok(Some(done.then(made)))
}

/// One step of the move, by the offset's own routes: `asks` closes nothing on the way that is read
/// here. Its work is on `budget`.
fn step(
    body: &Brep,
    own: &OwnSurfaces,
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    let moved =
        |cx: &mut Cx<'_>| match crate::blends::with_blends(body, own, asks, Offsetting::Faces, cx)?
        {
            Some(made) => Ok(made),
            None => extend_resolved(body, asks, &[], Offsetting::Faces, cx),
        };
    let mut made = counted(budget, cx, moved, |g| Some(&g.done.report))??.done;
    // Counted: what follows says its own work alone, and all else this step says.
    made.report = Report {
        work: 0,
        ..made.report
    };
    // As the whole offset ends: a boss whose foot comes past its face's edge stays whole.
    let picked: Vec<FaceId> = asks.iter().map(|a| a.0).collect();
    let whole = |cx: &mut Cx<'_>| scx_local::without_cut_open(body, &picked, made, cx);
    counted(budget, cx, whole, |d| Some(&d.report))?.map_err(OffsetError::of_move)
}

/// The part `k` of each distance of `asks`.
fn share(asks: &[(FaceId, Length)], k: f64) -> Vec<(FaceId, Length)> {
    let part = |&(f, d): &(FaceId, Length)| (f, Length::from_mm(d.mm() * k));
    asks.iter().map(part).collect()
}

/// The whole way the faces go: the farthest any does, and whether all of them go as far, so that
/// how far the move had gone is one length.
#[derive(Clone, Copy)]
struct Way {
    far: f64,
    one: bool,
}

impl Way {
    /// The way of `asks` as far as the flat faces of `body` go: what closes here stands between
    /// those, whatever a ball elsewhere is asked.
    fn of(body: &Brep, asks: &[(FaceId, Length)]) -> Self {
        let zone = body.resolution().zone().mm();
        let flat = |f: FaceId| {
            body.face(f)
                .is_some_and(|f| scx_local::flat_face(f, zone).is_some())
        };
        let flat: Vec<(FaceId, Length)> = asks.iter().copied().filter(|a| flat(a.0)).collect();
        let far = farthest(&flat);
        Self {
            far,
            one: one_distance(&flat, far),
        }
    }

    /// `made`, a step that starts with the part `rest` of the way to go: how far the move had gone
    /// at each closing, counted from its start.
    fn later(self, made: &mut Done<Offset>, rest: f64) {
        let gone = (1.0 - rest) * self.far;
        for c in &mut made.report.closed {
            c.after = c.after.filter(|_| self.one).map(|a| Mm::new(a.mm() + gone));
        }
    }

    /// The closings `shut` of the move of `left` on `body`, with the part `rest` of the way to go,
    /// as the report states them.
    fn events(
        self,
        body: &Brep,
        shut: &[Shut],
        left: &[(FaceId, Length)],
        rest: f64,
    ) -> Vec<Closure> {
        let by: BTreeMap<FaceId, f64> = left.iter().map(|&(f, d)| (f, d.mm())).collect();
        let gone = shut.iter().map(|s| {
            let after = (1.0 - rest + rest * s.at.min(1.0)) * self.far;
            let asked = by.get(&s.face).map(|d| d / rest);
            (used(body, s, &by, asked), after)
        });
        let mut closed = Closure::events(body, gone.collect(), body.resolution().zone().mm());
        if !self.one {
            for c in &mut closed {
                c.after = None;
            }
        }
        closed
    }
}

/// The first of `faces`, of the body `done` made, that comes of one of `body`'s: the first in its
/// order. The changes and the body are read once for all of them, each entry and face charged.
fn first_given(
    body: &Brep,
    done: &Done<Offset>,
    faces: &[FaceId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<FaceId>, OffsetError> {
    let kept = done.changes.faces.kept_index(|n| read(budget, n, stop))?;
    let mut from: BTreeMap<FaceId, FaceId> = BTreeMap::new();
    for f in body.faces().map(Face::id) {
        read(budget, 1, stop)?;
        for g in kept.of(f) {
            read(budget, 1, stop)?;
            from.entry(g).or_insert(f);
        }
    }
    read(budget, faces.len(), stop)?;
    Ok(faces.iter().find_map(|f| from.get(f).copied()))
}

/// Where the faces of `left` are in `made`, a step that moved them by the part `went` of that from
/// `body`, and how far each still has to go: `None` where one is joined with a face that goes on
/// otherwise, as the rest of the move cannot part them, or where a face stands on its plane that
/// the step does not name as made of it. `kept` is the index of its changes; each face is charged,
/// with all that came of it and all that it is made of.
fn still(
    body: &Brep,
    made: &Done<Offset>,
    kept: &KeptIndex<FaceId>,
    left: &[(FaceId, Length)],
    went: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<(FaceId, Length)>>, OffsetError> {
    let faces = &made.changes.faces;
    let zone = body.resolution().zone().mm();
    let mut lost = Vec::new();
    for &(f, d) in left {
        read(budget, 1, stop)?;
        if kept.of(f).next().is_none()
            && let Some((o, n)) = body.face(f).and_then(|f| scx_local::flat_face(f, zone))
        {
            lost.push((n, o.to_vec().dot(n) + d.mm() * went));
        }
    }
    if !lost.is_empty() && stands_unnamed(body, made, kept, &lost, budget, stop)? {
        return Ok(None);
    }
    let left = share(left, 1.0 - went);
    let by: BTreeMap<FaceId, Length> = left.iter().copied().collect();
    let mut on: BTreeMap<FaceId, Length> = BTreeMap::new();
    for (f, d) in left {
        read(budget, 1, stop)?;
        for g in kept.of(f) {
            read(budget, 1, stop)?;
            if on.insert(g, d).is_some_and(|e| e != d) {
                return Ok(None);
            }
        }
    }
    // A face joined of others goes on only where all of those do.
    for m in &faces.merged {
        read(budget, 1 + m.absorbed.len(), stop)?;
        let mut of = m.absorbed.iter().chain([&m.survivor]);
        if on.contains_key(&m.survivor) && !of.all(|f| by.contains_key(f)) {
            return Ok(None);
        }
    }
    for g in on.keys() {
        let origins = faces.origins(*g).map_or(&[][..], |o| o.as_slice());
        read(budget, 1 + origins.len(), stop)?;
        let goes = |o: &Origin| !matches!(o, Origin::Face(f) if !by.contains_key(f));
        if !origins.iter().all(goes) {
            return Ok(None);
        }
    }
    Ok(Some(on.into_iter().collect()))
}

/// Whether a face of `made` that is none of the faces of `body` lies on one of `planes`, each its
/// outward normal and height along it.
fn stands_unnamed(
    body: &Brep,
    made: &Done<Offset>,
    kept: &KeptIndex<FaceId>,
    planes: &[(Vec3, f64)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let zone = body.resolution().zone().mm();
    let mut named: BTreeSet<FaceId> = BTreeSet::new();
    for f in body.faces() {
        read(budget, 1, stop)?;
        for g in kept.of(f.id()) {
            read(budget, 1, stop)?;
            named.insert(g);
        }
    }
    for f in made.body.faces().filter(|f| !named.contains(&f.id())) {
        read(budget, 1 + planes.len(), stop)?;
        let Some((o, m)) = scx_local::flat_face(f, zone) else {
            continue;
        };
        let on = |&(n, h): &(Vec3, f64)| {
            n.dot(m) > 0.0
                && n.cross(m).length() <= scx_local::TANGENT_ANGLE
                && (o.to_vec().dot(n) - h).abs() <= zone
        };
        if planes.iter().any(on) {
            return Ok(true);
        }
    }
    Ok(false)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use core::f64::consts::TAU;
    use core::sync::atomic::{AtomicU32, AtomicU64, Ordering};

    use scx_bodyq::{BodyqDefect, BodyqError, BodyqRefusal};
    use scx_boolean::BooleanError;
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, PlainCx, Scratch, Settings};
    use scx_local::LocalRefusal;
    use scx_num::frame::Frame;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};

    use super::*;

    /// The section `pts` extruded 11 along z.
    fn prism(pts: &[Point2]) -> Brep {
        let next = pts.iter().cycle().skip(1);
        let sides = pts.iter().zip(next).map(|(&a, &b)| Segment::line(a, b));
        let doc = Document::default();
        let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
        let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(11.0));
        let mut cx = PlainCx::new();
        let made = scx_make::extrude(&region, &Frame::WORLD, span, &mut cx.cx(&doc));
        made.unwrap().body
    }

    /// The step whose riser two moved planes close (`tests/closes_between_moved.rs`), its tread and
    /// its riser.
    fn step_part() -> (Brep, FaceId, FaceId) {
        let pts = [
            (0.0, 0.0),
            (21.0, 0.0),
            (21.0, 5.0),
            (15.0, 5.0),
            (15.0, 8.0),
            (13.0, 9.0),
            (0.0, 9.0),
        ];
        let b = prism(&pts.map(|(x, y)| Point2::new(x, y)));
        let on = |n: Vec3, h: f64| {
            let is = |f: &Face<'_>| {
                let (o, m) = scx_local::flat_face(*f, 1e-6).unwrap();
                (m - n).length() < 1e-9 && (o.to_vec().dot(n) - h).abs() < 1e-9
            };
            b.faces().find(is).unwrap().id()
        };
        let (tread, riser) = (on(Vec3::Y, 5.0), on(Vec3::X, 15.0));
        (b, tread, riser)
    }

    /// Every side of a regular prism moved in to its axis closes with every other at one place: one
    /// group, read once, so that the reading grows as the sides do.
    #[test]
    fn a_prism_closing_on_its_axis_is_read_in_proportion_to_its_sides() {
        let stop = Stop::new();
        let work = [16_u32, 64].map(|n| {
            let at = |k: u32| TAU * f64::from(k) / f64::from(n);
            let ring = (0..n).map(|k| {
                let (s, c) = scx_num::fmath::sin_cos(at(k));
                Point2::new(10.0 * c, 10.0 * s)
            });
            let b = prism(&ring.collect::<Vec<_>>());
            let to_axis = Length::from_mm(-10.0 * scx_num::fmath::cos(0.5 * at(1)));
            let side = |f: &Face<'_>| scx_local::flat_face(*f, 1e-6).unwrap().1.z.abs() < 0.5;
            let asks: Vec<_> = b.faces().filter(side).map(|f| (f.id(), to_axis)).collect();
            let mut budget = Budget::unlimited();
            let made = first(&b, &asks, &mut budget, &stop).unwrap();
            assert_eq!((made.shut.len(), made.whole.len()), (0, asks.len()));
            let short = first(&b, &asks, &mut Budget::new(budget.used() - 1), &stop);
            assert_eq!(short.unwrap_err(), OffsetError::Exhausted);
            budget.used()
        });
        // Four edges a side and two at the ends, and in the group itself and two neighbours, each
        // told from both.
        assert_eq!(work, [16 * 11, 64 * 11]);
        stop.set();
        let (b, tread, riser) = step_part();
        let asks = [tread, riser].map(|f| (f, Length::from_mm(2.4)));
        let stopped = first(&b, &asks, &mut Budget::unlimited(), &stop);
        assert_eq!(stopped.unwrap_err(), OffsetError::Stopped);
    }

    /// Errors that say nothing of the geometry, wrapped as the steps' own operations wrap them.
    fn no_refusals(f: FaceId) -> [OffsetError; 9] {
        let query = |e| OffsetError::Local(LocalError::Defect(LocalDefect::Query(e)));
        [
            OffsetError::Stopped,
            OffsetError::Exhausted,
            OffsetError::Local(LocalError::Stopped),
            OffsetError::Local(LocalError::Boolean(BooleanError::Cancelled)),
            OffsetError::Local(LocalError::Boolean(BooleanError::Exhausted { limit: 7 })),
            OffsetError::Local(LocalError::RailProjectionExhausted(f)),
            OffsetError::Local(LocalError::Defect(LocalDefect::NoBox)),
            query(BodyqError::Cancelled),
            query(BodyqError::Defect(BodyqDefect::Ray)),
        ]
    }

    /// The walk with `fault` in place of the face's deletion, or of the step number `at`.
    fn with_fault(fault: &OffsetError, at: Option<u32>) -> Result<(), OffsetError> {
        let (b, tread, riser) = step_part();
        let asks = [tread, riser].map(|f| (f, Length::from_mm(2.4)));
        let steps = AtomicU32::new(0);
        let by = Makes {
            without: &crate::by_shell::without_lumps,
            deleted: &|b, faces, moved, cx| match at {
                None => Err(fault.clone()),
                Some(_) => crate::passes::deleted(b, faces, moved, cx),
            },
            step: &|b, own, asks, budget, cx| {
                let now = steps.fetch_add(1, Ordering::Relaxed) + 1;
                if at == Some(now) {
                    return Err(fault.clone());
                }
                step(b, own, asks, budget, cx)
            },
        };
        let (doc, mut plain) = (Document::default(), PlainCx::new());
        let mut cx = plain.cx(&doc);
        let mut budget = cx.budget();
        let own = OwnSurfaces::new();
        staged_by(&by, &b, &own, &asks, &mut budget, &mut cx).map(|made| assert!(made.is_some()))
    }

    /// A stop, a spent budget and a defect in the deletion, in the step before it and in the one
    /// after it end the move as they are; a refusal there names the riser that closes.
    #[test]
    fn only_a_refusal_of_the_geometry_is_named_by_the_face_that_closes() {
        let (_, tread, riser) = step_part();
        let sites = [None, Some(1), Some(2)];
        for at in sites {
            for fault in no_refusals(tread) {
                assert_eq!(with_fault(&fault, at), Err(fault), "{at:?}");
            }
            let refused = OffsetError::Local(LocalError::Refused(LocalRefusal::EveryFace));
            let e = with_fault(&refused, at).unwrap_err();
            let OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { cause, .. }) = e
            else {
                panic!("{at:?}: {e:?}")
            };
            let named = GapCause::FaceCloses { face: riser };
            assert_eq!(cause, Some(TopologyCause::Gap(named)), "{at:?}");
        }
        // No third step: the sites above are all there are.
        assert_eq!(with_fault(&OffsetError::Stopped, Some(3)), Ok(()));
    }

    #[test]
    fn a_question_not_answered_keeps_its_stop_budget_and_defect() {
        let (b, tread, riser) = step_part();
        let asks = [tread, riser].map(|f| (f, Length::from_mm(2.4)));
        let mut budget = Budget::unlimited();
        let shut = first(&b, &asks, &mut budget, &Stop::new()).unwrap().shut;
        let shut = shut.first().unwrap();
        let kind = |e| unread(&e, shut).kind();
        assert_eq!(kind(BodyqError::Cancelled), ErrorKind::Cancelled);
        assert_eq!(
            kind(BodyqError::Exhausted { limit: 7 }),
            ErrorKind::Exhausted
        );
        assert_eq!(
            kind(BodyqError::Defect(BodyqDefect::Ray)),
            ErrorKind::Defect
        );
        let refused = unread(&BodyqError::Refused(BodyqRefusal::NotFinite), shut);
        assert_eq!(refused, closes(Some(riser), &[]));
    }

    /// The step, and beside it `n` separate prisms on triangles, their sides moved in by
    /// twice the way to the axis; the step's riser closes later on the same move.
    fn step_and_prisms(n: u32) -> (Brep, Vec<(FaceId, Length)>) {
        let (doc, mut plain) = (Document::default(), PlainCx::new());
        let (mut b, ..) = step_part();
        for k in 0..n {
            // Each side 2 from the axis.
            let at = |i: u32| {
                let (s, c) = scx_num::fmath::sin_cos(TAU * f64::from(i) / 3.0 + 0.1);
                Point2::new(40.0 + 12.0 * f64::from(k) + 4.0 * c, 4.0 * s)
            };
            let one = prism(&[at(0), at(1), at(2)]);
            let both = scx_boolean::BooleanOp::Union;
            b = scx_boolean::boolean(&b, &one, both, &mut plain.cx(&doc))
                .unwrap()
                .body;
        }
        let mut asks = Vec::new();
        for f in b.faces() {
            let (o, m) = scx_local::flat_face(f, 1e-6).unwrap();
            let h = o.to_vec().dot(m);
            let is = |n: Vec3, at: f64| (m - n).length() < 1e-9 && (h - at).abs() < 1e-9;
            let far = f.uses().all(|u| u.start().point().x > 30.0);
            if is(Vec3::Y, 5.0) || is(Vec3::X, 15.0) {
                asks.push((f.id(), Length::from_mm(2.4)));
            } else if far && m.z.abs() < 0.5 {
                asks.push((f.id(), Length::from_mm(-4.0)));
            }
        }
        (b, asks)
    }

    /// Prisms that run down to their axes together, before the riser of a step beside them closes,
    /// go in one edit, and the step comes out as it does alone.
    #[test]
    fn pieces_that_close_together_go_in_one_edit() {
        let made = |n: u32| {
            let (b, asks) = step_and_prisms(n);
            assert_eq!(b.lumps().count(), 1 + n as usize);
            let edits = AtomicU32::new(0);
            let by = Makes {
                without: &|b, gone, budget, cx| {
                    edits.fetch_add(1, Ordering::Relaxed);
                    assert_eq!(gone.len(), n as usize);
                    crate::by_shell::without_lumps(b, gone, budget, cx)
                },
                deleted: &crate::passes::deleted,
                step: &step,
            };
            let (doc, mut plain) = (Document::default(), PlainCx::new());
            let mut cx = plain.cx(&doc);
            let mut budget = cx.budget();
            let own = OwnSurfaces::new();
            let done = staged_by(&by, &b, &own, &asks, &mut budget, &mut cx).unwrap();
            let body = done.unwrap().body;
            let rel = scx_mass::RelAccuracy::new(1e-12).unwrap();
            let (mut s, mut n) = (Scratch::new(), Budget::unlimited());
            let volume = scx_mass::volume(&body, rel, &mut s, &mut n, &Stop::new()).unwrap();
            (edits.into_inner(), body.faces().len(), volume.value)
        };
        let (alone, one, five) = (made(0), made(1), made(5));
        assert_eq!((alone.0, one.0, five.0), (0, 1, 1));
        for m in [one, five] {
            assert_eq!(m.1, alone.1);
            assert!((m.2 - alone.2).abs() < 1e-9 * alone.2);
        }
    }

    /// Taking them out says what it cost: at every smaller limit it is a spent budget, and a stop set
    /// once the edit has begun ends it.
    #[test]
    fn pieces_that_go_are_charged_and_polled() {
        let (b, asks) = step_and_prisms(4);
        let moved: Vec<FaceId> = asks.iter().map(|a| a.0).collect();
        let shut = first(&b, &asks, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert_eq!((shut.shut.len(), shut.whole.len()), (1, 12));
        let doc = Document::default();
        let made = |limit: Option<u64>, stops: bool| {
            let settings = limit.map_or_else(Settings::new, |n| Settings::new().with_budget(n));
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let by = Makes {
                without: &|b, gone, budget, cx| {
                    if stops {
                        cx.stop.set();
                    }
                    crate::by_shell::without_lumps(b, gone, budget, cx)
                },
                deleted: &crate::passes::deleted,
                step: &step,
            };
            let made = emptied(&by, &b, &shut.whole, &moved, &mut cx).map(|d| {
                let report = &d.report;
                report.work
            });
            (made, scratch.unreported())
        };
        let work = made(None, false).0.unwrap();
        // Each face is read three times, once with its edges, and each edge and vertex once.
        let size = b.faces().len() + b.edges().len() + b.vertices().len();
        assert!(work > size as u64, "{work} for {size}");
        assert_eq!(made(Some(work), false), (Ok(work), 0));
        for limit in 0..work {
            let (e, spent) = made(Some(limit), false);
            assert_eq!(e, Err(OffsetError::Exhausted), "{limit} of {work}");
            assert!(spent > limit, "{spent} noted at {limit}");
        }
        assert_eq!(made(None, true).0, Err(OffsetError::Stopped));
    }

    /// Past the prisms the walk reads what their going changed once, on its budget and stop: its work
    /// up to the step after grows no faster than their number, every smaller limit is spent before that
    /// step, and a stop set as they go ends the walk there.
    #[test]
    fn what_goes_on_past_the_pieces_is_read_once_on_the_budget_and_stop() {
        // Its work when the first step after the prisms starts, at which it is stopped, if it does.
        let walk = |(b, asks): &(Brep, Vec<(FaceId, Length)>), limit: u64, stops: bool| {
            let (doc, settings) = (Document::default(), Settings::new());
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let (gone, reached) = (AtomicU32::new(0), AtomicU64::new(0));
            let by = Makes {
                without: &|b, pieces, budget, cx| {
                    let made = crate::by_shell::without_lumps(b, pieces, budget, cx);
                    gone.store(1, Ordering::Relaxed);
                    if stops {
                        cx.stop.set();
                    }
                    made
                },
                deleted: &crate::passes::deleted,
                step: &|_, _, _, budget, _| {
                    assert_eq!(gone.load(Ordering::Relaxed), 1);
                    reached.store(budget.used(), Ordering::Relaxed);
                    Err(OffsetError::Stopped)
                },
            };
            let mut budget = Budget::new(limit);
            let own = OwnSurfaces::new();
            let e = staged_by(&by, b, &own, asks, &mut budget, &mut cx).unwrap_err();
            (e, reached.into_inner(), gone.into_inner() == 1)
        };
        let parts = [1, 4, 16].map(step_and_prisms);
        let to_step = [0, 1, 2].map(|i| walk(&parts[i], u64::MAX, false).1);
        let [one, four, many] = to_step;
        assert!(
            one > 0 && four <= 4 * one && many <= 4 * four,
            "{to_step:?}"
        );
        // From the prisms' going to the step, and before.
        let mut after = 0;
        for limit in 0..four {
            let (e, reached, gone) = walk(&parts[1], limit, false);
            assert_eq!(
                (e, reached),
                (OffsetError::Exhausted, 0),
                "{limit} of {four}"
            );
            after += u32::from(gone);
        }
        // Each of the twenty faces that went is an entry of the changes, read again for the face
        // given, and twelve of them are sides that moved.
        assert!(after >= 20 + 20 + 12, "{after}");
        assert_eq!(
            walk(&parts[1], u64::MAX, true),
            (OffsetError::Stopped, 0, true)
        );
    }
}
