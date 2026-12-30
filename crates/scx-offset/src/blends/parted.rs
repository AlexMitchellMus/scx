// Written for solidcorex. Apache-2.0.
//! Rounds beside a face in pieces (issue 1402).
//!
//! A split parts a face that a round rolls on: three faces or more lie along the round's sides,
//! still on two surfaces. The pieces of one surface are one support ([`supports`]), so the split
//! changes nothing about the round.
//!
//! **What is made.** Such a round stays on the body. Taken off, as other rounds are, it would take the
//! split with it: the heal joins the pieces, or cannot tell which of them closes the gap. Its face
//! goes on the round of its new radius, tangent to both supports where they come to rest
//! ([`rolled`]), every piece of a moved support goes with it, and the edges are met again there
//! ([`put`]). Each face, and each piece of the split, keeps its id.
//!
//! **Which rounds.** One alone between two flat supports, or a torus between flat, cylindrical and
//! conical ones: the section of each support is a line there, so the new centre is where two lines
//! cross. Any other is refused, [`BlendWhy::Supports`]. So are a support in pieces on nets, which are
//! no one record, and faces at one height that no edge joins: the faces beside a slot are two
//! supports, not one.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, Entity, Face, FaceId};
use scx_local::Offsetting;
use scx_num::budget::Budget;
use scx_num::cert::Owed;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_surface::{Cylinder, Surface, Torus, same_surface};

use super::{
    BlendWhy, Offset, OffsetError, PIN_TANGENCY_DEG, Route, feet, nets, normal_at, onward,
    rail_middle, unsupported,
};
use crate::faces::offset_surfaces;
use crate::join::{counted, settled};
use crate::margin::outward_sign;
use crate::thin::outward_plane;

/// A round that stays on the body: its face, a piece of each support, and its radius before and
/// after.
#[derive(Debug, Clone, Copy)]
pub(super) struct Stays {
    pub(super) face: FaceId,
    pub(super) on: [FaceId; 2],
    pub(super) from: Length,
    pub(super) to: Length,
}

/// The body with its rounds in place, and the asks left.
pub(super) type Put = (Done<Offset>, Vec<(FaceId, Length)>);

/// How far `f` is asked to move, 0 where it is not.
pub(super) fn by(asked: &BTreeMap<FaceId, Length>, f: FaceId) -> f64 {
    asked.get(&f).map_or(0.0, |d| d.mm())
}

/// The resolution within which the pieces of a face lie on one surface ([`same_surface`]): an eighth
/// of the body's, 1.25e-6 mm by default. The records may differ in their last digits.
///
/// An edge that comes to rest on one piece is written on the others too, which an exact pcurve
/// takes within half the zone ([`Resolution::approx`]). A quarter of that for each of the most sizes a
/// kind compares, a torus's four, keeps every piece within it. Farther apart the pieces are no one
/// support.
fn alike(body: &Brep) -> Option<Resolution> {
    Resolution::new(Length::from_mm(body.resolution().approx().mm() / 4.0))
}

/// A face and its box, which is read once: at a step for each of its edges and of its net's poles, as it
/// holds them all.
type Boxed<'b> = (Face<'b>, Option<Extent3d>);

/// [`Boxed`], paid for before it is read.
fn boxed<'b>(
    face: Face<'b>,
    balance: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Boxed<'b>, OffsetError> {
    for _ in face.uses() {
        feet::pay((&mut *balance, cx.stop))?;
        cx.scratch.note_charged(1);
    }
    if let Surface::Nurbs(net) = face.surface() {
        let work = onward::poles(net);
        cx.scratch.note_charged(work);
        balance.charge(work).map_err(|_| OffsetError::Exhausted)?;
    }
    Ok((face, face.bounding_box()))
}

/// Whether two faces lie on one surface over either of them, whichever is named first.
fn one_surface((a, over): &Boxed<'_>, (b, under): &Boxed<'_>, res: Option<Resolution>) -> bool {
    let (s, t) = (a.surface(), b.surface());
    s == t
        || over
            .as_ref()
            .zip(under.as_ref())
            .zip(res)
            .is_some_and(|((over, under), res)| {
                same_surface(s, t, over, res) && same_surface(t, s, under, res)
            })
}

/// The numbers of a surface a round may roll on, an order of the pieces that is not their ids'.
fn numbers(s: &Surface) -> [f64; 11] {
    let (frame, sizes) = match s {
        Surface::Plane(p) => (p.frame(), [0.0; 2]),
        Surface::Cylinder(c) => (c.frame(), [c.radius().mm(), 0.0]),
        Surface::Cone(c) => (c.frame(), [c.radius().mm(), c.half_angle()]),
        _ => return [0.0; 11],
    };
    let (o, z, x) = (frame.origin(), frame.z().as_vec(), frame.x().as_vec());
    let [r, h] = sizes;
    [o.x, o.y, o.z, z.x, z.y, z.z, x.x, x.y, x.z, r, h]
}

/// The pieces of the face `f`, itself among them: the faces joined
/// to it by edges of two faces, one after the other, each on the surface of the last
/// ([`one_surface`]) and moved by `asked` as `f` is. `None` where one of them is not on the surface of
/// the [`least`] of them, as where each piece lies a little higher than the last.
///
/// The answer depends neither on the piece asked from nor on the ids: two pieces with the same
/// [`numbers`] lie on one record.
///
/// **Cost.** A step for each use of the pieces' edges and of their neighbours'. A neighbour on another
/// surface is read once, however many edges it shares with the pieces.
fn pieces(
    body: &Brep,
    f: FaceId,
    asked: &BTreeMap<FaceId, Length>,
    balance: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<BTreeSet<FaceId>>, OffsetError> {
    let Some(first) = body.face(f) else {
        return Ok(None);
    };
    let res = alike(body);
    let first = boxed(first, balance, cx)?;
    let mut read: BTreeMap<FaceId, Boxed<'_>> = BTreeMap::from([(f, first)]);
    let mut all = BTreeSet::from([f]);
    let mut todo = vec![first];
    while let Some(piece) = todo.pop() {
        for u in piece.0.uses() {
            feet::pay((&mut *balance, cx.stop))?;
            cx.scratch.note_charged(1);
            let mut fins = u.edge().fins().map(|n| n.face);
            let (Some(a), Some(b), None) = (fins.next(), fins.next(), fins.next()) else {
                continue;
            };
            let other = if a == piece.0.id() { b } else { a };
            if all.contains(&other) || by(asked, other) != by(asked, f) {
                continue;
            }
            let next = match read.get(&other) {
                Some(&known) => known,
                None => {
                    let Some(face) = body.face(other) else {
                        continue;
                    };
                    let new = boxed(face, balance, cx)?;
                    read.insert(other, new);
                    new
                }
            };
            if one_surface(&next, &piece, res) {
                all.insert(other);
                todo.push(next);
            }
        }
    }
    let stands = least(body, all.iter().copied())
        .and_then(|g| read.get(&g))
        .copied();
    let one = |s: Boxed<'_>| {
        all.iter()
            .filter_map(|g| read.get(g))
            .all(|g| one_surface(g, &s, res))
    };
    Ok(stands.is_some_and(one).then_some(all))
}

/// The one of `faces` whose surface has the least [`numbers`].
fn least(body: &Brep, faces: impl Iterator<Item = FaceId>) -> Option<FaceId> {
    faces
        .filter_map(|f| body.face(f).map(|x| (f, numbers(x.surface()))))
        .min_by(|(_, a), (_, b)| a.partial_cmp(b).unwrap_or(Ordering::Equal))
        .map(|(f, _)| f)
}

/// The two supports of a round from the faces `along` its sides, one piece of each; `None` where they
/// are not the pieces of two.
pub(super) fn supports(
    body: &Brep,
    along: &BTreeSet<FaceId>,
    asked: &BTreeMap<FaceId, Length>,
    cx: &mut Cx<'_>,
) -> Result<Option<[FaceId; 2]>, OffsetError> {
    let mut balance = cx.budget();
    let mut left = along.clone();
    let mut on: Vec<FaceId> = Vec::new();
    while let Some(&f) = left.first() {
        if on.len() == 2 {
            return Ok(None);
        }
        let Some(all) = pieces(body, f, asked, &mut balance, cx)? else {
            return Ok(None);
        };
        left.retain(|g| !all.contains(g));
        on.push(least(body, along.intersection(&all).copied()).unwrap_or(f));
    }
    Ok(on.try_into().ok())
}

/// The surface of the round `s` where it comes to rest, its supports moved as `asked` says.
///
/// Its centre stands under a support by its radius on a convex edge, over it by as much in a concave
/// one. It moves by the one step that puts it at the new radius from both supports where they come to
/// rest.
///
/// # Errors
///
/// [`BlendWhy::Supports`] for a support whose section is no line, or two that do not meet at an angle;
/// [`BlendWhy::NoSection`] where a normal is not read; [`BlendWhy::Size`] where there is no such round.
fn rolled(
    body: &Brep,
    s: &Stays,
    asked: &BTreeMap<FaceId, Length>,
    cx: &Cx<'_>,
) -> Result<Surface, OffsetError> {
    let bad = |why| unsupported(s.face, why);
    let face = body.face(s.face).ok_or_else(|| bad(BlendWhy::Supports))?;
    let side = nets::away_from_centre(body, s.face, s.on[0], cx)?;
    // how far the centre is to rise over the support `on`, from where it stands `high` over it now
    let rise = |on: FaceId, high: f64| by(asked, on) - side * s.to.mm() - high;
    let flat = |on: FaceId| body.face(on).and_then(outward_plane);
    if let Surface::Torus(t) = face.surface() {
        let (o, axis) = (t.frame().origin(), t.frame().z().as_vec());
        // each support's normal out from the axis and along it, and the rise over it
        let mut lines = [([0.0; 2], 0.0); 2];
        for (line, &on) in lines.iter_mut().zip(&s.on) {
            *line = if let Some((p, n)) = flat(on) {
                ([0.0, n.dot(axis)], rise(on, (o - p).dot(n)))
            } else {
                let lined = body.face(on).is_some_and(|x| {
                    matches!(x.surface(), Surface::Cylinder(_) | Surface::Cone(_))
                });
                if !lined {
                    return Err(bad(BlendWhy::Supports));
                }
                let (at, _) = rail_middle(body, s.face, on, cx)?;
                let n = normal_at(face, at).ok_or_else(|| bad(BlendWhy::NoSection))?;
                let n = n * outward_sign(face);
                let out = t.point(at) - o;
                let out = out - axis * out.dot(axis);
                (
                    [n.dot(out) / out.length(), n.dot(axis)],
                    rise(on, -side * s.from.mm()),
                )
            };
        }
        let [out, up] = crossing(lines).ok_or_else(|| bad(BlendWhy::Supports))?;
        let major = Length::from_mm(t.major().mm() + out);
        return Frame::new(o + axis * up, axis, t.frame().x().as_vec())
            .and_then(|f| Torus::new(f, major, s.to, t.sense()).ok())
            .map(Surface::Torus)
            .ok_or_else(|| bad(BlendWhy::Size));
    }
    let [Some((p1, n1)), Some((p2, n2))] = s.on.map(flat) else {
        return Err(bad(BlendWhy::Supports));
    };
    let along = n1.cross(n2);
    let (o, z, x, sense) = if let Surface::Cylinder(c) = face.surface() {
        let f = c.frame();
        (f.origin(), f.z().as_vec(), f.x().as_vec(), c.sense())
    } else {
        // a net: its axis at the middle of a rail, and its natural normal kept
        let (at, _) = rail_middle(body, s.face, s.on[0], cx)?;
        let sense = if side * outward_sign(face) > 0.0 {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        let o = face.surface().point(at) - n1 * (side * s.from.mm());
        (o, along, n1, sense)
    };
    let across = along.cross(n1) * (1.0 / along.length());
    let lines = [
        ([1.0, 0.0], rise(s.on[0], (o - p1).dot(n1))),
        (
            [n1.dot(n2), across.dot(n2)],
            rise(s.on[1], (o - p2).dot(n2)),
        ),
    ];
    let [out, up] = crossing(lines).ok_or_else(|| bad(BlendWhy::Supports))?;
    Frame::new(o + n1 * out + across * up, z, x)
        .and_then(|f| Cylinder::new(f, s.to, sense).ok())
        .map(Surface::Cylinder)
        .ok_or_else(|| bad(BlendWhy::Size))
}

/// Where two lines cross, each by its unit normal and its height along it; `None` for lines less than
/// the pin's 2 degree tangency from parallel, as two supports are that no round lies between.
fn crossing([([a1, b1], h1), ([a2, b2], h2)]: [([f64; 2], f64); 2]) -> Option<[f64; 2]> {
    let det = a1 * b2 - a2 * b1;
    let apart = det.abs() > fmath::sin(PIN_TANGENCY_DEG.to_radians());
    apart.then(|| [(h1 * b2 - h2 * b1) / det, (a1 * h2 - a2 * h1) / det])
}

/// The route of the round `f`, picked, to the radius `to`. One that closes up comes off, which joins
/// the pieces beside it.
///
/// # Errors
///
/// [`BlendWhy::Supports`] where it closes up and the pieces are asked too.
pub(super) fn route(
    f: FaceId,
    on: [FaceId; 2],
    to: Option<Length>,
    asked: &BTreeMap<FaceId, Length>,
) -> Result<Route, OffsetError> {
    match to {
        Some(to) => Ok(Route::Stays(to)),
        None if on.iter().any(|&s| by(asked, s) != 0.0) => Err(unsupported(f, BlendWhy::Supports)),
        None => Ok(Route::Exact(None)),
    }
}

/// `body` with the rounds `stays` where they come to rest and the pieces of their supports moved as
/// `asks` says, and the asks this leaves.
///
/// # Errors
///
/// Those of [`rolled`], and of the replacement: it names the faces where a piece no longer ends on its
/// round, as where a split ran into the corner the round's rail ends in.
pub(super) fn put(
    body: &Brep,
    stays: &[Stays],
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Put, OffsetError> {
    cx.own_budget(|budget, cx| {
        let Some(still) = as_cylinders(body, stays, budget, cx)? else {
            return put_on(body, stays, asks, budget, cx);
        };
        let (done, left) = put_on(&still.body, stays, asks, budget, cx)?;
        Ok((settled(still.then(done), budget)?, left))
    })
}

/// `body` with the rounds of `stays` stored as nets on their cylinders, where they are; `None` where
/// none is a net.
///
/// The replacement turns a new surface to face as the old one did. For two of one kind their senses
/// tell it. For a net and a cylinder it is read at the foot of an old corner, which lies on the far
/// side of the new round where the round is carried about its radius or more: a lid raised by 3 over a
/// round of 3 took the other three quarters of the circle away, 26391.770 for 27522.743, clean. In its
/// own place the foot is the corner itself.
///
/// perf: a replacement of its own for each move with such a round.
fn as_cylinders(
    body: &Brep,
    stays: &[Stays],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let mut with: Vec<(FaceId, Surface)> = Vec::new();
    for s in stays {
        let net = |f: Face<'_>| matches!(f.surface(), Surface::Nurbs(_));
        if body.face(s.face).is_some_and(net) {
            // read as a round at samples ([`super::rebuild`])
            cx.scratch.owe(Owed::FilletRibs, Some(Entity::Face(s.face)));
            let here = Stays { to: s.from, ..*s };
            with.push((s.face, rolled(body, &here, &BTreeMap::new(), cx)?));
        }
    }
    if with.is_empty() {
        return Ok(None);
    }
    let known = (
        BTreeMap::new(),
        Vec::new(),
        BTreeMap::new(),
        BTreeMap::new(),
    );
    let done = counted(
        budget,
        cx,
        |cx| {
            let (given, faces) = ((BTreeMap::new(), BTreeMap::new()), Offsetting::Faces);
            scx_local::replace_faces_opened(body, &with, given, known, BTreeMap::new(), faces, cx)
        },
        |d| Some(&d.report),
    )?
    .map_err(|e| crate::join::replaced(body, &[], e, budget))?;
    Ok(Some(done.kind()))
}

/// [`put`], no round of which is stored as a net, all its work on `budget`.
fn put_on(
    body: &Brep,
    stays: &[Stays],
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Put, OffsetError> {
    let asked: BTreeMap<FaceId, Length> = asks.iter().copied().collect();
    let mut with: Vec<(FaceId, Surface)> = Vec::new();
    let mut moved: BTreeMap<FaceId, Length> = BTreeMap::new();
    for s in stays {
        with.push((s.face, rolled(body, s, &asked, cx)?));
        for &on in s.on.iter().filter(|&&f| by(&asked, f) != 0.0) {
            let d = Length::from_mm(by(&asked, on));
            let all = pieces(body, on, &asked, budget, cx)?
                .ok_or_else(|| unsupported(s.face, BlendWhy::Supports))?;
            moved.extend(all.into_iter().map(|f| (f, d)));
        }
    }
    let supports: Vec<(FaceId, Length)> = moved.into_iter().collect();
    let aim = body.resolution().xsect().mm();
    let made =
        offset_surfaces(body, &supports, aim, budget, cx.stop).map_err(OffsetError::Faces)?;
    let alongs: BTreeMap<FaceId, f64> = made.iter().map(|m| (m.face, m.along.mm())).collect();
    with.extend(made.into_iter().map(|m| (m.face, m.offset.surface)));
    let new: BTreeMap<FaceId, &Surface> = with.iter().map(|(f, s)| (*f, s)).collect();
    // the edges and corners inside a moved support, which no two surfaces cross in
    let (given, records) = crate::smooth::moved_edges(
        body,
        &alongs,
        (&new, &BTreeMap::new()),
        cx.settings.proofs,
        budget,
        cx.stop,
    );
    let images = crate::smooth::vertex_images(body, &alongs);
    let known = (BTreeMap::new(), Vec::new(), BTreeMap::new(), alongs);
    let done = counted(
        budget,
        cx,
        |cx| {
            let faces = Offsetting::Faces;
            scx_local::replace_faces_opened(body, &with, (given, records), known, images, faces, cx)
        },
        |d| Some(&d.report),
    )?
    .map_err(|e| crate::join::replaced(body, &supports, e, budget))?;
    let left = asks
        .iter()
        .copied()
        .filter(|(f, _)| !new.contains_key(f))
        .collect();
    Ok((settled(done.kind(), budget)?, left))
}
