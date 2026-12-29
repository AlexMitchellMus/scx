// Written for solidcorex. Apache-2.0.
//! Whole rims that touch on a wall stored as a net, rounded together while geometry promotion is
//! off (rows `PF6404` and `PF6194`, issue 1086).
//!
//! Where two rim circles of a ball touch, their rounds meet in a sharp line (decision D97), and no
//! ball is rolled between the two faces they bound ([`crate::touching_faces`]). On a ball and
//! planes, or nets read as them, [`crate::crease::rings`] turns each round about its circle's axis.
//! With promotion off a net is read as neither, so [`crate::crease::rims_touch`] doesn't see the
//! touch: the vertex was taken for two flat faces that only touch, and refused.
//!
//! **What is read** ([`touch_at`]). The rims' edges are stored as circles whether or not the faces
//! are nets, and a net's normal at a point is its own. A vertex is such a touch where exactly
//! four edge ends meet, all of them asked for a round of one radius:
//!
//! - they are two circles' arcs, two ends of each; each circle bounds a face of its own there, and
//!   the faces on the other side of the arcs have one normal at the vertex: one smooth wall;
//! - the circles are of one radius, and each lies on the body's side of the other's face, as
//!   [`crate::crease::rims_touch`] asks of the planes.
//!
//! What surface the wall or a face is, is not asked. That the rounds meet as D97 has it is proved
//! where the line is made ([`crate::crease_sheet::rims_trim`]).
//!
//! **What is built** ([`first`]). Every asked edge has to be an arc of a rim that touches another
//! so, asked whole. All their rounds are one sheet, sewn into the body at once.
//!
//! **Refused**, at the vertex of the touch ([`RollWhy::TouchUncut`]): circles of two radii, a rim
//! asked in part, other edges asked with the rims, a corner the caller asks to be set back or
//! rolled ([`CornerChoice`]) where the rounds meet in the line alone, and rounds the sheet is not
//! made of or that do not fit the body. The ball is never rolled over the touch in their place.

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use std::collections::{BTreeMap, BTreeSet};

use crate::chain;
use crate::corner::{BlendOptions, CornerChoice};
use crate::crease_sheet::{Arc1, Rim, Touch, Uncut, rims_trim};
use crate::crease_trim::{Creased, Cut};
use crate::insert::reported;
use crate::plan::Overflow;
use crate::touching_faces::{End, TANGENT, angle};
use crate::{BlendAsk, Blended, InsertError, PlanError, RollWhy, Size};

/// A circle at a touch: its centre and radius, and the ends of its arcs there.
struct Circle {
    centre: Point3,
    radius: f64,
    ends: Vec<End>,
}

/// One of the two circles that touch at a vertex, and the face it bounds alone.
#[derive(Debug, Clone, Copy)]
struct Side {
    centre: Point3,
    radius: f64,
    face: FaceId,
    /// An arc of the circle at the touch.
    edge: EdgeId,
}

/// Two rims that touch on a smooth wall ([`touch_at`]).
#[derive(Debug, Clone, Copy)]
struct Touching {
    vertex: VertexId,
    at: Point3,
    sides: [Side; 2],
}

/// The edges asked, each with its ask and its radius.
type Asked = BTreeMap<EdgeId, (usize, f64)>;

/// The edges asked; `None` where an ask is not a circular round of one radius.
///
/// # Errors
///
/// A spent budget or a stop.
fn picked(asks: &[BlendAsk], budget: &mut Budget, stop: &Stop) -> Result<Option<Asked>, PlanError> {
    let mut out = Asked::new();
    for (k, a) in asks.iter().enumerate() {
        stop.check().map_err(|_| PlanError::Stopped)?;
        budget.charge(1).map_err(PlanError::Exhausted)?;
        let (Size::Radius(r), Section::Circle) = (&a.size, a.section) else {
            return Ok(None);
        };
        for &e in &a.edges {
            stop.check().map_err(|_| PlanError::Stopped)?;
            budget.charge(1).map_err(PlanError::Exhausted)?;
            out.entry(e).or_insert_with(|| (k, r.mm()));
        }
    }
    Ok(Some(out))
}

/// The four edge ends at `v`; `None` at a vertex of any other number, no more than a fifth read.
fn four_ends(body: &Brep, v: VertexId, budget: &mut Budget) -> Result<Option<[End; 4]>, PlanError> {
    let mut out = Vec::with_capacity(4);
    for e in body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges) {
        budget.charge(1).map_err(PlanError::Exhausted)?;
        for (at, start) in [(e.start(), true), (e.end(), false)] {
            if at.id() == v {
                out.push(End {
                    edge: e.id(),
                    start,
                });
            }
        }
        if out.len() > 4 {
            return Ok(None);
        }
    }
    Ok(out.try_into().ok())
}

/// The two rims that touch at `v` on a smooth wall, at least one face there a net (module docs).
/// The normals are read only at a vertex of four ends of circles.
///
/// # Errors
///
/// A spent budget or a stop.
fn touch_at(
    body: &Brep,
    v: VertexId,
    asked: &Asked,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Touching>, PlanError> {
    let tol = body.resolution().approx().mm();
    let Some(ends) = four_ends(body, v, budget)? else {
        return Ok(None);
    };
    let Some(at) = body.vertex(v).map(scx_brep::Vertex::point) else {
        return Ok(None);
    };
    let mut size = None;
    let mut circles: Vec<Circle> = Vec::with_capacity(2);
    for &end in &ends {
        let Some(&(_, r)) = asked.get(&end.edge) else {
            return Ok(None);
        };
        let Some(c) = circle_of(body, end.edge) else {
            return Ok(None);
        };
        if *size.get_or_insert(r) != r {
            return Ok(None);
        }
        match (circles.iter_mut()).find(|x| x.centre.distance(c.0) <= tol) {
            Some(x) => x.ends.push(end),
            None => circles.push(Circle {
                centre: c.0,
                radius: c.1,
                ends: vec![end],
            }),
        }
    }
    let [a, b] = circles.as_slice() else {
        return Ok(None);
    };
    // before any normal is read: a body of no nets is not this module's
    let net = (ends.iter().filter_map(|x| body.edge(x.edge)))
        .flat_map(scx_brep::Edge::fins)
        .filter_map(|f| body.face(f.face))
        .any(|f| matches!(f.surface(), Surface::Nurbs(_)));
    if !net {
        return Ok(None);
    }
    // each end's faces with their outward normals at the vertex
    let mut read: [Vec<[(FaceId, Vec3); 2]>; 2] = [Vec::new(), Vec::new()];
    for (c, out) in [a, b].into_iter().zip(&mut read) {
        for &end in &c.ends {
            let Some(faces) = normals(body, end, budget, stop)? else {
                return Ok(None);
            };
            out.push(faces);
        }
    }
    let [Some((fa, na, wa)), Some((fb, nb, wb))] =
        [(&read[0], &read[1]), (&read[1], &read[0])].map(|(own, other)| own_face(own, other))
    else {
        return Ok(None);
    };
    let walls = || wa.iter().chain(&wb);
    let smooth = walls().all(|w| walls().all(|x| angle(w.1, x.1) <= TANGENT));
    let inside = |c: Point3, n: Vec3| (c - at).dot(n) < -tol;
    if !(smooth && inside(a.centre, nb) && inside(b.centre, na)) {
        return Ok(None);
    }
    let side = |c: &Circle, face| {
        Some(Side {
            centre: c.centre,
            radius: c.radius,
            face,
            edge: c.ends.first()?.edge,
        })
    };
    let sides = side(a, fa).zip(side(b, fb));
    Ok(sides.map(|(a, b)| Touching {
        vertex: v,
        at,
        sides: [a, b],
    }))
}

/// The centre and radius of the circle `e` is an arc of; `None` for another edge.
fn circle_of(body: &Brep, e: EdgeId) -> Option<(Point3, f64)> {
    match body.edge(e)?.shape() {
        EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        } => Some((c.frame().origin(), c.radius().mm())),
        _ => None,
    }
}

/// The two faces of `end`'s edge with their outward normals at the vertex; `None` where they are
/// not read.
fn normals(
    body: &Brep,
    end: End,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[(FaceId, Vec3); 2]>, PlanError> {
    let Some(EdgeShape::Curve { interval, .. }) = body.edge(end.edge).map(scx_brep::Edge::shape)
    else {
        return Ok(None);
    };
    let t = if end.start {
        interval.min()
    } else {
        interval.max()
    };
    let r = match chain::read(body, end.edge, t, budget, stop) {
        Ok(r) => r,
        Err(crate::TraceError::Exhausted(x)) => return Err(PlanError::Exhausted(x)),
        Err(crate::TraceError::Stopped) => return Err(PlanError::Stopped),
        Err(_) => return Ok(None),
    };
    let [f, g] = r.faces;
    let out = |f, n| chain::outward(body, f, n).map(|n| (f, n));
    Ok(out(f, r.n[0]).zip(out(g, r.n[1])).map(|(a, b)| [a, b]))
}

/// The one face both ends `own` of a circle have and no end `other` of the second circle has, with
/// its normal, and the faces across the arcs from it.
#[allow(clippy::type_complexity)]
fn own_face(
    own: &[[(FaceId, Vec3); 2]],
    other: &[[(FaceId, Vec3); 2]],
) -> Option<(FaceId, Vec3, [(FaceId, Vec3); 2])> {
    let &[p, q] = own else {
        return None;
    };
    let mut both = p.iter().filter(|(f, _)| {
        q.iter().any(|(g, _)| f == g) && !other.iter().flatten().any(|(g, _)| f == g)
    });
    let (Some(&(face, out)), None) = (both.next(), both.next()) else {
        return None;
    };
    let across = |x: [(FaceId, Vec3); 2]| x.into_iter().find(|(f, _)| *f != face);
    Some((face, out, [across(p)?, across(q)?]))
}

/// The rim of `side`'s face through the touch, whole: each edge of that loop an asked arc of the
/// one circle, all of one radius, in one ask or in several. `None` for any other loop.
///
/// # Errors
///
/// A spent budget or a stop.
fn rim_of(
    body: &Brep,
    side: &Side,
    asked: &Asked,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Rim>, PlanError> {
    let tol = body.resolution().approx().mm();
    let mut found = None;
    'loops: for l in (body.face(side.face).into_iter()).flat_map(scx_brep::Face::loops) {
        stop.check().map_err(|_| PlanError::Stopped)?;
        for u in l.uses() {
            budget.charge(1).map_err(PlanError::Exhausted)?;
            if u.edge().id() == side.edge {
                found = Some(l);
                break 'loops;
            }
        }
    }
    let mut size = None;
    let mut arcs = Vec::new();
    for u in found.into_iter().flat_map(scx_brep::Loop::uses) {
        budget.charge(1).map_err(PlanError::Exhausted)?;
        let edge = u.edge().id();
        let (Some((centre, radius)), Some(&(ask, r))) = (circle_of(body, edge), asked.get(&edge))
        else {
            return Ok(None);
        };
        let same = centre.distance(side.centre) <= tol && (radius - side.radius).abs() <= tol;
        if !same || *size.get_or_insert(r) != r {
            return Ok(None);
        }
        let forward = u.record().sense == Sense::Forward;
        arcs.push(Arc1 { edge, ask, forward });
    }
    Ok((!arcs.is_empty()).then_some(Rim { arcs }))
}

/// The rims to build, and where they touch.
struct Planned {
    rims: Vec<Rim>,
    touches: Vec<Touch>,
}

/// The rims of `found` with the plane each two meet in; the touch that is not built where there
/// is one (module docs, "Refused").
///
/// # Errors
///
/// A spent budget or a stop.
fn planned(
    body: &Brep,
    found: &[Touching],
    asked: &Asked,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<Planned, VertexId>, PlanError> {
    let tol = body.resolution().approx().mm();
    let mut rims: Vec<Rim> = Vec::new();
    let mut rim_of_edge: BTreeMap<EdgeId, usize> = BTreeMap::new();
    let mut touches = Vec::with_capacity(found.len());
    for t in found {
        let [a, b] = &t.sides;
        if (a.radius - b.radius).abs() > tol {
            return Ok(Err(t.vertex));
        }
        let mut at = [0; 2];
        for (side, k) in t.sides.iter().zip(&mut at) {
            *k = if let Some(&k) = rim_of_edge.get(&side.edge) {
                k
            } else {
                let Some(rim) = rim_of(body, side, asked, budget, stop)? else {
                    return Ok(Err(t.vertex));
                };
                rim_of_edge.extend(rim.arcs.iter().map(|x| (x.edge, rims.len())));
                rims.push(rim);
                rims.len() - 1
            };
        }
        let Some(normal) = (a.centre - b.centre).normalized() else {
            return Ok(Err(t.vertex));
        };
        touches.push(Touch {
            rims: at,
            plane: Cut {
                at: t.at,
                normal: normal.into(),
            },
        });
    }
    let Some(first) = found.first() else {
        return Ok(Ok(Planned { rims, touches }));
    };
    // every edge asked is an arc of one of them, and where more edges than a rim's own two meet on
    // it, it touches another there
    if asked.len() != rim_of_edge.len() {
        return Ok(Err(first.vertex));
    }
    let mut met: BTreeSet<VertexId> = found.iter().map(|t| t.vertex).collect();
    for &e in rim_of_edge.keys() {
        stop.check().map_err(|_| PlanError::Stopped)?;
        for v in body.edge(e).into_iter().flat_map(scx_brep::Edge::ends) {
            if !met.insert(v) {
                continue;
            }
            let mut ends = 0_usize;
            for x in body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges) {
                budget.charge(1).map_err(PlanError::Exhausted)?;
                if asked.contains_key(&x.id()) {
                    ends += x.ends().iter().filter(|at| **at == v).count();
                }
            }
            if ends != 2 {
                return Ok(Err(first.vertex));
            }
        }
    }
    Ok(Ok(Planned { rims, touches }))
}

/// `asks` with the rounds of rims that touch on a net wall meeting in a sharp line at each touch,
/// while geometry promotion is off (module docs). `None`, nothing built, where no two of them
/// touch so, promotion is on, a setback is asked or a turn may be swept.
///
/// # Errors
///
/// [`RollWhy::TouchUncut`] at a touch whose rounds are not made to meet, or are asked to meet
/// another way; the refusal of an arc's own round; a spent budget or a stop.
pub(crate) fn first(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    if cx.promotes() || !opts.setbacks.is_empty() || opts.any_swept() {
        return Ok(None);
    }
    let mut budget = cx.budget();
    let before = cx.scratch.charged();
    let made = built(body, asks, opts, &mut budget, cx);
    // the splits and the stitch are noted as they are done; the rest here, built or not
    let noted = cx.scratch.charged().saturating_sub(before);
    cx.scratch.note_charged(budget.used().saturating_sub(noted));
    let Some((body, changes, made, corners)) = made? else {
        return Ok(None);
    };
    let report = reported(&body, budget.used());
    Ok(Some(Blended::new(
        Done::new(body, changes, report),
        made,
        corners,
    )))
}

/// [`first`] on `budget`.
fn built(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Creased>, InsertError> {
    let found = searched(body, asks, budget, cx.stop).map_err(InsertError::Plan)?;
    let Some((asked, found)) = found else {
        return Ok(None);
    };
    let Some(any) = found.first().map(|t| t.vertex) else {
        return Ok(None);
    };
    let uncut = |vertex| InsertError::Unrolled {
        overflow: Box::new(Overflow::Touches { chain: 0, vertex }),
        why: RollWhy::TouchUncut { vertex },
    };
    // the line is what [`CornerChoice::Auto`] makes of a touch: no other corner is made there
    let styled = |t: &&Touching| opts.corner_style(t.vertex) != CornerChoice::Auto;
    if let Some(t) = found.iter().find(styled) {
        return Err(uncut(t.vertex));
    }
    let Planned { rims, touches } = planned(body, &found, &asked, budget, cx.stop)
        .map_err(InsertError::Plan)?
        .map_err(uncut)?;
    let reads = opts.reads(cx.settings.proofs);
    let made = rims_trim(body, asks, (&rims, &touches), reads, budget, cx)?;
    made.map(Some).map_err(|Uncut(at)| {
        let at = at.and_then(|k| found.get(k));
        uncut(at.map_or(any, |t| t.vertex))
    })
}

/// The edges asked and every touch at an end of one, in the edges' order; `None` where an ask is
/// not a circular round of one radius.
// perf: runs ahead of every blend with promotion off; a unit an edge asked, and one for each edge
// at an end of it, no more than five a vertex
fn searched(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Asked, Vec<Touching>)>, PlanError> {
    let Some(asked) = picked(asks, budget, stop)? else {
        return Ok(None);
    };
    let mut seen: BTreeSet<VertexId> = BTreeSet::new();
    let mut found = Vec::new();
    for &e in asked.keys() {
        stop.check().map_err(|_| PlanError::Stopped)?;
        for v in body.edge(e).into_iter().flat_map(scx_brep::Edge::ends) {
            if seen.insert(v) {
                found.extend(touch_at(body, v, &asked, budget, stop)?);
            }
        }
    }
    Ok(Some((asked, found)))
}

#[cfg(test)]
mod tests;
