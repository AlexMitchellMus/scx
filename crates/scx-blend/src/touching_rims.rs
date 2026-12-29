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

use crate::chain;
use crate::corner::{BlendOptions, CornerChoice};
use crate::crease_sheet::{Arc1, Rim, Touch, Uncut, rims_trim};
use crate::crease_trim::{Creased, Cut};
use crate::insert::reported;
use crate::plan::Overflow;
use crate::touching_faces::{End, TANGENT, angle, ends_at};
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
}

/// Two rims that touch on a smooth wall ([`touch_at`]).
#[derive(Debug, Clone, Copy)]
struct Touching {
    vertex: VertexId,
    at: Point3,
    sides: [Side; 2],
}

/// The edges asked, each with its ask and its radius; `None` where an ask is not a circular round
/// of one radius.
fn picked(asks: &[BlendAsk]) -> Option<Vec<(EdgeId, usize, f64)>> {
    let mut out = Vec::new();
    for (k, a) in asks.iter().enumerate() {
        let (Size::Radius(r), Section::Circle) = (&a.size, a.section) else {
            return None;
        };
        out.extend(a.edges.iter().map(|&e| (e, k, r.mm())));
    }
    Some(out)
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
    asked: &[(EdgeId, usize, f64)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Touching>, PlanError> {
    let tol = body.resolution().approx().mm();
    let ends = ends_at(body, v);
    let Some(at) = body.vertex(v).map(scx_brep::Vertex::point) else {
        return Ok(None);
    };
    if ends.len() != 4 {
        return Ok(None);
    }
    let mut size = None;
    let mut circles: Vec<Circle> = Vec::with_capacity(2);
    for &end in &ends {
        let Some(&(_, _, r)) = asked.iter().find(|a| a.0 == end.edge) else {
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
    let net = (walls().map(|w| w.0).chain([fa, fb])).any(|f| {
        matches!(
            body.face(f).map(scx_brep::Face::surface),
            Some(Surface::Nurbs(_))
        )
    });
    let smooth = walls().all(|w| walls().all(|x| angle(w.1, x.1) <= TANGENT));
    let inside = |c: Point3, n: Vec3| (c - at).dot(n) < -tol;
    if !(net && smooth && inside(a.centre, nb) && inside(b.centre, na)) {
        return Ok(None);
    }
    let side = |c: &Circle, face| Side {
        centre: c.centre,
        radius: c.radius,
        face,
    };
    Ok(Some(Touching {
        vertex: v,
        at,
        sides: [side(a, fa), side(b, fb)],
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

/// The rim of `side`'s face through `v`, whole: each edge of that loop an asked arc of the one
/// circle, all of one radius, in one ask or in several. `None` for any other loop.
fn rim_of(body: &Brep, side: &Side, v: VertexId, asked: &[(EdgeId, usize, f64)]) -> Option<Rim> {
    let tol = body.resolution().approx().mm();
    let face = body.face(side.face)?;
    let found = face
        .loops()
        .find(|l| l.uses().any(|u| u.edge().ends().contains(&v)))?;
    let mut size = None;
    let mut arcs = Vec::new();
    for u in found.uses() {
        let edge = u.edge().id();
        let (centre, radius) = circle_of(body, edge)?;
        let &(_, ask, r) = asked.iter().find(|a| a.0 == edge)?;
        let same = centre.distance(side.centre) <= tol && (radius - side.radius).abs() <= tol;
        if !same || *size.get_or_insert(r) != r {
            return None;
        }
        let forward = u.record().sense == Sense::Forward;
        arcs.push(Arc1 { edge, ask, forward });
    }
    Some(Rim { arcs })
}

/// The rims to build, and where they touch.
struct Planned {
    rims: Vec<Rim>,
    touches: Vec<Touch>,
}

/// The rims of `found` with the plane each two meet in; the touch that is not built where there
/// is one (module docs, "Refused").
fn planned(
    body: &Brep,
    found: &[Touching],
    asked: &[(EdgeId, usize, f64)],
) -> Result<Planned, VertexId> {
    let tol = body.resolution().approx().mm();
    let mut rims: Vec<Rim> = Vec::new();
    let mut touches = Vec::with_capacity(found.len());
    for t in found {
        let refused = || t.vertex;
        let [a, b] = &t.sides;
        if (a.radius - b.radius).abs() > tol {
            return Err(t.vertex);
        }
        let mut place = |side: &Side| {
            let rim = rim_of(body, side, t.vertex, asked)?;
            let first = rim.arcs.first()?.edge;
            let has = |r: &Rim| r.arcs.iter().any(|x| x.edge == first);
            Some(rims.iter().position(has).unwrap_or_else(|| {
                rims.push(rim);
                rims.len() - 1
            }))
        };
        let (i, j) = (place(a).ok_or_else(refused)?, place(b).ok_or_else(refused)?);
        let normal = (a.centre - b.centre).normalized().ok_or_else(refused)?;
        touches.push(Touch {
            rims: [i, j],
            plane: Cut {
                at: t.at,
                normal: normal.into(),
            },
        });
    }
    // every edge asked is an arc of one of them, and where more edges than a rim's own two meet on
    // it, it touches another there
    let of_a_rim = |e: EdgeId| rims.iter().any(|r| r.arcs.iter().any(|a| a.edge == e));
    let ends = (rims.iter().flat_map(|r| &r.arcs))
        .filter_map(|a| body.edge(a.edge))
        .flat_map(scx_brep::Edge::ends);
    let met = |v: VertexId| {
        let picked = |e: &End| asked.iter().any(|a| a.0 == e.edge);
        ends_at(body, v).iter().filter(|e| picked(e)).count() == 2
            || found.iter().any(|t| t.vertex == v)
    };
    let whole = asked.iter().all(|a| of_a_rim(a.0)) && ends.into_iter().all(met);
    match found.first() {
        Some(t) if !whole => Err(t.vertex),
        _ => Ok(Planned { rims, touches }),
    }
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
    let Some(asked) = picked(asks) else {
        return Ok(None);
    };
    let mut budget = cx.budget();
    let before = cx.scratch.charged();
    let made = built(body, asks, opts, &asked, &mut budget, cx);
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

/// [`first`] on `budget`, for the edges `asked`.
fn built(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    asked: &[(EdgeId, usize, f64)],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Creased>, InsertError> {
    let found = touches(body, asked, budget, cx.stop).map_err(InsertError::Plan)?;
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
    let Planned { rims, touches } = planned(body, &found, asked).map_err(uncut)?;
    let reads = opts.reads(cx.settings.proofs);
    let made = rims_trim(body, asks, (&rims, &touches), reads, budget, cx)?;
    made.map(Some).map_err(|Uncut(at)| {
        let at = at.and_then(|k| found.get(k));
        uncut(at.map_or(any, |t| t.vertex))
    })
}

/// Every touch at an end of an `asked` edge, in the order they are reached.
fn touches(
    body: &Brep,
    asked: &[(EdgeId, usize, f64)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Touching>, PlanError> {
    let mut seen: Vec<VertexId> = Vec::new();
    let mut found = Vec::new();
    for &(e, _, _) in asked {
        stop.check().map_err(|_| PlanError::Stopped)?;
        for v in body.edge(e).into_iter().flat_map(scx_brep::Edge::ends) {
            if !seen.contains(&v) {
                seen.push(v);
                found.extend(touch_at(body, v, asked, budget, stop)?);
            }
        }
    }
    Ok(found)
}

#[cfg(test)]
mod tests;
