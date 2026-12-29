// Written for solidcorex. Apache-2.0.

//! Row `PF11822`: an end whose opening widens before the wall beside the edge ends.
//!
//! A hole open at a block's side has its mouth countersunk, and a plate lies on the block. The
//! hole's upright edges end on the countersink, below the plate. A blend no wider than the mouth
//! ends there whole. A wider one passes beside the mouth: its rail runs on up the block's side as
//! far as that side goes, to the plate's underside. The end face carried on (the countersink's
//! cone, a chamfered mouth's plane) meets that rail only farther up, inside the plate, so a
//! region ended on it alone cuts a notch in the plate.
//!
//! **What ends the blend there.** The face the rail leaves its support through: past it the wall
//! that is blended is no more. [`over_end`] finds it on the support's own boundary, followed from
//! the edge's end to the first side that reaches the rail. The region is kept before that face's
//! plane as well as before the end face carried on, so what lies past it stays as it was, and the
//! blend below is the one the part has with nothing on it.
//!
//! It does so only where that face looks back at the end, across a concave side of the support
//! (the plate's underside, the plate standing out past the wall), and where the edge does not run
//! up against a wall at its end (a window's edge under its filled corner). A face that looks away
//! ends nothing: material past its plane may well be the blend's to take.
//!
//! **Not taken**: a turned round, a side that is no plane, and a wall that goes on beside the
//! opening past the plate (flush with it), where no face ends the rail.
//!
//! [`past_support`] asks the same of an edge between supports of any kind, for a blend written
//! as a solid of its own ([`crate::cone_wall`]).
//!
//! The pin's `end_under_a_ceiling` reads the first of the two, and cuts its sheet on that plane
//! alone. Both are kept here: where the opening narrows again before the plate, the end face
//! still ends the blend.

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_num::budget::Budget;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{Check, Continued, Cut, FillWall, Round, at_end, end_hull};
use crate::flat::Flats;
use crate::outline::DIR_TOL;
use crate::own_plane::{OwnPlane, of_net};
use crate::plan::{Character, character};
use crate::{Bend, InsertError, PlanError, RollWhy};

/// The planes that end the straight round `r` past its end `v`, besides its cut there: one, or
/// none where the cut ends the region first or no plane does (module docs). Refused where the two
/// supports end on different planes.
#[allow(clippy::too_many_arguments)] // the end, and what reads it
pub(super) fn over_end(
    body: &Brep,
    r: &Round,
    v: VertexId,
    cut: &Cut,
    flats: &mut Flats,
    tol: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Check<Option<FillWall>>, InsertError> {
    let Some(at) = body.vertex(v).map(scx_brep::Vertex::point) else {
        return Ok(Ok(None));
    };
    if r.turned.is_some() || cut.touches {
        return Ok(Ok(None));
    }
    let (d, feet, _) = at_end(r, v);
    let hull = end_hull(r, v).map_or([Vec3::new(0.0, 0.0, 0.0), feet[0], feet[1], feet[1]], |h| {
        h.1
    });
    let mut found: Option<(Vec3, f64, FaceId)> = None;
    for (face, foot) in r.faces.into_iter().zip(feet) {
        let Some(side) = side_reached(body, (face, r.edge, v), (at, d), foot.length(), budget, cx)?
        else {
            continue;
        };
        let Some(p) = flats.plane(body, side, r.chain, budget, cx)? else {
            continue;
        };
        let Some(n) = crate::runout::outward_of(body, side, &p) else {
            continue;
        };
        // away from the end, and how far past it along the edge
        let up = if n.dot(d) > 0.0 { -n } else { n };
        let rise = -up.dot(d);
        if rise <= DIR_TOL {
            continue;
        }
        let high = (p.frame().origin() - at).dot(up);
        if high / rise <= tol {
            continue;
        }
        // it looks away
        if up.dot(n) > 0.0 {
            continue;
        }
        // the cut ends every line of the region before the plane
        let steep = -cut.normal.dot(d);
        let ended = steep < 0.0
            && hull.iter().all(|h| {
                let t = (cut.at - (at + *h)).dot(cut.normal) / steep;
                let q = at + *h - d * t;
                (q - at).dot(up) <= high + tol
            });
        if ended {
            continue;
        }
        match found {
            Some((o, h, _)) if (o - up).length() > DIR_TOL || (h - high).abs() > tol => {
                return Ok(Err(RollWhy::Cap { vertex: v }));
            }
            Some(_) => {}
            None => found = Some((up, high, side)),
        }
    }
    Ok(Ok(found.map(|(up, high, face)| FillWall {
        wall: Continued::Plane {
            at: at + up * high,
            normal: up,
        },
        face,
        within: None,
    })))
}

/// Where along an edge [`past_support`] reads it for being straight, as shares of its range.
const READ: [f64; 5] = [0.1, 0.3, 0.5, 0.7, 0.9];

/// The plane of the face the rails leave their supports through past the end `v` of the straight
/// edge `edge`, as [`over_end`] finds it: a point and the unit normal that looks back at the
/// edge. `faces` are the edge's two supports, each with its foot at `v`. `Ok(None)` where no plane
/// does `Err` where the two supports end on different ones.
///
/// A net is read as the plane its own corners span where the whole face is proved on it
/// ([`crate::own_plane`]), whether or not geometry is promoted: only the place of the cut is
/// taken from it. A bent edge has none: it is read at five places, a sample.
///
/// # Errors
///
/// A spent budget or a stop.
#[allow(clippy::type_complexity)] // a refusal inside the call's own errors
pub(crate) fn past_support(
    body: &Brep,
    edge: EdgeId,
    v: VertexId,
    faces: [(FaceId, Point3); 2],
    tol: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Result<Option<(Point3, Vec3)>, ()>, InsertError> {
    let (Some(e), Some(at)) = (body.edge(edge), body.vertex(v).map(scx_brep::Vertex::point)) else {
        return Ok(Ok(None));
    };
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Ok(Ok(None));
    };
    let [a, b] = [e.start(), e.end()].map(scx_brep::Vertex::point);
    let other = if e.start().id() == v { b } else { a };
    // from the end into the edge
    let Some(d) = (other - at).normalized() else {
        return Ok(Ok(None));
    };
    let off = |q: Point3| {
        let w = q - at;
        (w - *d * w.dot(*d)).length()
    };
    if (READ.iter()).any(|&k| off(curve.point(interval.evaluate(k))) > tol) {
        return Ok(Ok(None));
    }
    let mut found: Option<(Point3, Vec3)> = None;
    for (face, foot) in faces {
        let Some(side) = side_reached(body, (face, edge, v), (at, *d), off(foot), budget, cx)?
        else {
            continue;
        };
        let Some((on, n)) = plane_of(body, side, *d, tol) else {
            continue;
        };
        let up = if n.dot(*d) < 0.0 { -n } else { n };
        let rise = up.dot(*d);
        let high = (on - at).dot(up);
        if rise <= DIR_TOL || -high / rise <= tol {
            continue;
        }
        match found {
            Some((o, m)) if (m - up).length() > DIR_TOL || (on - o).dot(up).abs() > tol => {
                return Ok(Err(()));
            }
            Some(_) => {}
            None => found = Some((at + up * high, up)),
        }
    }
    Ok(Ok(found))
}

/// A point and the unit normal of the plane `face` lies on: its own, or a net's corners' where
/// the whole net is proved on it and it is not square to `toward`.
fn plane_of(body: &Brep, face: FaceId, toward: Vec3, tol: f64) -> Option<(Point3, Vec3)> {
    let f = body.face(face)?;
    if let Surface::Plane(p) = f.surface() {
        return Some((p.frame().origin(), p.frame().z().into()));
    }
    let on = f.uses().next()?.start().point();
    match of_net(body, face, on, None, toward, tol)? {
        OwnPlane::On { at, normal } => Some((at, normal)),
        _ => None,
    }
}

/// The face across the first edge of `face`'s boundary, followed from the end `v` of the blended
/// edge, that comes `width` away from that edge's line (through `at` along `d`). `None` where the
/// edge next to the blended one does so (the rail ends on the end face) or is concave (the blended
/// edge runs up against a wall), and where the edge reached is not concave: a face across a concave
/// one looks back at the end.
fn side_reached(
    body: &Brep,
    (face, edge, v): (FaceId, EdgeId, VertexId),
    (at, d): (Point3, Vec3),
    width: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<FaceId>, InsertError> {
    let Some(first) = body
        .face(face)
        .and_then(|f| f.uses().find(|u| u.record().edge == edge))
    else {
        return Ok(None);
    };
    let onward = first.end().id() == v;
    let mut u = first;
    for k in 0.. {
        budget.charge(1)?;
        cx.stop.check().map_err(|_| InsertError::Stopped)?;
        u = if onward { u.next() } else { u.prev() };
        let id = u.record().edge;
        let far = if onward { u.end() } else { u.start() };
        if id == edge {
            return Ok(None);
        }
        let concave = |budget: &mut Budget| match character(body, id, width, budget, cx.stop) {
            Ok(c) => Ok(matches!(c, Character::Sharp(Bend::Concave))),
            Err(PlanError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
            Err(PlanError::Stopped) => Err(InsertError::Stopped),
            Err(_) => Ok(false),
        };
        if k == 0 && concave(budget)? {
            return Ok(None);
        }
        let w = far.point() - at;
        if (w - d * w.dot(d)).length() < width {
            continue;
        }
        if k == 0 || !concave(budget)? {
            return Ok(None);
        }
        let across = body
            .edge(id)
            .and_then(|e| e.fins().map(|x| x.face).find(|x| *x != face));
        return Ok(across);
    }
    Ok(None)
}
