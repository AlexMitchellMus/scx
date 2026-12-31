// Written for solidcorex. Apache-2.0.
//! Move one face of a divided ring (#3663). Between radii 0 and R the normal
//! coordinates of a ring are one to one, modulo the two periods. A piece keeps
//! its parameter domain. At its rim, join the old and new copies of each point
//! along a normal. The untouched side keeps its edge and the picked side gets
//! the new rail. A seam with both uses on the pick moves in place.
//!
//! Meridians and equators give planar annuli. A cut beside the axis can give
//! a space curve on the new ring even where the old curve lay in a plane.
//! Fit its image at the original edge parameter against the exact rational
//! form of the torus. The thickener's ruled wall uses this same parameter.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{
    Brep, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, Entity, Face, FaceId, FaceRecord, FaceSide,
    LoopRecord, Origin, UseGeom, VertexId, VertexRecord,
};
use scx_curve::{Circle, Curve};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::Point3;
use scx_surface::{Plane, Surface, Torus, pcurve_of};

use crate::between::read;
use crate::error::{OffsetDefect, OffsetError, OffsetUnsupported, TopologyCause};
use crate::join::{Offset, gate_moved};
use crate::spline_rim::{self, Fitted, Ruled, WallEdges};

fn defect() -> OffsetError {
    OffsetError::Defect(OffsetDefect::Geometry)
}

fn lineage(e: scx_brep::LineageError) -> OffsetError {
    OffsetError::Defect(OffsetDefect::Lineage(e))
}

fn unsupported(face: FaceId) -> OffsetError {
    OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
        faces: vec![face],
        cause: Some(TopologyCause::RingStep { face }),
    })
}

/// Only an entire solid ring divided on one chart. A toroidal fillet, a
/// sheet, a whole torus or a request for several faces takes its usual path.
// perf: one pass over the faces for a divided torus, then only the pick's uses.
pub(crate) fn one(
    body: &Brep,
    id: FaceId,
    distance: Length,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let Some(face) = body.face(id) else {
        return Ok(None);
    };
    let Surface::Torus(old) = face.surface() else {
        return Ok(None);
    };
    if body.faces().len() < 2
        || distance.mm() == 0.0
        || old.pole().is_some()
        || !face.shell(FaceSide::Back).region().is_solid()
        || !face.shell(FaceSide::Front).region().is_outside()
    {
        return Ok(None);
    }
    if body.resolution() != cx.doc.resolution() {
        return Err(OffsetError::OtherDocument);
    }
    for f in body.faces() {
        cx.stop.check().map_err(|_| OffsetError::Stopped)?;
        if f.record().sides != face.record().sides || f.surface() != face.surface() {
            return Ok(None);
        }
    }
    cx.counted(|cx| {
        let mut budget = cx.budget();
        let made = build(body, face, old, distance, &mut budget, cx);
        if made.is_err() {
            cx.scratch.note_unreported(budget.used());
        }
        (made.map(Some), budget.used())
    })
}

struct Rail {
    image: Fitted,
    over: Extent1d,
    travel: Sense,
    seam: bool,
}

/// A meridian grows about its own centre. The two equators grow in opposite
/// directions about the axis. The angle parameter, including its start, stays.
fn circle_on(old: &Torus, new: &Torus, c: &Circle, zone: f64) -> Option<Circle> {
    let r = old.minor().mm();
    let big = old.major().mm();
    let frame = c.frame();
    let z = *old.frame().z();
    let to = frame.origin() - old.frame().origin();
    let radius = c.radius().mm();
    let by = new.minor().mm() - r;
    let moved = if to.length() <= zone
        && frame.z().cross(z).length() * radius <= zone
        && ((radius - big).abs() - r).abs() <= zone
    {
        radius + (radius - big).signum() * by
    } else if (to.length() - big).abs() <= zone
        && to.dot(z).abs() <= zone
        && frame.z().dot(to).abs() <= zone
        && frame.z().dot(z).abs() * r <= zone
        && (radius - r).abs() <= zone
    {
        radius + by
    } else {
        return None;
    };
    Circle::new(*frame, Length::from_mm(moved), c.sense()).ok()
}

fn rails(
    face: Face<'_>,
    old: &Torus,
    new: &Torus,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<EdgeId, Rail>, OffsetError> {
    let mut out = BTreeMap::new();
    let refuse = || unsupported(face.id());
    for u in face.uses() {
        read(budget, 1, stop)?;
        let edge = u.edge();
        let id = edge.id();
        if out.contains_key(&id) {
            continue;
        }
        let mut fins = edge.fins();
        let (Some(a), Some(b), None) = (fins.next(), fins.next(), fins.next()) else {
            return Err(refuse());
        };
        if a.sense == b.sense {
            return Err(refuse());
        }
        let seam = a.face == b.face;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Err(refuse());
        };
        let mut image = match curve {
            Curve::Circle(c) => Fitted {
                curve: Curve::Circle(circle_on(old, new, c, res.zone().mm()).ok_or_else(refuse)?),
                bound: None,
            },
            Curve::Nurbs(_) if !seam => {
                let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
                    return Err(refuse());
                };
                let domain = Extent2d::from_bounds(0., 0., 1., 1.).ok_or_else(defect)?;
                let net = Arc::new(new.to_nurbs(&domain).map_err(|_| refuse())?);
                let fit = spline_rim::image(&net, pc, *interval, res.approx().mm(), budget, stop);
                read(budget, 0, stop)?;
                fit.map_err(|_| refuse())?
            }
            _ => return Err(refuse()),
        };
        // A fit on a rational patch has to hold on the actual torus too.
        // A previous bound on a circle's use likewise belongs to the old radius.
        if image.bound.is_some() || u.bound().is_some() {
            let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
                return Err(refuse());
            };
            let held = spline_rim::also_holds(
                image.bound.as_ref(),
                (&Surface::Torus(*new), pc, &image.curve),
                *interval,
                res.approx().mm(),
                budget,
                stop,
            )?;
            image.bound = Some(held.ok_or_else(refuse)?);
        }
        out.insert(
            id,
            Rail {
                image,
                over: *interval,
                travel: u.sense(),
                seam,
            },
        );
    }
    Ok(out)
}

#[derive(Clone, Copy)]
struct Corner {
    point: Point3,
    moved: VertexId,
}

/// Split only vertices on the boundary of the pick. Two rails incident on
/// the same vertex must agree on its image, including a seam's two ends.
fn corners(
    body: &Brep,
    pick: FaceId,
    rails: &BTreeMap<EdgeId, Rail>,
    draft: &mut Draft,
) -> Result<BTreeMap<VertexId, Corner>, OffsetError> {
    let mut boundary = BTreeSet::new();
    for (&e, r) in rails {
        if !r.seam {
            boundary.extend(body.edge(e).ok_or_else(defect)?.ends());
        }
    }
    if boundary.is_empty() {
        return Err(unsupported(pick));
    }
    let mut out = BTreeMap::<VertexId, Corner>::new();
    for (&e, r) in rails {
        let ends = body.edge(e).ok_or_else(defect)?.ends();
        for (v, t) in ends.into_iter().zip([r.over.min(), r.over.max()]) {
            let p = r.image.curve.point(t);
            if let Some(c) = out.get(&v) {
                if c.point.distance(p) > body.resolution().zone().mm() {
                    return Err(unsupported(pick));
                }
                continue;
            }
            let moved = if boundary.contains(&v) {
                let id = draft
                    .add_vertex(VertexRecord::new(p))
                    .map_err(|e| OffsetError::Defect(OffsetDefect::Table(e)))?;
                draft
                    .derive(id, Origin::Offset(Entity::Vertex(v)))
                    .map_err(lineage)?;
                id
            } else {
                draft.vertex_mut(v).ok_or_else(defect)?.point = p;
                v
            };
            out.insert(v, Corner { point: p, moved });
        }
    }
    Ok(out)
}

/// A closed meridian or equator has two loops. On the old rail the wall
/// follows the use the pick gave up. The outer loop fixes the plane's normal,
/// also for a shrinking tube and for the ring around its hole.
fn annulus(
    old: (EdgeId, &Circle),
    moved: (EdgeId, &Circle),
    travel: Sense,
    over: Extent1d,
    res: Resolution,
) -> Result<(Surface, Vec<LoopRecord>), OffsetError> {
    let (outer, inner, sense) = if old.1.radius().mm() > moved.1.radius().mm() {
        (old, moved, travel)
    } else {
        (moved, old, travel.reversed())
    };
    let frame = outer.1.frame();
    let z = if sense == outer.1.sense() {
        *frame.z()
    } else {
        -*frame.z()
    };
    let at = Frame::new(frame.origin(), z, *frame.x()).ok_or_else(defect)?;
    let plane = Surface::Plane(Plane::new(at));
    let ring = |(edge, c): (EdgeId, &Circle), way| {
        let curve = pcurve_of(&Curve::Circle(*c), &plane, over, res).map_err(|_| defect())?;
        let geom = UseGeom::Pcurve {
            curve,
            interval: over,
        };
        Ok::<_, OffsetError>(LoopRecord::new(vec![EdgeUse::new(edge, way, geom)]))
    };
    let loops = vec![ring(outer, sense)?, ring(inner, sense.reversed())?];
    Ok((plane, loops))
}

struct Walls<'a> {
    body: &'a Brep,
    corners: &'a BTreeMap<VertexId, Corner>,
    uprights: BTreeMap<VertexId, EdgeId>,
}

impl Walls<'_> {
    fn up(&mut self, draft: &mut Draft, v: VertexId) -> Result<EdgeId, OffsetError> {
        if let Some(&edge) = self.uprights.get(&v) {
            return Ok(edge);
        }
        let p = self.body.vertex(v).ok_or_else(defect)?.point();
        let c = self.corners.get(&v).ok_or_else(defect)?;
        let edge = crate::thicken::straight(draft, [p, c.point], [v, c.moved])?;
        draft.derive(edge, Origin::Vertex(v)).map_err(lineage)?;
        self.uprights.insert(v, edge);
        Ok(edge)
    }

    fn add(
        &mut self,
        draft: &mut Draft,
        pick: Face<'_>,
        id: EdgeId,
        r: &Rail,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<EdgeId, OffsetError> {
        read(budget, 1, stop)?;
        let edge = self.body.edge(id).ok_or_else(defect)?;
        let [a, b] = edge.ends();
        let vertex = |v| self.corners.get(&v).map(|p| p.moved).ok_or_else(defect);
        let ends = [vertex(a)?, vertex(b)?];
        let shape = EdgeShape::Curve {
            curve: r.image.curve.clone(),
            interval: r.over,
        };
        if r.seam {
            let g = draft.edge_mut(id).ok_or_else(defect)?;
            g.ends = ends;
            g.shape = shape;
            g.accuracy.clone_from(&r.image.bound);
            return Ok(id);
        }
        let mut geom = EdgeGeom::new(shape, ends);
        geom.accuracy.clone_from(&r.image.bound);
        let rail = draft
            .add_edge(geom)
            .map_err(|e| OffsetError::Defect(OffsetDefect::Table(e)))?;
        draft
            .derive(rail, Origin::Offset(Entity::Edge(id)))
            .map_err(lineage)?;
        let EdgeShape::Curve { curve, .. } = edge.shape() else {
            return Err(defect());
        };
        let res = self.body.resolution();
        let (surface, loops) = match (curve, &r.image.curve) {
            (Curve::Circle(c), Curve::Circle(k)) if a == b => {
                annulus((id, c), (rail, k), r.travel, r.over, res)?
            }
            _ => {
                let (from, to) = if r.travel == Sense::Forward {
                    (a, b)
                } else {
                    (b, a)
                };
                let edges = WallEdges {
                    low: id,
                    high: rail,
                    start: self.up(draft, from)?,
                    end: self.up(draft, to)?,
                };
                let (net, rim) = spline_rim::ruled(
                    [Ruled::Rim(curve), Ruled::Rim(&r.image.curve)],
                    r.over,
                    r.travel,
                    &edges,
                    res.approx().mm(),
                    budget,
                    stop,
                )?
                .ok_or_else(|| unsupported(pick.id()))?;
                (net, vec![rim])
            }
        };
        let wall = draft
            .add_face(FaceRecord::new(surface, pick.record().sides, loops))
            .map_err(|e| OffsetError::Defect(OffsetDefect::Table(e)))?;
        draft.derive(wall, Origin::Edge(id)).map_err(lineage)?;
        Ok(rail)
    }
}

fn build(
    body: &Brep,
    face: Face<'_>,
    old: &Torus,
    distance: Length,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    read(budget, body.faces().len(), cx.stop)?;
    let id = face.id();
    let res = body.resolution();
    let mut offsets =
        crate::offset_surfaces(body, &[(id, distance)], res.approx().mm(), budget, cx.stop)
            .map_err(OffsetError::Faces)?;
    let Surface::Torus(new) = offsets.pop().ok_or_else(defect)?.offset.surface else {
        return Err(unsupported(id));
    };
    let zone = res.zone().mm();
    if distance.mm().abs() <= zone
        || new.minor().mm() <= zone
        || new.major().mm() - new.minor().mm() <= zone
    {
        return Err(unsupported(id));
    }
    let rails = rails(face, old, &new, res, budget, cx.stop)?;
    let mut draft = body.edit();
    let corners = corners(body, id, &rails, &mut draft)?;
    let mut walls = Walls {
        body,
        corners: &corners,
        uprights: BTreeMap::new(),
    };
    let mut map = BTreeMap::new();
    for (&e, r) in &rails {
        let next = walls.add(&mut draft, face, e, r, budget, cx.stop)?;
        map.insert(e, (next, &r.image.bound));
    }
    draft
        .edit_face(id, |record| {
            record.surface = Surface::Torus(new);
            for u in record.loops.iter_mut().flat_map(|l| &mut l.uses) {
                let &(next, bound) = map.get(&u.edge).ok_or_else(defect)?;
                u.edge = next;
                u.bound.clone_from(bound);
            }
            Ok::<(), OffsetError>(())
        })
        .ok_or_else(defect)??;
    let (mut made, changes) = draft
        .finish(cx.doc)
        .map_err(|u| OffsetError::Defect(OffsetDefect::Finish(u.cause)))?;
    cx.metered(budget, |inner| gate_moved(&mut made, inner))?;
    read(budget, 0, cx.stop)?;
    Ok(Done::new(made, changes, Report::empty(budget.used())))
}
