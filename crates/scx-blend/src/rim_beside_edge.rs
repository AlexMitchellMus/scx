// Written for solidcorex. Apache-2.0.
//! A hole's rim and a straight edge beside it on one flat, blended in one call (issue 3356).
//!
//! The wall between the hole and the edge is thinner than the two blends together, so their bands
//! cross on the flat, or one contact line has no flat left beside the other's edge. Both blends are
//! still there on each side of the thin place, and what one call asks for is the part less both
//! regions: neither blend is rolled onto the other, so the picks' order says nothing. The crease trim
//! takes the two regions ([`crate::crease`]), each made on the part as it was given, the rim's a whole
//! turn wherever the seam is.
//!
//! **When** ([`read`]). Told from the part and the sizes, before a plan is made and whichever is
//! picked first:
//!
//! - two edges are asked and nothing else: a whole circle between the flat and a cylinder, and a
//!   line between the flat and another plane, both walls square to the flat, both edges convex;
//! - each is a circular round or a chamfer of equal distances, so on a square wall the band on the
//!   flat and the band on the wall are as wide as the size;
//! - the hole stands clear of the edge (more than the zone), and their bands overlap;
//! - the edge's band ends short of the hole's axis, and the rim's band ends short of both ends of the
//!   edge: past the thin place there is flat between the two again;
//! - no other edge of the flat is in either band, and both walls go down past the larger size, so
//!   neither region cuts anything but the flat and the two walls.
//!
//! Anything else is planned as any blend is.

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::{BlendAsk, Chamfer, InsertError, PlanError, Size};

/// A hole's rim and the straight edge beside it whose blends cross ([`read`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct RimBesideEdge {
    /// The hole's rim.
    pub(crate) rim: EdgeId,
    /// The straight edge.
    pub(crate) edge: EdgeId,
    /// The flat both bound.
    pub(crate) face: FaceId,
    /// Where the two contact lines cross on the flat, or the middle of the thin place where the one
    /// is past the other.
    pub(crate) at: Point3,
}

impl RimBesideEdge {
    /// Whether `asks` are of these two edges and nothing else.
    pub(crate) fn asked(&self, asks: &[BlendAsk]) -> bool {
        let mut edges = asks.iter().flat_map(|a| a.edges.iter().copied());
        let two = [edges.next(), edges.next(), edges.next()];
        two == [Some(self.rim), Some(self.edge), None]
            || two == [Some(self.edge), Some(self.rim), None]
    }
}

/// One of the two picks: its edge, its wall and how wide its band is on the flat and on the wall.
struct Pick {
    edge: EdgeId,
    wall: FaceId,
    size: f64,
}

/// The hole's circle.
struct Hole {
    centre: Point3,
    radius: f64,
}

/// The straight edge: its start, unit direction and length.
struct Side {
    start: Point3,
    dir: Vec3,
    len: f64,
}

/// The size of a circular round or an equal chamfer.
fn size(ask: &BlendAsk) -> Option<f64> {
    match (&ask.size, ask.section) {
        (Size::Radius(r), Section::Circle) => Some(r.mm()),
        (Size::Chamfer(Chamfer::Equal(d)), Section::Chord) => Some(d.mm()),
        _ => None,
    }
}

/// The pair `asks` are, or `None` ([the module](self)). Every edge looked at is charged.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn read(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<RimBesideEdge>, InsertError> {
    let mut picks = asks
        .iter()
        .flat_map(|a| a.edges.iter().map(move |&e| (e, a)));
    let (Some(a), Some(b), None) = (picks.next(), picks.next(), picks.next()) else {
        return Ok(None);
    };
    let zone = cx.doc.resolution().zone().mm();
    let tol = cx.doc.resolution().approx().mm();
    let Some((hole, side)) = shapes(body, [a.0, b.0], tol) else {
        return Ok(None);
    };
    // the rim first, however the two were picked
    let [rim, line] = if hole.0 == 0 { [a, b] } else { [b, a] };
    let (hole, side) = (hole.1, side);
    let (Some(f), Some(g)) = (body.edge_face_pair(rim.0), body.edge_face_pair(line.0)) else {
        return Ok(None);
    };
    let Some(face) = f.into_iter().find(|x| g.contains(x)) else {
        return Ok(None);
    };
    let pick = |(edge, ask): (EdgeId, &BlendAsk), pair: [FaceId; 2]| {
        let wall = pair.into_iter().find(|&x| x != face)?;
        Some(Pick {
            edge,
            wall,
            size: size(ask)?,
        })
    };
    let (Some(rim), Some(line)) = (pick(rim, f), pick(line, g)) else {
        return Ok(None);
    };
    let surface = |f| body.face(f).map(scx_brep::Face::surface);
    let (Some(Surface::Plane(flat)), Some(Surface::Cylinder(bore)), Some(Surface::Plane(wall))) =
        (surface(face), surface(rim.wall), surface(line.wall))
    else {
        return Ok(None);
    };
    let top = *flat.frame();
    let n = Vec3::from(top.z());
    let deep = rim.size.max(line.size);
    let square = n.cross(Vec3::from(bore.frame().z())).length() * deep <= zone
        && n.dot(Vec3::from(wall.frame().z())).abs() * deep <= zone;
    // across the thin place, from the hole's axis to the edge
    let along = (hole.centre - side.start).dot(side.dir);
    let foot = side.start + side.dir * along;
    let far = (foot - hole.centre).length();
    let thin = far - hole.radius;
    let reach = hole.radius + rim.size;
    if !square
        || thin <= zone
        || thin >= rim.size + line.size - zone
        || line.size >= far - zone
        || along <= reach + zone
        || along >= side.len - reach - zone
    {
        return Ok(None);
    }
    for pick in [&rim, &line] {
        match crate::plan::convex(body, pick.edge, pick.size, budget, cx.stop) {
            Ok(true) => {}
            Ok(false) => return Ok(None),
            Err(PlanError::Stopped) => return Err(InsertError::Stopped),
            Err(PlanError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(e) => return Err(InsertError::Plan(e)),
        }
    }
    let clear = Clear {
        body,
        picks: [&rim, &line],
        top: &top,
        zone,
    };
    if !clear.flat(face, (&hole, reach), &side, budget, cx.stop)?
        || !clear.walls(deep, budget, cx.stop)?
    {
        return Ok(None);
    }
    // the contact lines cross where the rim's circle on the flat is the edge's size off the edge
    let half = reach * reach - (far - line.size) * (far - line.size);
    let across = (hole.centre - foot) * (line.size / far);
    let at = if half > 0.0 {
        foot + across + side.dir * half.sqrt()
    } else {
        foot + (hole.centre - foot) * (0.5 * thin / far)
    };
    Ok(Some(RimBesideEdge {
        rim: rim.edge,
        edge: line.edge,
        face,
        at,
    }))
}

/// The whole circle among `picked`, with its place, and the line that is the other.
fn shapes(body: &Brep, picked: [EdgeId; 2], tol: f64) -> Option<((usize, Hole), Side)> {
    let circle = |e: EdgeId| {
        let e = body.edge(e)?;
        match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            } if e.start().id() == e.end().id() => Some(Hole {
                centre: c.frame().origin(),
                radius: c.radius().mm(),
            }),
            _ => None,
        }
    };
    let line = |e: EdgeId| {
        let e = body.edge(e)?;
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return None;
        };
        crate::flat::line_of(curve, *interval, tol)?;
        let (p, q) = (e.start().point(), e.end().point());
        Some(Side {
            start: p,
            dir: (q - p).normalized()?.into(),
            len: (q - p).length(),
        })
    };
    let [a, b] = picked;
    match (circle(a), circle(b)) {
        (Some(hole), None) => Some(((0, hole), line(b)?)),
        (None, Some(hole)) => Some(((1, hole), line(a)?)),
        _ => None,
    }
}

/// What the two regions must not meet.
struct Clear<'a> {
    body: &'a Brep,
    picks: [&'a Pick; 2],
    /// The flat's frame.
    top: &'a Frame,
    zone: f64,
}

impl Clear<'_> {
    /// Whether no other edge of the flat `face` is in the rim's band, `reach` from the hole's axis,
    /// or in the edge's. The edges at the straight edge's own ends are in its band, and end it.
    fn flat(
        &self,
        face: FaceId,
        (hole, reach): (&Hole, f64),
        side: &Side,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        let Some(flat) = self.body.face(face) else {
            return Ok(false);
        };
        let [_, line] = self.picks;
        let ends = self.ends(line.edge);
        // off the edge, over the flat
        let Some(inward) = toward(hole.centre, side) else {
            return Ok(false);
        };
        for e in flat.uses().map(scx_brep::Use::edge) {
            stop.check()?;
            budget.charge(1)?;
            if self.picks.iter().any(|p| p.edge == e.id()) {
                continue;
            }
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return Ok(false);
            };
            // the nearest of a line or a circle to the hole's axis; no other curve is read
            let near = if crate::flat::line_of(curve, *interval, self.zone).is_some() {
                let (p, q) = (e.start().point(), e.end().point());
                let v = q - p;
                let t = ((hole.centre - p).dot(v) / v.dot(v)).clamp(0.0, 1.0);
                (hole.centre - (p + v * t)).length()
            } else if let Curve::Circle(c) = curve {
                let apart = (c.frame().origin() - hole.centre).length();
                (apart - c.radius().mm()).abs()
            } else {
                return Ok(false);
            };
            if near <= reach + self.zone {
                return Ok(false);
            }
            if e.ends().iter().any(|v| ends.contains(v)) {
                continue;
            }
            let low = heights(curve, e, side.start, inward, self.zone, budget, stop)?;
            if low.is_none_or(|[least, _]| least <= line.size + self.zone) {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Whether both walls go down from the flat more than `deep`, but for the picks, their ends and
    /// the seam.
    fn walls(&self, deep: f64, budget: &mut Budget, stop: &Stop) -> Result<bool, InsertError> {
        for pick in self.picks {
            let Some(wall) = self.body.face(pick.wall) else {
                return Ok(false);
            };
            let ends = self.ends(pick.edge);
            for e in wall.uses().map(scx_brep::Use::edge) {
                stop.check()?;
                budget.charge(1)?;
                let seam = (self.body.edge_face_pair(e.id())).is_some_and(|[f, g]| f == g);
                if e.id() == pick.edge || seam {
                    continue;
                }
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return Ok(false);
                };
                let from = self.top.origin();
                let z = self.top.z();
                let Some([least, most]) = heights(curve, e, from, z, self.zone, budget, stop)?
                else {
                    return Ok(false);
                };
                // an edge down from the pick's own end: how far it goes is what the wall is deep there
                let past = if e.ends().iter().any(|v| ends.contains(v)) {
                    crate::flat::line_of(curve, *interval, self.zone).is_some()
                        && least.abs().max(most.abs()) > deep + self.zone
                } else {
                    least > deep + self.zone || most < -deep - self.zone
                };
                if !past {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// The ends of `edge`.
    fn ends(&self, edge: EdgeId) -> Vec<VertexId> {
        let edge = self.body.edge(edge);
        edge.map_or_else(Vec::new, |e| e.ends().to_vec())
    }
}

/// The unit direction from the line of `side` to `p`, square to it.
fn toward(p: Point3, side: &Side) -> Option<UnitVec3> {
    let v = p - side.start;
    (v - side.dir * v.dot(side.dir)).normalized()
}

/// The least and the most height of `e`'s curve over the plane through `from` square to `z`.
fn heights(
    curve: &Curve,
    e: scx_brep::Edge<'_>,
    from: Point3,
    z: UnitVec3,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[f64; 2]>, InsertError> {
    let EdgeShape::Curve { interval, .. } = e.shape() else {
        return Ok(None);
    };
    match curve.heights_over(*interval, from, z, zone, budget, stop) {
        Ok(Some(h)) => Ok(Some([h.least.lo, h.most.hi])),
        Err(CurveError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
        Err(CurveError::Stopped) => Err(InsertError::Stopped),
        Ok(None) | Err(_) => Ok(None),
    }
}
