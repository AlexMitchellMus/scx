// Written for solidcorex. Apache-2.0.
//! A sheet grown past its boundary edges (research 78 LO8, §2.1 Extend):
//! [`extend_sheet`] for line and arc edges on planes and cylinders.
//!
//! Each picked edge `e` on face `f` (surface `S`) moves `by` outward across `f`: it becomes
//! the curve where `S` meets a **wall** `W_e`, built in closed form from `e`'s curve and the
//! outward direction `o = t × N` (`t` the loop's direction along `e`, `N` the natural normal;
//! the face lies to the left of its uses):
//!
//! - a line on a plane: the plane through the line moved `by·o`, square to `o`; the new edge
//!   is the line moved `by·o`;
//! - an arc on a plane: the cylinder about the arc's axis of radius `r ± by`; the new edge is
//!   the circle of that radius (refused where the radius would reach the centre);
//! - a cross-section circle of a cylinder: the plane square to the axis moved `by` along
//!   it; the new edge is the circle moved so.
//!
//! The surfaces themselves are extended through LO1 ([`scx_surface::extend`]), which is the
//! identity on analytic kinds: an analytic face stores no uv box, so only its trim moves, and
//! the trim moves exactly. On a plane or cylinder every [`Continuation`] is the surface
//! itself (it is `C∞`), so all three give one result.
//!
//! **The sides** follow the edges (LO3's engine: [`intersect_curve`] within the work box,
//! and each edge's interval between its moved ends with the curve kept running its way). At
//! each end `v` of a picked edge:
//!
//! - a **seam** (an edge shared by two faces of the sheet) at `v` runs on as its own curve to
//!   the wall; every boundary edge at `v` is then picked too, so the whole side rises from
//!   any one pick, and the corner must lie on each of their walls;
//! - a picked **neighbour** meets it where the moved curve crosses the neighbour's wall;
//! - an unpicked **straight neighbour** is lengthened along its line to the wall;
//! - an unpicked **curved neighbour on a plane** is kept, and a straight edge is added from
//!   `v` along its end tangent to the wall (`G1`, the pin's `trim_extend`);
//! - a closed picked edge takes its vertex onto its moved curve.
//!
//! A neighbour is followed forward only, away from its own edge, and only within the work
//! box (the body's box grown by its diagonal and twice `by`, not a reach constant): one that
//! never meets the wall there, or meets it only behind `v`, is refused
//! ([`ExtendRefusal::NeverMeets`]). An edge whose ends cross is refused
//! ([`ExtendRefusal::Flips`]), and each plane face's new loops are checked for crossings
//! exactly ([`scx_planar::Region::new`]); a crossing is [`ExtendRefusal::Crosses`].
//!
//! The result contract is not run (research 78 R11); the input is read only.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{
    Brep, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, UseGeom, VertexId, VertexRecord,
};
use scx_curve::{Circle, Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{PlanarError, Region, Segment};
use scx_surface::{CurveSurfaceHit, Cylinder, Plane, Surface, intersect_curve};

use crate::error::{LocalDefect, LocalError, LocalRefusal};
use crate::replace::{Work, absent};

/// How the surface is continued past its old trim. On a plane or a cylinder each is the
/// surface itself: it is smooth to every order, so it meets the old face with any continuity.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Continuation {
    /// The surface's own continuation.
    Natural,
    /// Tangent to the old face across the old edge.
    Tangent,
    /// Curvature-continuous across the old edge.
    Curvature,
}

/// Nothing is skipped by an extension: the type of the cause of its skipped items.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Extended {}

/// Why an extension is refused: the input asks for a sheet that cannot be grown.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum ExtendRefusal {
    /// No edge was picked.
    NoEdges,
    /// The body has no such edge.
    NoEdge(EdgeId),
    /// An edge is picked twice.
    Repeated(EdgeId),
    /// The edge is not on the sheet's boundary (it has other than one face).
    NotBoundary(EdgeId),
    /// The distance is not finite or not positive.
    NotPositive,
    /// The distance is within the resolution: the edge would not move.
    BelowResolution,
    /// The arc would shrink to its centre or past it.
    PastCentre(EdgeId),
    /// The neighbour, followed forward from its end, never meets the moved edge's wall
    /// within the work box (it runs along the picked edge's line, or turns away).
    NeverMeets(EdgeId),
    /// The side's picked edges move to walls that do not meet on the seam at this vertex.
    WallsDisagree(VertexId),
    /// The edge's moved ends meet or cross: the neighbours cross before the distance.
    Flips(EdgeId),
    /// The face's grown loops cross or touch.
    Crosses(FaceId),
}

/// What an extension does not do yet.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum ExtendUnsupported {
    /// The face is not a plane or a cylinder (cones, spheres, tori and NURBS: `LO8n`).
    Surface(FaceId),
    /// The picked edge is not a line or arc this face's kind moves: a cylinder's ruling, a
    /// conic other than a circle, a NURBS curve, or a circle off the face's axis.
    Curve(EdgeId),
    /// The neighbour is curved and the face is not a plane, so its end tangent leaves the
    /// surface.
    Neighbour(EdgeId),
    /// The vertex has more than one seam, a closed neighbour, or an arrangement of edges
    /// this build does not follow.
    Vertex(VertexId),
    /// The plane face has an edge other than a line or an arc, so its loops are not checked
    /// for crossings.
    Unchecked(FaceId),
}

/// `sheet` grown by `by` past each of `edges` (module docs), the neighbours carried along.
/// `how` is honoured exactly: on a plane or cylinder every continuation is the surface.
///
/// The work in the report is the curve-surface intersections made.
///
/// # Errors
///
/// [`LocalRefusal::OtherDocument`] for a body finished under another resolution than
/// `cx.doc`'s; [`LocalRefusal::Extend`] for edges, a distance or a shape that cannot be
/// grown ([`ExtendRefusal`]); [`LocalCause::Extend`](crate::LocalCause::Extend) for faces,
/// edges and vertices not built yet ([`ExtendUnsupported`]); a [`LocalDefect`] when a stage
/// fails its own postcondition; [`LocalError::Stopped`] when the stop flag was set.
pub fn extend_sheet(
    sheet: &Brep,
    edges: &[EdgeId],
    by: Length,
    how: Continuation,
    cx: &mut Cx<'_>,
) -> Result<Done<Extended>, LocalError> {
    // Every continuation of an analytic surface is the surface itself.
    match how {
        Continuation::Natural | Continuation::Tangent | Continuation::Curvature => {}
    }
    let res = cx.doc.resolution();
    if sheet.resolution() != res {
        return Err(LocalRefusal::OtherDocument.into());
    }
    let d = by.mm();
    if !d.is_finite() || d <= 0.0 {
        return Err(ExtendRefusal::NotPositive.into());
    }
    if d <= res.zone().mm() {
        return Err(ExtendRefusal::BelowResolution.into());
    }
    if edges.is_empty() {
        return Err(ExtendRefusal::NoEdges.into());
    }
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    let mut picked: BTreeSet<EdgeId> = BTreeSet::new();
    for &e in edges {
        let edge = sheet.edge(e).ok_or(ExtendRefusal::NoEdge(e))?;
        if !picked.insert(e) {
            return Err(ExtendRefusal::Repeated(e).into());
        }
        if edge.fins().len() != 1 {
            return Err(ExtendRefusal::NotBoundary(e).into());
        }
    }
    let mut budget = cx.budget();
    let mut x = Grow {
        work: Work {
            body: sheet,
            new: BTreeMap::new(),
            res,
            tol: res.xsect().mm(),
            budget: &mut budget,
            stop: cx.stop,
            calls: 0,
            carry: None,
            wide: BTreeMap::new(),
        },
        d,
        corners: [Point3::ORIGIN; 8],
    };
    x.corners = x.corners()?;
    let plan = x.plan(picked)?;
    let calls = x.work.calls;
    let (made, changes) = build(sheet, &plan, cx)?;
    check_loops(&made, &plan.faces)?;
    Ok(Done::new(made, changes, Report::empty(calls)))
}

/// What the extension reads while it plans.
struct Grow<'a, 'b> {
    work: Work<'a, 'b>,
    /// The distance, mm.
    d: f64,
    corners: [Point3; 8],
}

/// A picked edge's move.
struct Moved {
    face: FaceId,
    curve: Curve,
    wall: Surface,
}

/// A straight edge added along a curved neighbour's end tangent.
struct Added {
    /// The neighbour's end, which stays.
    at: VertexId,
    /// Where the added edge meets the wall: the picked edge's new end.
    to: Point3,
    /// The picked edge.
    edge: EdgeId,
    /// Where the added edge's use goes in the face: `(loop, position, sense)`.
    face: FaceId,
    slot: (usize, usize, Sense),
}

/// The geometry the draft is given.
struct Plan {
    vertices: BTreeMap<VertexId, Point3>,
    added: Vec<Added>,
    /// Every edge whose curve or ends change, with its new curve and interval; a picked
    /// edge with an added neighbour ends at the added vertex, given by `added`.
    edges: BTreeMap<EdgeId, (Curve, Extent1d)>,
    /// The faces whose trim changes.
    faces: BTreeSet<FaceId>,
}

impl Grow<'_, '_> {
    /// The work box's corners: the body's box grown by its diagonal, twice the distance and
    /// one millimetre.
    fn corners(&self) -> Result<[Point3; 8], LocalError> {
        let b = self.work.body.bounding_box().ok_or(LocalDefect::NoBox)?;
        let (lo, hi) = (b.min(), b.max());
        let m = lo.distance(hi) + 2.0 * self.d + 1.0;
        let (lo, hi) = (
            Point3::new(lo.x - m, lo.y - m, lo.z - m),
            Point3::new(hi.x + m, hi.y + m, hi.z + m),
        );
        let mut out = [lo; 8];
        for (i, c) in out.iter_mut().enumerate() {
            *c = Point3::new(
                if i & 1 == 0 { lo.x } else { hi.x },
                if i & 2 == 0 { lo.y } else { hi.y },
                if i & 4 == 0 { lo.z } else { hi.z },
            );
        }
        Ok(out)
    }

    fn plan(&mut self, mut picked: BTreeSet<EdgeId>) -> Result<Plan, LocalError> {
        let body = self.work.body;
        // The side's closure: at a vertex with a seam, every boundary edge is picked.
        let mut queue: Vec<EdgeId> = picked.iter().copied().collect();
        while let Some(e) = queue.pop() {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            for v in edge.ends() {
                let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
                let mut seam = false;
                let mut boundary = Vec::new();
                for n in vx.edges() {
                    match n.fins().len() {
                        1 => boundary.push(n.id()),
                        2 => seam = true,
                        _ => return Err(ExtendUnsupported::Vertex(v).into()),
                    }
                }
                if seam {
                    for n in boundary {
                        if picked.insert(n) {
                            queue.push(n);
                        }
                    }
                }
            }
        }
        // The surfaces, extended through LO1, and each picked edge's wall and new curve.
        let mut faces: BTreeSet<FaceId> = BTreeSet::new();
        let mut moved: BTreeMap<EdgeId, Moved> = BTreeMap::new();
        for &e in &picked {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            let face = edge
                .fins()
                .next()
                .ok_or(ExtendRefusal::NotBoundary(e))?
                .face;
            if faces.insert(face) {
                self.lo1(face)?;
            }
            moved.insert(e, self.wall(e, face)?);
        }
        // The vertices.
        let mut ends: BTreeSet<VertexId> = BTreeSet::new();
        for &e in &picked {
            ends.extend(body.edge(e).ok_or_else(|| absent(e.into()))?.ends());
        }
        let mut vertices: BTreeMap<VertexId, Point3> = BTreeMap::new();
        let mut added: Vec<Added> = Vec::new();
        for &v in &ends {
            self.work.stop.check().map_err(|_| LocalError::Stopped)?;
            match self.vertex(v, &picked, &moved)? {
                End::Moves(p) => {
                    vertices.insert(v, p);
                }
                End::Adds(a) => added.push(a),
            }
        }
        // The edges: the picked ones on their new curves, and every edge at a moved vertex
        // on its own.
        let mut changed: BTreeSet<EdgeId> = picked.clone();
        for &v in vertices.keys() {
            let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
            changed.extend(vx.edges().map(scx_brep::Edge::id));
        }
        let mut edges: BTreeMap<EdgeId, (Curve, Extent1d)> = BTreeMap::new();
        for &e in &changed {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            let [v0, v1] = edge.ends();
            let place = |v: VertexId| -> Result<Point3, LocalError> {
                if let Some(a) = added.iter().find(|a| a.edge == e && a.at == v) {
                    return Ok(a.to);
                }
                match vertices.get(&v) {
                    Some(p) => Ok(*p),
                    None => Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point()),
                }
            };
            let (p0, p1) = (place(v0)?, place(v1)?);
            let new = moved.get(&e).map(|m| &m.curve);
            edges.insert(e, self.span(e, new, p0, p1, v0 == v1)?);
            faces.extend(edge.fins().map(|f| f.face));
        }
        Ok(Plan {
            vertices,
            added,
            edges,
            faces,
        })
    }

    /// Calls LO1 on the face's surface over the work box: the identity on the kinds built.
    fn lo1(&mut self, face: FaceId) -> Result<(), LocalError> {
        let s = self.work.surface_of(face)?.clone();
        if !matches!(s, Surface::Plane(_) | Surface::Cylinder(_)) {
            return Err(ExtendUnsupported::Surface(face).into());
        }
        let over = self.work.extent(&s, &self.corners)?;
        let grown = scx_surface::extend(&s, over)?;
        if grown.surface != s || !grown.joints.is_empty() {
            return Err(ExtendUnsupported::Surface(face).into());
        }
        Ok(())
    }

    /// The picked edge's wall and new curve (module docs).
    fn wall(&mut self, e: EdgeId, face: FaceId) -> Result<Moved, LocalError> {
        let body = self.work.body;
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            return Err(ExtendUnsupported::Curve(e).into());
        };
        let f = body.face(face).ok_or_else(|| absent(face.into()))?;
        let sense = f
            .uses()
            .find(|u| u.record().edge == e)
            .map(scx_brep::Use::sense)
            .ok_or_else(|| absent(e.into()))?;
        let s = f.surface().clone();
        let t = interval.mid();
        let p = curve.point(t);
        let along = curve.jet::<1>(t, Approach::Above).d[0] * sense.sign();
        let (uv, _) = self.work.foot(&s, p)?;
        let n = s
            .normal(uv, [Approach::Above; 2])
            .ok_or(ExtendUnsupported::Curve(e))?;
        let o = along
            .cross(n.as_vec())
            .normalized()
            .ok_or(ExtendUnsupported::Curve(e))?
            .as_vec();
        let d = self.d;
        let tol = self.work.tol;
        let frame = |at: Point3, z: Vec3, x: Vec3| Frame::new(at, z, x).ok_or(LocalDefect::NoBox);
        match (&s, curve) {
            (Surface::Plane(_), Curve::Line(l)) => {
                let new = Line::new(l.origin() + o * d, l.direction())?;
                let wall = Plane::new(frame(p + o * d, o, l.direction())?);
                Ok(Moved {
                    face,
                    curve: new.into(),
                    wall: Surface::Plane(wall),
                })
            }
            (Surface::Plane(pl), Curve::Circle(c)) => {
                let z = c.frame().z().as_vec();
                if z.cross(pl.frame().z().as_vec()).length() > SQUARE {
                    return Err(ExtendUnsupported::Curve(e).into());
                }
                let r = c.radius().mm();
                let radial = (p - c.frame().origin()) * (1.0 / r);
                let r2 = if radial.dot(o) > 0.0 { r + d } else { r - d };
                if r2 <= tol {
                    return Err(ExtendRefusal::PastCentre(e).into());
                }
                let new = Circle::new(*c.frame(), Length::from_mm(r2), c.sense())?;
                let wall = Cylinder::new(*c.frame(), Length::from_mm(r2), Sense::Forward)?;
                Ok(Moved {
                    face,
                    curve: new.into(),
                    wall: Surface::Cylinder(wall),
                })
            }
            (Surface::Cylinder(cy), Curve::Circle(c)) => {
                let axis = cy.frame().z().as_vec();
                let z = c.frame().z().as_vec();
                let centre = c.frame().origin();
                let off = centre - cy.frame().origin();
                let off_axis = (off - axis * off.dot(axis)).length();
                if z.cross(axis).length() > SQUARE
                    || off_axis > tol
                    || (c.radius().mm() - cy.radius().mm()).abs() > tol
                {
                    return Err(ExtendUnsupported::Curve(e).into());
                }
                let up = if o.dot(axis) > 0.0 { axis } else { axis * -1.0 };
                let x = c.frame().x().as_vec();
                let new_frame = frame(centre + up * d, z, x)?;
                let new = Circle::new(new_frame, c.radius(), c.sense())?;
                let wall = Plane::new(frame(centre + up * d, up, x)?);
                Ok(Moved {
                    face,
                    curve: new.into(),
                    wall: Surface::Plane(wall),
                })
            }
            _ => Err(ExtendUnsupported::Curve(e).into()),
        }
    }

    /// Where the vertex goes (module docs).
    fn vertex(
        &mut self,
        v: VertexId,
        picked: &BTreeSet<EdgeId>,
        moved: &BTreeMap<EdgeId, Moved>,
    ) -> Result<End, LocalError> {
        let body = self.work.body;
        let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let old = vx.point();
        let (mut mine, mut seams, mut others) = (Vec::new(), Vec::new(), Vec::new());
        for e in vx.edges() {
            let id = e.id();
            if picked.contains(&id) {
                mine.push(id);
            } else if e.fins().len() == 2 {
                seams.push(id);
            } else {
                others.push(id);
            }
        }
        let wall_of = |e: EdgeId| moved.get(&e).ok_or_else(|| absent(e.into()));
        match (mine.as_slice(), seams.as_slice(), others.as_slice()) {
            // A seam runs on to the side's walls.
            (&[first, ..], &[s], &[]) => {
                let (k, out) = self.carried(s, v)?;
                let wall = wall_of(first)?.wall.clone();
                let p = self
                    .reach(&k, old, out, &wall)?
                    .ok_or(ExtendRefusal::NeverMeets(s))?;
                for &e in &mine {
                    let w = wall_of(e)?.wall.clone();
                    let (_, dist) = self.work.foot(&w, p)?;
                    if dist > self.work.tol {
                        return Err(ExtendRefusal::WallsDisagree(v).into());
                    }
                }
                Ok(End::Moves(p))
            }
            // Two picked edges meet where one's new curve crosses the other's wall.
            (&[a, b], &[], &[]) => {
                let c = wall_of(a)?.curve.clone();
                let w = wall_of(b)?.wall.clone();
                let corners = self.corners;
                let p = self
                    .work
                    .hit(&c, &w, old, &corners)?
                    .ok_or(ExtendRefusal::NeverMeets(b))?;
                Ok(End::Moves(p))
            }
            // A closed picked edge alone: its vertex onto its new curve.
            (&[e], &[], &[]) => {
                let c = &wall_of(e)?.curve;
                let at = c.invert(old, None)?.foot().at;
                Ok(End::Moves(c.point(at)))
            }
            // A neighbour carried along.
            (&[e], &[], &[n]) => {
                let face = wall_of(e)?.face;
                let wall = wall_of(e)?.wall.clone();
                let nb = body.edge(n).ok_or_else(|| absent(n.into()))?;
                let EdgeShape::Curve { curve, .. } = &nb.geometry().shape else {
                    return Err(ExtendUnsupported::Vertex(v).into());
                };
                let (k, out) = self.carried(n, v)?;
                if matches!(curve, Curve::Line(_)) {
                    let p = self
                        .reach(&k, old, out, &wall)?
                        .ok_or(ExtendRefusal::NeverMeets(n))?;
                    return Ok(End::Moves(p));
                }
                if !matches!(self.work.surface_of(face)?, Surface::Plane(_)) {
                    return Err(ExtendUnsupported::Neighbour(n).into());
                }
                let tangent: Curve = Line::new(old, out)?.into();
                let to = self
                    .reach(&tangent, old, out, &wall)?
                    .ok_or(ExtendRefusal::NeverMeets(n))?;
                let slot = slot(body, face, n, e, v)?;
                Ok(End::Adds(Added {
                    at: v,
                    to,
                    edge: e,
                    face,
                    slot,
                }))
            }
            _ => Err(ExtendUnsupported::Vertex(v).into()),
        }
    }

    /// The edge's curve and its direction out of the edge at its end `v`.
    fn carried(&self, e: EdgeId, v: VertexId) -> Result<(Curve, Vec3), LocalError> {
        let edge = self.work.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            return Err(ExtendUnsupported::Vertex(v).into());
        };
        let [a, b] = edge.ends();
        let out = if a == b {
            return Err(ExtendUnsupported::Vertex(v).into());
        } else if b == v {
            curve.jet::<1>(interval.max(), Approach::Below).d[0]
        } else {
            curve.jet::<1>(interval.min(), Approach::Above).d[0] * -1.0
        };
        Ok((curve.clone(), out))
    }

    /// Where `k`, followed from `from` in the direction `out`, first crosses `wall` past
    /// `from`, within the work box.
    fn reach(
        &mut self,
        k: &Curve,
        from: Point3,
        out: Vec3,
        wall: &Surface,
    ) -> Result<Option<Point3>, LocalError> {
        let t = k.invert(from, None)?.foot().at;
        let vel = k.jet::<1>(t, Approach::Above).d[0];
        let length = match k.domain().period() {
            Some(p) => p,
            None => self.corners[0].distance(self.corners[7]) / vel.length().max(f64::MIN_POSITIVE),
        };
        let ce = if vel.dot(out) >= 0.0 {
            Extent1d::new(t, t + length)
        } else {
            Extent1d::new(t - length, t)
        };
        let Some(ce) = ce else {
            return Ok(None);
        };
        let se = self.work.extent(wall, &self.corners)?;
        self.work.calls += 1;
        let hits = intersect_curve(
            k,
            &ce,
            wall,
            &se,
            self.work.res,
            self.work.budget,
            self.work.stop,
        )?;
        let tol = self.work.tol;
        Ok(hits
            .iter()
            .filter_map(|h| match h {
                CurveSurfaceHit::Point { point, .. } => Some(*point),
                CurveSurfaceHit::Overlap { .. } => None,
            })
            .filter(|p| (*p - from).dot(out) > tol * out.length())
            .min_by(|a, b| a.distance(from).total_cmp(&b.distance(from))))
    }

    /// The edge's curve (its new one when given, turned to run as the old one did) over its
    /// new ends; a closed edge takes a full turn.
    fn span(
        &self,
        e: EdgeId,
        new: Option<&Curve>,
        p0: Point3,
        p1: Point3,
        closed: bool,
    ) -> Result<(Curve, Extent1d), LocalError> {
        let edge = self.work.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve {
            curve: old,
            interval,
        } = &edge.geometry().shape
        else {
            return Err(ExtendUnsupported::Curve(e).into());
        };
        let mut curve = new.unwrap_or(old).clone();
        let old_dir = old.jet::<1>(interval.min(), Approach::Above).d[0];
        let mut t0 = curve.invert(p0, None)?.foot().at;
        if curve.jet::<1>(t0, Approach::Above).d[0].dot(old_dir) < 0.0 {
            curve = curve.reversed();
            t0 = curve.invert(p0, None)?.foot().at;
        }
        let t1 = match curve.domain().period() {
            Some(per) if closed => t0 + per,
            Some(per) => {
                let mut t1 = curve.invert(p1, None)?.foot().at;
                while t1 <= t0 {
                    t1 += per;
                }
                while t1 > t0 + per {
                    t1 -= per;
                }
                t1
            }
            None => curve.invert(p1, None)?.foot().at,
        };
        if !closed && p0.distance(p1) <= self.work.tol {
            return Err(ExtendRefusal::Flips(e).into());
        }
        match Extent1d::new(t0, t1) {
            Some(ivl) if t1 > t0 => Ok((curve, ivl)),
            _ => Err(ExtendRefusal::Flips(e).into()),
        }
    }
}

/// Where a picked edge's end goes.
enum End {
    Moves(Point3),
    Adds(Added),
}

/// Below this sine two axes are taken as parallel.
const SQUARE: f64 = 1.0e-9;

/// Where an edge added at `v` between the neighbour `n` and the picked edge `e` goes in the
/// face's loops, and its sense: it runs from `v` out to the wall.
fn slot(
    body: &Brep,
    face: FaceId,
    n: EdgeId,
    e: EdgeId,
    v: VertexId,
) -> Result<(usize, usize, Sense), LocalError> {
    let f = body.face(face).ok_or_else(|| absent(face.into()))?;
    for (li, lp) in f.loops().enumerate() {
        let uses: Vec<_> = lp.uses().collect();
        let next = uses.iter().cycle().skip(1);
        for (i, (&a, &b)) in uses.iter().zip(next).enumerate() {
            let (ea, eb) = (a.record().edge, b.record().edge);
            if a.end().id() != v || b.start().id() != v {
                continue;
            }
            if ea == n && eb == e {
                return Ok((li, i + 1, Sense::Forward));
            }
            if ea == e && eb == n {
                return Ok((li, i + 1, Sense::Reversed));
            }
        }
    }
    Err(ExtendUnsupported::Vertex(v).into())
}

/// The draft of the plan, finished.
fn build(
    body: &Brep,
    plan: &Plan,
    cx: &mut Cx<'_>,
) -> Result<(Brep, scx_brep::Changes), LocalError> {
    let mut draft = body.edit();
    for (v, p) in &plan.vertices {
        let rec = draft.vertex_mut(*v).ok_or_else(|| absent((*v).into()))?;
        rec.point = *p;
        rec.accuracy = None;
    }
    for (e, (curve, interval)) in &plan.edges {
        let geom: &mut EdgeGeom = draft.edge_mut(*e).ok_or_else(|| absent((*e).into()))?;
        geom.shape = EdgeShape::Curve {
            curve: curve.clone(),
            interval: *interval,
        };
        geom.accuracy = None;
    }
    // Added edges, last slot first within a loop so earlier positions hold.
    let mut order: Vec<&Added> = plan.added.iter().collect();
    order.sort_by_key(|a| (a.face, a.slot.0, core::cmp::Reverse(a.slot.1)));
    for a in order {
        let from = body
            .vertex(a.at)
            .ok_or_else(|| absent(a.at.into()))?
            .point();
        let w = draft.add_vertex(VertexRecord::new(a.to))?;
        let line: Curve = Line::through(from, a.to)?.into();
        let unit = Extent1d::new(0.0, 1.0).ok_or(LocalDefect::NoBox)?;
        let g = draft.add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: line,
                interval: unit,
            },
            [a.at, w],
        ))?;
        let geom = draft
            .edge_mut(a.edge)
            .ok_or_else(|| absent(a.edge.into()))?;
        for end in &mut geom.ends {
            if *end == a.at {
                *end = w;
            }
        }
        let (li, at, sense) = a.slot;
        let placed = draft.edit_face(a.face, |rec| {
            rec.loops.get_mut(li).is_some_and(|lp| {
                let fits = at <= lp.uses.len();
                if fits {
                    lp.uses
                        .insert(at, EdgeUse::new(g, sense, UseGeom::Point(Point2::ORIGIN)));
                }
                fits
            })
        });
        if placed != Some(true) {
            return Err(absent(a.face.into()));
        }
    }
    for f in &plan.faces {
        draft
            .write_pcurves(*f, cx.doc)
            .map_err(LocalDefect::Pcurves)?;
    }
    draft
        .finish(cx.doc)
        .map_err(|u| LocalDefect::Finish(u.cause).into())
}

/// Each plane face's loops, read back from the result in the plane's own coordinates, are a
/// region: no two of their segments cross or touch.
fn check_loops(body: &Brep, faces: &BTreeSet<FaceId>) -> Result<(), LocalError> {
    for &f in faces {
        let face = body.face(f).ok_or_else(|| absent(f.into()))?;
        let Surface::Plane(pl) = face.surface() else {
            continue;
        };
        let fr = pl.frame();
        let (o, x, y, z) = (
            fr.origin(),
            fr.x().as_vec(),
            fr.y().as_vec(),
            fr.z().as_vec(),
        );
        let at = |p: Point3| Point2::new((p - o).dot(x), (p - o).dot(y));
        let mut loops: Vec<Vec<Segment>> = Vec::new();
        for lp in face.loops() {
            let mut segs = Vec::new();
            for u in lp.uses() {
                let edge = u.edge();
                let (s, e) = (u.start().point(), u.end().point());
                let seg = match edge.shape() {
                    EdgeShape::Curve {
                        curve: Curve::Line(_),
                        ..
                    } => Segment::line(at(s), at(e)),
                    EdgeShape::Curve {
                        curve: Curve::Circle(c),
                        ..
                    } => {
                        let turn =
                            c.frame().z().as_vec().dot(z) * c.sense().sign() * u.sense().sign();
                        let sense = if turn > 0.0 {
                            Sense::Forward
                        } else {
                            Sense::Reversed
                        };
                        let centre = at(c.frame().origin());
                        if u.start().id() == u.end().id() {
                            Segment::circle(centre, c.radius().mm(), sense)
                        } else {
                            Segment::arc(centre, at(s), at(e), sense)
                        }
                    }
                    _ => return Err(ExtendUnsupported::Unchecked(f).into()),
                };
                segs.push(seg);
            }
            loops.push(segs);
        }
        if loops.is_empty() {
            continue;
        }
        let outer = loops.remove(0);
        match Region::new(outer, loops, body.resolution()) {
            Ok(_) => {}
            Err(PlanarError::Undecided { .. }) => {
                return Err(ExtendUnsupported::Unchecked(f).into());
            }
            Err(_) => return Err(ExtendRefusal::Crosses(f).into()),
        }
    }
    Ok(())
}
