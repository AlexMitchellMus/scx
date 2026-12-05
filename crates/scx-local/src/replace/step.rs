// Written for solidcorex. Apache-2.0.
//! A step wall across an edge between two faces of one plane that the change moves apart
//! along their normal (the pin's WR-530 addendum: `offset_geometry_creation::is_step_across_edge`
//! and `create_step_wall`, the wall's ends closed as `step_gaps::close_loop_gap` closes them).
//!
//! A block whose top is split in two, one piece moved up: the two pieces' planes stay parallel
//! and no longer meet, so their edge has no section. The pin puts a ruled wall between the two
//! offset edges (the old edge moved along each face's normal). Between planes and for a
//! straight edge that wall is the plane through the old edge and the faces' normal, and every
//! corner is where three planes meet, closed form:
//!
//! - The edge stays on the first face (`faces[0]`), now between it and the wall, along the
//!   first face's new plane; a new edge runs between the wall and the second face along the
//!   second face's.
//! - Each end joins exactly three edges: the step edge and one edge on each face, both on one
//!   third face (`sides`), a plane that is not parallel to the wall. The end vertex stays with
//!   the first face's edge, where the first face, the side and the wall meet; a new vertex
//!   takes the second face's edge, where the second face, the side and the wall meet; a new
//!   edge between the two runs between the side and the wall.
//!
//! Anything else (a curved edge or face, a fourth edge at an end, the pin's
//! `split_edges_at_step_corners`) leaves the edge refused as before.

use std::collections::BTreeSet;

use scx_brep::{
    Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, Fin, LoopRecord, Origin,
    UseGeom, VertexId, VertexRecord,
};
use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

use super::flip::{meet, place, plane, rewire};
use super::{Work, absent};
use crate::error::{LocalDefect, LocalError};

/// A step across one edge, planned (module docs).
pub(super) struct Step {
    /// The edge; it stays with `faces[0]` and the wall.
    pub(super) edge: EdgeId,
    /// The two faces of the old plane; the second's use of the edge goes to the new edge.
    pub(super) faces: [FaceId; 2],
    /// The edge's two ends, first to last.
    pub(super) ends: [End; 2],
}

/// One end of a step.
#[derive(Clone, Copy)]
pub(super) struct End {
    /// The end vertex; it stays with `first`.
    pub(super) v: VertexId,
    /// The third face, and its edges on the step's first and second faces.
    pub(super) side: FaceId,
    pub(super) first: EdgeId,
    pub(super) second: EdgeId,
    /// The corner on the first face's new plane (the vertex's place) and on the second's
    /// (the new vertex's).
    pub(super) high: Point3,
    pub(super) low: Point3,
}

impl Step {
    /// The vertex places the step sets: each end at its first corner.
    pub(super) fn places(&self) -> impl Iterator<Item = (VertexId, Point3)> + '_ {
        self.ends.iter().map(|x| (x.v, x.high))
    }

    /// The end vertices.
    pub(super) fn vertices(&self) -> impl Iterator<Item = VertexId> + '_ {
        self.ends.iter().map(|x| x.v)
    }

    /// Where edge `e` now ends, an end vertex for the second face's edge there, moved to
    /// the new vertex's place.
    pub(super) fn lowered(&self, e: EdgeId) -> impl Iterator<Item = (VertexId, Point3)> + '_ {
        self.ends
            .iter()
            .filter(move |x| x.second == e)
            .map(|x| (x.v, x.low))
    }

    /// The edge's new line, from its first end to its second.
    pub(super) fn line(&self) -> Result<Curve, LocalError> {
        let [a, b] = self.ends;
        Ok(Curve::Line(
            Line::new(a.high, b.high - a.high).map_err(LocalDefect::Curve)?,
        ))
    }
}

impl Work<'_, '_> {
    /// The steps among the changed edges (module docs).
    pub(super) fn steps(&self, changed: &BTreeSet<EdgeId>) -> Result<Vec<Step>, LocalError> {
        let body = self.body;
        let mut out: Vec<Step> = Vec::new();
        for &e in changed {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            let ends = edge.geometry().ends;
            let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
                continue;
            };
            if !matches!(curve, Curve::Line(_)) {
                continue;
            }
            if ends[0] == ends[1] {
                continue;
            }
            let fins: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
            let [f0, f1] = fins[..] else {
                continue;
            };
            if f0 == f1 {
                continue;
            }
            let old = |f: FaceId| body.face(f).and_then(|x| plane(x.surface()));
            let (Some(o0), Some(o1)) = (old(f0), old(f1)) else {
                continue;
            };
            let (Some(n0), Some(n1)) = (plane(self.surface_of(f0)?), plane(self.surface_of(f1)?))
            else {
                continue;
            };
            let at = [curve.point(interval.min()), curve.point(interval.max())];
            // One plane before, two parallel planes apart after.
            if !self.one_plane(o0, o1, at) || !self.apart(n0, n1, at) {
                continue;
            }
            let run = at[1] - at[0];
            let Some(wall_normal) = n0.1.cross(run).normalized() else {
                continue;
            };
            let wall = (at[0], *wall_normal);
            let mut found = Vec::with_capacity(2);
            for &v in &ends {
                match self.step_end(e, v, [f0, f1], [n0, n1], wall, at)? {
                    Some(end) => found.push(end),
                    None => break,
                }
            }
            if let [a, b] = found[..]
                && a.side != b.side
            {
                out.push(Step {
                    edge: e,
                    faces: [f0, f1],
                    ends: [a, b],
                });
            }
        }
        // An end shared by two steps has more than one change: those stay as they are.
        let mut seen: BTreeSet<VertexId> = BTreeSet::new();
        let mut shared: BTreeSet<VertexId> = BTreeSet::new();
        for v in out.iter().flat_map(Step::vertices) {
            if !seen.insert(v) {
                shared.insert(v);
            }
        }
        out.retain(|s| s.vertices().all(|v| !shared.contains(&v)));
        Ok(out)
    }

    /// Whether the planes `a` and `b` are one plane over the edge `at`.
    fn one_plane(&self, a: (Point3, Vec3), b: (Point3, Vec3), at: [Point3; 2]) -> bool {
        self.planes_line(a, b, at).is_none()
            && at.iter().all(|p| {
                (*p - a.0).dot(a.1).abs() <= self.tol && (*p - b.0).dot(b.1).abs() <= self.tol
            })
    }

    /// Whether the planes `a` and `b` are parallel over the edge `at` and more than the
    /// tolerance apart.
    fn apart(&self, a: (Point3, Vec3), b: (Point3, Vec3), at: [Point3; 2]) -> bool {
        self.planes_line(a, b, at).is_none() && (b.0 - a.0).dot(a.1).abs() > self.tol
    }

    /// The end `v` of step edge `e` (faces `faces`, new planes `planes`, the wall plane
    /// `wall`); `None` where the end is not one this step closes.
    fn step_end(
        &self,
        e: EdgeId,
        v: VertexId,
        faces: [FaceId; 2],
        planes: [(Point3, Vec3); 2],
        wall: (Point3, Vec3),
        at: [Point3; 2],
    ) -> Result<Option<End>, LocalError> {
        let body = self.body;
        let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let others: Vec<EdgeId> = vx
            .edges()
            .map(scx_brep::Edge::id)
            .filter(|&x| x != e)
            .collect();
        let [x, y] = others[..] else {
            return Ok(None);
        };
        let faces_of = |x: EdgeId| -> Vec<FaceId> {
            body.edge(x)
                .map_or_else(Vec::new, |ed| ed.fins().map(|f| f.face).collect())
        };
        let (fx, fy) = (faces_of(x), faces_of(y));
        let [g0, g1] = faces;
        let [p0, p1] = planes;
        let (first, second, fa, fb) = if fx.contains(&g0) && fy.contains(&g1) {
            (x, y, fx, fy)
        } else if fy.contains(&g0) && fx.contains(&g1) {
            (y, x, fy, fx)
        } else {
            return Ok(None);
        };
        let side_of = |fs: &[FaceId], own: FaceId| -> Option<FaceId> {
            match fs {
                [a, b] if *a == own && *b != own => Some(*b),
                [a, b] if *b == own && *a != own => Some(*a),
                _ => None,
            }
        };
        let (Some(s), Some(s2)) = (side_of(&fa, g0), side_of(&fb, g1)) else {
            return Ok(None);
        };
        if s != s2 || faces.contains(&s) {
            return Ok(None);
        }
        let Some(side) = plane(self.surface_of(s)?) else {
            return Ok(None);
        };
        // The side's line with the wall, met with each face's new plane.
        let Some(line) = self.planes_line(side, wall, at) else {
            return Ok(None);
        };
        let (Some(high), Some(low)) = (meet(line, p0, self.tol), meet(line, p1, self.tol)) else {
            return Ok(None);
        };
        Ok(Some(End {
            v,
            side: s,
            first,
            second,
            high,
            low,
        }))
    }
}

/// Writes the steps into `draft` (module docs), the edges' and end vertices' new places
/// already written; the walls made.
pub(super) fn build(draft: &mut Draft, steps: &[Step]) -> Result<Vec<FaceId>, LocalError> {
    let mut walls = Vec::new();
    for s in steps {
        walls.push(build_one(draft, s)?);
    }
    Ok(walls)
}

fn build_one(draft: &mut Draft, s: &Step) -> Result<FaceId, LocalError> {
    let lineage = |_| absent(s.edge.into());
    let unit = Extent1d::new(0.0, 1.0).ok_or_else(|| absent(s.edge.into()))?;
    let line = |p: Point3, q: Point3| -> Result<EdgeShape, LocalError> {
        Ok(EdgeShape::Curve {
            curve: Curve::Line(Line::new(p, q - p).map_err(LocalDefect::Curve)?),
            interval: unit,
        })
    };
    let [a, b] = s.ends;
    // The new vertices, with the second face's edges.
    let mut lows = [a.v; 2];
    for (w, x) in lows.iter_mut().zip(&s.ends) {
        *w = draft.add_vertex(VertexRecord::new(x.low))?;
        draft.derive(*w, Origin::Vertex(x.v)).map_err(lineage)?;
        rewire(draft, x.v, *w, Some(x.second))?;
    }
    // The second face's new edge, in place of its use of the step edge.
    let low = draft.add_edge(EdgeGeom::new(line(a.low, b.low)?, lows))?;
    draft.derive(low, Origin::Edge(s.edge)).map_err(lineage)?;
    let [f0, f1] = s.faces;
    let mut first_sense = None;
    let mut second_sense = None;
    for (f, slot) in [(f0, &mut first_sense), (f1, &mut second_sense)] {
        let rec = draft.face_mut(f).ok_or_else(|| absent(f.into()))?;
        for u in rec.loops.iter_mut().flat_map(|l| l.uses.iter_mut()) {
            if u.edge == s.edge {
                *slot = Some(u.sense);
                if f == f1 {
                    u.edge = low;
                }
            }
        }
    }
    let (Some(s0), Some(s1)) = (first_sense, second_sense) else {
        return Err(absent(s.edge.into()));
    };
    // The edges up each end's side.
    let mut ups = [s.edge; 2];
    for ((up, x), &w) in ups.iter_mut().zip(&s.ends).zip(&lows) {
        *up = draft.add_edge(EdgeGeom::new(line(x.high, x.low)?, [x.v, w]))?;
        draft.derive(*up, Origin::Vertex(x.v)).map_err(lineage)?;
        let sense = place(draft, x.side, [x.first, x.second], *up, x.v)?;
        draft
            .adjacency_mut(*up)
            .ok_or_else(|| absent((*up).into()))?
            .fins
            .push(Fin::new(x.side, sense));
    }
    let [up0, up1] = ups;
    // The wall's loop runs against the first face along the step edge, against the second
    // along the new edge, and against each side up its edge.
    let placeholder = UseGeom::Point(Point2::new(0.0, 0.0));
    let (uses, corners) = if s0 == Sense::Forward {
        // the step edge v1 -> v0, up v0 -> w0, the new edge w0 -> w1, down w1 -> v1
        (
            [
                (s.edge, Sense::Reversed),
                (up0, Sense::Forward),
                (low, Sense::Forward),
                (up1, Sense::Reversed),
            ],
            [b.high, a.high, a.low, b.low],
        )
    } else {
        // the step edge v0 -> v1, up v1 -> w1, the new edge w1 -> w0, down w0 -> v0
        (
            [
                (s.edge, Sense::Forward),
                (up1, Sense::Forward),
                (low, Sense::Reversed),
                (up0, Sense::Reversed),
            ],
            [a.high, b.high, b.low, a.low],
        )
    };
    let sides_of = draft
        .face(f0)
        .ok_or_else(|| absent(f0.into()))?
        .record()
        .sides;
    // The wall's normal, from its loop (the corners in loop order, about the front).
    let [c0, c1, c2, _] = corners;
    let normal = (c1 - c0).cross(c2 - c1);
    let frame = Frame::new(c0, normal, c1 - c0).ok_or_else(|| absent(s.edge.into()))?;
    let face = draft.add_face(FaceRecord::new(
        Surface::Plane(Plane::new(frame)),
        sides_of,
        vec![LoopRecord::new(
            uses.iter()
                .map(|&(e, sense)| EdgeUse::new(e, sense, placeholder.clone()))
                .collect(),
        )],
    ))?;
    draft.derive(face, Origin::Edge(s.edge)).map_err(lineage)?;
    // The fins (the wall's own came with it): the step edge leaves the second face, and the
    // new edge has the second face's.
    draft
        .adjacency_mut(s.edge)
        .ok_or_else(|| absent(s.edge.into()))?
        .fins
        .retain(|f| f.face != f1);
    draft
        .adjacency_mut(low)
        .ok_or_else(|| absent(low.into()))?
        .fins
        .insert(0, Fin::new(f1, s1));
    Ok(face)
}
