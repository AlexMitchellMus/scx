// Written for solidcorex. Apache-2.0.
//! The thicken (research 80 §6e, row `OF5`): [`thicken`] makes a sheet into a solid of one
//! thickness.
//!
//! **Built:** a sheet of one plane face, bounded by lines, arcs and circles. Its solid is a
//! prism: the face kept, a copy of it moved along the face's natural normal, and a wall on
//! every edge (a plane on a line, a cylinder about the circle's axis on an arc or a circle).
//! The records carry their lineage: the copy and its edges and vertices are
//! [`Origin::Offset`] of the sheet's, each wall [`Origin::Edge`] of its edge and each edge
//! between the two faces [`Origin::Vertex`] of its vertex. [`Thicken::Both`] first moves the
//! sheet back by its inside part (the face is then modified, not created).
//!
//! **Not built** (research 80 `OF5 as built`): a sheet of several faces, a curved sheet (the
//! offset of a curved face is `offset_faces`' work, its walls ruled between the two edges),
//! an edge of another kind.

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{
    Brep, Draft, EdgeGeom, EdgeId, EdgeShape, Entity, FaceId, FaceRecord, Origin, RegionId,
    ShellId, ShellRecord, VertexId,
};
use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Plane, Surface};

use crate::error::{JoinWhy, OffsetDefect, OffsetError, OffsetUnsupported, SheetWhy};
use crate::join::Join;

/// Which way, and how far, a sheet is thickened: along its face's natural normal (`Out`),
/// against it (`In`), or both.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Thicken {
    /// The solid on the natural normal's side of the sheet, this thick.
    Out(Length),
    /// The solid on the other side, this thick.
    In(Length),
    /// The solid on the side of the sheet's plane that `point` is on, this thick. The side
    /// is named by a place, not by the surface's natural normal, so the result moves with the
    /// sheet: a mirror turns the natural normal to the image of the old back side (a sheet
    /// records no side of its own), but the image of `point` is on the image of the side.
    Toward {
        /// A point off the sheet's plane, by more than the resolution.
        point: Point3,
        /// The thickness.
        thickness: Length,
    },
    /// The solid on both sides: `out` along the natural normal, `inside` against it.
    Both {
        /// The part along the natural normal.
        out: Length,
        /// The part against it.
        inside: Length,
    },
}

impl Thicken {
    /// The solid's span along the natural normal, from the sheet: `[low, high]`, mm.
    fn span(self) -> [f64; 2] {
        match self {
            Self::Out(t) => [0.0, t.mm()],
            Self::In(t) => [-t.mm(), 0.0],
            // The side is read at the plane; the span is the thickness on the natural side.
            Self::Toward { thickness, .. } => [0.0, thickness.mm()],
            Self::Both { out, inside } => [-inside.mm(), out.mm()],
        }
    }

    /// `Out` or `In` for a `Toward`, by which side of the plane (through `origin`, normal
    /// `n`) the point is on; any other kind as it is.
    fn along(self, origin: Point3, n: Vec3, zone: f64) -> Result<Self, OffsetError> {
        let Self::Toward { point, thickness } = self else {
            return Ok(self);
        };
        let distance = (point - origin).dot(n);
        if !distance.is_finite() || distance.abs() <= zone {
            Err(OffsetError::SideOnPlane { distance })
        } else if distance > 0.0 {
            Ok(Self::Out(thickness))
        } else {
            Ok(Self::In(thickness))
        }
    }

    /// The parts as given, each of which must be finite and not negative.
    fn parts(self) -> [f64; 2] {
        match self {
            Self::Out(t) | Self::In(t) | Self::Toward { thickness: t, .. } => [t.mm(), t.mm()],
            Self::Both { out, inside } => [out.mm(), inside.mm()],
        }
    }
}

/// The result kind of [`thicken`]: nothing is skipped.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Thickened {}

/// The sheet's one face and its plane's natural normal: a body of no solid, one face on a
/// plane, every edge a line or a circle used once.
pub(crate) fn one_plane(body: &Brep) -> Result<(FaceId, Vec3), OffsetError> {
    if body.regions().any(scx_brep::Region::is_solid) {
        return Err(OffsetError::NotSheet);
    }
    let count = body.faces().len();
    let face = match body.faces().next() {
        Some(f) if count == 1 => f,
        _ => return Err(sheet(SheetWhy::Faces { count })),
    };
    let Surface::Plane(pl) = face.surface() else {
        return Err(sheet(SheetWhy::NotPlane { face: face.id() }));
    };
    for edge in body.edges() {
        let kind = matches!(
            edge.shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_) | Curve::Circle(_),
                ..
            }
        );
        if !kind || edge.fins().len() != 1 {
            return Err(sheet(SheetWhy::Edge { edge: edge.id() }));
        }
    }
    Ok((face.id(), pl.frame().z().as_vec()))
}

fn sheet(why: SheetWhy) -> OffsetError {
    OffsetError::Unsupported(OffsetUnsupported::Sheet(why))
}

fn defect() -> OffsetError {
    OffsetError::Defect(OffsetDefect::Geometry)
}

/// `sheet` made a solid `how` thick (module docs). `join` is how the walls of a curved
/// sheet would join; a plane sheet's walls meet its faces at right angles, so only
/// [`Join::Round`]'s refusal reads it.
///
/// The work in the report is one unit per record written.
///
/// # Errors
///
/// - [`OffsetError::Thickness`] for a part not finite or negative, or a total within the
///   resolution of zero; [`OffsetError::OtherDocument`]; [`OffsetError::NotSheet`] for a
///   body with a solid;
/// - [`OffsetError::Unsupported`]: [`SheetWhy`] for a sheet not built, [`Join::Round`];
/// - [`OffsetError::Defect`].
pub fn thicken(
    sheet_body: &Brep,
    how: Thicken,
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Done<Thickened>, OffsetError> {
    let [low, high] = how.span();
    for p in how.parts() {
        if !p.is_finite() || p < 0.0 {
            return Err(OffsetError::Thickness { value: p });
        }
    }
    if high - low <= sheet_body.resolution().zone().mm() {
        return Err(OffsetError::Thickness { value: high - low });
    }
    if sheet_body.resolution() != cx.doc.resolution() {
        return Err(OffsetError::OtherDocument);
    }
    if join == Join::Round {
        return Err(OffsetError::Unsupported(OffsetUnsupported::Join {
            edge: None,
            why: JoinWhy::Round,
        }));
    }
    let (f, n) = one_plane(sheet_body)?;
    let origin = match sheet_body.face(f).map(scx_brep::Face::surface) {
        Some(Surface::Plane(pl)) => pl.frame().origin(),
        _ => return Err(defect()),
    };
    let how = how.along(origin, n, sheet_body.resolution().zone().mm())?;
    let [low, high] = how.span();
    // The face stays where it is unless both sides grow: then it moves back first, in the
    // same draft, so the face is modified and every id kept.
    let (shift, up) = if low < 0.0 && high > 0.0 {
        (Some(n * low), high - low)
    } else if high > 0.0 {
        (None, high)
    } else {
        (None, low)
    };
    let base = match shift {
        Some(by) => moved(sheet_body, by, cx)?,
        None => sheet_body.clone(),
    };
    let copy = moved(&base, n * up, cx)?;
    let mut draft = sheet_body.edit();
    if let Some(by) = shift {
        draft
            .transform(&Affine::translation(by), cx.doc)
            .map_err(|e| OffsetError::Defect(OffsetDefect::Transform(e)))?;
    }
    let work = prism(&mut draft, &base, &copy, f, n, up > 0.0, cx)?;
    let (made, changes) = draft
        .finish(cx.doc)
        .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))?;
    Ok(Done::new(made, changes, Report::empty(work)))
}

/// `body` moved by `by`, every id kept.
fn moved(body: &Brep, by: Vec3, cx: &Cx<'_>) -> Result<Brep, OffsetError> {
    let mut draft = body.edit();
    draft
        .transform(&Affine::translation(by), cx.doc)
        .map_err(|e| OffsetError::Defect(OffsetDefect::Transform(e)))?;
    draft
        .finish(cx.doc)
        .map(|(b, _)| b)
        .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))
}

/// Writes into `draft` (of `base`, same ids) the prism between `base`'s face `f` and its
/// moved `copy` (same ids), the copy on the natural normal `n`'s side when `ahead`. Returns
/// the records written.
fn prism(
    draft: &mut Draft,
    base: &Brep,
    copy: &Brep,
    f: FaceId,
    n: Vec3,
    ahead: bool,
    cx: &Cx<'_>,
) -> Result<u64, OffsetError> {
    let table = |e| OffsetError::Defect(OffsetDefect::Table(e));
    let lineage = |e| OffsetError::Defect(OffsetDefect::Lineage(e));
    let face = base.face(f).ok_or_else(defect)?;
    let outside = face.record().sides[0];
    let region: RegionId = draft.add_region(true).map_err(table)?;
    let solid: ShellId = draft.add_shell(ShellRecord::new(region)).map_err(table)?;
    let mut work: u64 = 2;
    // The copies of the vertices, and the edge from each vertex to its copy.
    let mut vcopy: std::collections::BTreeMap<VertexId, (VertexId, EdgeId)> =
        std::collections::BTreeMap::new();
    for v in base.vertices() {
        let moved = copy.vertex(v.id()).ok_or_else(defect)?;
        let nv = draft.add_vertex(moved.record().clone()).map_err(table)?;
        draft
            .derive(nv, Origin::Offset(Entity::Vertex(v.id())))
            .map_err(lineage)?;
        let (p, q) = (v.point(), moved.point());
        let line = Line::new(p, q - p).map_err(|_| defect())?;
        let unit = Extent1d::new(0.0, 1.0).ok_or_else(defect)?;
        let up = draft
            .add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: Curve::Line(line),
                    interval: unit,
                },
                [v.id(), nv],
            ))
            .map_err(table)?;
        draft.derive(up, Origin::Vertex(v.id())).map_err(lineage)?;
        vcopy.insert(v.id(), (nv, up));
        work += 2;
    }
    let mut ecopy: std::collections::BTreeMap<EdgeId, EdgeId> = std::collections::BTreeMap::new();
    for e in base.edges() {
        let moved = copy.edge(e.id()).ok_or_else(defect)?;
        let g = moved.geometry();
        let [a, b] = e.ends();
        let (Some(&(na, _)), Some(&(nb, _))) = (vcopy.get(&a), vcopy.get(&b)) else {
            return Err(defect());
        };
        let mut rec = EdgeGeom::new(g.shape.clone(), [na, nb]);
        rec.accuracy.clone_from(&g.accuracy);
        let ne = draft.add_edge(rec).map_err(table)?;
        draft
            .derive(ne, Origin::Offset(Entity::Edge(e.id())))
            .map_err(lineage)?;
        ecopy.insert(e.id(), ne);
        work += 1;
    }
    // The walls, each with its front away from the solid.
    let walls_sides = [outside, solid];
    let mut copy_loops: Vec<Vec<(EdgeId, Sense)>> = Vec::new();
    for lp in face.loops() {
        let mut cl = Vec::with_capacity(lp.len());
        for u in lp.uses() {
            let e = u.edge();
            let (start, end) = (u.start(), u.end());
            let (Some(&(_, up_a)), Some(&(_, up_b)), Some(&e2)) = (
                vcopy.get(&start.id()),
                vcopy.get(&end.id()),
                ecopy.get(&e.id()),
            ) else {
                return Err(defect());
            };
            let s = u.sense();
            let surface = wall(e.shape(), start.point(), end.point(), s, n)?;
            let uses = if ahead {
                vec![
                    (e.id(), s),
                    (up_b, Sense::Forward),
                    (e2, s.reversed()),
                    (up_a, Sense::Reversed),
                ]
            } else {
                vec![
                    (up_a, Sense::Forward),
                    (e2, s),
                    (up_b, Sense::Reversed),
                    (e.id(), s.reversed()),
                ]
            };
            let loops = draft
                .exact_loops(&surface, &[uses], cx.doc)
                .map_err(|e| OffsetError::Defect(OffsetDefect::Pcurve(e)))?;
            let w = draft
                .add_face(FaceRecord::new(surface, walls_sides, loops))
                .map_err(table)?;
            draft.derive(w, Origin::Edge(e.id())).map_err(lineage)?;
            work += 1;
            cl.push((e2, s));
        }
        copy_loops.push(cl);
    }
    let top = copy.face(f).ok_or_else(defect)?;
    let surface = top.surface().clone();
    let loops = draft
        .exact_loops(&surface, &copy_loops, cx.doc)
        .map_err(|e| OffsetError::Defect(OffsetDefect::Pcurve(e)))?;
    let (top_sides, base_sides) = if ahead {
        ([outside, solid], [solid, outside])
    } else {
        ([solid, outside], [outside, solid])
    };
    let nf = draft
        .add_face(FaceRecord::new(surface, top_sides, loops))
        .map_err(table)?;
    draft
        .derive(nf, Origin::Offset(Entity::Face(f)))
        .map_err(lineage)?;
    work += 1;
    draft.face_mut(f).ok_or_else(defect)?.sides = base_sides;
    Ok(work)
}

/// The wall on the use of an edge of `shape` from `a` to `b` in `sense`, on a face of
/// natural normal `n`: its front to the right of the use's travel seen from `n`, which is
/// away from the face's material on either loop kind.
fn wall(
    shape: &EdgeShape,
    a: Point3,
    b: Point3,
    sense: Sense,
    n: Vec3,
) -> Result<Surface, OffsetError> {
    match shape {
        EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        } => {
            let d = b - a;
            let frame = Frame::new(a, d.cross(n), d).ok_or_else(defect)?;
            Ok(Surface::Plane(Plane::new(frame)))
        }
        EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        } => {
            let cf = c.frame();
            // The use turns counter-clockwise about `n` or clockwise.
            let ccw = cf.z().as_vec().dot(n) * c.sense().sign() * sense.sign() > 0.0;
            let centre = cf.origin();
            // The seam at the counter-clockwise-first end, so an arc runs from u = 0.
            let first = if ccw { a } else { b };
            let x = first - centre;
            let frame = Frame::new(centre, n, x).ok_or_else(defect)?;
            let side = if ccw { Sense::Forward } else { Sense::Reversed };
            let cyl = Cylinder::new(frame, c.radius(), side).map_err(|_| defect())?;
            Ok(Surface::Cylinder(cyl))
        }
        _ => Err(defect()),
    }
}
