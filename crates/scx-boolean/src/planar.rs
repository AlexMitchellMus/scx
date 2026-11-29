// Written for solidcorex. Apache-2.0.
//! [`planar`]: the 2-D Boolean of two coplanar sheets (research 75 §7 BO17).
//!
//! Each operand is read as regions on `scx-planar`: one [`Region`] per face, in the plane of
//! `a`'s first face (the result's front looks along that plane's normal). The operation is
//! the arrangement of the two boundaries, with no 3-D intersection stage:
//!
//! 1. **Atoms.** Every loop segment becomes pieces of a quarter turn or less (a line is one,
//!    an arc or a circle several), each with its exact conic form for `scx_planar::crossings`.
//! 2. **Cuts.** Every pair of atoms whose boxes meet is crossed; each meet, and the two ends
//!    of each shared stretch, cuts both atoms. Points within the resolution of each other
//!    are one vertex, and an operand's own ends are the vertices they sit at.
//! 3. **Sides.** The pieces between cuts are grouped where two lie on one curve. Each group
//!    knows, for each operand, the faces on its left and on its right: from the operand's own
//!    uses of it (a region's loops run with its material on the left), or, where only the
//!    other operand has it, the faces that contain it.
//! 4. **Select.** The operation picks the groups with the result on one side only, directed
//!    so it is on the left; every other group is interior or outside and dropped.
//! 5. **Loops and regions.** The kept pieces are traced into loops (at a vertex where
//!    several leave, the first met turning clockwise from the way back, ties broken by
//!    curvature), consecutive pieces on one line or circle joined where nothing else meets,
//!    and each outer loop takes the holes inside it as a [`Region`].
//! 6. **Faces.** Each region is a planar face of a sheet in `a`'s plane, its loops given
//!    exact pcurves by the draft ([`Draft::exact_loops`]); lineage names the faces of each
//!    operand that lie on its left.
//!
//! Nothing the operands do not already say is decided by a tolerance but the resolution
//! (vertex clustering and the planarity of the faces read); a tangent direction tie at a
//! vertex (two kept pieces leaving at one angle) falls to curvature.

use core::f64::consts::TAU;
use std::collections::BTreeMap;

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{
    Brep, Changes, Document, Draft, EdgeGeom, EdgeId, EdgeShape, Entity, FaceId, FaceRecord,
    Origin, RegionId, ShellRecord, VertexId, VertexRecord,
};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, RegionBooleanError, RegionOp, Segment, boolean};
use scx_surface::{Plane, Surface};

use crate::boolean::{BooleanOp, NoItems};
use crate::error::{BooleanError, BooleanRefusal, BooleanUnsupported};
use crate::geom::Side;

#[cfg(test)]
mod tests;

/// The Boolean `op` of the coplanar sheets `a` and `b`, as one sheet of planar faces built
/// from a new draft: its faces lie in the plane of `a`'s first face (of `b`'s when `a` has
/// none), front along that face's normal, each with exact pcurves.
///
/// Both operands are read as sets of regions: every face must be a plane within the
/// resolution of the reference plane, bounded by lines and circular arcs, and a face's
/// loops must form a [`Region`] there. Faces of one operand may share edges (their union
/// is then what the operand covers). An empty answer (an intersection of sheets that do not
/// overlap, say) is a body with no faces. Lineage names, for each result face, the faces of
/// each operand that lie on its boundary's left.
///
/// # Errors
///
/// - [`BooleanRefusal::OtherDocument`] for an operand finished under another resolution
///   than `cx.doc`'s.
/// - [`BooleanRefusal::NotCoplanarSheet`] for a face that is not a plane in the reference
///   plane, and [`BooleanRefusal::BadProfile`] for a face whose loops are no region there.
/// - [`BooleanUnsupported::PlanarEdge`] for an edge that is neither a line nor a circle.
/// - [`BooleanUnsupported::PlanarUndecided`] where the certified crossings or a point test
///   cannot settle a meet within the resolution, or where the result's loops are no region
///   (a hole touching its outer loop at a point).
/// - [`BooleanError::Exhausted`], [`BooleanError::Cancelled`], and [`BooleanError::Defect`]
///   when the result's draft does not finish.
pub fn planar(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, BooleanError> {
    let res = cx.doc.resolution();
    for (side, body) in Side::BOTH.into_iter().zip([a, b]) {
        if body.resolution() != res {
            return Err(BooleanError::Refused(BooleanRefusal::OtherDocument {
                operand: side.operand(),
            }));
        }
    }
    let mut budget = cx.budget();
    let frame = reference(a, b).unwrap_or(Frame::WORLD);
    let sides = Pair {
        a: read(a, Side::A, &frame, res)?,
        b: read(b, Side::B, &frame, res)?,
    };
    let regions = overlay(&sides, op, res, &mut budget, cx.stop)?;
    let (body, changes) = sheet(&regions, &sides, &frame, *cx.doc)?;
    Ok(Done::new(body, changes, Report::empty(budget.used())))
}

// ---------------------------------------------------------------------------------------
// Reading the operands.

/// One face of an operand as a region in the reference plane.
struct Piece {
    face: FaceId,
    region: Region,
}

/// The plane of the first face of `a`, else of `b`: the frame of the first plane found.
fn reference(a: &Brep, b: &Brep) -> Option<Frame> {
    [a, b].into_iter().find_map(|body| {
        body.faces().find_map(|f| match f.surface() {
            Surface::Plane(p) => Some(*p.frame()),
            _ => None,
        })
    })
}

/// `p` in the frame's plane: its coordinates and its height above.
pub(crate) fn local(frame: &Frame, p: Point3) -> (Point2, f64) {
    let d = p - frame.origin();
    (
        Point2::new(d.dot(*frame.x()), d.dot(*frame.y())),
        d.dot(*frame.z()),
    )
}

fn read(
    body: &Brep,
    side: Side,
    frame: &Frame,
    res: Resolution,
) -> Result<Vec<Piece>, BooleanError> {
    let mut out = Vec::new();
    for face in body.faces() {
        let region = face_region(face, side, frame, res)?;
        out.push(Piece {
            face: face.id(),
            region,
        });
    }
    Ok(out)
}

/// `face` of `side` as a region of the plane `frame`: each loop's uses as lines and
/// circular arcs, each in the plane within the zone.
pub(crate) fn face_region(
    face: scx_brep::Face<'_>,
    side: Side,
    frame: &Frame,
    res: Resolution,
) -> Result<Region, BooleanError> {
    let zone = res.zone().mm();
    let id = face.id();
    let off = |at| {
        BooleanError::Refused(BooleanRefusal::NotCoplanarSheet {
            operand: side.operand(),
            face: at,
        })
    };
    if !matches!(face.surface(), Surface::Plane(_)) {
        return Err(off(id));
    }
    let mut loops: Vec<Vec<Segment>> = Vec::new();
    for lp in face.loops() {
        let mut segs = Vec::with_capacity(lp.len());
        for u in lp.uses() {
            let (s, h) = local(frame, u.start().point());
            let (e, he) = local(frame, u.end().point());
            if h.abs() > zone || he.abs() > zone {
                return Err(off(id));
            }
            let unsupported = |edge| {
                BooleanError::Unsupported(BooleanUnsupported::PlanarEdge {
                    operand: side.operand(),
                    edge,
                })
            };
            let edge = u.edge();
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                return Err(unsupported(edge.id()));
            };
            match curve {
                Curve::Line(_) => segs.push(Segment::line(s, e)),
                Curve::Circle(c) => {
                    let f = c.frame();
                    let r = c.radius().mm();
                    let (centre, hc) = local(frame, f.origin());
                    let (px, hx) = local(frame, f.origin() + *f.x() * r);
                    let (_, hy) = local(frame, f.origin() + *f.y() * r);
                    if hc.abs() > zone || hx.abs() > zone || hy.abs() > zone {
                        return Err(off(id));
                    }
                    let _ = px;
                    // Counter-clockwise about the reference z along the use.
                    let flips = [
                        c.sense() == Sense::Reversed,
                        u.sense() == Sense::Reversed,
                        f.z().dot(*frame.z()) < 0.0,
                    ];
                    let ccw = flips.into_iter().filter(|&b| b).count() % 2 == 0;
                    let sense = if ccw { Sense::Forward } else { Sense::Reversed };
                    let [e0, e1] = edge.ends();
                    let whole = e0 == e1 && interval.max() - interval.min() > TAU - 1e-9;
                    segs.push(if whole {
                        Segment::circle(centre, r, sense)
                    } else {
                        Segment::arc(centre, s, e, sense)
                    });
                }
                _ => return Err(unsupported(edge.id())),
            }
        }
        loops.push(segs);
    }
    let mut it = loops.into_iter();
    let Some(outer) = it.next() else {
        return Err(off(id));
    };
    Region::new(outer, it.collect(), res).map_err(|_| {
        BooleanError::Refused(BooleanRefusal::BadProfile {
            operand: side.operand(),
            face: id,
        })
    })
}

// ---------------------------------------------------------------------------------------
// The overlay, on scx-planar.

/// A value for each operand.
#[derive(Debug, Clone, Default)]
pub(crate) struct Pair<T> {
    pub(crate) a: T,
    pub(crate) b: T,
}

impl<T> Pair<T> {
    pub(crate) const fn get(&self, side: Side) -> &T {
        match side {
            Side::A => &self.a,
            Side::B => &self.b,
        }
    }
}

/// A result region with the faces of each operand on its boundary's left.
struct Built {
    region: Region,
    faces: Pair<Vec<usize>>,
}

/// The regions of `op` over the operands' faces.
fn overlay(
    sides: &Pair<Vec<Piece>>,
    op: BooleanOp,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Built>, BooleanError> {
    let op = match op {
        BooleanOp::Union => RegionOp::Union,
        BooleanOp::Subtract => RegionOp::Subtract,
        BooleanOp::Intersect => RegionOp::Intersect,
    };
    let pieces = boolean(
        &regions(&sides.a),
        &regions(&sides.b),
        op,
        res,
        budget,
        stop,
    )
    .map_err(of_region)?;
    Ok(pieces
        .into_iter()
        .map(|p| {
            let [a, b] = p.left;
            Built {
                region: p.region,
                faces: Pair { a, b },
            }
        })
        .collect())
}

/// The Boolean's error for a region Boolean's.
pub(crate) fn of_region(e: RegionBooleanError) -> BooleanError {
    match e {
        RegionBooleanError::Exhausted(x) => BooleanError::of_budget(x),
        RegionBooleanError::Stopped => BooleanError::Cancelled,
        RegionBooleanError::Undecided => {
            BooleanError::Unsupported(BooleanUnsupported::PlanarUndecided)
        }
        _ => BooleanError::Defect(crate::error::BooleanDefect::Build),
    }
}

// ---------------------------------------------------------------------------------------
// The sheet.

fn sheet(
    built: &[Built],
    sides: &Pair<Vec<Piece>>,
    frame: &Frame,
    doc: Document,
) -> Result<(Brep, Changes), BooleanError> {
    let defect = || BooleanError::Defect(crate::error::BooleanDefect::Draft);
    let mut draft = Draft::new();
    let surface = Surface::Plane(Plane::new(*frame));
    let mut vertices: BTreeMap<(u64, u64), VertexId> = BTreeMap::new();
    for b in built {
        let loops = core::iter::once(b.region.outer()).chain(b.region.holes());
        let mut uses_of = Vec::new();
        for l in loops {
            let mut uses = Vec::new();
            for s in l.segments() {
                uses.push(edge(&mut draft, &mut vertices, frame, s).ok_or_else(defect)?);
            }
            uses_of.push(uses);
        }
        let records = draft
            .exact_loops(&surface, &uses_of, &doc)
            .map_err(|_| BooleanError::Defect(crate::error::BooleanDefect::Build))?;
        // One shell for each face: the shell of a sheet is a connected set of faces.
        let outside = draft
            .add_shell(ShellRecord::new(RegionId::OUTSIDE))
            .map_err(|_| defect())?;
        let face = draft
            .add_face(FaceRecord::new(
                surface.clone(),
                [outside, outside],
                records,
            ))
            .map_err(|_| defect())?;
        for side in Side::BOTH {
            for &f in b.faces.get(side) {
                let piece = sides.get(side).get(f).ok_or_else(defect)?;
                let from = Origin::Operand(side.operand(), Entity::Face(piece.face));
                draft.derive(face, from).map_err(|_| defect())?;
            }
        }
    }
    draft
        .finish(&doc)
        .map_err(|_| BooleanError::Defect(crate::error::BooleanDefect::Build))
}

/// The place of a plane point in space.
fn place(frame: &Frame, p: Point2) -> Point3 {
    frame.origin() + (*frame.x() * p.x + *frame.y() * p.y)
}

fn vertex(
    draft: &mut Draft,
    vertices: &mut BTreeMap<(u64, u64), VertexId>,
    frame: &Frame,
    p: Point2,
) -> Option<VertexId> {
    let key = (p.x.to_bits(), p.y.to_bits());
    if let Some(&v) = vertices.get(&key) {
        return Some(v);
    }
    let v = draft.add_vertex(VertexRecord::new(place(frame, p))).ok()?;
    vertices.insert(key, v);
    Some(v)
}

/// The edge of `s` and the sense of the use that runs along it.
fn edge(
    draft: &mut Draft,
    vertices: &mut BTreeMap<(u64, u64), VertexId>,
    frame: &Frame,
    s: &Segment,
) -> Option<(EdgeId, Sense)> {
    match *s {
        Segment::Line { start, end } => {
            let (vs, ve) = (
                vertex(draft, vertices, frame, start)?,
                vertex(draft, vertices, frame, end)?,
            );
            let (p, q) = (place(frame, start), place(frame, end));
            let line = Line::new(p, q - p).ok()?;
            let unit = Extent1d::new(0.0, 1.0)?;
            let shape = EdgeShape::Curve {
                curve: Curve::Line(line),
                interval: unit,
            };
            Some((
                draft.add_edge(EdgeGeom::new(shape, [vs, ve])).ok()?,
                Sense::Forward,
            ))
        }
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let (vs, ve) = (
                vertex(draft, vertices, frame, start)?,
                vertex(draft, vertices, frame, end)?,
            );
            let (first, last) = if sense == Sense::Forward {
                (start, end)
            } else {
                (end, start)
            };
            let r = 0.5 * (dist(centre, first) + dist(centre, last));
            let sweep = turn(centre, first, last);
            let from = *frame.x() * (first.x - centre.x) + *frame.y() * (first.y - centre.y);
            let f = Frame::new(place(frame, centre), *frame.z(), from)?;
            let circle = Circle::new(f, Length::from_mm(r), Sense::Forward).ok()?;
            let interval = Extent1d::new(0.0, sweep)?;
            let ends = if sense == Sense::Forward {
                [vs, ve]
            } else {
                [ve, vs]
            };
            let shape = EdgeShape::Curve {
                curve: Curve::Circle(circle),
                interval,
            };
            Some((draft.add_edge(EdgeGeom::new(shape, ends)).ok()?, sense))
        }
        Segment::Circle {
            centre,
            radius,
            sense,
        } => {
            let seam = Point2::new(centre.x + radius, centre.y);
            let v = vertex(draft, vertices, frame, seam)?;
            let f = Frame::new(place(frame, centre), *frame.z(), *frame.x())?;
            let circle = Circle::new(f, Length::from_mm(radius), Sense::Forward).ok()?;
            let interval = Extent1d::new(0.0, TAU)?;
            let shape = EdgeShape::Curve {
                curve: Curve::Circle(circle),
                interval,
            };
            Some((draft.add_edge(EdgeGeom::new(shape, [v, v])).ok()?, sense))
        }
        _ => None,
    }
}

/// The regions of one operand's pieces.
fn regions(side: &[Piece]) -> Vec<&Region> {
    side.iter().map(|p| &p.region).collect()
}

/// The distance between two plane points.
pub(crate) fn dist(p: Point2, q: Point2) -> f64 {
    let (dx, dy) = (p.x - q.x, p.y - q.y);
    (dx * dx + dy * dy).sqrt()
}

fn angle(c: Point2, p: Point2) -> f64 {
    fmath::atan2(p.y - c.y, p.x - c.x)
}

/// The counter-clockwise turn from `a` to `b` about `c`, in `(0, 2 pi]`.
fn turn(c: Point2, a: Point2, b: Point2) -> f64 {
    let t = (angle(c, b) - angle(c, a)).rem_euclid(TAU);
    if t <= 0.0 { TAU } else { t }
}
