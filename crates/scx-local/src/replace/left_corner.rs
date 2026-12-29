// Written for solidcorex. Apache-2.0.
//! The corner a parted touch leaves to walls that all stay (row PF11531).
//!
//! One vertex stands for a corner and the line it touches while the two are within the resolution, and
//! then it is off one of them. Parted ([`crate::part`]), each is its own again. A side with a moved face
//! is placed by the replacement; one whose faces all stay is placed by nothing, and a bar's corner would
//! be left where the touch had it, off the bar's own planes. So it is put where they meet, if that is the
//! resolution or more clear of the faces that moved away. Nearer, the two would be too close to be two,
//! and the corner stays where the one vertex stood, within the resolution of its planes.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, Draft, EdgeId, EdgeShape, FaceId, UseGeom, VertexId};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::extent1d::Extent1d;
use scx_num::tol::rounding_of_copies;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

use super::reach::three_planes;

/// `w` put on its planes, where it is a corner of three straight edges between three plane faces of `body`
/// that all stay, and stands off them by more than rounding and no more than one vertex may. Its edges
/// end there, each on the line of its two planes. Anything else is left as it is.
///
/// `v` is the vertex of `body` that `w` was parted from, `new` the moved faces' surfaces, and `ends` the
/// ends of the draft's edges at the parted vertices.
pub(crate) fn put(
    body: &Brep,
    draft: &mut Draft,
    [v, w]: [VertexId; 2],
    ends: &BTreeMap<EdgeId, [VertexId; 2]>,
    new: &BTreeMap<FaceId, Surface>,
) -> Option<()> {
    let edges: Vec<(EdgeId, usize)> = (ends.iter())
        .flat_map(|(&e, at)| (0..).zip(at).filter(|k| *k.1 == w).map(move |k| (e, k.0)))
        .collect();
    let mut faces = BTreeSet::new();
    for &(e, _) in &edges {
        faces.extend(body.edge(e)?.fins().map(|f| f.face));
    }
    if edges.len() != 3 || faces.len() != 3 || faces.iter().any(|f| new.contains_key(f)) {
        return None;
    }
    let mut planes: Vec<&Plane> = Vec::with_capacity(3);
    for &f in &faces {
        let Surface::Plane(p) = body.face(f)?.surface() else {
            return None;
        };
        planes.push(p);
    }
    let &[a, b, c] = planes.as_slice() else {
        return None;
    };
    let old = draft.vertex(w)?.point();
    // Measured about the old place, so that no coordinate far from the origin is multiplied.
    let normals = [a, b, c].map(|p| p.frame().z().as_vec());
    let heights = [a, b, c].map(|p| (p.frame().origin() - old).dot(p.frame().z().as_vec()));
    let by: Vec3 = three_planes(normals, heights)?;
    let size = old.to_array().iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    let rounding = rounding_of_copies(size).mm();
    let off = by.length();
    if off.is_nan() || off <= rounding || off > body.resolution().xsect().mm() {
        return None;
    }
    let to = old + by;
    let left: BTreeSet<FaceId> = (body.vertex(v)?.edges())
        .flat_map(|e| e.fins().map(|f| f.face))
        .collect();
    for s in left.iter().filter_map(|f| new.get(f)) {
        let Surface::Plane(p) = s else {
            return None;
        };
        let clear = (to - p.frame().origin()).dot(p.frame().z().as_vec()).abs();
        if clear + 2.0 * rounding < body.resolution().zone().mm() {
            return None;
        }
    }
    let mut runs = BTreeMap::new();
    for (e, k) in edges {
        runs.insert(e, run(body, draft, (e, k), to, rounding)?);
    }
    // Its image on each face is a line of the same parameter, or the corner stays.
    let mut images: BTreeMap<(FaceId, EdgeId), UseGeom> = BTreeMap::new();
    for &f in &faces {
        let face = draft.face(f)?;
        let Surface::Plane(plane) = face.surface() else {
            return None;
        };
        for u in face.record().loops.iter().flat_map(|l| &l.uses) {
            let Some((line, _)) = runs.get(&u.edge) else {
                continue;
            };
            let straight = UseGeom::Pcurve {
                curve: Curve2::Line(image(plane, line)?),
                interval: runs.get(&u.edge)?.1,
            };
            if !matches!(
                &u.geom,
                UseGeom::Pcurve {
                    curve: Curve2::Line(_),
                    ..
                }
            ) {
                return None;
            }
            images.insert((f, u.edge), straight);
        }
    }
    for &f in &faces {
        for u in (draft.face_mut(f)?.loops.iter_mut()).flat_map(|l| &mut l.uses) {
            if let Some(image) = images.get(&(f, u.edge)) {
                u.geom = image.clone();
            }
        }
    }
    for (e, (line, interval)) in runs {
        draft.edge_mut(e)?.shape = EdgeShape::Curve {
            curve: Curve::Line(line),
            interval,
        };
    }
    draft.vertex_mut(w)?.point = to;
    Some(())
}

/// The edge `e` of two planes as it ends in the corner `to`, its end `k`: its own line where that passes
/// there, and else the line of the planes, whose parameter is the old one's. (Run to the shared vertex,
/// the old line may lean.) `None` where the edge is not straight, or its other end is off the line.
fn run(
    body: &Brep,
    draft: &Draft,
    (e, k): (EdgeId, usize),
    to: Point3,
    rounding: f64,
) -> Option<(Line, Extent1d)> {
    let edge = draft.edge(e)?;
    let EdgeShape::Curve {
        curve: Curve::Line(own),
        ..
    } = &edge.geometry().shape
    else {
        return None;
    };
    let far = draft.vertex(*edge.geometry().ends.get(1 - k)?)?.point();
    let at = |line: &Line, p: Point3| {
        let along = line.direction();
        (p - line.origin()).dot(along) / along.dot(along)
    };
    let t = at(own, to);
    let line = if own.point(t).distance(to) <= 4.0 * rounding {
        *own
    } else {
        let mut normals =
            (body.edge(e)?.fins()).filter_map(|f| match body.face(f.face)?.surface() {
                Surface::Plane(p) => Some(p.frame().z().as_vec()),
                _ => None,
            });
        let along = normals.next()?.cross(normals.next()?);
        let speed = own
            .direction()
            .length()
            .copysign(along.dot(own.direction()));
        let along = along * (speed / along.length());
        Line::new(to - along * t, along).ok()?
    };
    let end = at(&line, far);
    if line.point(end).distance(far) > body.resolution().zone().mm() {
        return None;
    }
    let run = if k == 0 {
        Extent1d::new(t, end)
    } else {
        Extent1d::new(end, t)
    };
    Some((line, run?))
}

/// `line` in the coordinates of the plane it lies on.
fn image(plane: &Plane, line: &Line) -> Option<Line2> {
    let frame = plane.frame();
    let flat = |v: Vec3| Vec2::new(v.dot(frame.x().as_vec()), v.dot(frame.y().as_vec()));
    let from = flat(line.origin() - frame.origin());
    Line2::new(Point2::new(from.x, from.y), flat(line.direction())).ok()
}
