// Written for solidcorex. Apache-2.0. Ported from solidcore's `query/edge_contacts.rs` (#23816).
//! Where one body's straight edges meet another body, read-only: an edge lying on the other's
//! planar face in an open inside corner ([`edges_on_faces`]), and edges of the two lying side
//! by side with the faces beside them flush ([`flush_edges`]). For an application that offers
//! the places two parts could be joined (a weld's joint picking): it computes nothing itself
//! and is named after nothing the application joins.
//!
//! Each body is read on its own: [`side_edges`] reads one body's straight edges with the
//! planes and inward directions of their faces, and [`edges_on_faces`] tests them against the
//! other body's faces, so neither body is copied and every id stays the body's own.
//!
//! Planar faces and straight edges only. Any other face or edge, a seam, a sheet's border and
//! an edge of three faces is no candidate and is passed over; a query that fails is the
//! caller's error, never taken for no contact.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `side_edges(k, b, tol)`, a line by `is_line(k, 9, tol)` (also a spline that is straight) | [`side_edges`]: a [`Curve::Line`] edge only; a spline edge is no candidate |
//! | a face's plane from `face_normal_at_edge` and its first edge's first vertex | the plane's own frame, its normal turned out of the material by the regions ([`outward_normal`]); a face with no material side (a sheet's) is no candidate |
//! | `tol` and `reach` as bare `f64`, `Ok(empty)` for one that is not usable | [`Length`]s, [`BodyqRefusal::Tolerance`] for one that is not (a reach of 0 is allowed) |
//! | `point_on_face(.., tol)` | [`face_contains`] at the body's coincidence (a face holds its own edges); the probe past the edge steps ten tolerances and four zones, so it clears that coincidence |
//! | the crossings of a face's edges with the plane square to the stretch, by the kernel's curve/plane solve | `scx_surface::intersect_curve` of each boundary edge's curve with that plane |
//! | `edge_inward` | [`edge_inward`] (PF14) |
//! | `flush_edges` | [`flush_edges`], the same arithmetic, on [`SideEdge`]s |

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3};
use scx_surface::{CurveSurfaceHit, Plane, Surface, intersect_curve};

use crate::error::{BodyqDefect, BodyqError, BodyqRefusal};
use crate::reads::{face_contains, outward_normal};
use crate::straight::edge_inward;

/// A planar face's plane: a point of it and its outward unit normal.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FacePlane {
    /// A point of the face's plane.
    pub point: Point3,
    /// The face's outward unit normal.
    pub normal: UnitVec3,
}

impl FacePlane {
    /// The signed distance of `p` from the plane along the normal.
    #[must_use]
    pub fn height(&self, p: Point3) -> f64 {
        self.normal.dot(p - self.point)
    }

    fn foot(&self, p: Point3) -> Point3 {
        p - *self.normal * self.height(p)
    }
}

/// A straight edge between two vertices with exactly two faces, both planar, neither on both
/// sides of it (not a seam), and the unit direction into each face from the edge's middle.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SideEdge {
    /// The edge.
    pub edge: EdgeId,
    /// Its start and end points.
    pub ends: [Point3; 2],
    /// Its two faces with their planes.
    pub faces: [(FaceId, FacePlane); 2],
    /// The direction into each of `faces`.
    pub inward: [UnitVec3; 2],
}

/// A straight edge of one body lying on a planar face of the other in an open inside corner.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EdgeOnFace {
    /// The edge (an id of the edges' body).
    pub edge: EdgeId,
    /// The face beside the edge that faces `face` (the edges' body).
    pub against: FaceId,
    /// The other face beside the edge, rising from `face` (the edges' body).
    pub rising: FaceId,
    /// The face the edge lies on (the faces' body).
    pub face: FaceId,
    /// The stretch of the edge over `face`, its two ends on the edge.
    pub run: [Point3; 2],
    /// The distance from `face`'s plane at the run's ends, along its outward normal; negative
    /// where the edge lies inside the faces' body.
    pub gap: [f64; 2],
}

/// An edge of each body side by side: a face beside each facing the other, the other faces
/// beside them flush (in one plane, within the tolerance).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FlushEdges {
    /// The edge of the first body, then of the second.
    pub edges: [EdgeId; 2],
    /// The flush faces beside them, the first body's first.
    pub flush: [FaceId; 2],
    /// The stretch the two edges share, its ends on the first body's edge.
    pub run: [Point3; 2],
    /// The gap across the facing faces at the run's ends, from the first body's facing face;
    /// negative where the bodies overlap.
    pub gap: [f64; 2],
}

fn refused(r: BodyqRefusal) -> BodyqError {
    BodyqError::Refused(r)
}

/// A tolerance: finite and above 0. A reach: finite and not negative.
fn usable(tol: Length, reach: Option<Length>) -> Result<(f64, f64), BodyqError> {
    let tol = tol.mm();
    let reach = reach.map_or(0.0, Length::mm);
    if tol.is_finite() && tol > 0.0 && reach.is_finite() && reach >= 0.0 {
        Ok((tol, reach))
    } else {
        Err(refused(BodyqRefusal::Tolerance))
    }
}

/// Face `f`'s plane when it is planar and has a material side: the plane's origin, its normal
/// turned out of the material. `None` (no candidate) for a face that is not planar or has no
/// material side (a sheet's).
fn plane_of(body: &Brep, f: FaceId) -> Result<Option<FacePlane>, BodyqError> {
    let Some(face) = body.face(f) else {
        return Err(refused(BodyqRefusal::NoEntity {
            entity: scx_brep::Entity::Face(f),
        }));
    };
    let Surface::Plane(plane) = face.surface() else {
        return Ok(None);
    };
    let normal = match outward_normal(body, f, Point2::new(0.0, 0.0)) {
        Ok(Some(n)) => n,
        Ok(None) | Err(BodyqError::Refused(BodyqRefusal::NoMaterialSide { .. })) => {
            return Ok(None);
        }
        Err(e) => return Err(e),
    };
    let Some(normal) = normal.normalized() else {
        return Ok(None);
    };
    Ok(Some(FacePlane {
        point: plane.frame().origin(),
        normal,
    }))
}

/// The straight edges of `body` longer than `tol` between two vertices, with exactly two
/// faces, both planar with a material side, neither on both sides of the edge. Any other edge
/// (curved, a collapsed one, a seam, a sheet's border, an edge of three faces) is no candidate
/// and is passed over.
///
/// # Errors
///
/// [`BodyqRefusal::Tolerance`] for a tolerance that is not finite and above 0; the errors of
/// [`edge_inward`] and of the face reads: a failure there is returned, not taken for a
/// non-candidate.
pub fn side_edges(body: &Brep, tol: Length, cx: &mut Cx<'_>) -> Result<Vec<SideEdge>, BodyqError> {
    let (tol, _) = usable(tol, None)?;
    let mut out = Vec::new();
    for e in body.edges() {
        let EdgeShape::Curve { curve, .. } = e.shape() else {
            continue;
        };
        if !matches!(curve, Curve::Line(_)) {
            continue;
        }
        let ends = [e.start().point(), e.end().point()];
        if (ends[1] - ends[0]).length() <= tol {
            continue;
        }
        // Two faces, neither on both sides of the edge: a seam is no candidate.
        let mut faces: Vec<FaceId> = Vec::new();
        let mut seam = false;
        for fin in e.fins() {
            seam |= faces.contains(&fin.face);
            if !faces.contains(&fin.face) {
                faces.push(fin.face);
            }
        }
        let [f0, f1] = faces[..] else {
            continue;
        };
        if seam || e.fins().len() != 2 {
            continue;
        }
        let (Some(p0), Some(p1)) = (plane_of(body, f0)?, plane_of(body, f1)?) else {
            continue;
        };
        let id = e.id();
        let inward = [
            edge_inward(body, id, f0, cx)?,
            edge_inward(body, id, f1, cx)?,
        ];
        out.push(SideEdge {
            edge: id,
            ends,
            faces: [(f0, p0), (f1, p1)],
            inward,
        });
    }
    Ok(out)
}

/// The edges among `edges` (another body's, from [`side_edges`]) lying on planar faces of
/// `faces_body`, no farther from the face's plane than `reach` at either end of the stretch
/// over the face, in an open inside corner: the edge's face that faces the face most faces it,
/// the other rises off it, and the face goes on past the edge on the air side. Each stretch of
/// an edge over a face is its own entry.
///
/// # Errors
///
/// [`BodyqRefusal::Tolerance`] for a `tol` that is not finite and above 0 or a `reach` that is
/// not finite and not negative; the errors of the face reads and the boundary crossings.
pub fn edges_on_faces(
    faces_body: &Brep,
    edges: &[SideEdge],
    reach: Length,
    tol: Length,
    cx: &mut Cx<'_>,
) -> Result<Vec<EdgeOnFace>, BodyqError> {
    let (tol, reach) = usable(tol, Some(reach))?;
    let mut planes = Vec::new();
    for f in faces_body.faces() {
        if let Some(p) = plane_of(faces_body, f.id())? {
            planes.push((f.id(), p));
        }
    }
    let mut out = Vec::new();
    for side in edges {
        let [p0, p1] = side.ends;
        for &(f, plane) in &planes {
            let n = plane.normal;
            // The face beside the edge that faces `f` most lies against it; the other rises.
            let [f0, f1] = side.faces;
            let [i0, i1] = side.inward;
            let c = usize::from(f0.1.normal.dot(*n) > f1.1.normal.dot(*n));
            let ((against, pc), (rising, pr)) = if c == 0 { (f0, f1) } else { (f1, f0) };
            let (nc, nr) = (pc.normal, pr.normal);
            if nc.dot(*n) >= 0.0 || nr.dot(*n) <= nc.dot(*n) {
                continue;
            }
            // An edge wholly beyond reach of the plane on one side is no candidate.
            let (h0, h1) = (plane.height(p0), plane.height(p1));
            if (h0 > reach && h1 > reach) || (h0 < -reach && h1 < -reach) {
                continue;
            }
            let (rise, into_against) = if c == 0 { (i1, i0) } else { (i0, i1) };
            // Convex at the edge and rising off the face: open air between `rising` and the face.
            if rise.dot(*nc) >= 0.0 || rise.dot(*n) <= 0.0 {
                continue;
            }
            for [t0, t1] in runs_on_face(faces_body, f, &plane, [p0, p1], tol, cx)? {
                let run = [lerp(p0, p1, t0), lerp(p0, p1, t1)];
                let gap = run.map(|p| plane.height(p));
                if gap.iter().any(|g| g.abs() > reach) {
                    continue;
                }
                // Off the edge on the air side the face must go on, or there is no corner. The
                // step is taken in the face's plane, so a plate leaning on its edge is probed
                // on the face too.
                let Some(away) = (*into_against - *n * into_against.dot(*n)).normalized() else {
                    continue;
                };
                let mid = plane.foot(lerp(run[0], run[1], 0.5));
                // The step must clear what the body reads as on the face: its coincidence (at
                // most the resolution's zone) as well as the pin's ten tolerances.
                let step = 10.0 * tol + 4.0 * faces_body.resolution().zone().mm();
                let probe = mid - *away * step;
                let mut budget = cx.budget();
                if !face_contains(faces_body, f, probe, &mut budget, cx.stop)? {
                    continue;
                }
                out.push(EdgeOnFace {
                    edge: side.edge,
                    against,
                    rising,
                    face: f,
                    run,
                    gap,
                });
            }
        }
    }
    Ok(out)
}

/// Edges of two bodies (each from [`side_edges`]) side by side within `reach` over the stretch
/// they share, a face beside each facing the other within `reach`, and the other faces beside
/// them flush: the other edge in their plane within `tol`. A pair is kept only when it holds
/// measured from either edge, so swapping the two lists gives the same pairs, each entry's
/// fields swapped (its run and gap then measured from the other edge).
///
/// # Errors
///
/// [`BodyqRefusal::Tolerance`] for a `tol` that is not finite and above 0 or a `reach` that is
/// not finite and not negative.
pub fn flush_edges(
    a: &[SideEdge],
    b: &[SideEdge],
    reach: Length,
    tol: Length,
) -> Result<Vec<FlushEdges>, BodyqError> {
    let (tol, reach) = usable(tol, Some(reach))?;
    let mut out = Vec::new();
    for sa in a {
        for sb in b {
            for i in 0..2 {
                for j in 0..2 {
                    let (Some((run, gap, flush)), Some(_)) = (
                        side_by_side(sa, sb, [i, j], reach, tol),
                        side_by_side(sb, sa, [j, i], reach, tol),
                    ) else {
                        continue;
                    };
                    out.push(FlushEdges {
                        edges: [sa.edge, sb.edge],
                        flush,
                        run,
                        gap,
                    });
                }
            }
        }
    }
    Ok(out)
}

/// Measured from `sa`: the stretch of `sa` that `sb` shares, both edges within `reach` of each
/// other at its ends, `sa`'s face `facing[0]` and `sb`'s face `facing[1]` facing each other with
/// `sb`'s edge within `reach` of the first's plane, and the other faces flush (`sb`'s edge
/// within `tol` of `sa`'s other face's plane). The run's ends on `sa` and the gap from its
/// facing face.
fn side_by_side(
    sa: &SideEdge,
    sb: &SideEdge,
    facing: [usize; 2],
    reach: f64,
    tol: f64,
) -> Option<([Point3; 2], [f64; 2], [FaceId; 2])> {
    let [p0, p1] = sa.ends;
    let along = p1 - p0;
    let length = along.length();
    let dir = along.normalized()?;
    let [q0, q1] = sb.ends;
    let (s0, s1) = (dir.dot(q0 - p0), dir.dot(q1 - p0));
    if (s1 - s0).abs() <= tol {
        return None;
    }
    let (lo, hi) = (s0.min(s1).max(0.0), s0.max(s1).min(length));
    if hi - lo <= tol {
        return None;
    }
    let on_b = |s: f64| lerp(q0, q1, (s - s0) / (s1 - s0));
    let on_a = |s: f64| p0 + *dir * s;
    if [lo, hi]
        .iter()
        .any(|&s| (on_b(s) - on_a(s)).length() > reach)
    {
        return None;
    }
    let [i, j] = facing;
    let ((_, fa), (flush_a, ta)) = (*sa.faces.get(i)?, *sa.faces.get(1 - i)?);
    let ((_, fb), (flush_b, tb)) = (*sb.faces.get(j)?, *sb.faces.get(1 - j)?);
    if fa.normal.dot(*fb.normal) >= 0.0 || ta.normal.dot(*tb.normal) <= 0.0 {
        return None;
    }
    if [lo, hi].iter().any(|&s| ta.height(on_b(s)).abs() > tol) {
        return None;
    }
    let gap = [lo, hi].map(|s| fa.height(on_b(s)));
    if gap.iter().any(|g| g.abs() > reach) {
        return None;
    }
    Some(([on_a(lo), on_a(hi)], gap, [flush_a, flush_b]))
}

/// The intervals of `t` in [0, 1] where the foot of `p0 + t (p1 - p0)` on `plane` lies on face
/// `f`. The segment is cut where face `f`'s boundary edges cross the plane through it square to
/// the face, and each piece is tested at its middle, so a narrow stretch of the face or a narrow
/// hole in it is found wherever it lies.
fn runs_on_face(
    body: &Brep,
    f: FaceId,
    plane: &FacePlane,
    [p0, p1]: [Point3; 2],
    tol: f64,
    cx: &mut Cx<'_>,
) -> Result<Vec<[f64; 2]>, BodyqError> {
    let (a, z) = (plane.foot(p0), plane.foot(p1));
    let along = z - a;
    let length = along.length();
    let (Some(dir), Some(across)) = (along.normalized(), plane.normal.cross(along).normalized())
    else {
        return Ok(Vec::new());
    };
    let Some(frame) = Frame::new(a, *across, *dir) else {
        return Ok(Vec::new());
    };
    let cutting = Surface::Plane(Plane::new(frame));
    // A box of the plane's own parameters that holds every point of the body and of the stretch.
    let reach = body
        .bounding_box()
        .map_or(0.0, |b| b.max_distance_to_point(a))
        * 2.0
        + length
        + 1.0;
    let se = Extent2d::from_corners(Point2::new(-reach, -reach), Point2::new(reach, reach))
        .ok_or(BodyqError::Defect(BodyqDefect::Ray))?;
    let Some(face) = body.face(f) else {
        return Ok(Vec::new());
    };
    let mut edges: Vec<EdgeId> = face.uses().map(|u| u.edge().id()).collect();
    edges.sort_unstable();
    edges.dedup();
    let mut cuts = vec![0.0, 1.0];
    for id in edges {
        let Some(e) = body.edge(id) else { continue };
        // An edge without a curve is a point: it crosses nothing.
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let ce = Extent1d::new(interval.min(), interval.max())
            .ok_or(BodyqError::Defect(BodyqDefect::Ray))?;
        let mut budget = cx.budget();
        let hits = intersect_curve(
            curve,
            &ce,
            &cutting,
            &se,
            body.resolution(),
            &mut budget,
            cx.stop,
        )
        .map_err(|err| BodyqError::of_surface(err, f))?;
        for h in hits {
            if let CurveSurfaceHit::Point { point, .. } = h {
                let t = dir.dot(point - a) / length;
                if t > 0.0 && t < 1.0 {
                    cuts.push(t);
                }
            }
        }
    }
    cuts.sort_by(f64::total_cmp);
    let mut runs: Vec<[f64; 2]> = Vec::new();
    for w in cuts.windows(2) {
        let &[t0, t1] = w else { continue };
        if (t1 - t0) * length <= tol {
            continue;
        }
        let mid = lerp(a, z, 0.5 * (t0 + t1));
        let mut budget = cx.budget();
        if !face_contains(body, f, mid, &mut budget, cx.stop)? {
            continue;
        }
        match runs.last_mut() {
            Some(last) if (t0 - last[1]) * length <= tol => last[1] = t1,
            _ => runs.push([t0, t1]),
        }
    }
    Ok(runs)
}

fn lerp(a: Point3, b: Point3, t: f64) -> Point3 {
    a + (b - a) * t
}
