// Written for solidcorex. Apache-2.0.
//! [`tessellate`]: a body's faces triangulated on its [`wireframe`](crate::wireframe)
//! (research 72 TS2, TS3).
//!
//! A planar face is a constrained Delaunay triangulation ([`crate::cdt`]) of its loops'
//! edge polylines in the plane's `uv`, with no point added. A cylinder, cone, sphere or
//! torus face is triangulated in its own `uv` with interior points, refined until every
//! triangle is within the chord ([`crate::curved`]). Either way every triangle side on the
//! boundary is a polyline segment, so two faces meeting at an edge use the same indices
//! and a closed body gives a closed mesh by construction. NURBS and procedural faces are
//! meshed through their nets with a proved bound ([`crate::grid`]).

use scx_brep::{Brep, EdgeShape, Face, FaceId, FaceSide};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface, SurfaceKind};

use crate::cdt::{CdtError, triangulate};
use crate::curved::{Corners, Lines, Points, Rules, SLACK, curved_face, gather, refine};
use crate::error::{TessDefect, TessError, TessRefusal, TessUnsupported};
use crate::grid::Grid;
use crate::mesh::Mesh;
use crate::spec::{Ask, TessSpec};
use crate::stats::{PlanStats, RefusedFace, Unshaped};
use crate::wire::{wire, wire_for};

/// The mesh of every face of `body` under `spec`: [`wireframe`](crate::wireframe)'s points
/// and polylines, then each face's triangles in face id order.
///
/// # Errors
///
/// As [`tessellate_faces`] over every face.
pub fn tessellate(
    body: &Brep,
    spec: &TessSpec,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Mesh, TessError> {
    let faces: Vec<FaceId> = body.faces().map(Face::id).collect();
    tessellate_faces(body, spec, &faces, budget, stop)
}

/// The mesh of the listed faces of `body`: the whole [`wireframe`](crate::wireframe), then
/// the triangles of each listed face in face id order, whatever the list's order or repeats.
///
/// Each triangle is counter-clockwise seen from outside the solid (from the face's front
/// when neither or both sides are solid). A plane's normals are the plane's on that side; a
/// curved face's are the surface's at each corner: on a pole or apex its limit along the
/// triangle's way in, on a NURBS face's C0 knot line its triangle's side's. One unit of `budget` per point inserted and per flip, on top of the
/// wireframe's; a curved face pays again for each refinement round's triangulation.
///
/// # Errors
///
/// [`TessRefusal::NoFace`] for an id that is not a live face; [`TessUnsupported::FaceKind`]
/// for a listed NURBS or procedural face with no bound (no net over it, second partials
/// that cannot be enclosed, or under an angle bound a pole's turn not proved or a C0 knot
/// line not kept as triangle sides); [`TessRefusal::FaceTooFine`] when a curved face would need more
/// points than a mesh indexes; [`TessDefect::Crossing`] when two of a face's polyline
/// segments cross (two edges closer than their chords allow); [`TessDefect::Duplicate`]
/// when two of a face's points coincide in `uv`; [`TessDefect::Refinement`] when a curved
/// face still has a triangle outside its bound after the most rounds; otherwise as
/// [`wireframe`](crate::wireframe).
pub fn tessellate_faces(
    body: &Brep,
    spec: &TessSpec,
    faces: &[FaceId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Mesh, TessError> {
    let mut ids = faces.to_vec();
    ids.sort_unstable();
    ids.dedup();
    let mut jobs = Vec::with_capacity(ids.len());
    for &id in &ids {
        let face = body
            .face(id)
            .ok_or(TessError::Refused(TessRefusal::NoFace { face: id }))?;
        let work = work_of(face, spec).ok_or_else(|| unsupported(face))?;
        jobs.push((face, work));
    }
    let (wire_mesh, params) = wire(body, spec, budget, stop)?;
    let mut scratch = FaceScratch::default();
    let (mesh, ()) = rounds(body, spec, wire_mesh, params, |mesh, lines, points| {
        for (face, work) in &jobs {
            stop.check()?;
            mesh_face(
                mesh,
                lines,
                *face,
                work,
                &mut scratch,
                points,
                spec,
                budget,
                stop,
            )?;
        }
        Ok(())
    })?;
    cracks(body, &mesh, &ids)?;
    Ok(mesh)
}

/// A display plan of `body` under `spec`: the mesh of every face that can be meshed, and
/// [`PlanStats`] naming how each was meshed and what was left out.
///
/// As [`tessellate`], but a face or edge that cannot be meshed is left out and named, not
/// the end of the run, so a viewport still draws the rest (the pin's `plan`): a face of a
/// kind with no bound, its edges then sampled for their other faces alone; an edge that
/// cannot be sampled, with no polyline in the mesh's `edges`, and its faces; a face whose
/// own triangulation fails, with no triangles. Nothing is substituted for what is left
/// out: every face and polyline in the mesh holds `spec` as [`tessellate`]'s do, and the
/// mesh of a body with nothing left out is [`tessellate`]'s, bit for bit.
///
/// # Errors
///
/// [`TessRefusal::Resolution`] for a body of another resolution than the spec's;
/// [`TessError::Exhausted`], [`TessError::Cancelled`]; [`TessDefect::Crack`] when the faces
/// meshed do not meet along an edge.
pub fn plan(
    body: &Brep,
    spec: &TessSpec,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Mesh, PlanStats), TessError> {
    let mut stats = PlanStats::default();
    let mut keep = vec![false; body.face_slots()];
    let mut jobs = Vec::with_capacity(body.faces().len());
    for face in body.faces() {
        match work_of(face, spec) {
            Some(work) => {
                if let Some(k) = keep.get_mut(face.id().index()) {
                    *k = true;
                }
                jobs.push((face, work));
            }
            None => stats.unmeshed.push(RefusedFace {
                face: face.id(),
                reason: unsupported(face),
            }),
        }
    }
    let kept = |keep: &[bool], f: FaceId| keep.get(f.index()).copied().unwrap_or(false);
    let (wire_mesh, params) = wire_for(
        body,
        spec,
        |f| kept(&keep, f),
        Some(&mut stats.unsampled_edges),
        budget,
        stop,
    )?;
    for refused in &stats.unsampled_edges {
        let Some(edge) = body.edge(refused.edge) else {
            continue;
        };
        for u in edge.uses() {
            let f = u.face().id();
            if let Some(k) = keep.get_mut(f.index())
                && *k
            {
                *k = false;
                stats.unmeshed.push(RefusedFace {
                    face: f,
                    reason: refused.reason,
                });
            }
        }
    }
    let mut scratch = FaceScratch::default();
    let (mesh, (ids, round)) = rounds(body, spec, wire_mesh, params, |mesh, lines, points| {
        let mut round = PlanStats::default();
        let mut ids = Vec::with_capacity(jobs.len());
        for (face, work) in &jobs {
            if !kept(&keep, face.id()) {
                continue;
            }
            stop.check()?;
            let at = [
                mesh.positions.len(),
                mesh.triangles.len(),
                mesh.chord_bound.len(),
            ];
            match mesh_face(
                mesh,
                lines,
                *face,
                work,
                &mut scratch,
                points,
                spec,
                budget,
                stop,
            ) {
                Ok(()) => {
                    ids.push(face.id());
                    match work {
                        Work::Plane(_) => round.planar += 1,
                        Work::Curved(_) => round.curved += 1,
                        Work::Grid(_) => round.grid += 1,
                    }
                    if let Some(angle) = points.unshaped {
                        round.unshaped.push(Unshaped {
                            face: face.id(),
                            angle,
                        });
                    }
                }
                Err(e) if e.ends_run() => return Err(e),
                Err(reason) => {
                    // Back to the mesh before the face: its points and triangles go with it.
                    let [p, t, c] = at;
                    mesh.positions.truncate(p);
                    mesh.triangles.truncate(t);
                    mesh.normals.truncate(t);
                    mesh.face_of.truncate(t);
                    mesh.chord_bound.truncate(c);
                    round.unmeshed.push(RefusedFace {
                        face: face.id(),
                        reason,
                    });
                }
            }
        }
        Ok((ids, round))
    })?;
    stats.planar = round.planar;
    stats.curved = round.curved;
    stats.grid = round.grid;
    stats.unmeshed.extend(round.unmeshed);
    stats.unshaped = round.unshaped;
    stats.unmeshed.sort_unstable_by_key(|r| r.face);
    cracks(body, &mesh, &ids)?;
    Ok((mesh, stats))
}

/// How `face` is triangulated under `spec`, or `None` for a kind with no bound.
fn work_of<'b>(face: Face<'b>, spec: &TessSpec) -> Option<Work<'b>> {
    let surface = face.surface();
    if let Surface::Plane(plane) = surface {
        Some(Work::Plane(plane))
    } else if let Some(rules) = Rules::of(surface, spec) {
        Some(Work::Curved(rules))
    } else {
        Grid::of(face, spec).map(Work::Grid)
    }
}

fn unsupported(face: Face<'_>) -> TessError {
    TessError::Unsupported(TessUnsupported::FaceKind {
        face: face.id(),
        kind: SurfaceKind::of(face.surface()),
    })
}

/// Each edge slot's place in `mesh.edges`, `usize::MAX` for none.
fn lines_of(body: &Brep, mesh: &Mesh) -> Vec<usize> {
    let mut line_of = vec![usize::MAX; body.edge_slots()];
    for (i, line) in mesh.edges.iter().enumerate() {
        if let Some(slot) = line_of.get_mut(line.edge.index()) {
            *slot = i;
        }
    }
    line_of
}

/// The most rounds of edge cuts shaping asks for ([`crate::shape`]) before what is left
/// sharper is named.
pub(crate) const CUT_ROUNDS: usize = 16;

/// Meshes the faces by `run` onto the wireframe `wire` (its sample parameters `params`),
/// and, while a shaped face asks for an edge cut and [`CUT_ROUNDS`] allow, cuts those edges
/// and runs again from the wireframe. Unshaped, one run on `wire` itself.
fn rounds<T>(
    body: &Brep,
    spec: &TessSpec,
    wire: Mesh,
    mut params: Vec<Vec<f64>>,
    mut run: impl FnMut(&mut Mesh, &Lines<'_>, &mut Points) -> Result<T, TessError>,
) -> Result<(Mesh, T), TessError> {
    let line_of = lines_of(body, &wire);
    let mut points = Points::default();
    points.shape = spec.min_angle();
    let mut wire = wire;
    if points.shape.is_none() {
        let lines = Lines {
            line_of: &line_of,
            params: &params,
        };
        let out = run(&mut wire, &lines, &mut points)?;
        return Ok((wire, out));
    }
    let mut cuts = 0;
    loop {
        let mut mesh = wire.clone();
        let lines = Lines {
            line_of: &line_of,
            params: &params,
        };
        let out = run(&mut mesh, &lines, &mut points)?;
        if points.splits.is_empty() || cuts >= CUT_ROUNDS {
            return Ok((mesh, out));
        }
        cut_edges(body, &mut wire, &mut params, &mut points.splits)?;
        cuts += 1;
    }
}

/// Cuts each wireframe segment named in `splits` (a mesh index pair) at its edge's middle
/// parameter, keeping `wire`'s layout (the vertices, then each edge's samples in order).
/// A segment's halves keep the edge's chord bound: every curve's bound grows with the step.
fn cut_edges(
    body: &Brep,
    wire: &mut Mesh,
    params: &mut [Vec<f64>],
    splits: &mut Vec<[u32; 2]>,
) -> Result<(), TessError> {
    splits.sort_unstable();
    splits.dedup();
    let vertices = body.vertices().len();
    let mut positions: Vec<Point3> = wire.positions.get(..vertices).unwrap_or_default().to_vec();
    for (line, inner) in wire.edges.iter_mut().zip(params.iter_mut()) {
        let edge = line.edge;
        let lost = || TessError::Defect(TessDefect::Unindexed { edge });
        let shape = body.edge(edge).map(scx_brep::Edge::shape);
        let Some(EdgeShape::Curve { curve, interval }) = shape else {
            continue;
        };
        if line.points.len() != inner.len() + 2 {
            return Err(lost());
        }
        let ts: Vec<f64> = core::iter::once(interval.min())
            .chain(inner.iter().copied())
            .chain(core::iter::once(interval.max()))
            .collect();
        let mut new_points = Vec::with_capacity(line.points.len());
        let mut new_inner = Vec::with_capacity(inner.len());
        let last = line.points.len() - 1;
        new_points.extend(line.points.first().copied());
        for k in 0..last {
            let (Some(&p), Some(&q), Some(&t), Some(&u)) = (
                line.points.get(k),
                line.points.get(k + 1),
                ts.get(k),
                ts.get(k + 1),
            ) else {
                return Err(lost());
            };
            if splits.binary_search(&[p.min(q), p.max(q)]).is_ok() {
                let mid = 0.5 * (t + u);
                new_points.push(index(positions.len(), edge)?);
                positions.push(curve.point(mid));
                new_inner.push(mid);
            }
            if k + 1 == last {
                new_points.push(q);
            } else {
                new_points.push(index(positions.len(), edge)?);
                positions.push(*wire.positions.get(q as usize).ok_or_else(lost)?);
                new_inner.push(u);
            }
        }
        line.points = new_points;
        *inner = new_inner;
    }
    wire.positions = positions;
    splits.clear();
    Ok(())
}

/// The index of the point after `count`, refused past what a mesh indexes.
fn index(count: usize, edge: scx_brep::EdgeId) -> Result<u32, TessError> {
    u32::try_from(count).map_err(|_| {
        TessError::Refused(TessRefusal::TooFine {
            edge,
            needed: count as f64,
        })
    })
}
/// Triangulates `face` onto `mesh` by `work`.
#[allow(clippy::too_many_arguments)]
fn mesh_face(
    mesh: &mut Mesh,
    lines: &Lines<'_>,
    face: Face<'_>,
    work: &Work<'_>,
    scratch: &mut FaceScratch,
    points: &mut Points,
    spec: &TessSpec,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), TessError> {
    match work {
        Work::Plane(plane) if points.shape.is_some() || spec.size_field().is_some() => {
            let zone = spec.resolution().zone().mm();
            shaped_plane_face(
                mesh,
                lines.line_of,
                face,
                plane,
                scratch,
                points,
                &spec.ask(),
                zone,
                budget,
                stop,
            )
        }
        Work::Plane(plane) => plane_face(mesh, lines.line_of, face, plane, scratch, budget),
        Work::Curved(rules) => curved_face(mesh, lines, face, rules, points, budget, stop),
        Work::Grid(grid) => grid_face(mesh, lines, face, grid, points, budget, stop),
    }
}

/// The crack statement, checked: each segment of each edge's polyline is a triangle side
/// once on each of its listed faces, the two (an edge with two) the opposite way round. An
/// edge with more than two uses (non-manifold) is not checked for direction.
fn cracks(body: &Brep, mesh: &Mesh, ids: &[FaceId]) -> Result<(), TessError> {
    let mut sides: Vec<(u32, u32)> = Vec::with_capacity(3 * mesh.triangles.len());
    for t in &mesh.triangles {
        let [a, b, c] = *t;
        sides.extend([(a, b), (b, c), (c, a)]);
    }
    sides.sort_unstable();
    let count = |k: (u32, u32)| {
        let lo = sides.partition_point(|s| *s < k);
        let hi = sides.partition_point(|s| *s <= k);
        hi - lo
    };
    for line in &mesh.edges {
        let Some(edge) = body.edge(line.edge) else {
            continue;
        };
        let uses = edge
            .uses()
            .filter(|u| ids.binary_search(&u.face().id()).is_ok())
            .count();
        if uses == 0 || uses > 2 {
            continue;
        }
        for w in line.points.windows(2) {
            let (p, q) = match *w {
                [p, q] if p != q => (p, q),
                _ => continue,
            };
            let (f, r) = (count((p, q)), count((q, p)));
            let ok = if uses == 2 {
                f == 1 && r == 1
            } else {
                f + r == 1
            };
            if !ok {
                return Err(TessError::Defect(TessDefect::Crack { edge: line.edge }));
            }
        }
    }
    Ok(())
}

/// How one face is triangulated.
enum Work<'b> {
    Plane(&'b Plane),
    Curved(Rules),
    Grid(Grid),
}

/// Triangulates the NURBS (or procedural) `face` onto `mesh` under `grid`.
fn grid_face(
    mesh: &mut Mesh,
    lines: &Lines<'_>,
    face: Face<'_>,
    grid: &Grid,
    s: &mut Points,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), TessError> {
    let id = face.id();
    let surface = face.surface();
    let chord = gather(mesh, lines, face, s, &|a, b| grid.pole_steps(a, b))?;
    grid.lattice(surface, s)
        .map_err(|needed| TessError::Refused(TessRefusal::FaceTooFine { face: id, needed }))?;
    // A crease not kept as edges leaves both bounds unproved across it: the chord's Taylor
    // form needs the surface C1 along a triangle, the angle its normal continuous. After the
    // lattice, so the lattice's points on a crease become its stops.
    if grid.constrain(surface, s).is_err() {
        return Err(TessError::Unsupported(TessUnsupported::FaceKind {
            face: id,
            kind: SurfaceKind::of(surface),
        }));
    }
    let plain = |c: &Corners| grid.bound(surface, c);
    let sized = |c: &Corners| {
        if grid.ask().long_corners(c.at, SLACK) {
            None
        } else {
            grid.bound(surface, c)
        }
    };
    let bound: &dyn Fn(&Corners) -> Option<f64> = if grid.ask().is_set() { &sized } else { &plain };
    refine(
        mesh, face, s, grid.scale, chord, bound, grid.zone, None, budget, stop,
    )
}

/// Buffers reused from face to face.
#[derive(Default)]
struct FaceScratch {
    /// Each loop's ring of mesh indices, one after another.
    ring: Vec<u32>,
    /// Where each loop's ring starts in `ring`.
    starts: Vec<usize>,
    /// The face's distinct mesh indices, sorted: a local index is a place in it.
    locals: Vec<u32>,
    uv: Vec<Point2>,
    segments: Vec<[u32; 2]>,
}

/// Gathers the planar `face`'s boundary into `s`: its distinct mesh indices (`locals`),
/// their `uv` in the plane, and its segments between them. Returns the largest chord of its
/// edges' polylines.
fn plane_boundary(
    mesh: &Mesh,
    line_of: &[usize],
    face: Face<'_>,
    plane: &Plane,
    s: &mut FaceScratch,
) -> Result<Length, TessError> {
    let id = face.id();
    let defect = |d: TessDefect| TessError::Defect(d);
    s.ring.clear();
    s.starts.clear();
    let mut chord = Length::ZERO;
    for lp in face.loops() {
        s.starts.push(s.ring.len());
        for u in lp.uses() {
            let edge = u.edge().id();
            let line = line_of
                .get(edge.index())
                .and_then(|&i| mesh.edges.get(i))
                .ok_or_else(|| defect(TessDefect::Unindexed { edge }))?;
            chord = chord.max(line.chord);
            // Each use's points but its last, which is the next use's first.
            let pts = line.points.get(..line.points.len().saturating_sub(1));
            match u.sense() {
                Sense::Forward => s.ring.extend_from_slice(pts.unwrap_or_default()),
                Sense::Reversed => s.ring.extend(line.points.iter().skip(1).rev().copied()),
            }
        }
    }
    s.starts.push(s.ring.len());

    s.locals.clear();
    s.locals.extend_from_slice(&s.ring);
    s.locals.sort_unstable();
    s.locals.dedup();
    let frame = plane.frame();
    let (o, x, y) = (frame.origin(), frame.x().as_vec(), frame.y().as_vec());
    s.uv.clear();
    for &i in &s.locals {
        let d = *mesh
            .positions
            .get(i as usize)
            .ok_or_else(|| defect(TessDefect::Triangulation { face: id }))?
            - o;
        s.uv.push(Point2::new(d.dot(x), d.dot(y)));
    }
    let local = |i: u32| s.locals.binary_search(&i).map(|l| l as u32);
    s.segments.clear();
    for w in s.starts.windows(2) {
        let ring = match *w {
            [from, to] => s.ring.get(from..to).unwrap_or_default(),
            _ => &[],
        };
        // Each point to the next, the last back to the first.
        let next = ring.iter().cycle().skip(1);
        for (&a, &b) in ring.iter().zip(next) {
            if let (Ok(a), Ok(b)) = (local(a), local(b)) {
                s.segments.push([a, b]);
            }
        }
    }

    Ok(chord)
}

/// The planar `face` triangulated with inner points, shaped to `points.shape`
/// ([`crate::shape`]): its boundary as [`plane_face`]'s, a plane's triangles holding any chord.
#[allow(clippy::too_many_arguments)]
fn shaped_plane_face(
    mesh: &mut Mesh,
    line_of: &[usize],
    face: Face<'_>,
    plane: &Plane,
    s: &mut FaceScratch,
    points: &mut Points,
    ask: &Ask,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), TessError> {
    let chord = plane_boundary(mesh, line_of, face, plane, s)?;
    let lost = || TessError::Defect(TessDefect::Triangulation { face: face.id() });
    let at = s
        .locals
        .iter()
        .map(|&i| mesh.positions.get(i as usize).copied())
        .collect::<Option<Vec<Point3>>>()
        .ok_or_else(lost)?;
    points.load(&s.uv, &at, &s.locals, &s.segments);
    let plain = |_: &Corners| Some(0.0);
    let sized = |t: &Corners| {
        if ask.long_corners(t.at, SLACK) {
            None
        } else {
            Some(0.0)
        }
    };
    let bound: &dyn Fn(&Corners) -> Option<f64> = if ask.is_set() { &sized } else { &plain };
    refine(
        mesh,
        face,
        points,
        (1.0, 1.0),
        chord,
        // A plane holds any chord; a side longer than the size field asks at its middle
        // gets a point.
        bound,
        zone,
        None,
        budget,
        stop,
    )
}

fn plane_face(
    mesh: &mut Mesh,
    line_of: &[usize],
    face: Face<'_>,
    plane: &Plane,
    s: &mut FaceScratch,
    budget: &mut Budget,
) -> Result<(), TessError> {
    let id = face.id();
    let defect = |d: TessDefect| TessError::Defect(d);
    let chord = plane_boundary(mesh, line_of, face, plane, s)?;

    let tris = triangulate(&s.uv, &s.segments, budget).map_err(|f| match f {
        CdtError::Duplicate { .. } => defect(TessDefect::Duplicate { face: id }),
        CdtError::Crossing => defect(TessDefect::Crossing { face: id }),
        // The mesher's own points and segments are finite and in range: as before the
        // entry was public, any of these is the triangulation's fault.
        CdtError::Lost
        | CdtError::Parity
        | CdtError::NotFinite { .. }
        | CdtError::TooLarge { .. }
        | CdtError::NoSuchPoint { .. } => defect(TessDefect::Triangulation { face: id }),
        CdtError::Exhausted(e) => e.into(),
    })?;

    let solid = |side| face.shell(side).region().is_solid();
    let flip = solid(FaceSide::Front) && !solid(FaceSide::Back);
    let n: Vec3 = plane.normal(Point2::new(0.0, 0.0)).as_vec();
    let n = if flip { -n } else { n };
    mesh.triangles.reserve(tris.len());
    for tri in tris {
        let mut corners = [0; 3];
        for (m, l) in corners.iter_mut().zip(tri) {
            *m = *s
                .locals
                .get(l as usize)
                .ok_or_else(|| defect(TessDefect::Triangulation { face: id }))?;
        }
        let [a, b, c] = corners;
        mesh.triangles
            .push(if flip { [a, c, b] } else { [a, b, c] });
        mesh.normals.push([n; 3]);
        mesh.face_of.push(id);
    }
    mesh.chord_bound.push((id, chord));
    Ok(())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_testkit::bodies::made::block;

    use super::*;

    /// A block's mesh passes the crack check; the same mesh with one triangle turned over
    /// is a crack on the edges along that triangle.
    #[test]
    fn a_triangle_turned_over_is_a_crack() {
        let doc = scx_brep::Document::default();
        let body = block(&Frame::WORLD, [Length::from_mm(10.0); 3], &doc)
            .unwrap()
            .body;
        let spec = TessSpec::new(Length::from_mm(0.1), doc.resolution()).unwrap();
        let mut mesh = tessellate(&body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let ids: Vec<FaceId> = body.faces().map(Face::id).collect();
        assert_eq!(cracks(&body, &mesh, &ids), Ok(()));
        let [a, b, c] = mesh.triangles[0];
        mesh.triangles[0] = [a, c, b];
        assert!(matches!(
            cracks(&body, &mesh, &ids),
            Err(TessError::Defect(TessDefect::Crack { .. }))
        ));
    }
}
