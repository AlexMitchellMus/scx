// Written for solidcorex. Apache-2.0.
//! A body's display plan (research 94, the pin's `TessPlan`): each face's mesh nodes in its
//! own `uv` with the form the GPU evaluates them on ([`crate::form`]), made from the very run
//! that makes [`crate::plan`]'s mesh, which the plan holds whole as its CPU fallback.
//!
//! - Nodes are the face's triangle corners keyed by `(mesh index, uv)`, numbered by first
//!   appearance in the mesh's triangle order. A node is fixed (its point given, so faces
//!   meet bit for bit) when its point is a body vertex, on an edge's polyline, or a pole.
//! - A pole corner whose normal is the surface's limit along the triangle's way in is a copy
//!   per triangle at that triangle's foot. Where the shader's own normal there (its CPU twin,
//!   [`PlanSurface::shader_normal`]) is off the mesh's by more than [`SHADER_AGREEMENT`],
//!   and at every pole of higher order, averaged or without a limit, the node is named a
//!   [`PoleNode`]: the face is drawn from the mesh, whose corner normals are exact.
//! - `flip` is read from the mesh: the form's `S_u × S_v` against the corner normal at the
//!   face's first corner off a pole where both are defined.

use std::sync::Arc;

use scx_brep::{Brep, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;

use crate::curved::{CornerPole, TriCorners};
use crate::error::{TessDefect, TessError, TessRefusal};
use crate::face::{Capture, flipped, plan_run};
use crate::form::{PlanSurface, form_of};
use crate::{Mesh, PlanStats, TessSpec};

/// How far (as the length of the difference of two unit normals) the shader's normal at a
/// split pole copy may be from the mesh's corner normal there: the shader's own agreement
/// bound between two of its steps (its stepping loop starts `1e-4` inside, so the pin's
/// `TURN`, `1e-6`, between exact normals, cannot hold; ruling "TESS PLAN POLE TWIN BOUND").
pub const SHADER_AGREEMENT: f64 = 1e-3;

/// A body's display plan ([`display_plan`]).
#[derive(Clone, Debug, PartialEq)]
pub struct TessPlan {
    mesh: Arc<Mesh>,
    edge_slots: usize,
    edge_faces: Vec<Vec<FaceId>>,
    /// The forms, one per face with one (the pin's: per face; whole nets shared by `Arc`).
    pub surfaces: Vec<PlanSurface>,
    /// Each meshed face's share, in face id order.
    pub faces: Vec<FacePlan>,
}

/// One face's share of a [`TessPlan`] (the pin's `FacePlan`, with each node's mesh index).
#[derive(Clone, Debug, PartialEq)]
pub struct FacePlan {
    /// The face.
    pub face: FaceId,
    /// Its form in [`TessPlan::surfaces`]; `None`: every node fixed, normals given.
    pub surface: Option<u32>,
    /// Every node's parameters, in the face's own `uv` (the form's).
    pub uv: Vec<Point2>,
    /// Every node's index in the mesh's positions.
    pub index: Vec<u32>,
    /// The points of the first `fixed.len()` nodes, the mesh's own.
    pub fixed: Vec<Point3>,
    /// Every node's normal, only for a face with no form.
    pub normals: Vec<Vec3>,
    /// The form's natural normal (`S_u × S_v`) points into the solid.
    pub flip: bool,
    /// The triangles on the nodes, counterclockwise from outside, the mesh's in its order.
    pub triangles: Vec<[u32; 3]>,
    /// The nodes the shader cannot give the mesh's normal, with the normal they have.
    pub poles: Vec<PoleNode>,
    /// The form's gap from the surface: 0 for an exact form, an approximant's bound.
    pub gap: Length,
}

/// A node of a face where the shader does not give its normal ([`FacePlan::poles`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PoleNode {
    /// Its index in [`FacePlan::uv`].
    pub node: u32,
    /// The normal its triangle has there (the mesh's corner normal).
    pub rule: PoleRule,
}

/// The normal a [`PoleNode`] has.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum PoleRule {
    /// A copy per triangle with the surface's limit normal along its way in.
    Limit {
        /// The parameter the pole is collapsed along: every value of it is the pole point.
        along: ParamAxis,
        /// How near a pole a point is taken as one: the spec's zone (mm).
        reach: f64,
    },
    /// One node with the area-weighted mean of the face's normals there (the limit refused,
    /// [`crate::PlanStats::averaged_poles`]).
    Averaged,
    /// No limit points: the normal at its triangle's middle.
    Middle,
}

/// A plan's CPU mesh in node order ([`TessPlan::node_mesh`]): vertices shared within a face,
/// not across faces, so creases keep each face's normal (the pin's `evaluate`).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct NodeMesh {
    /// Each vertex's point.
    pub positions: Vec<Point3>,
    /// Each vertex's normal.
    pub normals: Vec<Vec3>,
    /// The triangles, counterclockwise from outside.
    pub triangles: Vec<[u32; 3]>,
    /// Each triangle's face.
    pub face_of: Vec<FaceId>,
}

/// The display plan of `body` under `spec`: [`crate::plan`]'s mesh, bit for bit, and each
/// face's nodes and form, with [`crate::plan`]'s stats and the forms' (`unformed`,
/// `approximated`, `sampled_forms`).
///
/// # Errors
///
/// As [`crate::plan`]; [`TessDefect::Triangulation`] where a triangle's corners were not
/// kept (never a skipped triangle).
pub fn display_plan(
    body: &Brep,
    spec: &TessSpec,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(TessPlan, PlanStats), TessError> {
    let capture = Capture {
        written: false,
        corners: true,
    };
    let (mesh, mut stats, captured) = plan_run(body, spec, &[], &[], capture, budget, stop)?;
    let plan = emit(body, mesh, &captured.corners, spec, &mut stats)?;
    Ok((plan, stats))
}

/// A node's key in a face: its mesh index and `uv` bits (and, for a face with no form, its
/// normal's: the given normals are per node).
type Key = (u32, [u64; 2], [u64; 3]);

/// The plan of `mesh`, whose `n`th triangle's corners are `corners[n]`.
// perf: per corner a lookup by mesh index; per face one form; a twin evaluation per split
// pole copy (display_plan over plan: see the WG-J slice reports).
fn emit(
    body: &Brep,
    mesh: Mesh,
    corners: &[TriCorners],
    spec: &TessSpec,
    stats: &mut PlanStats,
) -> Result<TessPlan, TessError> {
    let lost = |face: FaceId| TessError::Defect(TessDefect::Triangulation { face });
    if corners.len() != mesh.triangles.len() {
        let at = mesh.face_of.get(corners.len().min(mesh.triangles.len()));
        return Err(lost(
            at.or_else(|| mesh.face_of.last())
                .copied()
                .unwrap_or(FaceId::from_raw(0)),
        ));
    }
    let mut on_edge = vec![false; mesh.positions.len()];
    for line in &mesh.edges {
        for &i in &line.points {
            if let Some(f) = on_edge.get_mut(i as usize) {
                *f = true;
            }
        }
    }
    for f in on_edge.iter_mut().take(body.vertices().len()) {
        *f = true;
    }
    let reach = spec.resolution().zone().mm();
    let chord = spec.chord().mm();
    let mut surfaces = Vec::new();
    let mut faces = Vec::new();
    let mut first = vec![usize::MAX; mesh.positions.len()];
    let mut from = 0;
    while from < mesh.face_of.len() {
        let id = *mesh
            .face_of
            .get(from)
            .ok_or_else(|| lost(FaceId::from_raw(0)))?;
        let to = from
            + mesh
                .face_of
                .iter()
                .skip(from)
                .take_while(|f| **f == id)
                .count();
        let face = body.face(id).ok_or_else(|| lost(id))?;
        let tris = mesh.triangles.get(from..to).ok_or_else(|| lost(id))?;
        let normals = mesh.normals.get(from..to).ok_or_else(|| lost(id))?;
        let kept = corners.get(from..to).ok_or_else(|| lost(id))?;
        // A corner's node `uv`: a limit pole's foot, else the corner's own.
        let node_uv = |uv: Point2, pole: CornerPole| match pole {
            CornerPole::Limit { foot, .. } => foot,
            _ => uv,
        };
        let over = Extent2d::hull(
            kept.iter()
                .flat_map(|c| c.uv.into_iter().zip(c.pole).map(|(uv, p)| node_uv(uv, p))),
        )
        .ok_or_else(|| lost(id))?;
        let form = form_of(face.surface(), &over, chord);
        let formed = form.as_ref().ok();
        // The nodes, by first appearance; fixed ones first.
        // `first[i]` is the newest node at mesh index `i` in this face, `chain` each node's
        // previous one there: a lookup by index, then by `uv` among the few at one index (a
        // seam's two, a pole's copies).
        let mut chain: Vec<usize> = Vec::new();
        let mut order: Vec<(Key, bool, Point2, Vec3, CornerPole)> = Vec::new();
        let mut local = Vec::with_capacity(tris.len());
        for ((t, n), c) in tris.iter().zip(normals).zip(kept) {
            let mut at = [0usize; 3];
            for ((((slot, &i), &normal), &pole), &corner) in
                at.iter_mut().zip(t).zip(n).zip(&c.pole).zip(&c.uv)
            {
                let uv = node_uv(corner, pole);
                let bits = if formed.is_some() {
                    [0; 3]
                } else {
                    [normal.x, normal.y, normal.z].map(f64::to_bits)
                };
                // An averaged pole is one node, whichever corner `uv` comes first (the pin's).
                let at = if pole == CornerPole::Averaged {
                    [u64::MAX; 2]
                } else {
                    [uv.x.to_bits(), uv.y.to_bits()]
                };
                let key = (i, at, bits);
                let head = first.get_mut(i as usize).ok_or_else(|| lost(id))?;
                let mut node = *head;
                while let Some(o) = order.get(node) {
                    if o.0 == key {
                        break;
                    }
                    node = chain.get(node).copied().unwrap_or(usize::MAX);
                }
                if node == usize::MAX {
                    let fixed = pole != CornerPole::Off
                        || on_edge.get(i as usize).copied().unwrap_or(false);
                    chain.push(*head);
                    order.push((key, fixed, uv, normal, pole));
                    node = order.len() - 1;
                    *head = node;
                }
                *slot = node;
            }
            local.push(at);
        }
        for o in &order {
            if let Some(h) = first.get_mut(o.0.0 as usize) {
                *h = usize::MAX;
            }
        }
        let mut renumber = vec![0u32; order.len()];
        let mut next = 0u32;
        for pass in [true, false] {
            for (k, o) in order.iter().enumerate() {
                if o.1 == pass {
                    if let Some(r) = renumber.get_mut(k) {
                        *r = next;
                    }
                    next += 1;
                }
            }
        }
        let count = order.len();
        let mut plan = FacePlan {
            face: id,
            surface: None,
            uv: vec![Point2::ORIGIN; count],
            index: vec![0; count],
            fixed: Vec::new(),
            normals: Vec::new(),
            flip: flipped(face),
            triangles: Vec::with_capacity(local.len()),
            poles: Vec::new(),
            gap: Length::from_mm(0.0),
        };
        // Every slot is written below: `renumber` is a permutation of `0..count`.
        let mut given = vec![Vec3::ZERO; count];
        let mut kinds = vec![CornerPole::Off; count];
        for (k, (key, _, uv, normal, pole)) in order.iter().enumerate() {
            let r = *renumber.get(k).ok_or_else(|| lost(id))? as usize;
            *plan.uv.get_mut(r).ok_or_else(|| lost(id))? = *uv;
            *plan.index.get_mut(r).ok_or_else(|| lost(id))? = key.0;
            *given.get_mut(r).ok_or_else(|| lost(id))? = *normal;
            *kinds.get_mut(r).ok_or_else(|| lost(id))? = *pole;
        }
        let fixed = order.iter().filter(|o| o.1).count();
        for &i in plan.index.iter().take(fixed) {
            plan.fixed
                .push(*mesh.positions.get(i as usize).ok_or_else(|| lost(id))?);
        }
        for t in &local {
            let [a, b, c] = t.map(|k| renumber.get(k).copied());
            let (Some(a), Some(b), Some(c)) = (a, b, c) else {
                return Err(lost(id));
            };
            plan.triangles.push([a, b, c]);
        }
        match form {
            Ok(form) => {
                // The orientation from the mesh: the form's normal against a corner's off a
                // pole.
                let sign = (0..count).find_map(|k| {
                    let (uv, n) = (plan.uv.get(k)?, given.get(k)?);
                    if *kinds.get(k)? != CornerPole::Off {
                        return None;
                    }
                    let (_, m) = form.surface.point_normal(*uv)?;
                    let d = m.dot(*n);
                    (d != 0.0).then_some(d < 0.0)
                });
                if let Some(flip) = sign {
                    plan.flip = flip;
                }
                for k in 0..count {
                    let rule = match kinds.get(k) {
                        Some(CornerPole::Limit { order, .. }) => {
                            let uv = *plan.uv.get(k).ok_or_else(|| lost(id))?;
                            let shown = form
                                .surface
                                .shader_normal(uv)
                                .map(|m| if plan.flip { -m } else { m });
                            let agrees = shown.zip(given.get(k)).is_some_and(|(m, n)| {
                                n.normalized()
                                    .is_some_and(|n| (m - n.as_vec()).length() <= SHADER_AGREEMENT)
                            });
                            (*order > 1 || !agrees).then(|| PoleRule::Limit {
                                along: along(face.surface(), uv),
                                reach,
                            })
                        }
                        Some(CornerPole::Averaged) => Some(PoleRule::Averaged),
                        Some(CornerPole::Middle) => Some(PoleRule::Middle),
                        _ => None,
                    };
                    if let Some(rule) = rule {
                        plan.poles.push(PoleNode {
                            node: u32::try_from(k).map_err(|_| lost(id))?,
                            rule,
                        });
                    }
                }
                if let Some(owed) = form.owed {
                    stats.sampled_forms.push((id, form.gap));
                    stats.owed.get_or_insert(owed);
                } else if form.gap > 0.0 {
                    stats.approximated.push((id, Length::from_mm(form.gap)));
                }
                plan.gap = Length::from_mm(form.gap);
                plan.surface = Some(u32::try_from(surfaces.len()).map_err(|_| lost(id))?);
                surfaces.push(form.surface);
            }
            Err(why) => {
                stats.unformed.push((id, why));
                plan.normals = given;
                plan.fixed.clear();
                for &i in &plan.index {
                    plan.fixed
                        .push(*mesh.positions.get(i as usize).ok_or_else(|| lost(id))?);
                }
                // Every node fixed: the nodes keep their order, fixed first already.
            }
        }
        faces.push(plan);
        from = to;
    }
    let edge_slots = body.edge_slots();
    let mut edge_faces = vec![Vec::new(); edge_slots];
    for edge in body.edges() {
        if let Some(slot) = edge_faces.get_mut(edge.id().index()) {
            let mut fs: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
            fs.sort_unstable();
            fs.dedup();
            *slot = fs;
        }
    }
    Ok(TessPlan {
        mesh: Arc::new(mesh),
        edge_slots,
        edge_faces,
        surfaces,
        faces,
    })
}

/// The parameter a split pole copy at `uv` is collapsed along: the one whose partial at the
/// pole is the shorter (the mesher's own rule on an analytic pole; on a net the collapse's).
fn along(surface: &scx_surface::Surface, uv: Point2) -> ParamAxis {
    let j = surface.jet::<1>(uv, [scx_nurbs::Approach::Above; 2]);
    match (j.get(1, 0), j.get(0, 1)) {
        (Some(su), Some(sv)) if su.length_squared() > sv.length_squared() => ParamAxis::V,
        _ => ParamAxis::U,
    }
}

impl TessPlan {
    /// The mesh: [`crate::plan`]'s, bit for bit (the CPU fallback, the edges, the bounds).
    #[must_use]
    pub fn mesh(&self) -> &Mesh {
        &self.mesh
    }

    /// The pin-shaped CPU mesh in node order: per face, its nodes' mesh points and the mesh's
    /// corner normals, copied, never evaluated (review M3).
    ///
    /// # Errors
    ///
    /// [`TessDefect::Triangulation`] for a face whose node names no point of the mesh, or
    /// that no triangle of the face gives a normal: never a node drawn at a made-up point.
    pub fn node_mesh(&self) -> Result<NodeMesh, TessError> {
        let mut out = NodeMesh::default();
        let mut tri = 0usize;
        for f in &self.faces {
            let base = u32::try_from(out.positions.len())
                .map_err(|_| TessError::Defect(TessDefect::Triangulation { face: f.face }))?;
            let mut normal = vec![None; f.uv.len()];
            for (k, t) in f.triangles.iter().enumerate() {
                let n = self.mesh.normals.get(tri + k);
                for (&v, m) in t.iter().zip(n.into_iter().flatten()) {
                    if let Some(slot) = normal.get_mut(v as usize) {
                        slot.get_or_insert(*m);
                    }
                }
            }
            let lost = || TessError::Defect(TessDefect::Triangulation { face: f.face });
            for (&i, n) in f.index.iter().zip(&normal) {
                out.positions
                    .push(*self.mesh.positions.get(i as usize).ok_or_else(lost)?);
                out.normals.push(n.ok_or_else(lost)?);
            }
            for t in &f.triangles {
                let [a, b, c] = t.map(|v| base.checked_add(v));
                let (Some(a), Some(b), Some(c)) = (a, b, c) else {
                    return Err(TessError::Defect(TessDefect::Triangulation {
                        face: f.face,
                    }));
                };
                out.triangles.push([a, b, c]);
                out.face_of.push(f.face);
            }
            tri += f.triangles.len();
        }
        Ok(out)
    }

    /// Each edge's polyline points, at its body edge index; empty for an edge with none.
    #[must_use]
    pub fn edges(&self) -> Vec<Vec<Point3>> {
        let mut out = vec![Vec::new(); self.edge_slots];
        for line in &self.mesh.edges {
            if let Some(slot) = out.get_mut(line.edge.index()) {
                *slot = line
                    .points
                    .iter()
                    .filter_map(|&i| self.mesh.positions.get(i as usize).copied())
                    .collect();
            }
        }
        out
    }

    /// Each edge's faces, at its body edge index.
    #[must_use]
    pub fn edge_faces(&self) -> &[Vec<FaceId>] {
        &self.edge_faces
    }

    /// Which of `slots` face slots have triangles.
    #[must_use]
    pub fn faces_with_triangles(&self, slots: usize) -> Vec<bool> {
        let mut has = vec![false; slots];
        for f in &self.faces {
            if !f.triangles.is_empty()
                && let Some(h) = has.get_mut(f.face.index())
            {
                *h = true;
            }
        }
        has
    }

    /// The nodes summed over the faces (the pin's `vertex_count`).
    #[must_use]
    pub fn vertex_count(&self) -> usize {
        self.faces.iter().map(|f| f.uv.len()).sum()
    }

    /// This plan moved by `motion`, as [`Mesh::transformed`] moves its mesh: the fixed
    /// points, the forms, and, for a reflection, each triangle turned round and `flip`
    /// turned (the moved form's `S_u × S_v` is the moved normal's opposite).
    ///
    /// # Errors
    ///
    /// As [`Mesh::transformed`]; [`TessRefusal::Motion`] also where a net does not move.
    pub fn transformed(&self, motion: &Affine) -> Result<Self, TessError> {
        let mesh = self.mesh.transformed(motion)?;
        let (x, y, z) = (motion.x_axis(), motion.y_axis(), motion.z_axis());
        let mirror = x.cross(y).dot(z) < 0.0;
        let surfaces = self
            .surfaces
            .iter()
            .map(|s| s.transformed(motion))
            .collect::<Option<Vec<_>>>()
            .ok_or(TessError::Refused(TessRefusal::Motion))?;
        let faces = self
            .faces
            .iter()
            .map(|f| {
                let mut f = f.clone();
                for p in &mut f.fixed {
                    *p = motion.apply(*p);
                }
                for n in &mut f.normals {
                    let m = motion.apply_vec(*n);
                    *n = m
                        .normalized()
                        .map_or(m, scx_num::vector3d::UnitVec3::as_vec);
                }
                if mirror {
                    for t in &mut f.triangles {
                        t.swap(1, 2);
                    }
                    f.flip = !f.flip;
                }
                f
            })
            .collect();
        Ok(Self {
            mesh: Arc::new(mesh),
            edge_slots: self.edge_slots,
            edge_faces: self.edge_faces.clone(),
            surfaces,
            faces,
        })
    }
}
