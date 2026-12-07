// Written for solidcorex. Apache-2.0.
//! A body's display plan (research 94, the pin's `TessPlan`): each face's mesh nodes in its
//! own `uv` with the form the GPU evaluates them on ([`crate::form`]), and the mesh the plan
//! holds whole as its CPU fallback. scx-tess's `display_plan` makes one from a body; another
//! kernel may build one from its public fields. Nothing here reads a body: a plan is complete
//! on its own.
//!
//! - Nodes are the face's triangle corners keyed by `(mesh index, uv)`, numbered by first
//!   appearance in the mesh's triangle order. A node is fixed (its point given, so faces
//!   meet bit for bit) when its point is a body vertex, on an edge's polyline, or a pole.
//! - A pole corner whose normal is the surface's limit along the triangle's way in is a copy
//!   per triangle at that triangle's foot. Where the shader's own normal there (its CPU twin,
//!   [`PlanSurface::shader_normal`]) is off the mesh's by more than [`SHADER_AGREEMENT`],
//!   and at every pole of higher order, averaged or without a limit, the node is named a
//!   [`PoleNode`]: the face is drawn from the mesh, whose corner normals are exact.
//! - A face the mesher could not mesh is named in [`TessPlan::unmeshed`] with its error, never
//!   dropped unnamed: a drawer can tell a whole plan from one with a hole.
//! - `flip` is read from the mesh: the form's `S_u × S_v` against the corner normal at the
//!   face's first corner off a pole where both are defined.

use std::sync::Arc;

use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;

use crate::error::{TessDefect, TessError, TessRefusal};
use crate::form::PlanSurface;
use crate::index::FaceIndex;
use crate::mesh::Mesh;
use crate::stats::RefusedFace;

/// How far (as the length of the difference of two unit normals) the shader's normal at a
/// split pole copy may be from the mesh's corner normal there: the shader's own agreement
/// bound between two of its steps (its stepping loop starts `1e-4` inside, so the pin's
/// `TURN`, `1e-6`, between exact normals, cannot hold; ruling "TESS PLAN POLE TWIN BOUND").
pub const SHADER_AGREEMENT: f64 = 1e-3;

/// A body's display plan (scx-tess's `display_plan`, or built by another kernel).
#[derive(Clone, Debug, PartialEq)]
pub struct TessPlan {
    /// The mesh the plan's faces index into (the CPU fallback, the edges, the bounds).
    pub mesh: Arc<Mesh>,
    /// Each edge's faces, sorted, at its edge index; one entry per edge slot of the body
    /// (empty for a slot with no live edge).
    pub edge_faces: Vec<Vec<FaceIndex>>,
    /// The forms, one per face with one (the pin's: per face; whole nets shared by `Arc`).
    pub surfaces: Vec<PlanSurface>,
    /// Each meshed face's share, in face id order.
    pub faces: Vec<FacePlan>,
    /// Each face left out, in face id order, with why: no share in [`TessPlan::faces`] and
    /// no triangles in the mesh, so the drawing has a hole there. Every live face of the body
    /// is in `faces` or here; a plan with none here is whole ([`TessPlan::is_whole`]).
    pub unmeshed: Vec<RefusedFace>,
}

/// One face's share of a [`TessPlan`] (the pin's `FacePlan`, with each node's mesh index).
#[derive(Clone, Debug, PartialEq)]
pub struct FacePlan {
    /// The face.
    pub face: FaceIndex,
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
    pub face_of: Vec<FaceIndex>,
}

impl TessPlan {
    /// The mesh (the CPU fallback, the edges, the bounds): scx-tess's `plan` mesh, bit for bit.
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
        let mut out = vec![Vec::new(); self.edge_faces.len()];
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
    pub fn edge_faces(&self) -> &[Vec<FaceIndex>] {
        &self.edge_faces
    }

    /// Whether every face of the body is drawn: no face left out ([`TessPlan::unmeshed`]).
    #[must_use]
    pub fn is_whole(&self) -> bool {
        self.unmeshed.is_empty()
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
            edge_faces: self.edge_faces.clone(),
            surfaces,
            faces,
            unmeshed: self.unmeshed.clone(),
        })
    }
}
