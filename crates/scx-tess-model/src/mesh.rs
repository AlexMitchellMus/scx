// Written for solidcorex. Apache-2.0.
//! [`Mesh`]: the triangles and edge polylines of a body, sharing their points.

use crate::index::{EdgeIndex, FaceIndex};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

use crate::error::{TessError, TessRefusal};

/// How far from a rotation a motion's axes may be: unit and square to each other within
/// this. Its distances then stretch by less than `1 + STRETCH`.
const RIGID: f64 = 1e-9;

/// The stretch of a map whose axes are within [`RIGID`] of a rotation's: `AᵀA = I + E`, each
/// `|E_ij|` under `2 RIGID`, so `|A|² <= 1 + 6 RIGID`.
const STRETCH: f64 = 4.0 * RIGID;

/// A body's mesh.
///
/// `positions` lists the body's live vertices in id order, then each edge's interior samples
/// in edge id order, then each face's interior points. Every triangle and polyline names its
/// points by index into it, so two faces meeting at an edge share the edge's indices: a
/// closed body gives a closed mesh (research 72 §6.2).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Mesh {
    /// The points.
    pub positions: Vec<Point3>,
    /// The triangles, by face in id order, each counterclockwise seen from outside.
    pub triangles: Vec<[u32; 3]>,
    /// Each triangle's corner normals: the face's surface normal at each corner, so an index
    /// shared across a sharp edge still carries each face's own normal.
    pub normals: Vec<[Vec3; 3]>,
    /// Each triangle's face.
    pub face_of: Vec<FaceIndex>,
    /// Each live edge's polyline, in edge id order.
    pub edges: Vec<EdgePolyline>,
    /// Each meshed face's proved chord bound, in face id order.
    pub chord_bound: Vec<(FaceIndex, Length)>,
}

impl Mesh {
    /// The triangles as the indexed mesh exchange formats carry: positions and triangles, no
    /// normals, edges or face ids (the pin's `Mesh::faceted`).
    #[must_use]
    pub fn faceted(&self) -> scx_interchange::mesh::Mesh {
        scx_interchange::mesh::Mesh::new(self.positions.clone(), self.triangles.clone())
    }

    /// Which faces have triangles, by face index, for a body of `slots` face slots
    /// (`Brep::face_slots` in scx-brep); a face past `slots` is not counted.
    #[must_use]
    pub fn faces_with_triangles(&self, slots: usize) -> Vec<bool> {
        let mut has = vec![false; slots];
        for f in &self.face_of {
            if let Some(h) = has.get_mut(f.index()) {
                *h = true;
            }
        }
        has
    }

    /// This mesh moved by `motion`, a rotation (or reflection) and a translation: the mesh
    /// of the body moved by it, so a part placed many times is meshed once (the pin's
    /// `TessPlan::transformed`). A reflection turns each triangle round, so it is still
    /// counter-clockwise from outside. Each chord bound grows by the motion's stretch and
    /// the rounding of its map: it bounds the moved mesh from the moved surfaces.
    ///
    /// # Errors
    ///
    /// [`TessRefusal::Motion`] for a map that is not finite or whose axes are not unit and
    /// square to each other within a billionth.
    pub fn transformed(&self, motion: &Affine) -> Result<Self, TessError> {
        if !motion.is_rigid(RIGID) {
            return Err(TessError::Refused(TessRefusal::Motion));
        }
        let (x, y, z) = (motion.x_axis(), motion.y_axis(), motion.z_axis());
        let mirror = x.cross(y).dot(z) < 0.0;
        let positions: Vec<Point3> = self.positions.iter().map(|&p| motion.apply(p)).collect();
        // Each coordinate a sum of four terms, each within `1 + STRETCH` of the axes' unit
        // length: rounded within `3 eps` of the sum of their sizes; times `sqrt 3` for the
        // length, `2` covering both.
        let t = motion.translation_part();
        let size = self
            .positions
            .iter()
            .map(|p| p.x.abs().max(p.y.abs()).max(p.z.abs()))
            .fold(0.0, f64::max);
        let rounding = 6.0
            * f64::EPSILON
            * (t.x.abs().max(t.y.abs()).max(t.z.abs()) + 3.0 * (1.0 + STRETCH) * size);
        let grow = |c: Length| Length::from_mm(c.mm() * (1.0 + STRETCH) + rounding);
        let normal = |n: Vec3| {
            let m = motion.apply_vec(n);
            m.normalized()
                .map_or(m, scx_num::vector3d::UnitVec3::as_vec)
        };
        let (triangles, normals) = self
            .triangles
            .iter()
            .zip(&self.normals)
            .map(|(&[a, b, c], &[na, nb, nc])| {
                let [na, nb, nc] = [na, nb, nc].map(normal);
                if mirror {
                    ([a, c, b], [na, nc, nb])
                } else {
                    ([a, b, c], [na, nb, nc])
                }
            })
            .unzip();
        Ok(Self {
            positions,
            triangles,
            normals,
            face_of: self.face_of.clone(),
            edges: self
                .edges
                .iter()
                .map(|e| EdgePolyline {
                    edge: e.edge,
                    points: e.points.clone(),
                    chord: if e.chord == Length::ZERO {
                        // A line's polyline is on it: only the rounding parts them.
                        Length::from_mm(rounding)
                    } else {
                        grow(e.chord)
                    },
                })
                .collect(),
            chord_bound: self
                .chord_bound
                .iter()
                .map(|&(f, c)| (f, grow(c)))
                .collect(),
        })
    }
}

/// An edge's polyline in a [`Mesh`].
#[derive(Debug, Clone, PartialEq)]
pub struct EdgePolyline {
    /// The edge.
    pub edge: EdgeIndex,
    /// The point indices, start vertex to end vertex in the edge's own sense; a closed edge
    /// starts and ends at the same index; a collapsed edge is its vertex twice. A straight edge
    /// another one runs back along has that one's end vertex inside it, and the two share the
    /// points between.
    pub points: Vec<u32>,
    /// The proved bound on the distance between the polyline and the edge's curve, each
    /// way; zero for a line or a collapsed edge, but for a line's distance from a vertex inside it.
    pub chord: Length,
}

#[cfg(test)]
mod faceted_tests {
    use scx_num::vector3d::Point3;

    use super::Mesh;

    #[test]
    fn the_faceted_mesh_is_the_positions_and_triangles_alone() {
        // One triangle in the z = 0 plane, legs 2 and 3: area 3.
        let mesh = Mesh {
            positions: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(2.0, 0.0, 0.0),
                Point3::new(0.0, 3.0, 0.0),
            ],
            triangles: vec![[0, 1, 2]],
            normals: Vec::new(),
            face_of: Vec::new(),
            edges: Vec::new(),
            chord_bound: Vec::new(),
        };
        let faceted = mesh.faceted();
        assert_eq!(faceted.positions(), mesh.positions.as_slice());
        assert_eq!(faceted.triangles(), mesh.triangles.as_slice());
        assert!((faceted.area_mm2() - 3.0).abs() < 1e-12);
    }
}
