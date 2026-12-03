// Written for solidcorex. Apache-2.0.
//! A triangle mesh in source units (the pin's `faceted_exchange::mesh::Mesh`): the parts the
//! profile extrusion's mesh and its tests read. Its weld, tubes and the rest are LP2-B2's.

use crate::Map;
use scx_num::vector3d::Point3;

/// A triangle mesh in source units (millimetres for building models): corners, and triangles
/// that name them by index.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Mesh {
    positions: Vec<Point3>,
    triangles: Vec<[u32; 3]>,
}

impl Mesh {
    /// The mesh of these corners and triangles, taken as they are.
    #[must_use]
    pub fn new(positions: Vec<Point3>, triangles: Vec<[u32; 3]>) -> Self {
        Self {
            positions,
            triangles,
        }
    }

    /// Its corners.
    #[must_use]
    pub fn positions(&self) -> &[Point3] {
        &self.positions
    }

    /// Its triangles, by the indices of their corners.
    #[must_use]
    pub fn triangles(&self) -> &[[u32; 3]] {
        &self.triangles
    }

    fn corners(&self, t: [u32; 3]) -> Option<[Point3; 3]> {
        let [a, b, c] = t.map(|i| self.positions.get(i as usize).copied());
        Some([a?, b?, c?])
    }

    /// The volume the mesh encloses: meaningful for a closed mesh whose faces look outwards
    /// (negative when they look inwards). Triangles naming a missing corner are passed over.
    ///
    /// It is measured from the mesh's first corner, not from the origin of coordinates: for a
    /// closed mesh that is all the same, but a building stands hundreds of metres from its
    /// site's origin, and out there a volume is a small difference of huge numbers. Summed in
    /// triangle order.
    #[must_use]
    pub fn volume_mm3(&self) -> f64 {
        let Some(&from) = self.positions.first() else {
            return 0.0;
        };
        let mut six = 0.0;
        for [a, b, c] in self.triangles.iter().filter_map(|t| self.corners(*t)) {
            six += (a - from).dot((b - from).cross(c - from));
        }
        six / 6.
    }

    /// Whether the mesh bounds a solid: every edge of a triangle is met by exactly one edge of
    /// another, running the other way. Points that coincide (to a micrometre) count as one.
    #[must_use]
    pub fn is_closed(&self) -> bool {
        let mut ids: Map<[i64; 3], u32> = Map::default();
        let mut id_of = |p: Point3| {
            let next = ids.len() as u32;
            *ids.entry(p.to_array().map(|c| (c * 1000.0).round() as i64))
                .or_insert(next)
        };
        let mut edges: Map<(u32, u32), i32> = Map::default();
        for t in &self.triangles {
            let Some([a, b, c]) = self.corners(*t) else {
                return false;
            };
            let [a, b, c] = [id_of(a), id_of(b), id_of(c)];
            for (from, to) in [(a, b), (b, c), (c, a)] {
                if from == to {
                    continue;
                }
                // One way counts up, the other down: a closed mesh nets zero on every edge.
                let (key, way) = if from < to {
                    ((from, to), 1)
                } else {
                    ((to, from), -1)
                };
                *edges.entry(key).or_insert(0) += way;
            }
        }
        !edges.is_empty() && edges.values().all(|net| *net == 0)
    }
}
