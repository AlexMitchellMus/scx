// Written for solidcorex. Apache-2.0.
//! The edge-connected parts of indexed source facets, how each is closed, and the shells a
//! part is written as (the pin's `solidcore_record::facets` and
//! `solidcore_ops::faceted_exchange::component_shells`). Vertex ids are opaque: distinct
//! vertices are not joined just because their positions coincide.

use std::collections::BTreeMap;

use scx_num::vector3d::Point3;

use crate::Map;
use crate::error::FaceRefusal;
use crate::faces::{Faces, flat_faces};

/// Classification by the uses and orientations of the component's edges; later variants
/// outrank earlier ones.
#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub enum Closure {
    /// Two opposite uses of every edge.
    Closed,
    /// Consistently oriented, with one or more boundary edges.
    Open,
    /// A collapsed edge, more than two uses, or two uses in the same direction.
    NonManifold,
}

/// One edge-connected component, retaining the source facet order.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Component {
    /// Facets, using the original vertex ids.
    pub triangles: Vec<[u32; 3]>,
    /// Whether this is a closed shell, an open shell, or neither.
    pub closure: Closure,
}

fn edges([a, b, c]: [u32; 3]) -> [(u32, u32); 3] {
    [(a, b), (b, c), (c, a)]
}

/// Partition by common edges (not common vertices), in order of first source facet. Only
/// connectivity is inspected; no geometric validity or lack of self-intersection is implied.
#[must_use]
pub fn components(triangles: &[[u32; 3]]) -> Vec<Component> {
    let mut uses: Map<(u32, u32), Vec<(usize, bool)>> = Map::default();
    let mut unseen = BTreeMap::new();
    for (i, &triangle) in triangles.iter().enumerate() {
        unseen.insert(i, triangle);
        for (a, b) in edges(triangle) {
            uses.entry((a.min(b), a.max(b)))
                .or_default()
                .push((i, a < b));
        }
    }

    let mut result = Vec::new();
    while let Some(seed) = unseen.pop_first() {
        let mut pending = vec![seed];
        let mut group = Vec::new();
        let mut closure = Closure::Closed;
        while let Some((i, face)) = pending.pop() {
            group.push((i, face));
            for (a, b) in edges(face) {
                let Some(neighbors) = uses.remove(&(a.min(b), a.max(b))) else {
                    continue;
                };
                closure = closure.max(match neighbors.as_slice() {
                    [(_, ab), (_, ba)] if a != b && ab != ba => Closure::Closed,
                    [_] if a != b => Closure::Open,
                    _ => Closure::NonManifold,
                });
                for (other, _) in neighbors {
                    if let Some(triangle) = unseen.remove(&other) {
                        pending.push((other, triangle));
                    }
                }
            }
        }
        group.sort_unstable_by_key(|(i, _)| *i);
        result.push(Component {
            triangles: group.into_iter().map(|(_, t)| t).collect(),
            closure,
        });
    }
    result
}

/// The shells an edge-connected part of a mesh is written as, its points from `positions`:
/// one shell of the flat faces its facets tile at `precision`, or, for a non-manifold part, a
/// shell of each facet on its own. Shells without a face are left out.
///
/// # Errors
///
/// As [`flat_faces`].
pub fn component_shells(
    positions: &[Point3],
    component: &Component,
    precision: f64,
) -> Result<Vec<Faces>, FaceRefusal> {
    let groups: Vec<&[[u32; 3]]> = if component.closure == Closure::NonManifold {
        component
            .triangles
            .iter()
            .map(core::slice::from_ref)
            .collect()
    } else {
        vec![component.triangles.as_slice()]
    };
    let mut shells = Vec::new();
    for group in groups {
        let shell = flat_faces(positions, group, precision)?;
        if !shell.polygons.is_empty() {
            shells.push(shell);
        }
    }
    Ok(shells)
}

#[cfg(test)]
mod tests {
    use super::*;

    const PRECISION: f64 = 1e-3;

    #[test]
    fn sorts_interleaved_shells_and_keeps_vertex_only_contact_separate() {
        // A tetrahedron, its faces given around a triangle that only shares corner 0 with it.
        let tetra = [[0, 2, 1], [1, 2, 3], [0, 3, 2], [0, 1, 3]];
        let sheet = [0, 5, 6];
        let groups = components(&[tetra[0], sheet, tetra[1], tetra[2], tetra[3]]);
        assert_eq!(groups.len(), 2);
        assert_eq!(groups[0].triangles, tetra);
        assert_eq!(groups[0].closure, Closure::Closed);
        assert_eq!(groups[1].triangles, [sheet]);
        assert_eq!(groups[1].closure, Closure::Open);
    }

    #[test]
    fn same_way_and_collapsed_edges_are_not_shells() {
        // Edge 2-4 used twice the same way; edge 1-1 collapsed.
        for triangles in [&[[2, 4, 7], [2, 4, 9]][..], &[[1, 1, 2]]] {
            assert_eq!(components(triangles)[0].closure, Closure::NonManifold);
        }
    }

    #[test]
    fn a_closed_part_is_one_shell_and_a_non_manifold_one_a_shell_per_facet() {
        // A tetrahedron, and apart from it three triangles on one edge.
        let mut positions: Vec<Point3> = [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]]
            .map(Point3::from_array)
            .to_vec();
        positions.extend(
            [
                [5., 0., 0.],
                [6., 0., 0.],
                [5., 1., 0.],
                [5., -1., 0.],
                [5., 0., 1.],
            ]
            .map(Point3::from_array),
        );
        let triangles = [
            [0, 2, 1],
            [0, 1, 3],
            [1, 2, 3],
            [2, 0, 3],
            [4, 5, 6],
            [5, 4, 7],
            [4, 5, 8],
        ];
        let parts = components(&triangles);
        let closures: Vec<_> = parts.iter().map(|p| p.closure).collect();
        assert_eq!(closures, [Closure::Closed, Closure::NonManifold]);
        // Four faces of the tetrahedron, none in one plane with another.
        let closed = component_shells(&positions, &parts[0], PRECISION).unwrap();
        assert_eq!(closed.len(), 1);
        assert_eq!(closed[0].polygons.len(), 4);
        let fan = component_shells(&positions, &parts[1], PRECISION).unwrap();
        assert_eq!(fan.len(), 3);
        assert!(fan.iter().all(|shell| shell.polygons.len() == 1));
    }

    #[test]
    fn a_part_with_no_face_has_no_shell() {
        // A facet whose corners are two points has no area.
        let positions = [[0., 0., 0.], [1., 0., 0.]].map(Point3::from_array);
        let parts = components(&[[0, 0, 1]]);
        assert!(
            component_shells(&positions, &parts[0], PRECISION)
                .unwrap()
                .is_empty()
        );
    }
}
