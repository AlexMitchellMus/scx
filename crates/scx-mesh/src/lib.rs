// Written for solidcorex. Apache-2.0.
//! Triangle meshes (research 78 §3, task ME1).
//!
//! - [`TriMesh`]: indexed triangles, manifold by construction (each edge used once or
//!   twice, opposite ways; each vertex one fan). [`TriMesh::check_closed`] tells a closed
//!   mesh.
//! - [`weld`]: a triangle soup to a [`TriMesh`], exactly by default or within a stated
//!   distance ([`Weld`]), deterministic and independent of the soup's order, each refusal
//!   typed and naming its corner, triangle, edge or vertex.
//! - Errors are [`MeshError`] in 01 §5.1's shape.
//!
//! Exact orientation in space, which the later mesh tasks decide by, is
//! `scx_num::predicates::orient3d`; a faceted body's volume is `scx_mass::faceted_volume`.

mod error;
mod mesh;
mod weld;

pub use error::{Corner, MeshError, MeshRefusal};
pub use mesh::{TriMesh, TriangleId, VertexId};
pub use weld::{Weld, weld};
