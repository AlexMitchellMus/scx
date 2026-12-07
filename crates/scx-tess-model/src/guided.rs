// Written for solidcorex. Apache-2.0.
//! A guided display mesh's guides and result (scx-tess's `mesh_with_guides`, the pin's guided
//! charts), and a face's display isoparm lines (scx-tess's `isoparms`).

use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;

use crate::index::{EdgeIndex, FaceIndex};
use crate::mesh::Mesh;

/// A station of a display path: a point inside its face's chart, or an existing edge's
/// parameter, so the faces either side share it. No authored topology.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum DisplayGuidePoint {
    /// A point strictly inside the face's chart, in its `uv`.
    Surface(Point2),
    /// A point on one of the face's edges.
    Edge {
        /// The edge.
        edge: EdgeIndex,
        /// Its parameter, in the edge's interval.
        parameter: f64,
    },
}

/// One continuous display path on one face. Pieces of a path on neighbouring faces meet at
/// the same edge station.
#[derive(Clone, Debug, PartialEq)]
pub struct DisplayGuide {
    /// The face.
    pub face: FaceIndex,
    /// The path's stations, in order.
    pub points: Vec<DisplayGuidePoint>,
}

/// A display mesh with its guides held as triangle sides.
#[derive(Clone, Debug, PartialEq)]
pub struct GuidedMesh {
    /// The mesh, whose triangle sides run along the guides.
    pub mesh: Mesh,
    /// Each guide's points, in the order given: its stations and every mesh node between,
    /// each consecutive two a triangle side.
    pub guides: Vec<Vec<Point3>>,
}

/// Most isoparm lines one direction of a face may ask for.
pub const MAX_ISOPARMS: usize = 1024;

/// One isoparm line of a face: points on its display triangles, in order along the line.
#[derive(Debug, Clone, PartialEq)]
pub struct IsoLine {
    /// The face it is drawn on.
    pub face: FaceIndex,
    /// Its points, at least two.
    pub points: Vec<Point3>,
}
