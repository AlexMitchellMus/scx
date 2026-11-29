// Written for solidcorex. Apache-2.0.
//! [`MeshError`]: why a mesh operation did not finish, by [`ErrorKind`].
//!
//! Each variant names the triangle, corner, vertex or edge it failed at.

use core::fmt;

use scx_num::error::ErrorKind;

use crate::mesh::{TriangleId, VertexId};

/// Why a mesh operation did not finish.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum MeshError {
    /// The input is not one the operation takes.
    Refused(MeshRefusal),
}

/// One corner of a triangle of a soup: the triangle and which of its three corners.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Corner {
    /// The triangle.
    pub triangle: TriangleId,
    /// Which corner, `0`, `1` or `2`.
    pub corner: u8,
}

/// Why an input was refused.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum MeshRefusal {
    /// More triangles than a mesh indexes: its corners must number at most `u32::MAX`.
    TooLarge {
        /// The soup's triangle count.
        triangles: usize,
    },
    /// A corner with a coordinate that is not finite.
    NotFinite {
        /// The corner.
        at: Corner,
    },
    /// A `Weld::Within` distance below the document's resolution, or not finite: a weld
    /// distance is a request, at least the resolution.
    WeldBelowResolution,
    /// A class of corners joined through pairs within the weld distance whose diameter
    /// exceeds twice it: the corners do not form one place.
    ClusterTooWide {
        /// The vertex the class would have been.
        vertex: VertexId,
    },
    /// A triangle two of whose corners are one vertex after the weld.
    Collapsed {
        /// The triangle, in the soup.
        triangle: TriangleId,
    },
    /// An edge more than two triangles use.
    NonManifoldEdge {
        /// The lower vertex.
        a: VertexId,
        /// The higher vertex.
        b: VertexId,
    },
    /// Two triangles that run their shared edge the same way: they face opposite ways, or
    /// one repeats the other.
    Winding {
        /// The later of the two.
        triangle: TriangleId,
    },
    /// A vertex whose triangles do not form one fan: two sheets or cones meet at it.
    NonManifoldVertex {
        /// The vertex.
        vertex: VertexId,
    },
    /// An edge one triangle alone uses: the mesh does not close. `a` to `b` is the way
    /// that triangle runs it.
    OpenEdge {
        /// Where the triangle's edge starts.
        a: VertexId,
        /// Where it ends.
        b: VertexId,
    },
}

impl MeshError {
    /// The kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Refused(_) => ErrorKind::Refused,
        }
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Refused(MeshRefusal::TooLarge { .. }) => "too_large",
            Self::Refused(MeshRefusal::NotFinite { .. }) => "not_finite",
            Self::Refused(MeshRefusal::WeldBelowResolution) => "weld_below_resolution",
            Self::Refused(MeshRefusal::ClusterTooWide { .. }) => "cluster_too_wide",
            Self::Refused(MeshRefusal::Collapsed { .. }) => "collapsed",
            Self::Refused(MeshRefusal::NonManifoldEdge { .. }) => "non_manifold_edge",
            Self::Refused(MeshRefusal::Winding { .. }) => "winding",
            Self::Refused(MeshRefusal::NonManifoldVertex { .. }) => "non_manifold_vertex",
            Self::Refused(MeshRefusal::OpenEdge { .. }) => "open_edge",
        }
    }
}

impl fmt::Display for Corner {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{} corner {}", self.triangle, self.corner)
    }
}

impl fmt::Display for MeshError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::Refused(MeshRefusal::TooLarge { triangles }) => {
                write!(f, "{triangles} triangles: more corners than a mesh indexes")
            }
            Self::Refused(MeshRefusal::NotFinite { at }) => {
                write!(f, "{at}: a coordinate is not finite")
            }
            Self::Refused(MeshRefusal::WeldBelowResolution) => {
                write!(f, "the weld distance is below the resolution")
            }
            Self::Refused(MeshRefusal::ClusterTooWide { vertex }) => {
                write!(
                    f,
                    "{vertex}: its corners span more than twice the weld distance"
                )
            }
            Self::Refused(MeshRefusal::Collapsed { triangle }) => {
                write!(f, "{triangle}: two corners weld to one vertex")
            }
            Self::Refused(MeshRefusal::NonManifoldEdge { a, b }) => {
                write!(f, "edge {a}-{b}: more than two triangles use it")
            }
            Self::Refused(MeshRefusal::Winding { triangle }) => {
                write!(
                    f,
                    "{triangle}: runs a shared edge the way its neighbour does"
                )
            }
            Self::Refused(MeshRefusal::NonManifoldVertex { vertex }) => {
                write!(f, "{vertex}: its triangles are not one fan")
            }
            Self::Refused(MeshRefusal::OpenEdge { a, b }) => {
                write!(f, "edge {a}-{b}: one triangle alone uses it")
            }
        }
    }
}

impl std::error::Error for MeshError {}
