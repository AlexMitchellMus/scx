// Written for solidcorex. Apache-2.0.
//! [`MeshError`]: why a mesh operation did not finish, by [`ErrorKind`].
//!
//! Each variant names the triangle, corner, vertex or edge it failed at.

use core::fmt;

use scx_num::budget::{Exhausted, Stopped};
use scx_num::error::ErrorKind;

use scx_brep::{EdgeId, FaceId};
use scx_make::MakeError;

use crate::mesh::{TriangleId, VertexId};

/// Why a mesh operation did not finish.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum MeshError {
    /// The input is not one the operation takes.
    Refused(MeshRefusal),
    /// The input is valid but holds a kind the operation does not handle yet.
    Unsupported(MeshCause),
    /// The body a recognition rebuilds was not made (MK14's error, other than the form
    /// not fitting, which is `NotRecognised`). Boxed: the error is large.
    Make(Box<MakeError>),
    /// The caller's stop flag was set.
    Stopped,
    /// The caller's budget ran out.
    Exhausted(Exhausted),
}

/// What an operation does not handle yet.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum MeshCause {
    /// A face whose surface the distance proof has no closed form for: it takes planes and
    /// cylinders.
    FaceKind {
        /// The face.
        face: FaceId,
    },
    /// An edge whose curve the distance proof has no closed form for: it takes lines and
    /// circles.
    EdgeKind {
        /// The edge.
        edge: EdgeId,
    },
    /// A face with no bounded box in uv (it reaches infinity, or a pcurve cannot be
    /// enclosed).
    Unbounded {
        /// The face.
        face: FaceId,
    },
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
    /// A fit deviation below the document's resolution, or not finite: a deviation is a
    /// request, at least the resolution (research 78 R13).
    DeviationBelowResolution,
    /// A mesh with no triangles, or a body with no faces, to measure a distance to.
    Empty,
    /// Corner normals not one triple per triangle.
    NormalsCount {
        /// The mesh's triangles.
        triangles: usize,
        /// The normal triples given.
        normals: usize,
    },
    /// A corner normal with a coordinate that is not finite.
    NormalNotFinite {
        /// The corner.
        at: Corner,
    },
    /// A precision that is not positive and finite: a bound is enclosed to some positive
    /// width.
    PrecisionNotPositive,
}

impl MeshError {
    /// The kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Refused(_) => ErrorKind::Refused,
            Self::Unsupported(_) => ErrorKind::Unsupported,
            Self::Make(e) => e.kind(),
            Self::Stopped => ErrorKind::Cancelled,
            Self::Exhausted(e) => e.kind(),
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
            Self::Refused(MeshRefusal::DeviationBelowResolution) => "deviation_below_resolution",
            Self::Refused(MeshRefusal::Empty) => "empty",
            Self::Refused(MeshRefusal::NormalsCount { .. }) => "normals_count",
            Self::Refused(MeshRefusal::NormalNotFinite { .. }) => "normal_not_finite",
            Self::Refused(MeshRefusal::PrecisionNotPositive) => "precision_not_positive",
            Self::Unsupported(MeshCause::FaceKind { .. }) => "unsupported_face_kind",
            Self::Unsupported(MeshCause::EdgeKind { .. }) => "unsupported_edge_kind",
            Self::Unsupported(MeshCause::Unbounded { .. }) => "unbounded_face",
            Self::Make(_) => "make",
            Self::Stopped => "stopped",
            Self::Exhausted(e) => e.name(),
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
            Self::Refused(MeshRefusal::DeviationBelowResolution) => {
                write!(f, "the fit deviation is below the resolution")
            }
            Self::Refused(MeshRefusal::Empty) => {
                write!(f, "nothing to measure a distance to")
            }
            Self::Refused(MeshRefusal::NormalsCount { triangles, normals }) => {
                write!(
                    f,
                    "{normals} corner normal triples for {triangles} triangles"
                )
            }
            Self::Refused(MeshRefusal::NormalNotFinite { at }) => {
                write!(f, "{at}: a normal coordinate is not finite")
            }
            Self::Refused(MeshRefusal::PrecisionNotPositive) => {
                write!(f, "the precision is not positive and finite")
            }
            Self::Unsupported(MeshCause::FaceKind { face }) => {
                write!(f, "{face}: no closed-form distance for its surface")
            }
            Self::Unsupported(MeshCause::EdgeKind { edge }) => {
                write!(f, "{edge}: no closed-form distance for its curve")
            }
            Self::Unsupported(MeshCause::Unbounded { face }) => {
                write!(f, "{face}: no bounded box in uv")
            }
            Self::Make(ref e) => write!(f, "the rebuilt body: {e}"),
            Self::Stopped => write!(f, "stopped"),
            Self::Exhausted(e) => e.fmt(f),
        }
    }
}

impl From<Stopped> for MeshError {
    fn from(_: Stopped) -> Self {
        Self::Stopped
    }
}

impl From<Exhausted> for MeshError {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted(e)
    }
}

impl std::error::Error for MeshError {}
