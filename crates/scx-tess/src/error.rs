// Written for solidcorex. Apache-2.0.
//! [`TessError`]: why a tessellation did not finish, by [`ErrorKind`].
//!
//! No variant carries a string; each names the value or entity it failed at.

use core::fmt;

use scx_brep::{EdgeId, FaceId};
use scx_num::error::ErrorKind;
use scx_surface::{CurveKind, SurfaceKind};

/// Why a tessellation did not finish.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum TessError {
    /// The request is not one a tessellation can answer.
    Refused(TessRefusal),
    /// The body is valid and this mesher cannot bound it yet.
    Unsupported(TessUnsupported),
    /// The budget ran out.
    Exhausted {
        /// The budget's limit.
        limit: u64,
    },
    /// The stop flag was set.
    Cancelled,
    /// The mesher failed on a valid body: a bug.
    Defect(TessDefect),
}

/// Why a request was refused.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum TessRefusal {
    /// A chord that is not finite or not above the resolution's zone.
    Chord {
        /// The value asked for, in mm.
        value: f64,
    },
    /// A turning bound that is not finite or not above zero.
    Angle {
        /// The value asked for, in radians.
        value: f64,
    },
    /// A smallest angle to shape to outside (0, [`crate::MAX_MESH_MIN_ANGLE`]].
    MinAngle {
        /// The value asked for, in radians.
        value: f64,
    },
    /// An angle floor that is not finite or is negative.
    AngleFloor {
        /// The value asked for, in mm.
        value: f64,
    },
    /// A motion that is not a rotation and a translation.
    Motion,
    /// A mesh charged to a preview with a point that is not finite.
    NotFinite,
    /// A preview that needs more triangles than its budget has left: one per face before
    /// meshing, its triangles after.
    Preview {
        /// The triangles it needs.
        needed: usize,
        /// The triangles left.
        remaining: usize,
    },
    /// A longest segment that is not finite or not above the resolution's zone.
    EdgeLength {
        /// The value asked for, in mm.
        value: f64,
    },
    /// A body of another resolution than the spec was checked against.
    Resolution {
        /// The spec's zone, in mm.
        spec: f64,
        /// The body's zone, in mm.
        body: f64,
    },
    /// An edge would need more segments than a mesh can index.
    TooFine {
        /// The edge.
        edge: EdgeId,
        /// The segments it would need.
        needed: f64,
    },
    /// A face would need more points than a mesh can index.
    FaceTooFine {
        /// The face.
        face: FaceId,
        /// The points it would need.
        needed: f64,
    },
    /// A face id that is not a live face of the body.
    NoFace {
        /// The id.
        face: FaceId,
    },
}

/// What this mesher does not bound yet.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum TessUnsupported {
    /// An edge on a curve kind with no sampling rule: none of today's kinds (every one has
    /// a rule), a kind added after this sampler.
    EdgeKind {
        /// The edge.
        edge: EdgeId,
        /// Its curve's kind.
        kind: CurveKind,
    },
    /// A face with no curvature bound: a NURBS or procedural face whose net or second
    /// partials give none, or under an angle bound one with a box near a pole whose turn
    /// is not proved or a C0 knot line its boundary crosses between samples.
    FaceKind {
        /// The face.
        face: FaceId,
        /// Its surface's kind.
        kind: SurfaceKind,
    },
    /// A NURBS edge whose derivative enclosures bound no count: a speed that may vanish, or
    /// an enclosure that is not finite.
    NoBound {
        /// The edge.
        edge: EdgeId,
    },
}

/// The mesher's own failure on a valid body.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum TessDefect {
    /// The closed-form count missed the chord in its own check: a rounding the count's
    /// margin did not cover.
    Sagitta {
        /// The edge.
        edge: EdgeId,
    },
    /// An edge's end vertex is not among the body's live vertices.
    Unindexed {
        /// The edge.
        edge: EdgeId,
    },
    /// Two of a face's boundary segments cross in its `uv`: two edges closer than their
    /// chords, or a face whose loops cross.
    Crossing {
        /// The face.
        face: FaceId,
    },
    /// Two of a face's boundary points coincide in its `uv`, or on a planar face three on one
    /// triangle are on a line to rounding: two edges that touch where the body has no vertex
    /// for both.
    Duplicate {
        /// The face.
        face: FaceId,
    },
    /// The triangulation lost its own structure, or its constraints bound no region.
    Triangulation {
        /// The face.
        face: FaceId,
    },
    /// A curved face still has a triangle past its chord, angle or edge-length bound, or
    /// folded over, after the most rounds of added points.
    Refinement {
        /// The face.
        face: FaceId,
    },
    /// An edge's polyline segment is not a triangle side once on each of its two faces, the
    /// two the opposite way round: the faces' triangles do not meet along it (a face
    /// triangulated past its boundary). Checked once every face is meshed.
    Crack {
        /// The edge.
        edge: EdgeId,
    },
    /// A chord off every edge is a side of two faces' triangles, four in all, after one of
    /// them was meshed again with a point on it: the mesh would not be a manifold.
    Doubled {
        /// One of the two faces.
        face: FaceId,
    },
    /// Two of a face's triangles still fold back on each other after the most rounds of
    /// mending: a strip of the face far thinner than its bend between its points.
    Folded {
        /// The face.
        face: FaceId,
    },
}

impl TessError {
    /// The kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Refused(_) => ErrorKind::Refused,
            Self::Unsupported(_) => ErrorKind::Unsupported,
            Self::Exhausted { .. } => ErrorKind::Exhausted,
            Self::Cancelled => ErrorKind::Cancelled,
            Self::Defect(_) => ErrorKind::Defect,
        }
    }

    /// Whether it ends a whole run, not one face or edge of it: the budget ran out or the
    /// stop flag was set.
    #[must_use]
    pub const fn ends_run(&self) -> bool {
        matches!(self, Self::Exhausted { .. } | Self::Cancelled)
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Refused(TessRefusal::Chord { .. }) => "chord",
            Self::Refused(TessRefusal::Angle { .. }) => "angle",
            Self::Refused(TessRefusal::EdgeLength { .. }) => "edge_length",
            Self::Refused(TessRefusal::AngleFloor { .. }) => "angle_floor",
            Self::Refused(TessRefusal::MinAngle { .. }) => "min_angle",
            Self::Refused(TessRefusal::Motion) => "motion",
            Self::Refused(TessRefusal::Preview { .. }) => "preview",
            Self::Refused(TessRefusal::NotFinite) => "not_finite",
            Self::Refused(TessRefusal::Resolution { .. }) => "resolution",
            Self::Refused(TessRefusal::TooFine { .. }) => "too_fine",
            Self::Refused(TessRefusal::FaceTooFine { .. }) => "face_too_fine",
            Self::Refused(TessRefusal::NoFace { .. }) => "no_face",
            Self::Unsupported(TessUnsupported::EdgeKind { .. }) => "edge_kind",
            Self::Unsupported(TessUnsupported::FaceKind { .. }) => "face_kind",
            Self::Unsupported(TessUnsupported::NoBound { .. }) => "no_bound",
            Self::Exhausted { .. } => "exhausted",
            Self::Cancelled => "cancelled",
            Self::Defect(TessDefect::Sagitta { .. }) => "sagitta",
            Self::Defect(TessDefect::Unindexed { .. }) => "unindexed",
            Self::Defect(TessDefect::Crossing { .. }) => "crossing",
            Self::Defect(TessDefect::Duplicate { .. }) => "duplicate",
            Self::Defect(TessDefect::Triangulation { .. }) => "triangulation",
            Self::Defect(TessDefect::Refinement { .. }) => "refinement",
            Self::Defect(TessDefect::Crack { .. }) => "crack",
            Self::Defect(TessDefect::Doubled { .. }) => "doubled",
            Self::Defect(TessDefect::Folded { .. }) => "folded",
        }
    }
}

impl fmt::Display for TessError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::Refused(TessRefusal::Chord { value }) => {
                write!(f, "chord {value} mm is not finite and above the resolution")
            }
            Self::Refused(TessRefusal::Angle { value }) => {
                write!(f, "angle {value} rad is not finite and above zero")
            }
            Self::Refused(TessRefusal::EdgeLength { value }) => {
                write!(
                    f,
                    "edge length {value} mm is not finite and above the resolution"
                )
            }
            Self::Refused(TessRefusal::MinAngle { value }) => {
                write!(
                    f,
                    "smallest angle {value} rad is not above zero and at most {} rad",
                    crate::MAX_MESH_MIN_ANGLE
                )
            }
            Self::Refused(TessRefusal::AngleFloor { value }) => {
                write!(f, "angle floor {value} mm is not finite and at least zero")
            }
            Self::Refused(TessRefusal::Motion) => {
                f.write_str("the motion is not a rotation and a translation")
            }
            Self::Refused(TessRefusal::NotFinite) => f.write_str("a point is not finite"),
            Self::Refused(TessRefusal::Preview { needed, remaining }) => {
                write!(
                    f,
                    "the preview needs {needed} triangles and {remaining} are left"
                )
            }
            Self::Refused(TessRefusal::Resolution { spec, body }) => {
                write!(
                    f,
                    "the spec is for resolution {spec} mm and the body's is {body} mm"
                )
            }
            Self::Refused(TessRefusal::TooFine { edge, needed }) => {
                write!(f, "{edge}: {needed} segments are more than a mesh indexes")
            }
            Self::Refused(TessRefusal::FaceTooFine { face, needed }) => {
                write!(f, "{face}: {needed} points are more than a mesh indexes")
            }
            Self::Refused(TessRefusal::NoFace { face }) => write!(f, "{face} is not a live face"),
            Self::Unsupported(TessUnsupported::EdgeKind { edge, kind }) => {
                write!(f, "{edge}: no sampling rule for a {kind} edge")
            }
            Self::Unsupported(TessUnsupported::FaceKind { face, kind }) => {
                write!(f, "{face}: no curvature bound for a {kind} face")
            }
            Self::Unsupported(TessUnsupported::NoBound { edge }) => {
                write!(f, "{edge}: the derivative enclosures bound no count")
            }
            Self::Exhausted { limit } => write!(f, "the budget of {limit} ran out"),
            Self::Cancelled => f.write_str("stopped"),
            Self::Defect(TessDefect::Sagitta { edge }) => {
                write!(f, "{edge}: the closed-form count missed the chord")
            }
            Self::Defect(TessDefect::Unindexed { edge }) => {
                write!(f, "{edge}: an end vertex is not live")
            }
            Self::Defect(TessDefect::Crossing { face }) => {
                write!(f, "{face}: two boundary segments cross in uv")
            }
            Self::Defect(TessDefect::Duplicate { face }) => {
                write!(f, "{face}: two boundary points coincide")
            }
            Self::Defect(TessDefect::Triangulation { face }) => {
                write!(f, "{face}: the triangulation failed")
            }
            Self::Defect(TessDefect::Refinement { face }) => {
                write!(
                    f,
                    "{face}: a triangle still misses its bound after the most rounds"
                )
            }
            Self::Defect(TessDefect::Crack { edge }) => {
                write!(f, "{edge}: its faces' triangles do not meet along it")
            }
            Self::Defect(TessDefect::Doubled { face }) => {
                write!(f, "{face}: a chord of its triangles is another face's too")
            }
            Self::Defect(TessDefect::Folded { face }) => {
                write!(f, "{face}: its triangles fold back on each other")
            }
        }
    }
}

impl std::error::Error for TessError {}

impl From<scx_num::budget::Exhausted> for TessError {
    fn from(e: scx_num::budget::Exhausted) -> Self {
        Self::Exhausted { limit: e.limit }
    }
}

impl From<scx_num::budget::Stopped> for TessError {
    fn from(_: scx_num::budget::Stopped) -> Self {
        Self::Cancelled
    }
}
