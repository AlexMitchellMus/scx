// Written for solidcorex. Apache-2.0.
//! Why an interchange service refused its input: [`SweepRefusal`], [`FaceRefusal`],
//! [`DecodeRefusal`], [`MeshRefusal`] and [`RepairRefusal`].

use core::fmt;

/// Why an interchange sweep cannot become an exact prism, or its solid cannot be measured or
/// meshed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum SweepRefusal {
    /// The direction is not perpendicular to the profile.
    Oblique,
    /// The extrusion has no finite positive depth.
    NoDepth,
    /// The direction has no finite length above `1e-12` (not upstream: the pin measures and
    /// meshes such a sweep with its length taken as `1e-12`, or as nothing).
    NoDirection,
    /// The host has no usable placement frame.
    InvalidFrame,
    /// A corner is outside the caller's coordinate limit.
    OutsideDesign,
    /// The outer profile does not span an area.
    EmptyProfile,
    /// An opening's direction is not perpendicular to its profile.
    ObliqueOpening,
    /// An opening has no usable placement frame.
    InvalidOpeningFrame,
}

impl fmt::Display for SweepRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Oblique => "it is not extruded straight",
            Self::NoDepth => "it has no depth",
            Self::NoDirection => "it has no direction",
            Self::InvalidFrame => "its placement is not a frame",
            Self::OutsideDesign => "it lies further from the origin than a design holds",
            Self::EmptyProfile => "its profile has no area",
            Self::ObliqueOpening => "an opening is not extruded straight",
            Self::InvalidOpeningFrame => "an opening's placement is not a frame",
        })
    }
}

impl std::error::Error for SweepRefusal {}

/// Why no polygon set could be recovered from source facets.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum FaceRefusal {
    /// Precision must be positive and finite.
    Precision,
    /// A source facet references a non-finite coordinate.
    Coordinate,
    /// Point identifiers must fit the source facet representation.
    Capacity,
    /// The intermediate polygon graph refers to a missing facet or vertex.
    Topology,
}

impl fmt::Display for FaceRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Precision => "invalid facet precision",
            Self::Coordinate => "non-finite facet coordinate",
            Self::Capacity => "too many facet vertices for 32-bit indices",
            Self::Topology => "inconsistent source facet graph",
        })
    }
}

impl std::error::Error for FaceRefusal {}

/// Why a placement, curve or section could not be decoded from a file's numbers (not
/// upstream: the pin falls back to a coordinate axis, or returns no points, where these
/// refuse).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum DecodeRefusal {
    /// A given direction has no finite length above the decoder's minimum.
    NoDirection,
    /// A placement's reference direction lies along its axis, so it fixes no first axis.
    ReferenceAlongAxis,
    /// A point, radius or angle is not finite.
    NotFinite,
    /// A circle or arc was asked for in fewer than three sides.
    TooFewSides,
    /// A map shears the axes of a sweep, so its image is no right prism.
    Sheared,
}

impl fmt::Display for DecodeRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::NoDirection => "a direction has no length",
            Self::ReferenceAlongAxis => "the reference direction lies along the axis",
            Self::NotFinite => "a number is not finite",
            Self::TooFewSides => "a circle needs at least three sides",
            Self::Sheared => "the map shears the sweep",
        })
    }
}

impl std::error::Error for DecodeRefusal {}

/// Why source facets could not be welded, a tube meshed, or a mesh joined or cut (the pin's
/// `faceted_exchange::mesh::Refusal`, with the tube's refusals added: the pin gives an empty
/// mesh, or `None`, where these refuse).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum MeshRefusal {
    /// A coordinate is not finite, an index names no corner, or a tolerance is not positive
    /// and finite.
    Invalid,
    /// The caller's work limit or the result's index capacity was reached.
    Limit,
    /// A tube's path has fewer than two distinct points.
    NoPath,
    /// A tube's round has fewer than three sides.
    TooFewSides,
    /// A tube's radius is not positive and finite, or its bore not inside it.
    Radius,
}

impl fmt::Display for MeshRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Invalid => "invalid source facet or tolerance",
            Self::Limit => "source facet work or vertex limit exceeded",
            Self::NoPath => "the path has fewer than two distinct points",
            Self::TooFewSides => "a round needs at least three sides",
            Self::Radius => "the radius is not positive, or the bore is not inside it",
        })
    }
}

impl std::error::Error for MeshRefusal {}

/// Why a mesh was not repaired (the pin's `faceted_exchange::repair::RepairError`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum RepairRefusal {
    /// A corner that is not finite or is too far out, a triangle naming a corner the mesh
    /// does not have, or no triangles.
    Invalid,
    /// More triangles than [`crate::repair::MOST_TRIANGLES`], or holes too large to fill
    /// within the work limit.
    Limit,
    /// The caller stopped the repair.
    Cancelled,
}

impl fmt::Display for RepairRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Invalid => {
                "the mesh has corners that are not finite, triangles that name missing corners, or no triangles"
            }
            Self::Limit => "the mesh is too large to repair",
            Self::Cancelled => "the repair was cancelled",
        })
    }
}

impl std::error::Error for RepairRefusal {}
