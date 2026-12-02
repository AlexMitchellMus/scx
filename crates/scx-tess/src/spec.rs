// Written for solidcorex. Apache-2.0.
//! [`TessSpec`]: what a tessellation is asked to hold.

use scx_num::fmath::cos;
use scx_num::units::{Length, Resolution};

use crate::error::{TessError, TessRefusal};

/// What a tessellation holds: a chord bound, and optionally a turning bound and a longest
/// segment. Every value is checked when the spec is made, against the resolution of the
/// document its bodies belong to; a body of another resolution is refused
/// ([`TessRefusal::Resolution`]).
///
/// - **Chord.** No point of a segment or triangle lies farther than `chord` from the curve
///   or surface it stands for, and no point of those farther from the mesh. A proved bound,
///   not a target (research 72 §6.2, §12.4 row 6).
/// - **Angle** (radians). No segment turns its curve's tangent by more, and none is longer
///   than the length over which an adjacent face's normal could turn by more.
/// - **Angle floor** (a sag). The angle binds only where a curve or surface of radius `r`
///   sags more than the floor over a turn of the angle, `r (1 - cos(angle / 2)) > floor`;
///   below, the chord alone does: a tiny radius on a large body is not divided into
///   facets finer than the chord asks for (the pin's display rule, [`crate::MeshTolerance`]).
///   A NURBS face or edge, with no one radius, keeps the angle everywhere.
/// - **Edge length.** No segment is longer.
/// - **Smallest angle** (radians, the pin's `MeshSpec::min_angle`). Each face is shaped
///   after it holds the chord: a point at the circumcentre of each triangle sharper than
///   the angle, or, where that point would cross or crowd a boundary segment (Ruppert's
///   rule), that segment's edge cut at its middle parameter and every face planned again.
///   An aim, not a bound: a corner of the boundary sharper than the angle keeps it, and a
///   face that rounds leave short is named in [`crate::PlanStats::unshaped`]. With it,
///   planar faces are triangulated with inner points too. Without it nothing is shaped.
///
/// There is no default: an invalid chord is refused, never replaced (the pin's 0.05 mm).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TessSpec {
    chord: Length,
    resolution: Resolution,
    angle: Option<f64>,
    angle_floor: Option<Length>,
    edge_length: Option<Length>,
    min_angle: Option<f64>,
}

/// The smallest angle a shaped mesh aims for unless asked otherwise: 25°, in radians (the
/// pin's `MESH_MIN_ANGLE`).
pub const MESH_MIN_ANGLE: f64 = 25.0 * core::f64::consts::PI / 180.0;

/// The largest smallest angle a shaped mesh takes: 30°, in radians (the pin's
/// `MAX_MESH_MIN_ANGLE`). Past about 30° Delaunay refinement need not end: each point it adds
/// can make new triangles sharper than the angle.
pub const MAX_MESH_MIN_ANGLE: f64 = 30.0 * core::f64::consts::PI / 180.0;

impl TessSpec {
    /// A spec holding `chord`, for bodies of resolution `resolution`.
    ///
    /// # Errors
    ///
    /// [`TessRefusal::Chord`] for a chord that is not finite or not above the resolution's
    /// zone: a bound below what the document can tell apart proves nothing.
    pub fn new(chord: Length, resolution: Resolution) -> Result<Self, TessError> {
        if above(chord, resolution) {
            Ok(Self {
                chord,
                resolution,
                angle: None,
                angle_floor: None,
                edge_length: None,
                min_angle: None,
            })
        } else {
            Err(TessError::Refused(TessRefusal::Chord { value: chord.mm() }))
        }
    }

    /// The same, holding the turning bound `radians` too.
    ///
    /// # Errors
    ///
    /// [`TessRefusal::Angle`] for an angle that is not finite or not above zero.
    pub fn with_angle(self, radians: f64) -> Result<Self, TessError> {
        if radians.is_finite() && radians > 0.0 {
            Ok(Self {
                angle: Some(radians),
                ..self
            })
        } else {
            Err(TessError::Refused(TessRefusal::Angle { value: radians }))
        }
    }

    /// The same, the turning bound binding only where it sags more than `sag`.
    ///
    /// # Errors
    ///
    /// [`TessRefusal::AngleFloor`] for a sag that is not finite or is negative.
    pub fn with_angle_floor(self, sag: Length) -> Result<Self, TessError> {
        if sag.mm().is_finite() && sag.mm() >= 0.0 {
            Ok(Self {
                angle_floor: Some(sag),
                ..self
            })
        } else {
            Err(TessError::Refused(TessRefusal::AngleFloor {
                value: sag.mm(),
            }))
        }
    }

    /// The same, with no segment longer than `length`.
    ///
    /// # Errors
    ///
    /// [`TessRefusal::EdgeLength`] for a length that is not finite or not above the
    /// resolution's zone.
    pub fn with_edge_length(self, length: Length) -> Result<Self, TessError> {
        if above(length, self.resolution) {
            Ok(Self {
                edge_length: Some(length),
                ..self
            })
        } else {
            Err(TessError::Refused(TessRefusal::EdgeLength {
                value: length.mm(),
            }))
        }
    }

    /// The same, shaped to the smallest angle `radians` ([`MESH_MIN_ANGLE`] the pin's
    /// default).
    ///
    /// # Errors
    ///
    /// [`TessRefusal::MinAngle`] for an angle not in (0, [`MAX_MESH_MIN_ANGLE`]].
    pub fn with_min_angle(self, radians: f64) -> Result<Self, TessError> {
        if radians > 0.0 && radians <= MAX_MESH_MIN_ANGLE {
            Ok(Self {
                min_angle: Some(radians),
                ..self
            })
        } else {
            Err(TessError::Refused(TessRefusal::MinAngle { value: radians }))
        }
    }

    /// The smallest angle shaped to, in radians.
    #[must_use]
    pub const fn min_angle(&self) -> Option<f64> {
        self.min_angle
    }

    /// The chord bound.
    #[must_use]
    pub const fn chord(&self) -> Length {
        self.chord
    }

    /// The resolution the spec was checked against.
    #[must_use]
    pub const fn resolution(&self) -> Resolution {
        self.resolution
    }

    /// The turning bound, in radians.
    #[must_use]
    pub const fn angle(&self) -> Option<f64> {
        self.angle
    }

    /// The sag below which the turning bound does not bind.
    #[must_use]
    pub const fn angle_floor(&self) -> Option<Length> {
        self.angle_floor
    }

    /// The turning bound at radius of curvature `rho` (mm): none where a turn of it sags no
    /// more than the floor.
    pub(crate) fn angle_at(&self, rho: f64) -> Option<f64> {
        turn_at(self.angle, self.angle_floor.map_or(0.0, Length::mm), rho)
    }

    /// The longest segment.
    #[must_use]
    pub const fn edge_length(&self) -> Option<Length> {
        self.edge_length
    }

    /// Refuses a body of another resolution.
    pub(crate) fn check(&self, body: Resolution) -> Result<(), TessError> {
        if body == self.resolution {
            Ok(())
        } else {
            Err(TessError::Refused(TessRefusal::Resolution {
                spec: self.resolution.zone().mm(),
                body: body.zone().mm(),
            }))
        }
    }
}

/// `angle` where radius `rho` sags more than `floor` over a turn of it; with no floor
/// (`0.0`) always `angle`.
pub(crate) fn turn_at(angle: Option<f64>, floor: f64, rho: f64) -> Option<f64> {
    angle.filter(|a| floor <= 0.0 || rho * (1.0 - cos(0.5 * a)) > floor)
}

fn above(l: Length, res: Resolution) -> bool {
    l.mm().is_finite() && l.mm() > res.zone().mm()
}
