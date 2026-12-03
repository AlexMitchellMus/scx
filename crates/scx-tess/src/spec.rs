// Written for solidcorex. Apache-2.0.
//! [`TessSpec`]: what a tessellation is asked to hold.

use std::sync::Arc;

use scx_num::fmath::cos;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::Point3;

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
/// - **Size field** ([`SizeField`], the pin's `size_at`). The longest side a segment or
///   triangle may have at a point; where it asks for less than the edge length (or the edge
///   length is not set), it is the longest side there, read at the middle of each edge
///   segment and each triangle side. Never below the resolution's zone. Where it asks for
///   nothing (`None`) nothing changes.
///
/// There is no default: an invalid chord is refused, never replaced (the pin's 0.05 mm).
#[derive(Debug, Clone, PartialEq)]
pub struct TessSpec {
    chord: Length,
    resolution: Resolution,
    angle: Option<f64>,
    angle_floor: Option<Length>,
    edge_length: Option<Length>,
    min_angle: Option<f64>,
    size_field: Option<SizeField>,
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
                size_field: None,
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

    /// The same, with the size field `field` (see the type's docs).
    #[must_use]
    pub fn with_size_field(self, field: SizeField) -> Self {
        Self {
            size_field: Some(field),
            ..self
        }
    }

    /// The size field, if one is set.
    #[must_use]
    pub const fn size_field(&self) -> Option<&SizeField> {
        self.size_field.as_ref()
    }

    /// The size field with the zone it is read against.
    pub(crate) fn ask(&self) -> Ask {
        Ask {
            field: self.size_field.clone(),
            zone: self.resolution.zone().mm(),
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

/// A spec's size field with its resolution's zone, as a face's rules read it.
#[derive(Clone, Debug)]
pub(crate) struct Ask {
    field: Option<SizeField>,
    zone: f64,
}

impl Ask {
    /// The side asked at `p`, in mm; `None` for no field or no ask there.
    pub(crate) fn at(&self, p: Point3) -> Option<f64> {
        self.field.as_ref().and_then(|f| f.at(p, self.zone))
    }

    /// Whether `a` and `b`, a triangle side or segment, are longer than the field asks at
    /// their middle (within `slack`, a relative room).
    pub(crate) fn exceeded_by(&self, a: Point3, b: Point3, slack: f64) -> bool {
        let d = b - a;
        self.at(a + d * 0.5)
            .is_some_and(|ask| d.length() > ask * (1.0 + slack))
    }

    /// Whether a side of the triangle `t` is longer than the field asks at its middle.
    pub(crate) fn long_corners(&self, t: [Point3; 3], slack: f64) -> bool {
        let [a, b, c] = t;
        [(a, b), (b, c), (c, a)]
            .iter()
            .any(|&(p, q)| self.exceeded_by(p, q, slack))
    }

    /// Whether a field is set.
    pub(crate) const fn is_set(&self) -> bool {
        self.field.is_some()
    }
}

/// A size function: the longest side asked at a point of space, in mm, or `None` where it
/// asks for nothing (the pin's `size_at`, whose non-finite or non-positive value meant the
/// same). Held by [`TessSpec::with_size_field`]; two fields are equal when they are the same
/// function.
#[derive(Clone)]
pub struct SizeField(Arc<dyn Fn(Point3) -> Option<Length> + Send + Sync>);

impl SizeField {
    /// The field `f`, read from many threads.
    #[must_use]
    pub fn new(f: impl Fn(Point3) -> Option<Length> + Send + Sync + 'static) -> Self {
        Self(Arc::new(f))
    }

    /// The side asked at `p`, in mm, at least `zone`; `None` for no ask (or one that is not
    /// finite and above zero).
    pub(crate) fn at(&self, p: Point3, zone: f64) -> Option<f64> {
        (self.0)(p)
            .map(Length::mm)
            .filter(|s| s.is_finite() && *s > 0.0)
            .map(|s| s.max(zone))
    }
}

impl core::fmt::Debug for SizeField {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str("SizeField(..)")
    }
}

impl PartialEq for SizeField {
    fn eq(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.0, &other.0)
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
