// Written for solidcorex. Apache-2.0.
//! [`sweep_helix`] and [`loft_to_point`]: the app's entries over the screw sweep and the loft
//! to a point (research 88 PT41; the pin's `app/helix.rs`).
//!
//! The constructors are `scx_make::screw` and `scx_make::loft::loft_to_point`; what is here is
//! what the pin's entries add: a profile drawn in any plane, a helix about an axis through any
//! point of that plane, and the checks the app relies on, named as causes.
//!
//! - **Helix.** The profile of `plane` is moved into the screw's frame (origin on the axis, y
//!   along it, z the plane's) and swept `turns` turns, rising `pitch` per turn, right-handed
//!   about the axis; with a radial law of `(turn, offset)` pairs, a thread's groove fading in
//!   or out. Turns are in `(0, 200]` and the law's turns ascend within the sweep (pin).
//!   The pin sweeps the profile's outer loop only; the holes of the region are swept here too
//!   (a hollow profile gives a hollow coil), which `scx_make::screw` does for every region.
//! - **Loft to a point.** A planar loop of lines and arcs to an apex off its plane: a pyramid or
//!   cone, the base facing away from the apex whichever side it is on. A convex loop is the
//!   hull with the apex; one that is not goes to the loft to a point.
//!
//! | pin | here |
//! |---|---|
//! | `helix::sweep_helix`, `sweep_helix_radial`, `helix_profile` | [`sweep_helix`] (`radial` empty or not); the profile checks are `scx_make::ScrewFault` plus [`HelixCause`] |
//! | `helix::loft_to_point` | [`loft_to_point`] |
//! | `helix::rot` | `scx_surface::Rotation::about` (not needed) |
//! | `helix::sweep_helix_mesh`, `loft_to_point_with_rails` | not built: see 88 PT41 as built |

use scx_brep::Document;
use scx_make::loft::{LoftEnd, LoftError, LoftRefusal, Section, loft_hull_to_point};
use scx_make::{LawPoint, Made, MakeError, Screw, ScrewFaces, Walls};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

use crate::error::Caused;

/// Most turns of a helical sweep (the pin's cap).
pub const MAX_TURNS: f64 = 200.0;
/// The pitch's bound, in mm per turn (the pin's cap).
pub const MAX_PITCH: f64 = 1e7;

/// The helix a profile is swept along.
#[derive(Debug, Clone, Copy)]
pub struct Helix<'a> {
    /// The rise per turn (mm), signed.
    pub pitch: f64,
    /// The turns, in `(0, 200]`.
    pub turns: f64,
    /// The radial law: `(turn, offset mm)` pairs, turns strictly ascending within
    /// `[0, turns]`; empty for none.
    pub law: &'a [(f64, f64)],
    /// Whether a wall is cut only where it must be (the pin's `continuous_flanks`).
    pub continuous_flanks: bool,
}

/// Why a helical sweep or a loft to a point was refused.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum HelixCause {
    /// The axis has no direction, or a point is not finite.
    Axis,
    /// The turns are not in `(0, 200]`, or the pitch is not finite and below 1e7 mm.
    Motion,
    /// The radial law's turns do not ascend within the sweep's turns, or are not finite.
    Law,
    /// The profile has no area.
    Area,
    /// The axis does not lie in the profile's plane (the pin sweeps a profile across the
    /// helix through SMLib; the screw here turns a profile in a plane of its axis).
    AxisOutOfPlane,
    /// A segment other than a line, an arc or a circle (moved into the screw's frame).
    Segment,
    /// The apex is not finite, the loop is empty or has over 10 000 segments, or the apex
    /// lies in the loop's plane.
    Apex,
    /// The constructor's own refusal.
    Make(MakeError),
}

impl Caused for HelixCause {
    fn kind(&self) -> ErrorKind {
        match self {
            Self::Axis
            | Self::Motion
            | Self::Law
            | Self::Area
            | Self::AxisOutOfPlane
            | Self::Apex => ErrorKind::Refused,
            Self::Segment => ErrorKind::Unsupported,
            Self::Make(e) => e.kind(),
        }
    }

    fn name(&self) -> &'static str {
        match self {
            Self::Axis => "axis",
            Self::Motion => "motion",
            Self::Law => "law",
            Self::Area => "area",
            Self::AxisOutOfPlane => "axis_out_of_plane",
            Self::Segment => "segment",
            Self::Apex => "apex",
            Self::Make(e) => e.name(),
        }
    }
}

impl From<MakeError> for HelixCause {
    fn from(e: MakeError) -> Self {
        Self::Make(e)
    }
}

/// `point` of the plane's coordinates moved to the screw frame's.
fn mapped(plane: &Frame, to: &Frame, p: Point2) -> Point2 {
    let w = plane.origin().to_vec() + plane.x().as_vec() * p.x + plane.y().as_vec() * p.y
        - to.origin().to_vec();
    Point2::new(w.dot(to.x().as_vec()), w.dot(to.y().as_vec()))
}

/// The segments with each point moved by `m`, a rigid map of the plane (senses kept).
fn carried(segs: &[Segment], m: impl Fn(Point2) -> Point2) -> Result<Vec<Segment>, HelixCause> {
    segs.iter()
        .map(|s| {
            Ok(match *s {
                Segment::Line { start, end } => Segment::line(m(start), m(end)),
                Segment::Arc {
                    centre,
                    start,
                    end,
                    sense,
                } => Segment::arc(m(centre), m(start), m(end), sense),
                Segment::Circle {
                    centre,
                    radius,
                    sense,
                } => Segment::circle(m(centre), radius, sense),
                _ => return Err(HelixCause::Segment),
            })
        })
        .collect()
}

/// The region `profile` of `plane` as a region of frame `to`.
fn moved_region(profile: &Region, plane: &Frame, to: &Frame) -> Result<Region, HelixCause> {
    let map = |p: Point2| mapped(plane, to, p);
    let outer = carried(profile.outer().segments(), map)?;
    let holes = profile
        .holes()
        .iter()
        .map(|h| carried(h.segments(), map))
        .collect::<Result<Vec<_>, _>>()?;
    Region::new(outer, holes, profile.resolution()).map_err(|_| HelixCause::Area)
}

/// Sweeps `profile`, drawn in `plane`, along a helix about `axis` through `axis_origin`
/// (both in `plane`): `helix.turns` right-handed turns about the axis, rising `helix.pitch` per
/// turn, the profile keeping its attitude to the axis as a screw motion does, one wall per
/// profile segment.
///
/// # Errors
///
/// [`HelixCause`]: an axis with no direction or a point not finite; turns or pitch out of
/// range; a law out of order; a profile with no area; an axis out of the plane; a segment other
/// than a line or an arc; the constructor's own refusals (a profile on both sides of the axis
/// or touching it, coils that would meet, a pitch of zero without offset).
pub fn sweep_helix(
    profile: &Region,
    plane: &Frame,
    axis_origin: Point3,
    axis: Vec3,
    helix: &Helix<'_>,
    doc: &Document,
) -> Result<Made<ScrewFaces>, HelixCause> {
    let k = axis.normalized().ok_or(HelixCause::Axis)?.as_vec();
    if !(axis_origin.is_finite() && k.is_finite()) {
        return Err(HelixCause::Axis);
    }
    let Helix {
        pitch,
        turns,
        law,
        continuous_flanks,
    } = *helix;
    if !(pitch.is_finite()
        && turns.is_finite()
        && turns > 0.0
        && turns <= MAX_TURNS
        && pitch.abs() < MAX_PITCH)
    {
        return Err(HelixCause::Motion);
    }
    if !law.windows(2).all(|w| matches!(w, [a, b] if b.0 > a.0))
        || law
            .iter()
            .any(|(t, o)| !(t.is_finite() && o.is_finite() && *t >= 0.0 && *t <= turns))
    {
        return Err(HelixCause::Law);
    }
    if profile.area().abs() < 1e-9 {
        return Err(HelixCause::Area);
    }
    // The screw's frame: origin on the axis, y along it, z the plane's.
    let tol = doc.resolution().zone().mm();
    let z = plane.z().as_vec();
    if k.dot(z).abs() > 1e-9
        || (axis_origin.to_vec() - plane.origin().to_vec())
            .dot(z)
            .abs()
            > tol
    {
        return Err(HelixCause::AxisOutOfPlane);
    }
    let x = k.cross(z);
    let frame = Frame::new(axis_origin, z, x).ok_or(HelixCause::Axis)?;
    let region = moved_region(profile, plane, &frame)?;
    let motion = Screw {
        pitch,
        turns,
        law: law
            .iter()
            .map(|&(turn, offset)| LawPoint { turn, offset })
            .collect(),
        walls: if continuous_flanks {
            Walls::Joined
        } else {
            Walls::Pieces
        },
    };
    Ok(scx_make::screw(&region, &frame, &motion, doc)?)
}

/// The faces of a [`loft_to_point`], by role.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ApexLoft {
    /// The cap on the loop.
    pub base: Option<scx_brep::FaceId>,
    /// The walls round the loop, one per piece for a convex loop and a loft's walls for the
    /// other.
    pub walls: Vec<scx_brep::FaceId>,
}

/// A solid from the planar loop `segments` of `plane` (lines and arcs, in its coordinates) to
/// `apex`, off the plane: a pyramid, or a cone for a circle. The base faces away from the apex.
///
/// A convex loop is the hull of the loop and the apex (`scx_make::loft::loft_hull_to_point`:
/// a flat triangle for each side, a cone for each arc), the apex on either side of the plane.
/// A loop that is not convex is the loft through the loop to the apex
/// (`scx_make::loft::loft_to_point`), which takes smooth one-piece loops (an ellipse, a spline
/// section) and refuses the others, as the constructor says.
///
/// # Errors
///
/// [`HelixCause::Apex`] for an apex not finite or in the plane (within 1e-9 mm), an empty
/// loop, or over 10 000 segments; [`HelixCause::Segment`] for a segment other than a line, an
/// arc or a circle; the constructors' refusals as [`HelixCause::Make`]. A convex loop with a
/// cone beside a flat wall (a rounded square) is refused there, `ApexUndecided`: the pin
/// builds it.
pub fn loft_to_point(
    segments: &[Segment],
    plane: &Frame,
    apex: Point3,
    doc: &Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Made<ApexLoft>, HelixCause> {
    if !apex.is_finite() || segments.is_empty() || segments.len() > 10_000 {
        return Err(HelixCause::Apex);
    }
    let height = (apex.to_vec() - plane.origin().to_vec()).dot(plane.z().as_vec());
    if height.abs() < 1e-9 {
        return Err(HelixCause::Apex);
    }
    if segments.iter().any(|s| {
        !matches!(
            s,
            Segment::Line { .. } | Segment::Arc { .. } | Segment::Circle { .. }
        )
    }) {
        return Err(HelixCause::Segment);
    }
    let section = Section::new(*plane, segments.to_vec());
    match loft_hull_to_point(&section, apex, doc) {
        Ok(Made { body, faces }) => Ok(Made {
            body,
            faces: ApexLoft {
                base: Some(faces.base),
                walls: faces.walls,
            },
        }),
        Err(MakeError::Loft(LoftError::Refused(LoftRefusal::NotConvex { .. }))) => {
            let Made { body, faces } =
                scx_make::loft::loft_to_point(&[section], apex, LoftEnd::Free, doc, budget, stop)?;
            Ok(Made {
                body,
                faces: ApexLoft {
                    base: faces.start,
                    walls: faces.walls,
                },
            })
        }
        Err(e) => Err(e.into()),
    }
}
