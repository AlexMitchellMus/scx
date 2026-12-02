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
use scx_brep::op::Cx;
use scx_make::loft::{LoftEnd, LoftError, LoftRefusal, Section, loft_hull_to_point};
use scx_make::{LawPoint, Made, MakeError, Screw, ScrewFaces, Walls};
use scx_num::budget::Budget;
use scx_num::cert::{Basis, Owed};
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
    /// A guide rail that is not a polyline of two or more distinct finite points, or more than
    /// two rails.
    Rails,
    /// A mesh sweep's polygon, stations or turns out of range (3 to 64 corners, 8 to 720
    /// stations a turn, turns in `(0, 200]`).
    MeshRange,
    /// The welded mesh was refused.
    Mesh(scx_mesh::MeshError),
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
            | Self::Apex
            | Self::MeshRange
            | Self::Rails => ErrorKind::Refused,
            Self::Segment => ErrorKind::Unsupported,
            Self::Mesh(_) => ErrorKind::Defect,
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
            Self::Rails => "rails",
            Self::MeshRange => "mesh_range",
            Self::Mesh(_) => "mesh",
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
#[derive(Debug, Clone, PartialEq)]
pub struct ApexLoft {
    /// The cap on the loop.
    pub base: Option<scx_brep::FaceId>,
    /// The walls round the loop, one per piece for a convex loop and a loft's walls for the
    /// other.
    pub walls: Vec<scx_brep::FaceId>,
    /// `Some(Basis::Sampled { owed: Owed::ApexCrossing })` where the walls meet at the apex in
    /// a way the crossing check cannot decide (the body is exact; its proof is owed).
    pub basis: Option<Basis>,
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
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<ApexLoft>, HelixCause> {
    let (doc, stop) = (cx.doc, cx.stop);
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
        Ok(Made { body, faces }) => {
            // The walls meet at the apex: where the crossing check cannot decide the pairs the body
            // is exact but its proof is owed (the pin builds it).
            let decided = scx_check::faces_cross(&body, cx)
                .is_ok_and(|f| f.list.is_empty() && f.undecided.is_empty());
            let basis = (!decided).then_some(Basis::Sampled {
                owed: Owed::ApexCrossing,
            });
            Ok(Made {
                body,
                faces: ApexLoft {
                    base: Some(faces.base),
                    walls: faces.walls,
                    basis,
                },
            })
        }
        Err(MakeError::Loft(LoftError::Refused(LoftRefusal::NotConvex { .. }))) => {
            let Made { body, faces } =
                scx_make::loft::loft_to_point(&[section], apex, LoftEnd::Free, doc, budget, stop)?;
            Ok(Made {
                body,
                faces: ApexLoft {
                    base: faces.start,
                    walls: faces.walls,
                    basis: None,
                },
            })
        }
        Err(e) => Err(e.into()),
    }
}

/// The most corners of a mesh sweep's polygon, and the range of its stations a turn (the pin's).
pub const MESH_CORNERS: core::ops::RangeInclusive<usize> = 3..=64;
/// The stations a turn of a mesh sweep may have.
pub const MESH_STATIONS: core::ops::RangeInclusive<usize> = 8..=720;

/// A screw sweep of the convex `polygon` (in `plane`'s coordinates) about `axis` through
/// `axis_origin` as a closed triangle mesh, wound outward: `stations` sections a turn, flat end
/// caps. Watertight by construction (corners at one position are welded exactly), for faceted
/// Booleans (modelled threads). Any axis, in the plane or not: it is a rigid motion of points.
///
/// # Errors
///
/// [`HelixCause::Axis`], [`HelixCause::Motion`] (turns not in `(0, 200]`, a pitch not finite),
/// [`HelixCause::MeshRange`], and [`HelixCause::Mesh`] if the welded mesh is not a manifold
/// (a polygon that crosses itself).
pub fn sweep_helix_mesh(
    plane: &Frame,
    polygon: &[Point2],
    axis_origin: Point3,
    axis: Vec3,
    pitch: f64,
    turns: f64,
    stations: usize,
    doc: &Document,
) -> Result<scx_mesh::TriMesh, HelixCause> {
    let k = axis.normalized().ok_or(HelixCause::Axis)?.as_vec();
    let m = polygon.len();
    if !(pitch.is_finite() && turns.is_finite() && turns > 0.0 && turns <= MAX_TURNS) {
        return Err(HelixCause::Motion);
    }
    if !(MESH_CORNERS.contains(&m) && MESH_STATIONS.contains(&stations)) {
        return Err(HelixCause::MeshRange);
    }
    let n = (turns * stations as f64).ceil() as usize;
    let total = core::f64::consts::TAU * turns;
    let rot = |v: Vec3, ang: f64| {
        let (s, c) = scx_num::fmath::sin_cos(ang);
        v * c + k.cross(v) * s + k * (k.dot(v) * (1.0 - c))
    };
    let at =
        |p: Point2| plane.origin().to_vec() + plane.x().as_vec() * p.x + plane.y().as_vec() * p.y;
    let ring = |i: usize| -> Vec<Point3> {
        let a = total * i as f64 / n as f64;
        polygon
            .iter()
            .map(|q| {
                let w = at(*q);
                (axis_origin.to_vec()
                    + rot(w - axis_origin.to_vec(), a)
                    + k * (pitch * a / core::f64::consts::TAU))
                    .to_point()
            })
            .collect()
    };
    let rings: Vec<Vec<Point3>> = (0..=n).map(ring).collect();
    let p = |i: usize, j: usize| rings.get(i).and_then(|r| r.get(j % m)).copied();
    let mut soup: Vec<[Point3; 3]> = Vec::new();
    for i in 0..n {
        for j in 0..m {
            let (Some(a), Some(b), Some(c), Some(d)) =
                (p(i, j), p(i + 1, j), p(i + 1, j + 1), p(i, j + 1))
            else {
                return Err(HelixCause::MeshRange);
            };
            soup.push([a, b, c]);
            soup.push([a, c, d]);
        }
    }
    for j in 1..m - 1 {
        let (Some(a0), Some(a1), Some(a2), Some(z0), Some(z1), Some(z2)) =
            (p(0, 0), p(0, j), p(0, j + 1), p(n, 0), p(n, j + 1), p(n, j))
        else {
            return Err(HelixCause::MeshRange);
        };
        soup.push([a0, a1, a2]);
        soup.push([z0, z1, z2]);
    }
    // Wound outward: a negative volume turns every triangle over.
    let volume: f64 = soup
        .iter()
        .map(|[a, b, c]| a.to_vec().dot(b.to_vec().cross(c.to_vec())))
        .sum();
    if volume < 0.0 {
        for t in &mut soup {
            t.swap(1, 2);
        }
    }
    scx_mesh::weld(&soup, scx_mesh::Weld::Exact, doc).map_err(HelixCause::Mesh)
}

/// `Some(Sampled ApexCrossing)` where the crossing check cannot decide the walls of `body`.
fn apex_basis(body: &scx_brep::Brep, cx: &mut Cx<'_>) -> Option<Basis> {
    let decided =
        scx_check::faces_cross(body, cx).is_ok_and(|f| f.list.is_empty() && f.undecided.is_empty());
    (!decided).then_some(Basis::Sampled {
        owed: Owed::ApexCrossing,
    })
}

/// A polyline as a clamped degree-1 NURBS curve over its chord length.
fn rail_curve(points: &[Point3]) -> Option<scx_nurbs::NurbsCurve<3>> {
    if points.len() < 2 || !points.iter().all(|p| p.is_finite()) {
        return None;
    }
    let mut t = vec![0.0];
    for w in points.windows(2) {
        let [a, b] = w else { return None };
        let d = a.distance(*b);
        if d.is_nan() || d <= 0.0 {
            return None;
        }
        t.push(t.last().copied().unwrap_or(0.0) + d);
    }
    let end = t.last().copied()?;
    let mut knots = vec![0.0];
    knots.extend(t);
    knots.push(end);
    let kv = scx_nurbs::KnotVector::new(1, knots).ok()?;
    scx_nurbs::NurbsCurve::<3>::new(kv, points.iter().map(|p| [p.x, p.y, p.z]).collect(), None).ok()
}

/// [`loft_to_point`] following one or two guide `rails` (polylines from the loop to the apex),
/// `fit` saying how they reshape the section on the way (the pin's `loft_to_point_with_rails`,
/// #20985): the stations are `scx_make::loft::loft_rails_to_point`'s. Without rails, the plain
/// [`loft_to_point`].
///
/// # Errors
///
/// [`HelixCause::Rails`] for a rail that is not a polyline of at least two distinct finite points,
/// or more than two rails; those of [`loft_to_point`]; the loft's own refusals (a rail that does
/// not cross a station's plane once, a station that shrinks to nothing) as
/// [`HelixCause::Make`].
#[allow(clippy::too_many_arguments)] // the loft's inputs, the rails' and the run's
pub fn loft_to_point_with_rails(
    segments: &[Segment],
    plane: &Frame,
    apex: Point3,
    rails: &[Vec<Point3>],
    fit: scx_make::RailFit,
    tolerance: scx_num::units::Accuracy,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<ApexLoft>, HelixCause> {
    if rails.is_empty() {
        return loft_to_point(segments, plane, apex, cx, budget);
    }
    if rails.len() > 2 {
        return Err(HelixCause::Rails);
    }
    if !apex.is_finite() || segments.is_empty() || segments.len() > 10_000 {
        return Err(HelixCause::Apex);
    }
    if (apex.to_vec() - plane.origin().to_vec())
        .dot(plane.z().as_vec())
        .abs()
        < 1e-9
    {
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
    let curves: Vec<scx_nurbs::NurbsCurve<3>> = rails
        .iter()
        .map(|r| rail_curve(r))
        .collect::<Option<_>>()
        .ok_or(HelixCause::Rails)?;
    let (doc, stop) = (cx.doc, cx.stop);
    let section = Section::new(*plane, segments.to_vec());
    let Made { body, faces } = scx_make::loft::loft_rails_to_point(
        &section, apex, &curves, fit, tolerance, doc, budget, stop,
    )?;
    let basis = apex_basis(&body, cx);
    Ok(Made {
        body,
        faces: ApexLoft {
            base: faces.start,
            walls: faces.walls,
            basis,
        },
    })
}
