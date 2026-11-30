// Written for solidcorex. Apache-2.0.
//! Faces moved by a rigid motion or an offset (research 78 LO4, R12): [`move_faces`] computes
//! each face's moved surface and gives them to [`replace_faces`](crate::replace_faces),
//! which closes the body around them.
//!
//! - **[`Motion::Translate`] and [`Motion::Rotate`]** map each face's surface by the rigid map
//!   ([`Surface::transformed`]): an exact image of a plane, cylinder, cone, sphere or torus.
//! - **[`Motion::Offset`]** is `scx_surface`'s closed-form offset (research 80 `OF2a`) along the
//!   face's outward normal, the side the material is not on: a positive distance grows the
//!   solid at that face, a negative one cuts into it. A sheet's face has no outward side
//!   ([`MoveRefusal::NoMaterialSide`]). An offset that collapses its surface (a radius to
//!   zero) is [`MoveRefusal::OffsetCollapses`], carrying the distance at which it collapses.
//!   A NURBS or procedural face's offset is a fitted definition and waits on PK2 (`LO4n`):
//!   [`MoveUnsupported::NurbsOffset`].
//!
//! **No reblend (ruling F).** A face a move would tear from a face it is tangent to is a
//! blend's: its fillet would have to be rebuilt. Each edge with exactly one face moved, a
//! curved analytic face on one side and the two faces' normals within [`TANGENT_ANGLE`] all
//! along it (proved by `scx_bodyq::tangent_all_along`; an undecided edge counts as tangent) is
//! [`MoveRefusal::TouchesBlend`], naming the curved faces. Moving a blend with its tangent
//! neighbours together keeps its tangency (a rigid motion of both, or an offset of both) and
//! is not refused. The remedy is to remove the fillets first (`LO6`) or to move with reblend
//! (research 80's entry in `scx-offset`, translate and rotate), which composes remove, move and
//! reblend; this crate does neither.
//!
//! **Rigid carry (LO3s).** A translation or rotation is passed on with the moved faces: an
//! edge between two of them, and a vertex all of whose faces move, is carried by the map
//! instead of met again. So a blend moved with its tangent sides keeps its tangent edges
//! without a tangent meet, and every face moved is `Draft::transform`'s body to the bit with
//! no intersection. An offset has no map and is met as before.
//!
//! The cost is the tangency proofs of the edges between a moved and an unmoved face when one
//! of the two is curved (none for planes alone), plus the replacement's own work, which
//! carry lowers.

use std::collections::BTreeSet;

use scx_bodyq::{BodyqError, Tangency, tangent_all_along};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, EdgeId, FaceId};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_surface::{OffsetError, Surface};

use crate::draft::out_side;
use crate::error::{LocalDefect, LocalError, LocalRefusal};
use crate::replace::{Carry, ReplaceRefusal, absent, is_analytic, replace_carrying};

/// The most the normals of two faces across an edge may differ, radians, for the edge to be
/// taken as a tangent joint of a blend.
pub const TANGENT_ANGLE: f64 = 1.0e-8;

/// The result kind of [`move_faces`]: its report has nothing besides its work.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Moved {}

/// How faces move.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Motion {
    /// Every named face moves by this vector.
    Translate(Vec3),
    /// Every named face turns by `angle` radians, right-handed about the line through `point`
    /// along `axis`.
    Rotate {
        /// A point of the axis.
        point: Point3,
        /// The axis's direction.
        axis: UnitVec3,
        /// The turn, radians.
        angle: f64,
    },
    /// Every named face moves along its outward normal by this distance: positive grows the
    /// solid there.
    Offset(Length),
}

/// Why a move is refused.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum MoveRefusal {
    /// The motion has a number that is not finite (or a translation too large to represent).
    NotFinite,
    /// The face has solid on both sides or neither, so it has no outward normal to offset along.
    NoMaterialSide {
        /// The face.
        face: FaceId,
    },
    /// The offset would collapse the face's surface (a radius or tube to zero or less).
    OffsetCollapses {
        /// The face.
        face: FaceId,
        /// The signed distance at which it collapses along the surface's own normal; the face's
        /// outward distance is this times the face's side.
        at: f64,
    },
    /// The offset's size or origin is past what a number holds.
    OffsetOverflow {
        /// The face.
        face: FaceId,
    },
    /// The move would tear a face from a curved face it is tangent to: a blend. Remove the
    /// fillets first (`LO6`), or move with reblend (research 80's entry in `scx-offset`).
    TouchesBlend {
        /// The curved faces of the tangent edges the move would break, in id order.
        faces: Vec<FaceId>,
    },
}

/// What a move does not do yet.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum MoveUnsupported {
    /// A NURBS or procedural face's offset (`LO4n`, waiting on `PK2`).
    NurbsOffset {
        /// The face.
        face: FaceId,
    },
    /// The offset would make a spindle torus.
    SpindleOffset {
        /// The face.
        face: FaceId,
    },
    /// The budget ran out before a tangent edge was decided.
    TangencyUndecided {
        /// The edge.
        edge: EdgeId,
    },
}

/// `body` with each of `faces` moved by `by` and the body closed around them (module docs). A
/// motion that leaves every surface as it was returns the body as it was.
///
/// The work in the report is [`replace_faces`](crate::replace_faces)'.
///
/// # Errors
///
/// [`LocalRefusal::OtherDocument`], [`LocalRefusal::NoFaces`], [`LocalRefusal::NoFace`],
/// [`ReplaceRefusal::Repeated`] and [`LocalRefusal::Move`] ([`MoveRefusal`]);
/// [`LocalCause::Move`](crate::LocalCause::Move) ([`MoveUnsupported`]); every error of
/// [`replace_faces`](crate::replace_faces); [`LocalError::Stopped`].
pub fn move_faces(
    body: &Brep,
    faces: &[FaceId],
    by: Motion,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, LocalError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(LocalRefusal::OtherDocument.into());
    }
    if faces.is_empty() {
        return Err(LocalRefusal::NoFaces.into());
    }
    let mut moved: BTreeSet<FaceId> = BTreeSet::new();
    for &f in faces {
        body.face(f).ok_or(LocalRefusal::NoFace(f))?;
        if !moved.insert(f) {
            return Err(ReplaceRefusal::Repeated { face: f }.into());
        }
    }
    let map = match by {
        Motion::Translate(d) => {
            if !d.is_finite() {
                return Err(MoveRefusal::NotFinite.into());
            }
            Some(Affine::translation(d))
        }
        Motion::Rotate { point, axis, angle } => Some(
            Affine::rotation(point, axis.as_vec(), angle)
                .map_err(|_| LocalError::from(MoveRefusal::NotFinite))?,
        ),
        Motion::Offset(d) => {
            if !d.mm().is_finite() {
                return Err(MoveRefusal::NotFinite.into());
            }
            None
        }
    };
    let mut budget = cx.budget();
    let mut with: Vec<(FaceId, Surface)> = Vec::with_capacity(faces.len());
    for &f in faces {
        let face = body.face(f).ok_or_else(|| absent(f.into()))?;
        let surface = match (&map, by) {
            (Some(a), _) => face.surface().transformed(a)?.0,
            (None, Motion::Offset(d)) => {
                if !is_analytic(face.surface()) {
                    return Err(MoveUnsupported::NurbsOffset { face: f }.into());
                }
                let out = out_side(body, f)?.ok_or(MoveRefusal::NoMaterialSide { face: f })?;
                let over = unit_box().ok_or_else(|| LocalError::from(LocalDefect::NoBox))?;
                face.surface()
                    .offset(
                        Length::from_mm(out * d.mm()),
                        over,
                        0.0,
                        &mut budget,
                        cx.stop,
                    )
                    .map_err(|e| offset_cause(e, f))?
                    .0
            }
            (None, _) => return Err(MoveRefusal::NotFinite.into()),
        };
        with.push((f, surface));
    }
    // A face moved onto its own surface is no change; only the others can tear a blend.
    let changed: BTreeSet<FaceId> = with
        .iter()
        .filter(|(f, s)| body.face(*f).is_some_and(|face| face.surface() != s))
        .map(|(f, _)| *f)
        .collect();
    let torn = touches_blend(body, &changed, &mut budget, cx)?;
    if !torn.is_empty() {
        return Err(MoveRefusal::TouchesBlend { faces: torn }.into());
    }
    // A rigid motion carries the edges and vertices between the faces it moves (LO3s).
    let carry = map.map(|map| Carry { map, faces: moved });
    let done = replace_carrying(body, &with, carry, cx)?;
    Ok(Done::new(
        done.body,
        done.changes,
        Report::empty(done.report.work),
    ))
}

/// A box of uv the analytic offsets do not read.
fn unit_box() -> Option<Extent2d> {
    Some(Extent2d::from_intervals(
        Extent1d::new(0.0, 1.0)?,
        Extent1d::new(0.0, 1.0)?,
    ))
}

fn offset_cause(e: OffsetError, face: FaceId) -> LocalError {
    match e {
        OffsetError::NotFinite { .. } => MoveRefusal::NotFinite.into(),
        OffsetError::Collapses { at, .. } => MoveRefusal::OffsetCollapses { face, at }.into(),
        OffsetError::Spindle { .. } => MoveUnsupported::SpindleOffset { face }.into(),
        OffsetError::Overflow => MoveRefusal::OffsetOverflow { face }.into(),
        e => LocalDefect::Offset(e).into(),
    }
}

/// The curved faces of the tangent edges between a face of `moved` and a face outside it.
fn touches_blend(
    body: &Brep,
    moved: &BTreeSet<FaceId>,
    budget: &mut scx_num::budget::Budget,
    cx: &Cx<'_>,
) -> Result<Vec<FaceId>, LocalError> {
    let mut edges: BTreeSet<EdgeId> = BTreeSet::new();
    for &f in moved {
        let face = body.face(f).ok_or_else(|| absent(f.into()))?;
        edges.extend(face.uses().map(|u| u.record().edge));
    }
    let mut torn: BTreeSet<FaceId> = BTreeSet::new();
    for e in edges {
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let fins: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
        let [a, b] = fins[..] else { continue };
        if moved.contains(&a) == moved.contains(&b) {
            continue;
        }
        let (Some(sa), Some(sb)) = (body.face(a), body.face(b)) else {
            continue;
        };
        let curved = |s: &Surface| is_analytic(s) && !matches!(s, Surface::Plane(_));
        let (ca, cb) = (curved(sa.surface()), curved(sb.surface()));
        if !(ca || cb) || !is_analytic(sa.surface()) || !is_analytic(sb.surface()) {
            continue;
        }
        match tangent_all_along(body, e, TANGENT_ANGLE, budget, cx.stop) {
            Ok(Tangency::NotTangent { .. }) => {}
            Ok(_) => {
                torn.extend([(a, ca), (b, cb)].into_iter().filter(|x| x.1).map(|x| x.0));
            }
            Err(BodyqError::Cancelled) => return Err(LocalError::Stopped),
            Err(BodyqError::Exhausted { .. }) => {
                return Err(MoveUnsupported::TangencyUndecided { edge: e }.into());
            }
            Err(other) => return Err(LocalDefect::Tangency(other).into()),
        }
    }
    Ok(torn.into_iter().collect())
}
