// Written for solidcorex. Apache-2.0.
//! The two guards that keep a Boolean from returning a wrong body as a success (CO8, 74 §77).
//!
//! - **A solid lost below the resolution** ([`thin_at_contacts`]). Where two faces meet
//!   tangentially within coincidence (a touch point, or a tangent section), stage 4 reads them
//!   as touching. Their exact surfaces may still cross there: two balls overlapping by 1e-6
//!   under a 1e-5 resolution have a lens between them that is in both. When the selection
//!   makes that sliver solid and both cells beside it void (an intersection's lens), the
//!   result would drop a whole solid as if it were not there: refused with
//!   [`BooleanRefusal::ThinnerThanResolution`]. A sliver that joins solid on one side (a union's
//!   neck, a subtraction's dimple) is within the resolution of the result and passes; so does
//!   a void sliver (a gap closed within the resolution). Faces stage 4 found coincident over a
//!   patch are asked the same at points of the patch (`MR1q`, 74 §106): a cube less a copy of
//!   itself raised by less than the resolution would otherwise lose the slab between them, and
//!   a cube in common with the half-space above a plane a millionth steep through its top's
//!   middle the wedge between them (research 88 `BB1`).
//! - **A body enclosing no volume** ([`encloses_volume`]). Every solid region of a built
//!   result must enclose a certified volume above the resolution's cube; a region whose
//!   enclosure cannot leave zero, or stays below it, is
//!   [`BooleanDefect::NoVolume`]. An empty result (no faces) is a correct answer and passes.

use std::collections::BTreeSet;

use scx_brep::{Brep, FaceId};
use scx_mass::{MassError, MassUnsupported, Sign};
use scx_num::budget::{Budget, Stop};
use scx_num::consts::EPS_REL;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;

use crate::cells::{Labels, Membership, Rule};
use crate::classify::material_back;
use crate::error::{BooleanDefect, BooleanError, BooleanRefusal};
use crate::faceface::FaceFace;
use crate::geom::{Operands, Side, face_foot};
use scx_ssi::analytic::Contact;

/// Units in the last place of a foot's coordinates that the offset between two feet may
/// carry: each foot is a closed form of a few roundings at the coordinates' magnitude, and
/// the offset is their difference read along a normal.
const COORD_ROUNDINGS: f64 = 16.0;

/// Refuses a selection that would drop a solid sliver thinner than the resolution at a
/// tangent contact of stage 4 (a touch point, or a tangent section's middle), where the exact
/// surfaces cross, or between two faces it found coincident over a patch (at the vertex
/// centroid of the patch's first piece and, unless both faces lie on one surface, halfway from
/// it to each of the piece's corners, on `a`'s surface), where the exact surfaces stand apart.
///
/// Along `a`'s face normal at the contact, `a`'s surface is at 0 and `b`'s at `s` (each
/// surface's foot of the contact point). Where `|s|` is above rounding the cells below, between
/// and above the two surfaces are read off the faces' sides; a solid cell between two void
/// ones, of a kind no kept face bounds (`kept` says whether one does), is a solid the result
/// loses. A component of the same kind kept elsewhere hides a lost one (two separate
/// overlaps, one thin at a touch): not caught.
///
/// Its work is two foot points per tangent contact, and per asked point of a coincident pair
/// (one more than the piece has corners, or the centroid alone on one surface), where the
/// operation could lose a solid there (an intersection's, or a subtraction's across a
/// coincident pair); none elsewhere.
///
/// # Errors
///
/// [`BooleanRefusal::ThinnerThanResolution`] as above; the feet's errors.
pub(crate) fn thin_at_contacts(
    ops: Operands<'_>,
    ff: &FaceFace,
    rule: &Rule<'_>,
    labels: Labels<'_>,
    kept: &dyn Fn(Membership) -> bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let touches = ff.touches.iter().map(|t| (t.faces, t.at));
    let tangents = ff
        .sections
        .iter()
        .filter(|s| s.contact == Contact::Tangent)
        .map(|s| (s.faces, s.curve.point(s.t.mid())));
    // A coincident pair is asked at its first piece's centroid and halfway from it to each
    // of the piece's corners: two planes within coincidence that cross under the piece
    // (a wedge a millionth steep, research 88 `BB1`) stand apart nowhere near a centroid on
    // their crossing line, and furthest apart at the piece's corners. Two faces on one
    // surface stand apart nowhere: the centroid alone is asked (a part less itself).
    let coincident = ff.coincident.iter().flat_map(|c| {
        let piece = c.overlaps.first().map_or(&[][..], |o| o.on_a.as_slice());
        let mid = crate::faceface::centroid(piece);
        let surface = ops.a.face(c.faces[0]).map(scx_brep::Face::surface);
        let same =
            surface.is_some_and(|s| ops.b.face(c.faces[1]).is_some_and(|f| f.surface() == s));
        let corners = if same { &[][..] } else { piece };
        let toward = corners.iter().map(move |q| {
            mid.map(|m| scx_num::vector2d::Point2::new(0.5 * (m.x + q.x), 0.5 * (m.y + q.y)))
        });
        core::iter::once(mid)
            .chain(toward)
            .filter_map(move |uv| Some((c.faces, surface?.point(uv?))))
    });
    for (faces, at) in touches.chain(tangents).chain(coincident) {
        stop.check()?;
        if lost_sliver(ops, faces, at, rule, labels, kept, budget, stop)? {
            return Err(BooleanError::Refused(
                BooleanRefusal::ThinnerThanResolution { faces },
            ));
        }
    }
    Ok(())
}

/// Whether the selection would lose a solid sliver at `at` between `faces`. The cells
/// are read first for each way the surfaces could lie (which crosses which, normals with or
/// against each other): where none loses a solid (a union, a subtraction that keeps the
/// rest of the wall) the feet are not taken.
#[expect(clippy::too_many_arguments, reason = "the build's read-only context")]
fn lost_sliver(
    ops: Operands<'_>,
    [fa, fb]: [FaceId; 2],
    at: Point3,
    rule: &Rule<'_>,
    labels: Labels<'_>,
    kept: &dyn Fn(Membership) -> bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let [front, back] = labels.face_cells(ops.a, fa)?;
    let b_back = material_back(ops.b, fb)?;
    // With `a`'s surface at 0 and `b`'s at `s` along `a`'s normal, `b`'s normal with
    // (`toward`) or against it: whether the cell between is solid, those either side void,
    // and no kept face bounds a solid cell of the between cell's kind (a wall thinned to the
    // resolution at a contact is one solid with the rest of its cell, and kept).
    let lost = |s: f64, toward: bool| {
        // The cell at height `h`: `a`'s side of its face, `b` added where `h` is on `b`'s
        // material side.
        let cell = |h: f64| -> Membership {
            let m = if h > 0.0 { front } else { back };
            let in_front_of_b = ((h - s) > 0.0) == toward;
            if in_front_of_b == b_back {
                m
            } else {
                m.union(labels.tool)
            }
        };
        let (lo, hi) = (s.min(0.0), s.max(0.0));
        let width = hi - lo;
        let solid = |h: f64| (rule.solid)(cell(h));
        let between = cell(0.5 * (lo + hi));
        (rule.solid)(between) && !solid(lo - width) && !solid(hi + width) && !kept(between)
    };
    if ![(1.0, true), (1.0, false), (-1.0, true), (-1.0, false)]
        .into_iter()
        .any(|(s, toward)| lost(s, toward))
    {
        return Ok(false);
    }
    let defect = || BooleanError::Defect(BooleanDefect::Build);
    let (Some(face_a), Some(face_b)) = (ops.a.face(fa), ops.b.face(fb)) else {
        return Err(defect());
    };
    let foot_a = face_foot(face_a, Side::A, at, budget, stop)?;
    let foot_b = face_foot(face_b, Side::B, at, budget, stop)?;
    let normal = |face: scx_brep::Face<'_>, uv| {
        face.surface()
            .normal(uv, [Approach::Above; 2])
            .map(scx_num::math::UnitVec3::as_vec)
    };
    // No normal (a cone's apex): nothing to read, as stage 4 read nothing.
    let (Some(na), Some(nb)) = (normal(face_a, foot_a.uv), normal(face_b, foot_b.uv)) else {
        return Ok(false);
    };
    let s = (foot_b.point - foot_a.point).dot(na);
    // Below this `s` is the feet's rounding: relative to the faces' own size, plus a few
    // units in the last place of the coordinates the feet are written in. Not relative to
    // the distance from the origin, which read a lens 1e-6 thick a million out as rounding
    // and lost it (`MR1q`, 74 §106).
    let size = [face_a.bounding_box(), face_b.bounding_box()]
        .into_iter()
        .flatten()
        .map(|b| {
            let d = b.size();
            d.x.max(d.y).max(d.z)
        })
        .fold(1.0_f64, f64::max);
    let coords = [at.x, at.y, at.z]
        .into_iter()
        .fold(0.0_f64, |m, c| m.max(c.abs()));
    if s.abs() <= EPS_REL * size + COORD_ROUNDINGS * f64::EPSILON * coords {
        return Ok(false);
    }
    Ok(lost(s, na.dot(nb) > 0.0))
}

/// The operands' faces stage 4 found coincident with a face of the other side over a patch,
/// `a`'s then `b`'s: the only faces a result cell of no volume can be bounded by (see
/// [`encloses_volume`]).
pub(crate) fn near_faces(ff: &FaceFace) -> BTreeSet<(Side, FaceId)> {
    ff.coincident
        .iter()
        .flat_map(|c| [(Side::A, c.faces[0]), (Side::B, c.faces[1])])
        .collect()
}

/// Defect unless every solid region of `body` encloses a certified volume above the cube of
/// its resolution: its shells' signed volumes, each refined until it excludes zero, sum above
/// it. A region whose shell scx-mass cannot read (a face with no series form) is passed: the
/// guard answers only where the enclosure does.
///
/// A closed shell encloses no volume only where its faces lie within coincidence of each
/// other over patches: faces that cross transversally, or meet tangentially along a curve or
/// at a point, bound a cell of some volume (a sliver at a tangent contact is
/// [`thin_at_contacts`]' to refuse). So a region is asked only where every face of its shells
/// is `near` (its draft face's operand face is one of [`near_faces`], or it has none); a
/// region with a face that is not is passed unasked, which keeps the guard's cost (a sign
/// enclosure per shell) off every Boolean but those whose result is all coincident faces.
///
/// # Errors
///
/// [`BooleanDefect::NoVolume`]; the budget and the stop flag.
pub(crate) fn encloses_volume(
    body: &Brep,
    near: impl Fn(FaceId) -> bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let zone = body.resolution().zone().mm();
    let floor = zone * zone * zone;
    let mut scratch = scx_brep::op::Scratch::new();
    for region in body.regions().filter(|r| r.is_solid()) {
        if !region
            .shells()
            .all(|s| s.faces().all(|(f, _)| near(f.id())))
        {
            continue;
        }
        let no_volume = || {
            BooleanError::Defect(BooleanDefect::NoVolume {
                region: region.id(),
            })
        };
        let mut hi = 0.0;
        for shell in region.shells() {
            match scx_mass::net_volume_signed(body, shell.id(), &mut scratch, budget, stop) {
                Ok(v) if v.sign == Sign::Zero => return Err(no_volume()),
                Ok(v) => hi += v.hi,
                Err(MassError::Unsupported(MassUnsupported::SignUndecided { .. })) => {
                    return Err(no_volume());
                }
                Err(MassError::Exhausted { limit }) => {
                    return Err(BooleanError::Exhausted { limit });
                }
                Err(MassError::Cancelled) => return Err(BooleanError::Cancelled),
                Err(_) => return Ok(()),
            }
        }
        if hi <= floor {
            return Err(no_volume());
        }
    }
    Ok(())
}
