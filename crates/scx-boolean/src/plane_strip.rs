// Written for solidcorex. Apache-2.0.
//! A plane crossing a plane of the other operand at an angle, on one side of the crossing
//! within the intersection tolerance of it up to an edge of its own (PF5222: the pin's
//! `wall_strips::plane_strip_witness` and `outward_plane`, #32349 and its #32502 review).
//!
//! A block's side drafted until its top edge stops `g` inside a box's wall crosses the wall
//! `g / sin θ` below that edge, and between the crossing and the edge the side lies within `g`
//! of the wall, the wall within `g` of the side. Each body runs on into the other past the
//! strip (the faces bound their bodies on the same side), so the thin wedge between the two
//! strips is real material of one operand and not of the other: it belongs to the cut's
//! leftover nowhere, to the union, and to the intersection nowhere either (the side's strip
//! bounds it). Read as one place ([`crate::classify`]'s strips), one copy stood for both and
//! the wedge, `g` thick, went with it unnamed: the union lost it and the intersection kept
//! it (`a_drafted_block_less_a_box_whose_walls_its_top_stops_a_hair_inside`, k 0.01). So the
//! two strips are not one place; each takes its own class: a cut then drops both
//! and ends the walls at the crossing, a union keeps the wall's strip and an intersection the
//! side's, as the pin builds them.
//!
//! **The class.** [`crate::classify`]'s strips read a pair as two places only where it is proved:
//! two pieces of planes, bounded by the same edges, within the operands' coincidence of each
//! other, the bodies on the same side, and one plane the farther out at every corner that tells
//! them apart. So each piece lies along the other's face on a known side of it, and it is in the
//! region the other operand has on that side of that face, wherever no other face of that operand
//! passes between the two. One that does leaves between them a region thinner than the
//! coincidence, whose place is not told: refused, naming the two faces.
//!
//! Deviation from the pin: `plane_strip_witness` finds the strip and its crossing from the piece's
//! edges, and asks for the region of a point a hundred intersection tolerances, 2e-3 mm, off it.
//! Where the operand ends nearer the strip than that, the point is in another region: a space
//! swept 2e-5 past a bevel's edge has its end wall that near, the body's strip in it read as out
//! of it, and the move was refused (PF11324).

use scx_brep::{FaceId, FaceSide, UvSide};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use crate::classify::{Class, class_of, inside, material_back, step};
use crate::error::{BooleanDefect, BooleanError, BooleanRefusal};
use crate::geom::{Operands, Side, face_foot};
use crate::imprint::Imprint;

/// The class of `side`'s piece `f` of a same-side plane strip pair of two places, `faces` the two
/// operands' faces the pieces were cut from, `farther` whether `f`'s plane is the farther out of
/// the materials (the module's proof).
///
/// # Errors
///
/// [`BooleanRefusal::ThinnerThanResolution`] on `faces` where another face of the other operand is
/// not proved to stay clear of the space between the two pieces; those of the feet.
// perf: one walk of the piece's outline, and one of the other operand's face boxes about a point.
pub(crate) fn plane_strip_class(
    ops: Operands<'_>,
    m: &Imprint,
    (side, f): (Side, FaceId),
    faces: [FaceId; 2],
    farther: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Class, BooleanError> {
    let defect = || BooleanError::Defect(BooleanDefect::Draft);
    let other = side.other();
    let g = match other {
        Side::A => faces[0],
        Side::B => faces[1],
    };
    let across = ops.of(other).face(g).ok_or_else(defect)?;
    // the outline, which the inner point is found from
    for _ in m.draft.face(f).ok_or_else(defect)?.uses() {
        step(budget, stop)?;
    }
    let at = inside(ops, m, side, f)?;
    let foot = face_foot(across, other, at, budget, stop)?;
    if !clear_between(ops, other, g, [foot.point, at], budget, stop)? {
        return Err(BooleanError::Refused(
            BooleanRefusal::ThinnerThanResolution { faces },
        ));
    }
    // out of the material behind the face is its front
    let beside = if farther == material_back(ops.of(other), g)? {
        FaceSide::Front
    } else {
        FaceSide::Back
    };
    Ok(class_of(ops.of(other), across.shell(beside).region().id()))
}

/// Whether every face of `side`'s operand but `g` is proved not to pass between the two points
/// `ends`, a foot on `g` and the point over it. A plane does not where the points are on one side of
/// it beyond rounding, or the foot of each is out of the face; a face on another surface where each
/// point's foot is out of the face or farther than the two points are apart.
pub(crate) fn clear_between(
    ops: Operands<'_>,
    side: Side,
    g: FaceId,
    ends: [Point3; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let Some(about) = Extent3d::spanning(ends[0], ends[1]) else {
        return Ok(false);
    };
    let apart = ends[0].distance(ends[1]);
    for h in ops.of(side).faces_meeting(about) {
        step(budget, stop)?;
        if h.id() == g {
            continue;
        }
        let plane = match h.surface() {
            Surface::Plane(p) => Some(p),
            _ => None,
        };
        if let Some(p) = plane {
            let (o, n) = (p.frame().origin(), p.frame().z().as_vec());
            let [a, b] = ends.map(|x| (x - o).dot(n));
            let rounding = gamma(16)
                * (ends[0].to_vec().length() + ends[1].to_vec().length() + o.to_vec().length());
            if (a > rounding && b > rounding) || (a < -rounding && b < -rounding) {
                continue;
            }
        }
        for x in ends {
            let foot = face_foot(h, side, x, budget, stop)?;
            let near = plane.is_some() || foot.distance <= apart;
            if near && foot.side != Some(UvSide::Outside) {
                return Ok(false);
            }
        }
    }
    Ok(true)
}
