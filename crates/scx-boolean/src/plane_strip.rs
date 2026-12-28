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
//! two strips are not one place; each takes the class of the material just past it on its own
//! side, a hundred intersection tolerances off a point of the strip: a cut then drops both
//! and ends the walls at the crossing, a union keeps the wall's strip and an intersection the
//! side's, as the pin builds them.
//!
//! **The proof**, as the pin reads it. The distance to a plane is affine, so a plane face whose
//! edges are lines lies between its vertices' distances from the other plane: where every
//! vertex lies within the intersection tolerance of it, all on one side past the rounding
//! (none on the other past the contact tolerance), and some edge of the face lies on it to
//! the contact tolerance (the crossing), the whole face does. Its vertices' feet must fall
//! within the other face's box, so that face is the one the strip lies along. The planes must
//! cross: two whose gap changes by no more than the intersection tolerance across both faces'
//! box (the sine of their angle times its diagonal) part nowhere either face reaches, the
//! coincident case. And the faces must bound their bodies on the same side (outward normals
//! within a quarter turn); two facing each other are bodies touching along a sliver, which
//! stays a contact (the one-place strip of [`crate::classify`]).
//!
//! **The witness.** The crossing's middle stepped across it, in the face's plane, half the way
//! to the nearest other edge that line meets: a point of the face whatever its outline (the
//! vertices' mean of a U-shaped strip, notched where the other operand's wall is notched,
//! lies over the notch, where the other operand has no material: #32502's review). The point
//! must lie in the piece and its foot in the other face, against their loops, or the piece is
//! classified as before.
//!
//! Deviations from the pin: the crossing is the edge nearest the plane, then the longest
//! (the pin takes the longest within the contact tolerance, which in a strip thinner than
//! that tolerance can be its far side); the piece's own draft face is read (the pin reads
//! the operand's face after imprinting, the same face); the tolerances are the document's zone (the pin's
//! contact tolerance) and twice it (its intersection tolerance), each widened by the
//! coordinates' rounding as [`crate::classify`]'s flat strips read it (the pin's
//! `within_contact_tol`).

use scx_bodyq::PointClass;
use scx_brep::{EdgeShape, FaceId, UvSide};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent3d::Extent3d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::classify::{Class, Reading, bodyq, class_of, material_back, step};
use crate::error::BooleanError;
use crate::geom::{Operands, Side, face_foot};
use crate::imprint::Imprint;

/// The length of the cross product of two unit normals within which the planes are parallel
/// (the pin's `PARALLEL`).
const PARALLEL: f64 = 1.0e-9;

/// How far off the strip the witness lies, in intersection tolerances (the pin's
/// `WITNESS_STEP`).
const WITNESS_STEP: f64 = 100.0;

/// The most items of a long pass read on one charge and one look at the stop.
pub(crate) const BLOCK: usize = 64;

/// Charges the items of a block, and asks the stop, before they are read.
fn pay<T>(block: &[T], budget: &mut Budget, stop: &Stop) -> Result<(), BooleanError> {
    stop.check()?;
    budget.charge(block.len() as u64)?;
    Ok(())
}

/// Where the draft face `f`, a piece of the face `mine` of `side`, is a plane strip along a plane
/// face of the other operand (the module's proof): the class `f` takes, that of the other operand's
/// material at the witness point; `None` where it is not proved to be one, or the point query does
/// not place the witness in a region.
///
/// # Errors
///
/// Those of the feet and the point query.
// perf: a surface-kind check per face of the other operand for each plane piece read; the
// vertices' offsets only against the planes that cross the piece's at an angle, up to the first
// one out of reach; a face's box only where all are in it. Each is charged before it is read.
pub(crate) fn plane_strip_class(
    ops: Operands<'_>,
    m: &Imprint,
    (side, mine): (Side, FaceId),
    f: FaceId,
    read: Reading<'_, '_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Class>, BooleanError> {
    let Some(q) = witness(ops, m, (side, mine), f, budget, stop)? else {
        return Ok(None);
    };
    let other = ops.of(side.other());
    let pc = read
        .class(other, q, budget, stop)
        .map_err(|e| bodyq(e, side, f))?;
    // a witness on the other operand is no reading: the caller goes on
    Ok(match pc {
        PointClass::In(r) => Some(class_of(other, r)),
        _ => None,
    })
}

/// The unit normal of the plane face `g` of `side`'s operand pointing out of its material
/// (the pin's `outward_plane`), with a point of the plane; `None` for a face on another
/// surface.
fn outward(
    ops: Operands<'_>,
    side: Side,
    g: FaceId,
) -> Result<Option<(Point3, Vec3)>, BooleanError> {
    let Some(face) = ops.of(side).face(g) else {
        return Ok(None);
    };
    let Surface::Plane(plane) = face.surface() else {
        return Ok(None);
    };
    // the material behind the face: its surface normal points out of it
    let sense = if material_back(ops.of(side), g)? {
        1.0
    } else {
        -1.0
    };
    Ok(Some((
        plane.frame().origin(),
        plane.frame().z().as_vec() * sense,
    )))
}

/// The witness point of the module's proof for the draft face `f`, a piece of the face `mine`
/// of `side`; `None` where the proof does not hold.
#[allow(clippy::too_many_lines)] // the pin's one proof, but for the order of its refusals
pub(crate) fn witness(
    ops: Operands<'_>,
    m: &Imprint,
    (side, mine): (Side, FaceId),
    f: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point3>, BooleanError> {
    let Some((base, own)) = outward(ops, side, mine)? else {
        return Ok(None);
    };
    let Some(face) = m.draft.face(f) else {
        return Ok(None);
    };
    // the piece's line edges' ends: every edge a line, so the piece lies within the hull of
    // its vertices. Each is read at its foot on the piece's own plane: the draft keeps a
    // vertex the operands share where one of them put it, for a rim of the other that is
    // the strip's thickness off this plane, and would show no thickness, or the wrong side,
    // there (PF9846; the pin reads the vertex as kept, and refuses such strips).
    let on_plane = |p: Point3| p - own * (p - base).dot(own);
    let mut lines: Vec<(Point3, Point3)> = Vec::new();
    for u in face.uses() {
        step(budget, stop)?;
        let (Some(e), Some(s), Some(z)) = (u.edge(), u.start(), u.end()) else {
            return Ok(None);
        };
        if !matches!(
            e.shape(),
            Some(EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            })
        ) {
            return Ok(None);
        }
        lines.push((on_plane(s.point()), on_plane(z.point())));
    }
    if lines.len() < 3 {
        return Ok(None);
    }
    let vertices: Vec<Point3> = lines.iter().flat_map(|&(s, z)| [s, z]).collect();
    let zone = ops.a.resolution().zone().mm();
    // the pin's `contact_tol_3d` and `xsect_tol_3d` at normal size
    let (contact, reach) = (zone, 2.0 * zone);
    let Some(own_box) = lines
        .iter()
        .filter_map(|&(s, z)| Extent3d::spanning(s, z))
        .reduce(Extent3d::union)
    else {
        return Ok(None);
    };
    let other = side.other();
    for g in ops.of(other).faces() {
        step(budget, stop)?;
        let g = g.id();
        let Some((origin, normal)) = outward(ops, other, g)? else {
            continue;
        };
        // the planes cross, and the two faces bound their bodies on the same side: each body
        // runs on into the other past the strip; two faces facing each other touch along a
        // sliver, which stays a contact
        if own.cross(normal).length() <= PARALLEL || own.dot(normal) <= 0.0 {
            continue;
        }
        let rounding = |p: &Point3| {
            gamma(32)
                * (2.0 * p.to_vec().length() + origin.to_vec().length() + base.to_vec().length())
        };
        let offset = |p: &Point3| (*p - origin).dot(normal);
        let within = |p: &Point3, tol: f64| offset(p).abs() <= tol + rounding(p);
        // every vertex within the intersection tolerance of the plane: most planes end here,
        // at the first
        let mut near = true;
        for p in &vertices {
            step(budget, stop)?;
            if !within(p, reach) {
                near = false;
                break;
            }
        }
        if !near {
            continue;
        }
        let Some(gb) = ops.of(other).face(g) else {
            continue;
        };
        // the face's box walks its rim
        for _ in gb.uses() {
            step(budget, stop)?;
        }
        let Some(bounds) = gb.bounding_box() else {
            continue;
        };
        // the planes part across the two faces by more than the intersection tolerance
        let gap = own.cross(normal).length() * bounds.union(own_box).size().length();
        // (a NaN gap is not proved to part)
        if gap.is_nan() || gap <= reach {
            continue;
        }
        // an edge on the plane: the crossing, the nearest to it past the rounding (the
        // longest, where the piece has more as near). A strip thinner than the contact
        // tolerance has every edge within it of the plane; its longest may be the far side
        // (PF5222: a wedge's top 4.9e-6 under a box's top, the far edge longer by the slope),
        // from which no line across meets the piece. The pin takes the longest within the
        // contact tolerance.
        let off_plane = |&(s, z): &(Point3, Point3)| {
            (offset(&s).abs() - rounding(&s))
                .max(offset(&z).abs() - rounding(&z))
                .max(0.0)
        };
        let mut nearest: Option<(usize, (Point3, Point3), [f64; 2])> = None;
        for (k, block) in lines.chunks(BLOCK).enumerate() {
            pay(block, budget, stop)?;
            for (i, line) in block.iter().enumerate() {
                if !(within(&line.0, contact) && within(&line.1, contact)) {
                    continue;
                }
                let [off, long] = [off_plane(line), line.0.distance(line.1)];
                if nearest.is_none_or(|(_, _, [o, l])| {
                    off.total_cmp(&o).then_with(|| l.total_cmp(&long)).is_lt()
                }) {
                    nearest = Some((k * BLOCK + i, *line, [off, long]));
                }
            }
        }
        let Some((crossing, (start, end), _)) = nearest else {
            continue;
        };
        // one side: the farthest vertex past the rounding, none on the other side past the
        // contact tolerance
        let mut far: Option<(Point3, f64)> = None;
        for block in vertices.chunks(BLOCK) {
            pay(block, budget, stop)?;
            for p in block {
                let off = offset(p);
                if far.is_none_or(|(_, o)| off.abs().total_cmp(&o.abs()).is_ge()) {
                    far = Some((*p, off));
                }
            }
        }
        let Some((far, far_offset)) = far else {
            continue;
        };
        if far_offset.abs() <= rounding(&far) {
            continue;
        }
        // and the strip lies along `g`: every vertex's foot within `g`'s box
        let mut along_g = true;
        for block in vertices.chunks(BLOCK) {
            pay(block, budget, stop)?;
            along_g = block.iter().all(|p| {
                let off = offset(p);
                (off * far_offset >= 0.0 || within(p, contact))
                    && bounds.contains_point(*p - normal * off, reach)
            });
            if !along_g {
                break;
            }
        }
        if !along_g {
            continue;
        }
        // the witness: from the crossing's middle, across it in the piece's plane towards
        // the strip, half the way to the nearest other edge that line meets
        let sign = if far_offset > 0.0 { 1.0 } else { -1.0 };
        let along = end - start;
        let length = along.length();
        let across = normal - own * normal.dot(own);
        let across = across - along * (across.dot(along) / (length * length));
        let width = across.length();
        // (a NaN is no direction)
        if !(length > 0.0 && width > 0.0) {
            continue;
        }
        let (along, across) = (along / length, across * (sign / width));
        let middle = start + (end - start) * 0.5;
        let mut depth = f64::INFINITY;
        for (k, block) in lines.chunks(BLOCK).enumerate() {
            pay(block, budget, stop)?;
            for (i, &(s, z)) in block.iter().enumerate() {
                let (xs, xz) = ((s - middle).dot(along), (z - middle).dot(along));
                if k * BLOCK + i == crossing || (xs <= 0.0) == (xz <= 0.0) {
                    continue;
                }
                let (ys, yz) = ((s - middle).dot(across), (z - middle).dot(across));
                let y = ys + (yz - ys) * xs / (xs - xz);
                if y > 0.0 {
                    depth = depth.min(y);
                }
            }
        }
        if !depth.is_finite() {
            continue;
        }
        let inside = middle + across * (0.5 * depth);
        // the point lies in the piece and its foot in `g` (against their loops), or the piece
        // is classified as before; the loops are walked in one call
        pay(&lines, budget, stop)?;
        let in_piece = match face.surface() {
            Surface::Plane(plane) => {
                let d = inside - plane.frame().origin();
                let uv = Point2::new(d.dot(*plane.frame().x()), d.dot(*plane.frame().y()));
                face.contains_uv(uv) == Some(UvSide::Inside)
            }
            _ => false,
        };
        if !in_piece {
            continue;
        }
        let foot = face_foot(gb, other, inside - normal * offset(&inside), budget, stop)?;
        if foot.side != Some(UvSide::Inside) {
            continue;
        }
        return Ok(Some(inside + normal * (sign * WITNESS_STEP * reach)));
    }
    Ok(None)
}
