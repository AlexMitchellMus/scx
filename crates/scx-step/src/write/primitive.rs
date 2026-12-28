// Written for solidcorex. Apache-2.0.
//! A primitive as the whole tree of a `CSG_SOLID` (issue 705).

use super::{Body, Cx, Exchange, Header, Instance, P21Error, Param, Solid, WriteError, Writer};
use super::{p42, r, s};

/// Why a primitive that was asked for is not in the file.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum PrimitiveCause {
    /// There is no such part, or the part has no such body.
    NotABody,
    /// A sweep or a tree would need more than a single primitive.
    NotPrimitive,
    /// The proposed records could not be written or rebuilt as a primitive.
    Unverified,
    /// The rebuilt primitive differs in placement, geometry, topology or stored accuracy.
    /// This includes one kept across an edit.
    Mismatch,
    /// The write also asks for records that may refer to the body's boundary.
    BoundaryNeeded,
}

/// The primitive itself is not a representation item of the shape. Only the enclosing
/// `CSG_SOLID` carries the body's name and identity. The sizes are in mm and radians.
fn root(w: &mut Writer, solid: &Solid) -> Result<Option<u64>, P21Error> {
    use Param::Real;

    let (kind, args) = match *solid {
        Solid::Block {
            position,
            size: [x, y, z],
        } => (
            "BLOCK",
            vec![
                s(""),
                r(p42::placement(w, &position)?),
                Real(x),
                Real(y),
                Real(z),
            ],
        ),
        Solid::Wedge {
            position,
            size: [x, y, z],
            ltx,
        } => (
            "RIGHT_ANGULAR_WEDGE",
            vec![
                s(""),
                r(p42::placement(w, &position)?),
                Real(x),
                Real(y),
                Real(z),
                Real(ltx),
            ],
        ),
        Solid::Cylinder {
            position,
            height,
            radius,
        } => (
            "RIGHT_CIRCULAR_CYLINDER",
            vec![
                s(""),
                r(p42::axis1(w, &position)?),
                Real(height),
                Real(radius),
            ],
        ),
        Solid::Cone {
            position,
            height,
            radius,
            semi_angle,
        } => (
            "RIGHT_CIRCULAR_CONE",
            vec![
                s(""),
                r(p42::axis1(w, &position)?),
                Real(height),
                Real(radius),
                Real(semi_angle),
            ],
        ),
        Solid::Sphere { radius, centre } => (
            "SPHERE",
            vec![s(""), Real(radius), r(p42::point(w, centre)?)],
        ),
        Solid::Torus {
            position,
            major_radius,
            minor_radius,
        } => (
            "TORUS",
            vec![
                s(""),
                r(p42::axis1(w, &position)?),
                Real(major_radius),
                Real(minor_radius),
            ],
        ),
        _ => return Ok(None),
    };
    w.add(Instance::simple(kind, args)).map(Some)
}

/// Try the actual records in isolation first. This also applies the reader's checks
/// on sizes and placements to caller-supplied data. A failed trial must leave no
/// orphan records and must not move any entity number in the ordinary file.
///
/// Equality of the complete boundary in the part's frame is sufficient, even where
/// different solids have identical volume, area, centre and box. A different numbering
/// or seam can fail this test too. In that case keep the boundary.
pub(super) fn checked(
    w: &mut Writer,
    body: &Body<'_>,
    solid: &Solid,
    needs_boundary: bool,
    cx: &mut Cx<'_>,
) -> Result<Result<u64, PrimitiveCause>, WriteError> {
    use PrimitiveCause::{BoundaryNeeded, Mismatch, NotPrimitive, Unverified};

    if needs_boundary {
        return Ok(Err(BoundaryNeeded));
    }
    let mut trial = Writer::new();
    let id = match root(&mut trial, solid) {
        Ok(Some(id)) => id,
        Ok(None) => return Ok(Err(NotPrimitive)),
        Err(_) => return Ok(Err(Unverified)),
    };
    let ex = Exchange::new(Header::default(), trial.finish(None));
    let made = crate::solids::rebuild_primitive(&ex, id, cx);
    if cx.stop.is_set() {
        return Err(WriteError::Cancelled);
    }
    let Some(made) = made else {
        return Ok(Err(Unverified));
    };
    if !made.same_content(body.body) {
        return Ok(Err(Mismatch));
    }
    let Some(id) = root(w, solid)? else {
        return Ok(Err(NotPrimitive));
    };
    let item = Instance::simple("CSG_SOLID", vec![s(body.name), r(id)]);
    Ok(Ok(w.add_distinct(item)?))
}
