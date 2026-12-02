// Written for solidcorex. Apache-2.0.
//! The empty result's witness (PT63; the pin's `Witnesses::of` and `refute`,
//! `solidcore-ops/src/boolean.rs:260-300`).
//!
//! A selection that leaves no material is a correct answer only if no vertex of an operand
//! shows material that should remain. The check is made on an empty result only, so a Boolean
//! with a result pays nothing for it. For a subtraction, a vertex of `a` strictly in a void
//! region of `b` has `a`'s material beside it, outside `b`, so `a - b` is not empty. For an
//! intersection, a vertex of either operand strictly in a solid region of the other has the
//! vertex's own material beside it, inside the other, so the common part is not empty. A
//! union is empty only when both operands are. A vertex on the other operand's boundary
//! decides nothing and is passed over, as are vertices that bound no face, and operands
//! with no solid region (sheets and wires have no side to be on).
//!
//! The pin returns `Error::EmptyRefuted` to the caller. The empty answer here means the
//! pipeline is wrong, not the input, so it is [`BooleanDefect::EmptyRefuted`].

use scx_bodyq::{BodyqError, PointClass, classify_point};
use scx_brep::Brep;
use scx_num::budget::{Budget, Stop};

use crate::boolean::BooleanOp;
use crate::error::{BooleanDefect, BooleanError};
use crate::geom::{Operands, recorded};

/// `Ok` when `a op b` may be empty; [`BooleanDefect::EmptyRefuted`] at a vertex that shows
/// material remains.
///
/// Its work is one point classification per vertex of an operand that bounds a face, in
/// `a`'s then `b`'s order, stopping at the first witness; none for a union.
///
/// # Errors
///
/// [`BooleanDefect::EmptyRefuted`]; [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`]
/// from `budget` and `stop`. Any other failure of a point's classification passes that vertex
/// over, as the pin does.
pub(crate) fn refute_empty(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let pairs: &[(&Brep, &Brep, bool)] = match op {
        BooleanOp::Union => &[],
        BooleanOp::Subtract => &[(a, b, false)],
        BooleanOp::Intersect => &[(a, b, true), (b, a, true)],
    };
    for &(from, against, material) in pairs {
        if !from.regions().any(scx_brep::Region::is_solid) {
            continue;
        }
        let ops = Operands {
            a: from,
            b: against,
        };
        for v in from.vertices() {
            if !v.edges().any(|e| e.fins().len() >= 1) {
                continue;
            }
            // A vertex within coincidence of a vertex of the other operand is on its boundary
            // (a stage 2 vertex-vertex contact) and decides nothing: not classified.
            if against.vertices().any(|x| {
                x.point().distance(v.point())
                    <= ops.coincidence(recorded(x.accuracy()), recorded(v.accuracy()))
            }) {
                continue;
            }
            match classify_point(against, v.point(), budget, stop) {
                Ok(PointClass::In(r)) => {
                    let solid = against.region(r).is_some_and(scx_brep::Region::is_solid);
                    if solid == material {
                        return Err(BooleanError::Defect(BooleanDefect::EmptyRefuted {
                            at: v.id(),
                        }));
                    }
                }
                Err(BodyqError::Exhausted { limit }) => {
                    return Err(BooleanError::Exhausted { limit });
                }
                Err(BodyqError::Cancelled) => return Err(BooleanError::Cancelled),
                Ok(_) | Err(_) => {}
            }
        }
    }
    Ok(())
}
