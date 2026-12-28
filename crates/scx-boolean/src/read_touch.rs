// Written for solidcorex. Apache-2.0.
//! Whether the faces let a ball and a post, stored a little off their touch, be read as touching
//! (rows PF9843 and PF10462).
//!
//! Read so, the pair is cut along the touch's curves, which run through the touch. The walls as
//! stored cross up to the opening `sqrt(2 R g)` beside it instead. An edge of either face is cut
//! with the other wall, not with those curves: near the touch the two places are up to the opening
//! apart, and past the tolerance the face's outline does not close. So the touch is read only where,
//! from the stored faces and before anything is solved,
//!
//! 1. the whole opening is within the tolerance, or every edge of both faces stays out of the ball
//!    about the touch past which the section stands within the tolerance of the curves
//!    ([`near_touch`]). A seam is an edge like any other;
//! 2. the touch lies on both faces: inside, or on the boundary, where 1 has decided.
//!
//! Where either is not shown the pair is asked for as stored. Owed (PF10462): a ball's seam through
//! its touch, whose opening is past the tolerance, is left to that. The cure is a vertex where the
//! seam does cross the other wall, as an edge farther from the touch has.

use scx_brep::{EdgeShape, Face, UvSide};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::Point3;
use scx_ssi::analytic::{Places, asks_capture, near_touch};

use crate::error::BooleanError;
use crate::geom::{Side, face_foot, passes_within};

/// How a common part or a join of `faces`, over `extents`, asks for their section. `reach` is the
/// coincidence the closed form is held to, `capture` the operands' own capture distance, asked for
/// only where it can decide ([`asks_capture`]), as it is a sweep of all their vertices.
// perf: a ball and a post near their touch alone pay for it: at most two passes over their edges.
pub(crate) fn places(
    faces: [Face<'_>; 2],
    extents: [&Extent2d; 2],
    (reach, res): (Accuracy, Resolution),
    capture: impl FnOnce(&mut Budget) -> Result<f64, BooleanError>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Places, BooleanError> {
    let [a, b] = faces;
    let [ae, be] = extents;
    let asked = asks_capture(a.surface(), ae, b.surface(), be, [reach, reach], res);
    let rounded = Places::Rounded {
        capture: if asked {
            Length::from_mm(capture(budget)?)
        } else {
            res.capture()
        },
    };
    let Some(near) = near_touch(a.surface(), ae, b.surface(), be, [reach, reach], res) else {
        return Ok(rounded);
    };
    let tol = reach.length().mm();
    // The edges are read only where the opening does not fit, and no further than the first that fails.
    if near.opening.is_none_or(|d| d.mm() > tol) {
        let Some(rho) = near.within else {
            return Ok(Places::AsStored);
        };
        for face in [a, b] {
            if passes(face, near.touch, rho.mm() + tol, budget, stop)? {
                return Ok(Places::AsStored);
            }
        }
    }
    for (face, side) in [(a, Side::A), (b, Side::B)] {
        // One unit an edge: where the touch lies against the face is read off its whole boundary.
        stop.check()?;
        budget.charge(face.uses().count() as u64)?;
        let inside = face_foot(face, side, near.touch, budget, stop)?.side == Some(UvSide::Inside);
        if !inside && !passes(face, near.touch, tol, budget, stop)? {
            return Ok(Places::AsStored);
        }
    }
    Ok(rounded)
}

/// Whether an edge of `face` passes within `reach` of `p`. One unit an edge, and what
/// [`passes_within`] charges.
fn passes(
    face: Face<'_>,
    p: Point3,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    for u in face.uses() {
        stop.check()?;
        budget.charge(1)?;
        if let EdgeShape::Curve { curve, interval } = u.edge().shape()
            && passes_within(curve, *interval, p, reach, budget, stop)?
        {
            return Ok(true);
        }
    }
    Ok(false)
}
