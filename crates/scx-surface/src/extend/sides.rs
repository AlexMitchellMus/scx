// Written for solidcorex. Apache-2.0.
//! A NURBS surface extended by a distance past every side of its domain in turn
//! ([`extend_sides`]): the pin's `Surface::extended_sides` (`surface/extend/sides.rs`,
//! `extended_in_turn`) on a B-spline, PF1239.
//!
//! Each side, in the pin's `BoxSide::ALL` order (`u` low, `u` high, `v` low, `v` high), is
//! extended on the domain the sides before it left ([`extend_by_distance_at`]), the length
//! across measured at the source's own domain along the side, as the pin's. A side is left,
//! and said so, where the source closes in its direction ([`closes`] at the pin's scaled
//! tolerance: a full turn, an extension would lap it), where it is one point (a pole), or
//! where the distance is below the side's least step ([`SurfaceError::BelowLeastStep`], the
//! pin's `SideExtension::Unchanged`). Natural round an edge row that closes on an ellipse is
//! asked a quarter of the turn left open at most ([`SideGrown::UpToLimit`]), and a side whose
//! rows make the turn already is closed (solidcore#3481). Every other side is extended or refused with its own
//! error.
//!
//! Against the pin: the pin measures every extended side again at the source's box once all
//! are done, and refuses one short of the distance. Here each extension keeps the net it
//! stands on bit for bit (a mirror or a continuation adds rows past the end only), so a later
//! side changes nothing over the source's extent along an earlier side, where that side was
//! measured: the second measure would read the same length, and is not made. The pin's
//! naming of a shorter distance that works after a `NotExact` refusal (a loop of halvings
//! whose only output is the refusal's message) is not ported: the refusal is the same.
//! Analytic kinds are their callers' (a plane or a cylinder is grown in its own closed form).

use scx_num::cert::Owed;
use scx_num::extent2d::Extent2d;
use scx_nurbs_surface::closure::{Tol, closes};
use scx_nurbs_surface::{Boundary, ParamAxis};

use super::mirror::{Turn, natural_turn};
use super::{ByDistance, ContinueAs, extend_by_distance_at};
use crate::{Result, Surface, SurfaceError};

/// The sides in the pin's `BoxSide::ALL` order.
const SIDES: [Boundary; 4] = [
    Boundary::UMin,
    Boundary::UMax,
    Boundary::VMin,
    Boundary::VMax,
];

/// What [`extend_sides`] did at one side of the source's domain (the pin's `SideExtension`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SideGrown {
    /// Extended by the distance.
    Extended,
    /// Left: the surface closes in the side's direction.
    Closed,
    /// Left: the side is one point.
    Collapsed,
    /// Left: the distance is below the side's least step.
    Unchanged,
    /// Extended less than asked (Natural): a quarter of the turn the source's edge rows leave
    /// open before their ellipse closes, where that is shorter than the distance
    /// (solidcore#3481).
    UpToLimit,
}

/// A NURBS surface extended past its sides ([`extend_sides`]).
#[derive(Debug, Clone, PartialEq)]
pub struct ExtendedSides {
    /// The result, on the source's parameters, the source's net kept inside.
    pub surface: Surface,
    /// Its domain: the source's, grown past each side extended.
    pub to: Extent2d,
    /// What was done at each side, in the pin's `BoxSide::ALL` order.
    pub sides: [SideGrown; 4],
    /// What the result owes, for the caller to note on its operation: the closure test's
    /// [`Owed::SurfaceClosure`] (sampled, as the pin's `base_is_closed`), and any side's
    /// [`ByDistance::retried`].
    pub owed: Vec<Owed>,
}

/// NURBS surface `surface` extended `distance` past each side of its domain in turn, as `how`
/// says (module docs).
///
/// # Errors
///
/// [`SurfaceError::NotExtendable`] for a surface that is not a NURBS one; those of
/// [`extend_by_distance_at`] at the first side refused, other than
/// [`SurfaceError::BelowLeastStep`] (the side is left).
pub fn extend_sides(surface: &Surface, how: ContinueAs, distance: f64) -> Result<ExtendedSides> {
    let Surface::Nurbs(source) = surface else {
        return Err(SurfaceError::NotExtendable {
            axis: ParamAxis::U,
            kind: "surface other than a NURBS one, on every side",
        });
    };
    let face = source.domain();
    // Closure is read once per direction, on the source, as the pin reads it at the face.
    let (closed_u, closed_v) = (
        closes(source, ParamAxis::U, Tol::Scaled),
        closes(source, ParamAxis::V, Tol::Scaled),
    );
    let mut owed = vec![Owed::SurfaceClosure];
    let mut current = surface.clone();
    let mut dom = face;
    let mut sides = [SideGrown::Unchanged; 4];
    for (done, side) in sides.iter_mut().zip(SIDES) {
        let is_u = matches!(side, Boundary::UMin | Boundary::UMax);
        if (is_u && closed_u) || (!is_u && closed_v) {
            *done = SideGrown::Closed;
            continue;
        }
        if surface.collapsed_side(side) {
            *done = SideGrown::Collapsed;
            continue;
        }
        // Measured at the face: the grown domain with its extent along the side cut back to
        // the source's.
        let at = if is_u {
            Extent2d::from_intervals(dom.x_interval(), face.y_interval())
        } else {
            Extent2d::from_intervals(face.x_interval(), dom.y_interval())
        };
        // Natural round an edge row that closes on an ellipse: up to a quarter of the turn
        // the source leaves open there, and said so; a source proved a full turn there
        // already is closed (the pin's arm, solidcore#3481). Read on the source at the face.
        let mut ask = distance;
        if how == ContinueAs::Natural {
            match natural_turn(source, face, face, side) {
                Some(Turn::Closed) => {
                    *done = SideGrown::Closed;
                    continue;
                }
                Some(Turn::Across(lower, _)) => ask = ask.min(0.25 * lower),
                None => {}
            }
        }
        match extend_by_distance_at(&current, dom, at, side, ask, how) {
            Ok(ByDistance {
                extended,
                to,
                retried,
                ..
            }) => {
                current = extended.surface;
                dom = to;
                owed.extend(retried);
                *done = if ask < distance {
                    SideGrown::UpToLimit
                } else {
                    SideGrown::Extended
                };
            }
            Err(SurfaceError::BelowLeastStep { .. }) => *done = SideGrown::Unchanged,
            Err(e) => return Err(e),
        }
    }
    Ok(ExtendedSides {
        surface: current,
        to: dom,
        sides,
        owed,
    })
}
