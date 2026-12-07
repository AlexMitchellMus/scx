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
//!
//! **Procedural surfaces** ([`extend_sides_over`], the pin's non-B-spline arms of
//! `extended_in_turn`, ledger-surface-5): over a face box, a blend, a revolution, an extrusion
//! or an offset grows side by side as [`extend_by_distance_at`] (or
//! [`extend_offset_by_distance`]) grows each. What a side is (closed, one point, a turn of
//! Natural) is read on the surface's exact NURBS form over the face, as the pin reads it on the
//! source: a NURBS surface itself, a blend's exact net, a revolution's or extrusion's exact
//! form, an offset's base (its sides mapped where the offset runs against it). A revolution's
//! sides round its axis (`u`) are left ([`SideGrown::AroundAxis`], the pin's `AroundAxis`). A
//! blend's spine is always its `u` here, so the pin's order of spine sides first is the order
//! below. An offset is measured at the middle of the grown box's side, not the face's (its
//! extension measures on the base over the box it is given). Not ported: the pin's revolution
//! of one circle arc turned round its axis as a torus (`revolution_turned_on`); such a side is
//! left round its axis.

use scx_num::cert::Owed;
use scx_num::extent2d::Extent2d;
use scx_nurbs_surface::closure::{Tol, closes};
use scx_nurbs_surface::{Boundary, ParamAxis};

use scx_num::budget::{Budget, Stop};
use scx_nurbs_surface::NurbsSurface;

use super::mirror::{Turn, natural_turn};
use super::{ByDistance, ContinueAs, extend_by_distance_at, extend_offset_by_distance};
use crate::procedural::Definition;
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
    /// Left: a revolution's side round its axis (the pin's `AroundAxis`).
    AroundAxis,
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
    in_turn(surface, source.domain(), how, distance, None)
}

/// `surface` over its face box `face` extended `distance` past each side of the box in turn,
/// as `how` says: a NURBS surface as [`extend_sides`], a blend, a revolution, an extrusion or
/// an offset by its own extension (module docs, procedural surfaces). `budget` and `stop` are
/// an offset's refit's.
///
/// # Errors
///
/// [`SurfaceError::NotExtendable`] for an analytic kind, a sweep, a surface in a volume map or
/// a drafted wall; those of [`extend_by_distance_at`] and [`extend_offset_by_distance`] at
/// the first side refused, other than [`SurfaceError::BelowLeastStep`] (the side is left).
pub fn extend_sides_over(
    surface: &Surface,
    face: Extent2d,
    how: ContinueAs,
    distance: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<ExtendedSides> {
    in_turn(surface, face, how, distance, Some((budget, stop)))
}

/// The exact NURBS form `surface`'s sides are read on over face box `face` (module docs),
/// with the axes along which it runs against the surface (an offset's flipped base); `None`
/// for a kind with no such form.
fn form_of(surface: &Surface, face: Extent2d) -> Result<Option<(NurbsSurface<3>, [bool; 2])>> {
    Ok(match surface {
        Surface::Nurbs(n) => Some(((**n).clone(), [false; 2])),
        Surface::Procedural(p) => match p.definition() {
            Definition::Blend(_) => p.exact_net().map(|n| (n.clone(), [false; 2])),
            Definition::Revolution(_) | Definition::Extrusion(_) => {
                Some((p.to_nurbs(&face)?, [false; 2]))
            }
            Definition::Offset(o) => {
                let flip = o.flip();
                form_of(o.base(), super::flipped(face, flip))?
                    .map(|(n, f)| (n, [f[0] != flip[0], f[1] != flip[1]]))
            }
            _ => None,
        },
        _ => None,
    })
}

/// `side` on a form that runs against its surface along the axes `flip`.
const fn side_on(side: Boundary, flip: [bool; 2]) -> Boundary {
    match (side, flip) {
        (Boundary::UMin, [true, _]) => Boundary::UMax,
        (Boundary::UMax, [true, _]) => Boundary::UMin,
        (Boundary::VMin, [_, true]) => Boundary::VMax,
        (Boundary::VMax, [_, true]) => Boundary::VMin,
        (s, _) => s,
    }
}

/// The sides of `surface`'s face box `face` in turn (the pin's `extended_in_turn`).
fn in_turn(
    surface: &Surface,
    face: Extent2d,
    how: ContinueAs,
    distance: f64,
    mut refit: Option<(&mut Budget, &Stop)>,
) -> Result<ExtendedSides> {
    let not_kind = || SurfaceError::NotExtendable {
        axis: ParamAxis::U,
        kind: "surface with no exact NURBS form, on every side",
    };
    let (form, flip) = form_of(surface, face)?.ok_or_else(not_kind)?;
    let is_offset = matches!(surface, Surface::Procedural(p)
        if matches!(p.definition(), Definition::Offset(_)));
    let is_revolution = matches!(surface, Surface::Procedural(p)
        if matches!(p.definition(), Definition::Revolution(_)));
    // The face on the form: an offset's base runs on its own parameters.
    let form_face = if is_offset {
        let mut own = surface;
        let mut f = face;
        while let Surface::Procedural(p) = own
            && let Definition::Offset(o) = p.definition()
        {
            f = super::flipped(f, o.flip());
            own = o.base();
        }
        f
    } else {
        face
    };
    // Closure is read once per direction, on the form, as the pin reads it at the face.
    let (closed_u, closed_v) = (
        closes(&form, ParamAxis::U, Tol::Scaled),
        closes(&form, ParamAxis::V, Tol::Scaled),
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
        let on_form = side_on(side, flip);
        if form.boundary_collapsed(on_form, 0.0).unwrap_or(false) {
            *done = SideGrown::Collapsed;
            continue;
        }
        // A revolution's `u` turns round its axis: those sides are left.
        if is_revolution && is_u {
            *done = SideGrown::AroundAxis;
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
        // already is closed (the pin's arm, solidcore#3481). Read on the form at the face.
        let mut ask = distance;
        if how == ContinueAs::Natural {
            match natural_turn(&form, form_face, form_face, on_form) {
                Some(Turn::Closed) => {
                    *done = SideGrown::Closed;
                    continue;
                }
                Some(Turn::Across(lower, _)) => ask = ask.min(0.25 * lower),
                None => {}
            }
        }
        let grown = if is_offset {
            let Some((budget, stop)) = refit.as_mut() else {
                return Err(not_kind());
            };
            extend_offset_by_distance(&current, dom, side, ask, how, budget, stop)
        } else {
            extend_by_distance_at(&current, dom, at, side, ask, how)
        };
        match grown {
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
