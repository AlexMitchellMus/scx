// Written for solidcorex. Apache-2.0.
//! Edge meets on NURBS faces (research 80 row `OF3n`): what the executive hands
//! `scx_local::replace_faces` for an asked face whose offset has no closed form.
//!
//! The offset of a NURBS face is the procedural [`Definition::Offset`] (77 `PK2`), and the
//! general surface intersection reads no procedural surface (research 75 §13.27). Its
//! certified net reads like any NURBS surface, so the face is put on the net and its edges
//! are met by the general method as 78 `LO3n` meets a NURBS face's: every traced branch held
//! to the boolean's bar, else refused by name.
//!
//! - **The net is the face.** It is fitted within the resolution's approximation tolerance
//!   (the bar a fitted entity is held to, half the zone) and must be certified there, folds
//!   included; otherwise [`NetWhy::Uncertified`].
//! - **Room to grow.** An outward offset moves a face's edges past its old box. The base is
//!   continued past its domain where it must be ([`scx_surface::extend`], the same surface
//!   on the old domain), and the net is fitted over the face's box grown in each direction
//!   by four times the distance in that direction's parameter (at the face's least chord
//!   speed across the box), at most the box's own width. A mitre on a corner of interior
//!   angle `a` runs `d cot(a / 2)` past the face, so four distances hold a corner of 28
//!   degrees. A sharper corner, or a face thinner than its offset's reach, is fitted again
//!   four times as far either way ([`WIDE`]: sixteen distances, at most four widths, a corner
//!   of 7 degrees); the net is certified however far it reaches, folds included.
//! - **Within the net.** The replacement takes a new surface over the domain it is given
//!   (it continues only the kept neighbours, `LO3n`), so every face ends inside its net: an
//!   edge that would run past it does not close, and is fitted again or refused as a gap.

use std::sync::Arc;

use scx_brep::Face;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_surface::{Definition, Surface, extend};

use crate::error::{NetWhy, OffsetSurfaceError};
use crate::surface::{Apex, Route, clamped, offset_with};

/// How far past the face's box a net is fitted (module docs): `distances` of the offset in
/// each direction's parameter, at most `widths` of the box's own width.
#[derive(Clone, Copy)]
pub(crate) struct Growth {
    distances: f64,
    widths: f64,
}

/// The first growth: four distances, at most the box's width.
pub(crate) const GROW: Growth = Growth {
    distances: 4.0,
    widths: 1.0,
};

/// The second, for a corner the first does not hold: four times as far either way.
pub(crate) const WIDE: Growth = Growth {
    distances: 16.0,
    widths: 4.0,
};

/// An asked face's surface for the replacement, or why it has none.
pub(crate) enum Meet {
    /// A closed form (or the face's own surface): the replacement meets it as it is.
    Exact(Surface),
    /// The certified net that stands in for the face's offset: the face must end inside it.
    Net(Surface),
    /// No stand-in.
    No(NetWhy),
}

/// The surface `face` goes on when offset by `along` (along its natural normal): the closed
/// form where its kind has one, else the certified net of its offset (module docs) within
/// `aim`, fitted over the face's box grown by `grow`.
///
/// # Errors
///
/// The surface step's refusals ([`offset_with`]): a collapse, a fold, a missing box, the
/// budget, the stop.
pub(crate) fn meet_surface(
    face: Face<'_>,
    along: Length,
    aim: f64,
    grow: Growth,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Meet, OffsetSurfaceError> {
    let s = face.surface();
    let (base, over) = match s {
        Surface::Nurbs(_) if along.mm() != 0.0 => {
            let fb = face.uv_box().ok_or(OffsetSurfaceError::NoBox)?;
            let to = grown(s, fb, along.mm().abs(), grow);
            // A continuation refused (a rational end whose weight would not stay positive)
            // leaves the base as it is: the net then ends at its domain.
            let base = extend(s, to).map_or_else(|_| s.clone(), |x| x.surface);
            let over = clamped(to, &base.domain()).ok_or(OffsetSurfaceError::NoBox)?;
            (base, Some(over))
        }
        _ => (s.clone(), None),
    };
    let reach = || match (&over, s) {
        (Some(o), _) => Some(*o),
        (None, Surface::Cone(_)) => face.uv_extent(),
        (None, _) => face.uv_box(),
    };
    // The replacement makes the face's edges again: a cone is not held to its old radii.
    let made = offset_with(&base, along, reach, Apex::Remade, aim, budget, stop)?;
    if made.route != Route::Defined {
        return Ok(Meet::Exact(made.surface));
    }
    let Surface::Procedural(p) = &made.surface else {
        return Ok(Meet::No(NetWhy::Uncertified));
    };
    let Definition::Offset(o) = p.definition() else {
        return Ok(Meet::No(NetWhy::Uncertified));
    };
    if !(o.proof().is_certified() && o.bound() <= aim) {
        return Ok(Meet::No(NetWhy::Uncertified));
    }
    Ok(Meet::Net(Surface::Nurbs(Arc::new(o.net().clone()))))
}

/// The face's box `fb` grown in each direction by `grow` (distances `d` in that direction's
/// parameter, at most a number of its own widths; module docs).
fn grown(s: &Surface, fb: Extent2d, d: f64, grow: Growth) -> Extent2d {
    let (u, v) = (fb.x_interval(), fb.y_interval());
    let mid = |e: Extent1d| 0.5 * (e.min() + e.max());
    // The least chord speed across the box in one direction, at the other's ends and middle.
    let speed = |across: Extent1d, along: Extent1d, swap: bool| {
        let at = |a: f64, b: f64| {
            if swap {
                s.point(Point2::new(b, a))
            } else {
                s.point(Point2::new(a, b))
            }
        };
        let w = across.length();
        [along.min(), mid(along), along.max()]
            .iter()
            .map(|&b| at(across.max(), b).distance(at(across.min(), b)) / w)
            .fold(f64::INFINITY, f64::min)
    };
    let margin = |e: Extent1d, sp: f64| {
        let w = e.length();
        let most = grow.widths * w;
        if sp.is_finite() && sp > 0.0 {
            (grow.distances * d / sp).min(most)
        } else {
            most
        }
    };
    let (mu, mv) = (margin(u, speed(u, v, false)), margin(v, speed(v, u, true)));
    Extent2d::from_bounds(u.min() - mu, v.min() - mv, u.max() + mu, v.max() + mv).unwrap_or(fb)
}
