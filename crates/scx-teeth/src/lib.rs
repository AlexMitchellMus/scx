// Written for solidcorex (docs/research/79-layer4-sketch-teeth-dxf.md §3, TE1).
//! solidcorex layer 4: involute spline teeth. This first part is the tooth itself: the
//! numbers of a rack-cut shaft ([`InvoluteRack`]) and a hub's spaces ([`HubSpaces`]), worked
//! out in closed form ([`RackCut`], [`HubForm`]), and the exact pieces of a tooth's side
//! ([`Flank`], [`Fillet`], [`HubFlank`]), joined where the fillet meets the flank
//! ([`Join`]: of an undercut tooth, a proved crossing) and with the root fillets proved apart.
//! An [`Outline`] (TE3) is one tooth of exact [`Piece`]s, repeated by exact rotation, of a
//! shaft ([`external`]) or a broached hub ([`hub`], fitted to its shaft by [`hub_for`]). Its
//! views (points, splines) follow. [`straight`] makes the straight-sided splines and
//! serrations the same way: exact lines and arcs in an [`Outline`].
//! [`gear`] reads the same rack as an internal spur gear and works out the mesh of a pinion
//! with an external or internal wheel in closed form.
//!
//! - Each piece is a [`CurveFn<2>`](scx_nurbs::fit::CurveFn): one evaluator, generic over
//!   [`Trig`](scx_num::trig::Trig), gives the point in `f64` with
//!   [`fmath`](scx_num::fmath) (correctly rounded, the same bits everywhere), and an
//!   enclosure with derivatives over an interval or a jet. Nothing is sampled or fitted.
//! - [`inv`] and [`roll_angle`] are the involute's two functions in `f64`.
//! - Every refusal names a geometric cause ([`TeethRefusal`]); there are no caps on counts
//!   or sizes beyond the doubles' range.
//! - The result depends only on the numbers.

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

mod chords;
mod error;
pub mod gear;
mod hub;
mod involute;
mod join;
pub mod master;
pub mod mesh;
mod outline;
pub mod pair;
mod piece;
mod rack;
pub mod seat;
pub mod section;
mod separation;
pub mod shaft_spline;
mod spline;
pub mod straight;
mod view;

pub use chords::{Chain, Sampled};
pub use error::{MOST_ITEMS, Member, Proof, Quantity, TeethError, TeethRefusal, TooMany};
pub use hub::{HubFit, HubForm, HubSpaces, hub_for, spline_pair};
pub use involute::{inv, roll_angle};
pub use join::Join;
pub use outline::{Outline, Piece, Side, external, hub};
pub use piece::{Fillet, Flank, HubFlank};
pub use rack::{InvoluteRack, RackCut};
pub use spline::Drawn;
pub use view::{SectionRefusal, ViewError};
