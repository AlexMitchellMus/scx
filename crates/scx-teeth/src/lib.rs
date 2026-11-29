// Written for solidcorex (docs/research/79-layer4-sketch-teeth-dxf.md §3, TE1).
//! solidcorex layer 4: involute spline teeth. This first part is the tooth itself: the
//! numbers of a rack-cut shaft ([`InvoluteRack`]) and a hub's spaces ([`HubSpaces`]), worked
//! out in closed form ([`RackCut`], [`HubForm`]), and the exact pieces of a tooth's side
//! ([`Flank`], [`Fillet`], [`HubFlank`]), joined where the fillet meets the flank
//! ([`Join`]: of an undercut tooth, a proved crossing) and with the root fillets proved apart.
//! The outline (TE3) and its views follow.
//!
//! - Each piece is a [`CurveFn<2>`](scx_nurbs::fit::CurveFn): one evaluator, generic over
//!   [`Trig`](scx_num::trig::Trig), gives the point in `f64` with
//!   [`fmath`](scx_num::fmath) (correctly rounded, the same bits everywhere), and an
//!   enclosure with derivatives over an interval or a jet. Nothing is sampled or fitted.
//! - [`inv`] and [`roll_angle`] are the involute's two functions in `f64`; over a range near
//!   zero the generic forms take their series with a bounded tail ([`series`]), which keeps
//!   an enclosure near the base circle narrow.
//! - Every refusal names a geometric cause ([`TeethRefusal`]); there are no caps on counts
//!   or sizes beyond the doubles' range.
//! - The result depends only on the numbers.

mod error;
mod hub;
mod join;
mod piece;
mod rack;
mod separation;
pub mod series;

pub use error::{Proof, Quantity, TeethError, TeethRefusal};
pub use hub::{HubForm, HubSpaces};
pub use join::Join;
pub use piece::{Fillet, Flank, HubFlank};
pub use rack::{InvoluteRack, RackCut};
pub use series::{inv, roll_angle};
