// Written for solidcorex. Apache-2.0.
//! solidcorex layer 9: weld beads and weld symbol marks (research 86 §5, tasks WE1 to WE3).
//!
//! This crate is the weld domain's feature crate. It shares the scx-features frame where it fits,
//! but a bead returns a new body as `Done` rather than editing the input.
//!
//! [`bead`] fills the inside corner along a straight edge between two planes with a bead body
//! of its own: the section of the edge's point, the two toes at the legs along each face, and
//! the crown between the toes (a line, or a circular arc of the asked sagitta), extruded along
//! the whole edge by `scx_make::extrude`. The crown face is a plane or an exact cylinder
//! through both toe lines; the section's numbers are closed forms ([`Section`]). The input
//! body is only read, and the result is a [`Done`](scx_brep::op::Done) whose contract the
//! caller runs (86 R19).
//!
//! Before building, each toe's strip on its face is checked against the face's trims in
//! closed form (lines, circles and ellipses; no samples): a toe past the trim is refused with
//! the room, the leg at which it reaches the trim. A crown that would cut a face is refused
//! with the largest sagitta that fits.
//!
//! Weld symbol marks ([`contour_mark`], [`v_groove_height`], WE3) are plane constructions on
//! `scx_planar::Seg2`, with their own pin-to-here table in the source of `symbol.rs`.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `beads_apart(k, target: &mut Brep, edges, sizes, sagitta: f64, along)`, one bead per edge | [`bead`]`(&Brep, `[`Joint`]`, `[`Crown`]`, &Cx)`, one joint; [`beads`] lists them |
//! | a signed `sagitta: f64`, 0 the flat bead | [`Crown`]`::{Flat, Convex, Concave}` with a length |
//! | the toe checked at 33 stations, the boundary at 32 points as a fallback, the fit by 64 halvings | the room on each face in closed form ([`BeadRefusal::LegPastFace`] names it) |
//! | the bead face defined as a blend over a ball | a cylinder made by `extrude` from an arc segment |
//! | `ObtuseToe` refused because the ball folds | still refused, as unsupported: a toe angle at or past 90° is a bead this build does not make yet (research 86, WE1 as built) |

mod bead;
mod beads;
mod error;
mod room;
mod section;
mod symbol;

pub use bead::{Bead, BeadFaces, Joint, NoItems, bead};
pub use beads::{BeadsError, beads};
pub use error::{BeadDefect, BeadError, BeadRefusal, BeadUnsupported, JointFailure};
pub use section::{Crown, Legs, Section};
pub use symbol::{Facing, Input, Side, SymbolError, WeldContour, contour_mark, v_groove_height};
