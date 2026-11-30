// Written for solidcorex. Apache-2.0.
//! Structural frames (01 §1.2, research 86 §4): members, and in later tasks their end trims
//! (FR2), tube copes (FR3), gussets (FR4) and section corners (FR5). Not scx-make's `frames`
//! module, which is the rotation-minimising frame a sweep carries its profile by (86 Q8).
//!
//! A helper crate (86 R18): it computes only closed-form placement (a section's axes, the
//! planes its ends lie in) and calls scx-make for the body. It returns an operation's
//! [`Done`](scx_brep::op::Done) and leaves the result contract to the caller (86 R19).
//!
//! | Rust                 | The pin's (`solidcore-ops` `frame_member`, kernel `sweep::member`) |
//! |----------------------|--------------------------------------------------------------------|
//! | [`order`]            | `orient(&mut [Piece])`, returning scx-make's [`Path`](scx_make::Path) |
//! | [`reversed`]         | `Piece::reverse(&mut self)`                                        |
//! | [`Axes::square_to`]  | `member_axes -> Option<(Vec3, Vec3)>`, total on a unit tangent     |
//! | [`Member::end_frames`] | `section_plane`, `terminal_planes -> [Plane; 2]`                 |
//! | [`Member::end_planes`] | the plane each [`End`] lies in (the pin's `[Option<Plane>; 2]`) |
//! | [`member`]           | the sweep of the member (`sweep_along_segments`)                   |
//! | the sweep's `TightArc` | `check_bend_clearance`                                           |
//!
//! Not ported: the pieces' record twins (`data`, `from_data`; application document types,
//! 86 R23), the `retained_line` and planar-sketch constructors (scx-make's [`Piece`](scx_make::Piece) is
//! built directly), and the section's anchor offset (the caller draws the section with the
//! path through its origin).

mod error;
mod member;
mod path;

pub use error::{Defect, FramesError, Unsupported, Which};
pub use member::{Axes, Cut, End, Ends, Framed, Member, NoItems, Turn, VERTICAL_SINE, member};
pub use path::{order, reversed};
