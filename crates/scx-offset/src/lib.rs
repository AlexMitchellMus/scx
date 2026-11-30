// Written for solidcorex. Apache-2.0.
//! solidcorex layer 11: offset faces, shell and thicken (research 80, tasks OF1-OF7).
//!
//! Built so far (OF2): the offset surface of each face, a distance per face, by kind
//! ([`offset_surfaces`], [`offset_surface`]): the closed forms of the analytic kinds (80
//! `OF2a`), a blend's offset as a blend where the identity holds (80 `OF1`), and the
//! procedural [`Definition::Offset`](scx_surface::Definition::Offset) (77 `PK2`) for every
//! other surface, other blends included. A collapse is a typed refusal
//! ([`OffsetSurfaceError::Collapses`], naming the [`Part`]). The executive that joins the
//! offset faces (`OF3a`'s `offset_faces` with its `Join`) builds on this step.
//!
//! The `OF7` fronts: [`offset_sheets`], the faces of a body copied out at a distance and
//! stitched where they meet (the pin's `offset_surface`), and [`certified_offset_net`], the
//! B-spline net that stands in for an offset surface within a tolerance.

mod error;
mod faces;
mod join;
mod net;
mod outline;
mod planar;
mod reach;
mod sheets;
mod surface;

pub use error::{
    JoinWhy, OffsetError, OffsetFacesError, OffsetSurfaceError, OffsetUnsupported, Part,
};
pub use faces::{FaceOffset, offset_surfaces};
pub use join::{Join, Offset, offset_faces};
pub use net::{OffsetNet, OffsetNetError, certified_offset_net};
pub use outline::{OutlineTouch, outline_touch};
pub use sheets::{
    DefectCause, EdgeImage, OffsetSheets, OffsetSheetsError, SheetFace, offset_sheets,
};
pub use surface::{Route, SurfaceOffset, offset_surface};
