// Written for solidcorex. Apache-2.0.
//! solidcorex layer 11: offset faces, shell and thicken (research 80, tasks OF1-OF7).
//!
//! Built so far (OF2): the offset surface of each face, a distance per face, by kind
//! ([`offset_surfaces`], [`offset_surface`]): the closed forms of the analytic kinds (80
//! `OF2a`), a blend's offset as a blend where the identity holds (80 `OF1`), and the
//! procedural [`Definition::Offset`](scx_surface::Definition::Offset) (77 `PK2`) for every
//! other surface, other blends included. A collapse is a typed refusal
//! ([`OffsetSurfaceError::Collapses`], naming the [`Part`]). The executive that joins the
//! offset faces (`OF3a`'s `offset_faces` with its `Join`) builds on this step, and `OF5` builds the shell, the thicken and the sheet offset on
//! the executive ([`shell`], [`thicken`], [`offset_sheet`]), a wall that does not fit being
//! [`OffsetError::WallTooThin`].

mod error;
mod faces;
mod join;
mod outline;
mod reach;
mod shell;
mod surface;
mod thicken;

pub use error::{
    JoinWhy, OffsetDefect, OffsetError, OffsetFacesError, OffsetSurfaceError, OffsetUnsupported,
    Part, SheetWhy, ShellWhy,
};
pub use faces::{FaceOffset, offset_surfaces};
pub use join::{Join, Offset, offset_faces};
pub use outline::{OutlineTouch, outline_touch};
pub use shell::{Shelled, offset_sheet, shell};
pub use surface::{Route, SurfaceOffset, offset_surface};
pub use thicken::{Thicken, Thickened, thicken};
