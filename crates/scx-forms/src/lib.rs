// Written for solidcorex (docs/research/92-forms.md). Apache-2.0.
//! solidcorex core: the Forms geometry of solidcore (pin 08ddd4cd09), ported for parity
//! (research 92). It is plain geometry over numbers, NURBS and surfaces, with no Brep:
//!
//! - [`cage`]: primitive control cages (box, plane, quadball, cylinder, sphere, torus, tube,
//!   pipe), control offsets, ruled trim strips, quad extrusion and line or plane projection.
//! - [`pipe`]: sampled pipe networks, their rotation-minimising quad sweeps and the spherical
//!   junctions that join three to six branches.
//!
//! An application builds a Forms body from ordinary kernel operations; that body and its
//! editor are application code, deferred (research 92 §2).

pub mod cage;
mod error;
pub mod pipe;

pub use error::{FormsError, Result};
