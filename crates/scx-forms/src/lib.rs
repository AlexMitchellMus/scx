// Written for solidcorex (docs/research/92-forms.md). Apache-2.0.
//! solidcorex core: the Forms geometry of solidcore (pin 08ddd4cd09), ported for parity
//! (research 92). It is plain geometry over numbers, NURBS and surfaces, with no Brep:
//!
//! - [`cage`]: primitive control cages (box, plane, quadball, cylinder, sphere, torus, tube,
//!   pipe), control offsets, ruled trim strips, quad extrusion and line or plane projection.
//! - [`pipe`]: sampled pipe networks, their rotation-minimising quad sweeps and the spherical
//!   junctions that join three to six branches.
//! - [`curves`]: the small geometry tests of curve controls, rims, selection frames and
//!   walls, and certified chord sampling of a rational spline.
//! - [`subdivision`]: the Catmull–Clark step of an editable cage, its limit stencils, and
//!   the derived trim-wall preview.
//! - [`guide_curves`]: exact rational Bézier pieces of native guide curves on their intervals.
//!
//! An application builds a Forms body from ordinary kernel operations; that body and its
//! editor are application code, deferred (research 92 §2).

pub mod cage;
pub mod curves;
mod error;
pub mod guide_curves;
pub mod pipe;
pub mod subdivision;

pub use error::{FormsError, Result};
