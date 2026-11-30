// Written for solidcorex. Apache-2.0.
//! The neutral CAD model, and (from CD2) its reader into bodies and (from CD3) its writer back
//! (research 86 §6, CD0 study).
//!
//! [`Model`] is plain data with public fields: bodies, regions, shells, faces, loops, coedges,
//! edges and vertices, each named by the source's string id and referring to the others by id,
//! over curves and surfaces held as carriers by kind. Its topology is STEP's (ISO 10303-42), which
//! is also CADIR's, so an application converts its own neutral model to this one a field at a
//! time and makes no judgement on the way: a placed carrier stays placed, a cone stays a cone, and
//! a kind scx does not read is [`CurveCarrier::Other`] or [`SurfaceCarrier::Other`] with its name.
//! Nothing here is checked when it is built: every id may dangle and every number may be
//! hostile. The reader checks each one and refuses with a typed cause; the model stays a value a
//! test can write directly.
//!
//! The crate uses the standard library only (R20). The finishing step that turns made geometry
//! into a body (shared topology, certified gaps, pcurves, orientation) is scx-step's
//! [`assemble`], shared with the STEP build so that a body read from either source is finished
//! the same way (86 §9 Q7).

pub mod geometry;
pub mod model;

pub use geometry::{
    Curve, CurveCarrier, Frame, NurbsCurve, NurbsSurface, Placement, Surface, SurfaceCarrier,
};
pub use model::{
    Body, BodyKind, Boundary, Coedge, Edge, EdgeCarrier, Face, FaceLoops, LengthUnit, Loop, Model,
    Region, Sense, Shell, Vertex,
};
/// The finishing step this crate's reader shares with the STEP build.
pub use scx_step::assemble;
