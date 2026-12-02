// Written for solidcorex. Apache-2.0.
//! Features: the common frame of every feature function (research 86 §3, task FE1).
//!
//! A feature composes core operations into a body and computes no geometry itself (R18). This
//! crate holds what every feature shares, and the features: [`to_next`] (FE2) cuts walls or an
//! extension where they first meet other bodies; [`hole`], [`pocket`] and [`extrude_cut`]
//! (`FE6a`) subtract a revolved or extruded tool in one Boolean; [`extrude_to_next`] (`FE6a`) extrudes
//! a profile up to the first solid in its way; [`pattern`] (`FE6b`) lays out copies of a cut
//! or boss and makes them in one n-ary Boolean; [`gear`] (`FE6c`) extrudes a wheel's outline;
//! [`fair::fair_faces`] (PT31) fairs NURBS faces under their edges; [`fill::patch_edges`]
//! (PT32) patches the hole bounded by the edges picked.
//!
//! - [`Featured`] is what a feature returns: the body as [`scx_check::Proved`], what changed,
//!   and the report. A feature builds one only through [`exit`], which runs
//!   [`scx_check::contract`] on the body (R19), or [`exit_since`] for an edit of a proved
//!   body, which proves only what the edit touched ([`scx_check::contract_since`], 74 CF7),
//!   so a `Featured` is always a proved body.
//! - [`FeatureError`] is the failure as data: which [`StepName`] failed and a typed cause.
//!   A feature's own cause enum (implementing [`Caused`]) is the `C` of `FeatureError<C>`;
//!   a feature with no enum of its own uses [`Cause`], an error kind and a stable name.
//! - [`Params`] is a feature's parameters as a canonical record (R24). [`Canonical::of`]
//!   writes them through `scx-record`'s binary encoding behind a header and the feature's
//!   tag, so equal parameters give equal bytes and a caller's memo can key on them. The
//!   bytes keep every bit, so `0.0` and `-0.0` are two keys (a missed reuse, never a wrong
//!   one). The memo is the caller's value: a feature holds no state.
//!
//! A feature is a pure function of its inputs: bodies by `&Brep`, [`Params`] and the
//! [`Cx`](scx_brep::op::Cx), whose document and settings belong to the key. Nothing here
//! reads the clock, a random source or a global.

pub mod bridge;
mod cut;
pub mod emboss;
mod error;
mod exit;
mod extrude_cut;
mod extrude_to_next;
pub mod fair;
pub mod fill;
mod helix;
mod hole;
mod lip;
mod params;
mod path_sweep;
mod pattern;
mod pocket;
mod point_path;
mod project;
mod shaft_spline;
mod side;
mod space_path;
mod spline_record;
mod to_next;
mod toothed;

pub use cut::{CutCause, Order, Quantity};
pub use error::{Cause, Caused, FeatureError, Stage, StepName};
pub use exit::{Featured, exit, exit_since};
pub use extrude_cut::{Extent, ExtrudeCut, extrude_cut};
pub use extrude_to_next::{UpTo, UpToCause, extrude_to_next};
pub use helix::{
    ApexLoft, Helix, HelixCause, MAX_PITCH, MAX_TURNS, MESH_CORNERS, MESH_STATIONS, loft_to_point,
    loft_to_point_with_rails, sweep_helix, sweep_helix_mesh,
};
pub use hole::{Depth, Hole, Shape, hole};
pub use lip::{Lip, LipCause, Rim, RimBand, raise_band, rim_band};
pub use params::{Canonical, Feature, MAGIC, ParamError, Params};
pub use path_sweep::{MAX_PATH_SEGMENTS, PathSweepCause, PathSwept, SUBSTEPS, sweep_point_path};
pub use pattern::{
    Layout, Leg, LegFault, Op, Orient, Pattern, PatternCause, Seed, Skip, Spacing, pattern,
};
pub use pocket::{Pocket, pocket};
pub use point_path::{
    PathCause, PathPiece, PointPath, SectionCause, along_path, along_segs, curve_path, curve_segs,
    edge_path, edge_segs, face_section_along,
};
pub use project::{ProjectCause, Projection, project_onto_face};
pub use shaft_spline::{
    Fit, Place, Seat, SplineBody, SplineCause, Unbuilt, shaft_spline, spline_body,
};
pub use side::{DEPTH, Side, TOUCH, Work, side};
pub use space_path::{MAX_BEZIER_CTRL, MAX_BEZIER_DEGREE, PathSeg, SpaceBezier, catmull_rom};
pub use spline_record::{PIN_DEDENDUM, Spline, pin_record};
pub use to_next::{Reach, Start, ToNext, ToNextCause, to_next};
pub use toothed::{Fill, Gear, Measure, Teeth, ToothedBody, ToothedCause, gear};
