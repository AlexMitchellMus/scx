// Written for solidcorex. Apache-2.0.
//! solidcorex layer 4: flat pattern and fold of sheet metal parts, from a stated [`Sheet`]
//! (research 78 §4, tasks SH1-SH7).
//!
//! SH1 is the sheet itself and its checks:
//!
//! - [`Sheet::new`] is the one gate. A [`Sheet`] that exists has a thickness above 0, a
//!   K-factor ([`BendRule`]) and a roll K ([`RollNeutral`]) from 0 to 1, no more than
//!   [`MAX_PANELS`] panels and [`MAX_JOINTS`] joints, and every id, anchor, bend, rip and
//!   surface checked. Each failure is one typed [`Refusal`] naming the panel or joint; the first
//!   in the documented order is the one returned.
//! - [`PanelId`] and [`JointId`] replace bare indices; [`Material`] and [`BendSide`] replace
//!   the pin's `material_inward` and `toward_material` flags.
//! - [`RollNeutral`] states what the pin hid in the constant `ROLL_K = 0.5`: rolls and cones
//!   flatten at their own K, not the sheet's (research 78 Q9).
//!
//! SH2 adds the 2-D segments and charts (research 78 Q10):
//!
//! - [`Seg`] is a line, an arc, a conic, a cubic or a Bézier, its ends data; [`Seg::area_term`]
//!   and [`Seg::length`] give [`Measure`]s with proved bounds. An [`Outline`] is checked loops of
//!   them: a panel's material ([`Panel::region`]), a cut, and a flat pattern's piece.
//! - [`Chart`] flattens a panel's parameters: a plane's and a roll's keep every segment's kind,
//!   a cone's follows every curve but its rulings and its circles by cubic pieces proved within
//!   an [`Aim`] ([`hermite`]). No chords.
//!
//! Development and fold are SH3 onwards. The types are the ones those rows read:
//! [`Sheet::roll`] with [`RollNeutral::neutral_offset`] gives a roll's neutral surface,
//! [`BendRule::allowance`] and [`Bend::setback`] a bend's flat width and anchor offset.

mod chart;
pub mod hermite;
mod joint;
mod outline;
mod refusal;
mod rule;
mod seg;
mod sheet;
mod surface;

pub use chart::{Aim, Chart, Flat, Followed};
pub use joint::{
    Anchor, Bend, BendSide, Corner, CornerRelief, Cut, Datum, Joint, JointKind, Lap, Relief, Rip,
    Tail, ZoneEnds,
};
pub use outline::{Outline, OutlineError, OutlineFault};
pub use refusal::{JointRefusal, PanelRefusal, Refusal, RuleRefusal, SheetCause, SheetError};
pub use rule::{BendRule, RollNeutral};
pub use seg::{ARC_RADIUS_TOL, MAX_BEZIER_DEGREE, Measure, Seg, SegFault};
pub use sheet::{JointId, MAX_JOINTS, MAX_PANELS, PanelId, Sheet, SheetParts};
pub use surface::{Material, Panel, Surface};
