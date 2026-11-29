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
//! SH3 lays a sheet out flat ([`develop`]):
//!
//! - every panel on its neutral surface by its [`Chart`], the joints' anchors with it;
//! - each piece the bends and seams hold together laid out by a breadth-first walk from its
//!   anchored panel, or its panel with the most material (each area worked out once), each panel
//!   placed by a [`Rigid2`] so that a bend's zone ([`BendRule::allowance`], [`Bend::setback`])
//!   fits between its panels; the free pieces laid beside the anchored ones;
//! - each bend's zone, and what it takes from its panels ([`Trim`]); a joint that closes a loop
//!   reported as a [`Mismatch`]; all of it a [`Development`] returned by value.
//!
//! [`JointFrame`] and [`BendMap`] are a joint's frame in the flat and where a bend at its sharp
//! carries its panels' material into the zone. Rips, corner reliefs and the reliefs past a
//! notch are [`SheetCause`]s until SH4.

mod bend;
mod chart;
mod develop;
pub mod hermite;
mod joint;
mod outline;
mod refusal;
mod rigid;
mod rule;
mod seg;
mod sheet;
mod surface;

pub use bend::{BendMap, JointFrame, Side};
pub use chart::{Aim, Chart, Flat, Followed};
pub use develop::{
    Development, EDGE_TOL, EdgeFrom, FlatPanel, Mismatch, PIECE_GAP, REACH_TOL, Trim, Zone, develop,
};
pub use joint::{
    Anchor, Bend, BendSide, Corner, CornerRelief, Cut, Datum, Joint, JointKind, LAP_ALONG_TOL, Lap,
    Relief, Rip, Tail, ZoneEnds,
};
pub use outline::{Outline, OutlineError, OutlineFault};
pub use refusal::{
    JointRefusal, PanelRefusal, Refusal, RuleRefusal, SheetCause, SheetDefect, SheetError,
};
pub use rigid::Rigid2;
pub use rule::{BendRule, RollNeutral};
pub use seg::{ARC_RADIUS_TOL, MAX_BEZIER_DEGREE, Measure, Seg, SegFault};
pub use sheet::{JointId, MAX_JOINTS, MAX_PANELS, PanelId, Sheet, SheetParts};
pub use surface::{Material, Panel, Surface};
