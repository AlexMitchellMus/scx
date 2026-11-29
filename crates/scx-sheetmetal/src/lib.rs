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
//! Charts, development and fold are SH2 onwards. The types are the ones those rows read:
//! [`Sheet::roll`] with [`RollNeutral::neutral_offset`] gives a roll's neutral surface,
//! [`BendRule::allowance`] and [`Bend::setback`] a bend's flat width and anchor offset.

mod joint;
mod refusal;
mod rule;
mod sheet;
mod surface;

pub use joint::{
    Anchor, Bend, BendSide, Corner, CornerRelief, Cut, Datum, Joint, JointKind, Lap, Relief, Rip,
    Tail, ZoneEnds,
};
pub use refusal::{JointRefusal, PanelRefusal, Refusal, RuleRefusal, SheetCause, SheetError};
pub use rule::{BendRule, RollNeutral};
pub use sheet::{JointId, MAX_JOINTS, MAX_PANELS, PanelId, Sheet, SheetParts};
pub use surface::{Material, Panel, Surface};
