// Written for solidcorex. Apache-2.0.
//! Why a sheet is not built, laid out or folded, as data: the panel or joint it is about and the
//! cause. An application words these for its users.
//!
//! | pin (`develop/refusal.rs`) | here |
//! |---|---|
//! | `usize` panel and joint numbers | [`PanelId`], [`JointId`] |
//! | `Refusal::Rule(Thickness \| KFactor)`; the roll's K was a constant | the same, plus [`RuleRefusal::RollK`] |
//! | `Refusal::NoPanel` for anchors and cuts only | also [`Refusal::NoJoint`], for a corner's joints |
//! | one `Refusal` | wrapped by [`SheetError`], with `Unsupported` for valid input not yet measured and `Defect` for the method's own faults |
//! | a duplicate anchor read from its first entry | [`Refusal::AnchoredTwice`] |
//! | `Refusal::Roots(n)`: a root count other than the pieces' | the panel it is about: [`Refusal::Unrooted`], [`Refusal::RootedTwice`]; and [`Refusal::OtherDevelopment`] for a development of another sheet |
//! | a corner relief with no zone, a relief no wider than 0: nothing cut | [`Refusal::Corner`], [`JointRefusal::ReliefWidth`] |
//! | `JointRefusal::NoDirection`, `NotUnit` read at `develop` | the same, read once by [`Sheet::new`](crate::Sheet::new) |
//!
//! Every refusal is `Copy`.

use core::fmt;

use scx_num::error::ErrorKind;

use crate::outline::OutlineFault;
use crate::sheet::{JointId, PanelId};

/// Why a sheet is not built ([`Sheet::new`](crate::Sheet::new)), laid out or folded.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Refusal {
    /// An anchor, a cut or the call names a panel the sheet does not have.
    NoPanel(PanelId),
    /// A corner names a joint the sheet does not have.
    NoJoint(JointId),
    /// A panel the development cannot lay out, and why.
    Panel {
        /// The panel.
        panel: PanelId,
        /// Why.
        why: PanelRefusal,
    },
    /// A joint the development cannot lay out, and why.
    Joint {
        /// The joint.
        joint: JointId,
        /// Why.
        why: JointRefusal,
    },
    /// More panels or joints than one development takes ([`MAX_PANELS`](crate::MAX_PANELS),
    /// [`MAX_JOINTS`](crate::MAX_JOINTS)): a work limit, never a truncation.
    TooLarge,
    /// The sheet's thickness, K-factor or roll K, and which.
    Rule(RuleRefusal),
    /// The fold's roots place this panel twice: two roots on it, or a second root in a piece
    /// the first already placed.
    RootedTwice(PanelId),
    /// No root reaches this panel's piece: the first such panel.
    Unrooted(PanelId),
    /// The development handed to the fold is not this sheet's: it lays out another number of
    /// panels.
    OtherDevelopment,
    /// The development's call anchors one panel twice.
    AnchoredTwice(PanelId),
    /// A corner relief, by its place in [`Sheet::corners`](crate::Sheet::corners), that is not
    /// cut: one of its bends has no zone, the two run alike, or its size is not above 0.
    Corner(usize),
}

/// Why a panel is not laid out.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PanelRefusal {
    /// A roll whose radius is 0 or less or not finite, or whose neutral surface would be (the
    /// material inward, the sheet thicker than the roll's radius allows).
    RollRadius,
    /// A cone whose rulings make 0 or less, or a quarter turn or more, with its axis.
    ConeHalfAngle,
    /// A cone whose neutral surface would pass its apex inside the panel: a loop's box (or a
    /// curve's) reaches the apex's distance.
    ConeApex,
    /// A cut drawn on a panel the flat has no place for.
    CutUnplaced,
    /// A curve on a cone whose image has no finite bound on its derivatives, so no cubic piece
    /// is proved to follow it. One that needs more pieces than a curve takes is followed, its
    /// bound recorded (04, 11-26), where the pin refused it.
    ConeSpiral,
    /// A cone flattened past a full turn round its apex, so that the flat overlaps itself.
    ConeOverlap,
}

/// Why a joint is not laid out.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum JointRefusal {
    /// An anchor's direction has no length where the layout reads it.
    NoDirection,
    /// An anchor's origin is not finite, or its direction is not a unit vector.
    NotUnit,
    /// A bend or a seam with both anchors on one panel (a rip may part a panel from itself).
    OnePanel,
    /// A bend that turns 0 or less, or more than a half turn, or round a radius below 0 or not
    /// finite.
    BendRange,
    /// A half turn anchored at its virtual sharp, which it has none of.
    HalfTurnSharp,
    /// A bend zone whose ends are not finite, or one of whose edges ends before it starts.
    ZoneEnds,
    /// A bend on the edge of a roll: not laid out yet.
    BendOnRoll,
    /// A rip without two or more points of its edge on each panel and a turn at each.
    RipPoints,
    /// A rip whose points, turns or curves are not finite.
    RipNotFinite,
    /// A rip whose curves on a side are not segments ([`Segment::check`](crate::Segment::check)) or do
    /// not run end to end.
    RipCurve,
    /// A rip that cuts less than 0, or a number that is not finite, from a side.
    RipLap,
    /// An overlap whose gap is 0 or less, or that covers 0 or less, or more than the sheet's
    /// thickness, or a number that is not finite.
    OverlapRange,
    /// An overlap where the sheet runs straight on or turns a half turn (it has no corner for
    /// one panel to cover the other at), or whose turns change sign.
    OverlapTurn,
    /// A full overlap in a plane that would collapse or invert a circular edge.
    OverlapArcRadius,
    /// A rip's edge that leaves its panel's surface where it is cut back.
    RipOffSurface,
    /// A rip's edge that is not on its panel's outline.
    RipOffOutline,
    /// A rip's edge that runs against its panel's outline.
    RipAgainstOutline,
    /// A torn end of the zone that no proved cubic following keeps within its tolerance of the
    /// curve it follows.
    TornEnd,
    /// A zone's end that follows its panels' outlines where an outline runs along its tangent
    /// line at the end, or meets it again before it reaches the sharp.
    OutlineEnd,
    /// A zone's end that follows its panels' outlines where no cubic pieces are proved to follow
    /// an outline's image in the zone within the tolerance.
    OutlineFit,
    /// An anchor with no frame on its panel's surface.
    NoFrame,
    /// A search for where curves cross that reached its limit: how many pairs of pieces it
    /// tests, or how finely it splits them, before a crossing is placed. A work limit.
    CrossingsUnresolved,
    /// A bend relief that cuts nothing: a slot or an obround no wider than 0 (its depth past the
    /// zone is clamped at 0, so the zone itself is still cut).
    ReliefWidth,
}

/// Which of the sheet's rule values is refused.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RuleRefusal {
    /// The thickness: not more than 0, or not finite.
    Thickness,
    /// The bend rule's K-factor: not from 0 to 1.
    KFactor,
    /// The roll's K ([`RollNeutral`](crate::RollNeutral)): not from 0 to 1.
    RollK,
}

/// Valid input that the method does not take yet: not a fault of the sheet.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SheetCause {
    /// A width across a curved panel, which a bend relief beside it runs on past, is not
    /// measured (the pin answered 0.0).
    CurvedAcross(PanelId),
}

/// A result the method built that fails its own check: a fault of the method (or of arithmetic
/// past its range), never of the sheet.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SheetDefect {
    /// A bend's zone whose outline is not one.
    Zone {
        /// The bend.
        joint: JointId,
        /// What is wrong with it.
        fault: OutlineFault,
    },
    /// What a bend takes from a panel, whose outline is not one.
    Trim {
        /// The bend.
        joint: JointId,
        /// The panel.
        panel: PanelId,
        /// What is wrong with it.
        fault: OutlineFault,
    },
    /// A panel cut back by its rips, whose outline is not one.
    Panel {
        /// The panel.
        panel: PanelId,
        /// What is wrong with it.
        fault: OutlineFault,
    },
    /// A corner relief's outline, by the corner's place, that is not one.
    Corner {
        /// The corner's place in [`Sheet::corners`](crate::Sheet::corners).
        corner: usize,
        /// What is wrong with it.
        fault: OutlineFault,
    },
}

/// Why an operation on a sheet gives no answer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SheetError {
    /// The sheet or the call is refused.
    Refused(Refusal),
    /// Valid, and not taken yet.
    Unsupported(SheetCause),
    /// The method failed its own check.
    Defect(SheetDefect),
}

impl SheetError {
    /// What the caller can do about it (01 §5): a [`Refusal::TooLarge`] is a work limit, every
    /// other refusal is the sheet's, and a defect is the method's.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Refused(
                Refusal::TooLarge
                | Refusal::Joint {
                    why: JointRefusal::CrossingsUnresolved,
                    ..
                },
            ) => ErrorKind::Exhausted,
            Self::Refused(_) => ErrorKind::Refused,
            Self::Unsupported(_) => ErrorKind::Unsupported,
            Self::Defect(_) => ErrorKind::Defect,
        }
    }
}

impl From<Refusal> for SheetError {
    fn from(r: Refusal) -> Self {
        Self::Refused(r)
    }
}

impl fmt::Display for PanelRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::RollRadius => {
                "a roll's radius is not above 0 or finite, or its neutral surface would not be"
            }
            Self::ConeHalfAngle => {
                "a cone's rulings make 0 or less, or a quarter turn or more, with its axis"
            }
            Self::ConeApex => "a cone's neutral surface would pass its apex inside the panel",
            Self::CutUnplaced => "a cut is drawn on a panel the flat has no place for",
            Self::ConeSpiral => "a curve on a cone has no finite bound on its derivatives",
            Self::ConeOverlap => "a cone flattened past a full turn overlaps itself",
        })
    }
}

impl fmt::Display for JointRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::NoDirection => "an anchor's direction has no length",
            Self::NotUnit => "an anchor's origin is not finite or its direction is not a unit vector",
            Self::OnePanel => "a bend or a seam has both anchors on one panel",
            Self::BendRange => "a bend turns 0 or less, or more than a half turn, or has a radius below 0 or not finite",
            Self::HalfTurnSharp => "a half turn is anchored at its virtual sharp, which it has none of",
            Self::ZoneEnds => "a bend zone's ends are not finite, or one of its edges ends before it starts",
            Self::BendOnRoll => "a bend on the edge of a roll is not laid out yet",
            Self::RipPoints => "a rip has fewer than two points of its edge on a panel, or no turn at each",
            Self::RipNotFinite => "a rip's points, turns or curves are not finite",
            Self::RipCurve => "a rip's curves on a side are not segments or do not run end to end",
            Self::RipLap => "a rip cuts less than 0, or a number that is not finite, from a side",
            Self::OverlapRange => "an overlap's gap or cover is out of range or not finite",
            Self::OverlapTurn => "an overlap has no corner for one panel to cover the other, or its turns change sign",
            Self::OverlapArcRadius => "a full overlap would collapse or invert a circular edge",
            Self::RipOffSurface => "a rip's edge leaves its panel's surface where it is cut back",
            Self::RipOffOutline => "a rip's edge is not on its panel's outline",
            Self::RipAgainstOutline => "a rip's edge runs against its panel's outline",
            Self::TornEnd => "no proved cubic keeps a torn end of the zone within tolerance of its curve",
            Self::OutlineEnd => "a zone's end cannot follow its panels' outlines",
            Self::OutlineFit => "no cubic pieces are proved to follow an outline within the tolerance",
            Self::NoFrame => "an anchor has no frame on its panel's surface",
            Self::CrossingsUnresolved => "the search for where curves cross reached its work limit",
            Self::ReliefWidth => "a bend relief cuts nothing: it is no wider than 0",
        })
    }
}

impl fmt::Display for RuleRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Thickness => "the thickness is not above 0 or not finite",
            Self::KFactor => "the bend rule's K-factor is not from 0 to 1",
            Self::RollK => "the roll's K is not from 0 to 1",
        })
    }
}

impl fmt::Display for Refusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoPanel(i) => write!(f, "no panel {i}"),
            Self::NoJoint(i) => write!(f, "no joint {i}"),
            Self::Panel { panel, why } => write!(f, "panel {panel}: {why}"),
            Self::Joint { joint, why } => write!(f, "joint {joint}: {why}"),
            Self::TooLarge => write!(f, "past the development's work limit"),
            Self::Rule(why) => write!(f, "rule: {why}"),
            Self::RootedTwice(i) => write!(f, "panel {i} rooted twice"),
            Self::Unrooted(i) => write!(f, "panel {i} has no root"),
            Self::OtherDevelopment => write!(f, "the development is not this sheet's"),
            Self::AnchoredTwice(i) => write!(f, "panel {i} anchored twice"),
            Self::Corner(c) => write!(f, "corner {c}: its relief is not cut"),
        }
    }
}

impl fmt::Display for SheetError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Refused(r) => r.fmt(f),
            Self::Unsupported(SheetCause::CurvedAcross(p)) => {
                write!(f, "panel {p}: width across a curved panel is not measured")
            }
            Self::Defect(SheetDefect::Zone { joint, fault }) => {
                write!(f, "joint {joint}: defect, zone outline {fault}")
            }
            Self::Defect(SheetDefect::Trim {
                joint,
                panel,
                fault,
            }) => write!(f, "joint {joint}: defect, trim of panel {panel} {fault}"),
            Self::Defect(SheetDefect::Panel { panel, fault }) => {
                write!(f, "panel {panel}: defect, ripped outline {fault}")
            }
            Self::Defect(SheetDefect::Corner { corner, fault }) => {
                write!(f, "corner {corner}: defect, relief outline {fault}")
            }
        }
    }
}

impl std::error::Error for Refusal {}
impl std::error::Error for SheetError {}
