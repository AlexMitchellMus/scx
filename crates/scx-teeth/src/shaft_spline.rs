// Derived from solidcore `solidcore/crates/solidcore/src/teeth/shaft_spline.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (none at the pin; its first module-doc paragraph, verbatim): A spline on a
// shaft and in its hub from plain numbers: the checks of the numbers, the pair of outlines the
// tooth modules make of them, the numbers the pair comes to, and a master spline.
// Not upstream: SolidCraft's shaft spline planner, a kernel primitive because it computes
// geometry any client could use (docs/layers.md §1). No recursion. Inputs are hostile: every
// number is checked before it is used.
// Changes: the flat `SplineNumbers` of options is a tagged one: the kind of teeth carries only
// its own numbers ([`SplineForm`]), a hub's diameter belongs to the [`SplineMake`] that makes
// a hub, a master spline's angle to the [`SplineMaster`] that has one, a chamfer's shape to its
// [`Chamfer`], a tip corner to the straight teeth's [`TipCorner`]; so the refusals for a number
// given without what it belongs to (`HubDiameterWithoutHub`, `MasterAngleWithoutMaster`,
// `ChamferShapeWithout`, `ChamferBothShapes`) and for a required number left out (but module and
// major diameter, which a shaft can fix) cannot happen. Every default the pin wrote as an
// `unwrap_or` literal (`:494-514`, `:569`, `:603`, `:639`, `:699-730`, `:921`) is the standard's
// and is written once: [`InvoluteRack::standard`], [`HubFit::standard`],
// [`Serration::DEFAULT_FLANK_ANGLE`]. The dedendum is 0.9 modules, ISO 4156-1's 30 degree
// fillet root rack (the pin took 0.85, which no standard has). The `MOST_MM` cap and the least
// length are gone (a length is above 0 and finite). The planner's string tables of quantities
// and reasons are `match`es on the typed causes ([`PlanError::Teeth`] names the number to
// change). The planner takes the caller's [`Budget`] and [`Stop`] (the tooth proofs run on
// them). The fitted splines of the pin's `fit.rs` and its `flank_tolerance` are the points and
// spline views of TE6, not the plan's; the plan keeps the exact pair. The straight-sided
// teeth's turning play is not in the plan (it needs an aim: [`crate::straight::turning_play`]
// takes one). Angles of a result are radians. The rim's "up to the next hundredth" rounding is
// gone: a hub too thin names the diameter it must exceed. The chamfer's second distance from
// an angle is `size tan(angle)` by `sincosd`.
//! A spline on a shaft and in its hub from plain numbers: the checks of the numbers, the pair
//! of outlines the tooth modules make of them, the numbers the pair comes to, and a master
//! spline. This is the planning half of a shaft spline: it knows numbers and outlines, not a
//! body, a command or a cut.
//!
//! [`plan`] takes [`SplineNumbers`] (lengths in the caller's unit, angles in degrees) and
//! gives a [`SplinePlan`], or refuses with a [`PlanError`] that names the number to change as a
//! [`SplineQuantity`] and says why. A caller that draws the teeth, one that cuts them and one
//! that reports them all ask [`plan`], so they cannot disagree about a value: the plan also
//! holds every angle a caller turns its tools by (the seams, the spaced teeth).

use core::f64::consts::TAU;
use core::fmt;

use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;

use crate::InvoluteRack;
use crate::error::{Proof, Quantity, TeethError, TeethRefusal, lengths, listed};
use crate::hub::{HubFit, hub_for};
use crate::master::{Form, MasterSpline, Placement, Span, master_spline};
use crate::outline::Outline;
use crate::pair::Pair;
use crate::straight::{
    Serration, StraightFit, StraightSpline, TipCorner, hub_for as straight_hub_for,
    serration_hub_for,
};

// ------------------------------------------------------------------------------------------
// The numbers
// ------------------------------------------------------------------------------------------

/// Which new part a shaft spline makes where it is not cut on a part that is there.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SplineMake {
    /// The splined shaft.
    Shaft,
    /// The hub that fits it, of this outside diameter.
    Hub {
        /// The outside diameter of the hub.
        diameter: f64,
    },
    /// Both, the hub of this outside diameter.
    Both {
        /// The outside diameter of the hub.
        hub_diameter: f64,
    },
}

impl SplineMake {
    /// The hub's outside diameter, where a hub is made.
    #[must_use]
    pub const fn hub_diameter(&self) -> Option<f64> {
        match *self {
            Self::Shaft => None,
            Self::Hub { diameter }
            | Self::Both {
                hub_diameter: diameter,
            } => Some(diameter),
        }
    }
}

/// The master spline: one tooth made different so that the hub goes on one way only. The angle
/// is where the middle of it sits, in degrees counter-clockwise from the x axis, from -360 to
/// 360.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SplineMaster {
    /// Every tooth alike.
    None,
    /// A tooth left out of the shaft, its space in the hub left uncut.
    ToothOut {
        /// Where the middle of the master spline sits, in degrees.
        angle: f64,
    },
    /// A space of the shaft left uncut (a wide tooth), a tooth left out of the hub.
    WideTooth {
        /// Where the middle of the master spline sits, in degrees.
        angle: f64,
    },
}

/// How a chamfer's second distance is given.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ChamferShape {
    /// As far across the end as along the round face: 45 degrees.
    Equal,
    /// This far across the end.
    Across(f64),
    /// At this angle to the round face, in degrees, between 0 and 90.
    Angle(f64),
}

/// A chamfer on the ends of a spline: `size` along the round face, of a shape.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Chamfer {
    /// How far it runs along the round face; 0 is no chamfer.
    pub size: f64,
    /// How far it runs across the end.
    pub shape: ChamferShape,
}

/// The numbers of an involute spline. A number left out (`None`) is the standard's: see
/// [`InvoluteRack::standard`] and [`HubFit::standard`]. Angles are degrees; the profile shift,
/// addendum, dedendum, root fillet and hub addendum are in modules.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct InvoluteNumbers {
    /// The module, the pitch diameter divided by the count of teeth. `None` on a shaft that is
    /// there: [`fit_to_shaft_within`] fixes it.
    pub module: Option<f64>,
    /// The pressure angle.
    pub pressure_angle: Option<f64>,
    /// The height of the shaft's teeth above the pitch circle.
    pub addendum: Option<f64>,
    /// The depth of the shaft's spaces below the pitch circle.
    pub dedendum: Option<f64>,
    /// The radius of the cutting tool's tip.
    pub root_fillet: Option<f64>,
    /// The profile shift.
    pub profile_shift: Option<f64>,
    /// What is taken off each tooth's thickness on the pitch circle.
    pub thinning: Option<f64>,
    /// The height of the hub's teeth inside the pitch circle.
    pub hub_addendum: Option<f64>,
    /// The radius of the round at the roots of the hub's teeth.
    pub hub_root_round: Option<f64>,
    /// The least gap between the hub's tips and the start of the shaft's root fillet.
    pub form_clearance: Option<f64>,
    /// The play between the flanks, both sides together, as an arc on the pitch circle.
    pub side_clearance: f64,
    /// The gap between the shaft's tips and the hub's roots.
    pub tip_clearance: f64,
}

/// The numbers of a straight-sided spline.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StraightNumbers {
    /// The diameter over the shaft's tips. `None` on a shaft that is there:
    /// [`fit_to_shaft_within`] fixes it.
    pub major_diameter: Option<f64>,
    /// The diameter at the bottoms of the shaft's spaces.
    pub minor_diameter: f64,
    /// The width of a tooth.
    pub tooth_width: f64,
    /// The round where a flank meets the minor circle (0 for sharp).
    pub root_round: f64,
    /// The finish of the tip corners.
    pub tip: TipCorner,
    /// How the hub fits.
    pub fit: StraightFit,
}

/// The numbers of a serration.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SerrationNumbers {
    /// The diameter over the shaft's tips. `None` on a shaft that is there:
    /// [`fit_to_shaft_within`] fixes it.
    pub major_diameter: Option<f64>,
    /// The diameter at the bottoms of the shaft's spaces.
    pub minor_diameter: f64,
    /// The angle between the two flanks of a tooth, in degrees; `None` is
    /// [`Serration::DEFAULT_FLANK_ANGLE`].
    pub flank_angle: Option<f64>,
    /// The round where a flank meets the minor circle (0 for sharp).
    pub root_round: f64,
    /// The finish of the tip corners.
    pub tip: TipCorner,
    /// How the hub fits.
    pub fit: StraightFit,
}

/// The kind of teeth of a shaft spline, with the numbers that kind has.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SplineForm {
    /// Involute flanks, as a gear's.
    Involute(InvoluteNumbers),
    /// Straight-sided teeth of one width.
    Straight(StraightNumbers),
    /// Serrations: straight flanks at an angle to each other.
    Serration(SerrationNumbers),
}

/// A shaft spline's numbers as plain values: lengths in the caller's unit, angles in degrees.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SplineNumbers {
    /// The kind of teeth and its numbers.
    pub form: SplineForm,
    /// The count of teeth.
    pub teeth: u32,
    /// How far the teeth run along the axis. Above 0.
    pub length: f64,
    /// Which new part is made.
    pub make: SplineMake,
    /// The master spline.
    pub master: SplineMaster,
    /// The diameter of the cutter that ends the tooth spaces of a shaft, where one does.
    pub cutter_diameter: Option<f64>,
    /// The chamfer on the ends of the teeth of a shaft that is there (down the shaft and in
    /// from the major diameter).
    pub end_chamfer: Option<Chamfer>,
    /// The chamfer where the teeth run out of a bore that is there (into the bore and out from
    /// the tops of the hub's teeth).
    pub entry_chamfer: Option<Chamfer>,
}

// ------------------------------------------------------------------------------------------
// What the plan holds
// ------------------------------------------------------------------------------------------

/// A chamfer as the numbers make it.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct ChamferSize {
    /// How far it runs along the round face.
    pub axial: f64,
    /// How far it runs across the end.
    pub radial: f64,
}

/// A tooth of the shaft with a space of its own after it.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct SpacedTooth {
    /// Its number, counted counter-clockwise from tooth 0.
    pub tooth: u32,
    /// The angle of its middle, in radians counter-clockwise from the x axis.
    pub angle: f64,
}

/// Where the master spline is, as placed.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MasterPlaced {
    /// The tooth and the turn it asked ([`crate::master::placement`]).
    pub placement: Placement,
    /// The angle of the middle of the master spline after the turn, in radians.
    pub middle: f64,
    /// The arc of the shaft that replaces a period, after the turn.
    pub shaft_arc: Span,
    /// The arc of the hub that replaces a period, in the hub's own coordinates, after the
    /// turn.
    pub hub_arc: Span,
}

/// The numbers a shaft spline comes to. Diameters and gaps in the caller's length unit, angles
/// in radians.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct SplineMade {
    /// The count of teeth.
    pub teeth: u32,
    /// Involute: the module.
    pub module: Option<f64>,
    /// The diameter over the shaft's tips.
    pub shaft_major_diameter: f64,
    /// The diameter at the bottoms of the shaft's spaces.
    pub shaft_minor_diameter: f64,
    /// The diameter at the bottoms of the hub's spaces.
    pub hub_major_diameter: f64,
    /// The diameter over the tips of the hub's teeth.
    pub hub_minor_diameter: f64,
    /// Involute: the pitch diameter.
    pub pitch_diameter: Option<f64>,
    /// Involute: the base diameter.
    pub base_diameter: Option<f64>,
    /// Involute: the diameter where the shaft's flanks start.
    pub form_diameter: Option<f64>,
    /// Involute: whether the cutting tool undercuts the shaft's teeth.
    pub undercut: Option<bool>,
    /// Serration: the diameter the flanks would meet at; none where that is beyond the
    /// doubles.
    pub sharp_tip_diameter: Option<f64>,
    /// The play on each side.
    pub side_clearance_each: f64,
    /// The gap at the tips of the shaft's teeth.
    pub tip_gap: f64,
    /// The gap at the roots of the shaft's teeth.
    pub root_gap: f64,
    /// Involute: the gap at the start of the shaft's root fillet.
    pub form_gap: Option<f64>,
    /// Involute: how far the hub turns on the shaft before the flanks touch, in radians. For
    /// straight-sided teeth ask [`crate::straight::turning_play`], which takes an aim.
    pub turning_play: Option<f64>,
    /// In how many positions the hub goes on: the count of teeth, or 1 with a master spline.
    pub positions: u32,
    /// With a master spline: the tooth left out, or the tooth before the space left uncut,
    /// counted counter-clockwise from the tooth on angle 0.
    pub master_tooth: Option<u32>,
    /// With a master spline: how far the whole spline was turned to put it at its angle, in
    /// radians.
    pub master_turn: Option<f64>,
}

/// What the numbers make, before any body is touched.
#[derive(Clone, Debug)]
pub struct SplinePlan {
    /// The shaft's exact outline, every tooth alike: the master spline, where there is one,
    /// is not in it (it is in [`SplinePlan::pair`] and [`SplinePlan::master`]).
    pub shaft: Outline,
    /// The hub's exact opening, every space alike, as the shaft's.
    pub hub: Outline,
    /// The shaft (first) and its hub (second) with the master spline cut in and the whole
    /// spline turned. Where no hub is made it is still the pair the numbers describe.
    pub pair: Pair,
    /// The numbers the spline comes to.
    pub made: SplineMade,
    /// The master spline as placed.
    pub master: Option<MasterPlaced>,
    /// The angle from one tooth to the next of the teeth as counted, in radians: a full turn
    /// over the count of teeth. Not the outline's own pitch angle, which is a full turn once
    /// a master spline is cut in.
    pub tooth_pitch: f64,
    /// The angle of the middle of a tooth that stands, in radians counter-clockwise from the
    /// x axis: tooth 0, or with a master spline the tooth opposite it.
    pub tooth_at: f64,
    /// With a master spline: the arc that stands in the hub's outline for what was changed,
    /// turned by the hub's start so that it lies over the shaft.
    pub hub_arc_on_shaft: Option<Span>,
    /// The chamfer on the ends of a shaft's teeth as made; none for no chamfer.
    pub end_chamfer: Option<ChamferSize>,
    /// The chamfer at the entry of a hub's bore as made; none for no chamfer.
    pub entry_chamfer: Option<ChamferSize>,
    /// An angle about the axis, in radians, that lies in a tooth space of the shaft: where a
    /// tool turned once about the axis has its seam, so that the seam is cut away with the
    /// space.
    pub shaft_seam: f64,
    /// An angle about the axis, in radians, that lies in a tooth space of the hub (over a
    /// tooth of the shaft), for the seam of a tool turned once about the axis.
    pub hub_seam: f64,
    /// Each tooth of the shaft with a space of its own after it, in order: every tooth but the
    /// one a master spline left out or made wide.
    pub spaced_teeth: Vec<SpacedTooth>,
}

// ------------------------------------------------------------------------------------------
// Refusals
// ------------------------------------------------------------------------------------------

/// A number of a spline, as the caller names it.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum SplineQuantity {
    /// The count of teeth.
    Teeth,
    /// The splined length.
    Length,
    /// The module.
    Module,
    /// The pressure angle.
    PressureAngle,
    /// The addendum.
    Addendum,
    /// The dedendum.
    Dedendum,
    /// The profile shift.
    ProfileShift,
    /// The radius of the cutting tool's tip.
    RootFillet,
    /// The thinning.
    Thinning,
    /// The side clearance.
    SideClearance,
    /// The hub's addendum.
    HubAddendum,
    /// The tip clearance.
    TipClearance,
    /// The form clearance.
    FormClearance,
    /// The round at the roots of the hub's teeth.
    HubRootRound,
    /// The round on the tips of the hub's teeth.
    HubTipRound,
    /// The major diameter.
    MajorDiameter,
    /// The minor diameter.
    MinorDiameter,
    /// The width of a straight-sided tooth.
    ToothWidth,
    /// The angle between a serration's flanks.
    FlankAngle,
    /// The round where a flank meets the minor circle.
    RootRound,
    /// The size of a chamfered or rounded tip corner.
    TipSize,
    /// The gap at the major circle.
    MajorClearance,
    /// The gap at the minor circle.
    MinorClearance,
    /// The outside diameter of a new hub.
    HubDiameter,
    /// Where the middle of the master spline sits.
    MasterAngle,
    /// The diameter of the cutter that ends the tooth spaces.
    CutterDiameter,
    /// The chamfer on the ends of a shaft's teeth.
    EndChamfer,
    /// The second distance of that chamfer.
    EndChamferDistance2,
    /// The angle of that chamfer.
    EndChamferAngle,
    /// The chamfer at a bore's entry.
    EntryChamfer,
    /// The second distance of that chamfer.
    EntryChamferDistance2,
    /// The angle of that chamfer.
    EntryChamferAngle,
}

impl SplineQuantity {
    /// The quantity in words.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Teeth => "the count of teeth",
            Self::Length => "the splined length",
            Self::Module => "the module",
            Self::PressureAngle => "the pressure angle",
            Self::Addendum => "the addendum",
            Self::Dedendum => "the dedendum",
            Self::ProfileShift => "the profile shift",
            Self::RootFillet => "the root fillet radius",
            Self::Thinning => "the thinning",
            Self::SideClearance => "the side clearance",
            Self::HubAddendum => "the hub's addendum",
            Self::TipClearance => "the tip clearance",
            Self::FormClearance => "the form clearance",
            Self::HubRootRound => "the round at the roots of the hub's teeth",
            Self::HubTipRound => "the round on the tips of the hub's teeth",
            Self::MajorDiameter => "the major diameter",
            Self::MinorDiameter => "the minor diameter",
            Self::ToothWidth => "the tooth width",
            Self::FlankAngle => "the flank angle",
            Self::RootRound => "the root round",
            Self::TipSize => "the tip corner size",
            Self::MajorClearance => "the major clearance",
            Self::MinorClearance => "the minor clearance",
            Self::HubDiameter => "the hub diameter",
            Self::MasterAngle => "the master angle",
            Self::CutterDiameter => "the cutter diameter",
            Self::EndChamfer => "the end chamfer",
            Self::EndChamferDistance2 => "the end chamfer's second distance",
            Self::EndChamferAngle => "the end chamfer angle",
            Self::EntryChamfer => "the entry chamfer",
            Self::EntryChamferDistance2 => "the entry chamfer's second distance",
            Self::EntryChamferAngle => "the entry chamfer angle",
        }
    }
}

/// Why a spline's numbers make nothing, where the planner itself refuses.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum PlanRefusal {
    /// A size left out that nothing fixed: the module or the major diameter of a spline whose
    /// shaft is not there to give it ([`fit_to_shaft_within`]).
    Required {
        /// The number left out.
        quantity: SplineQuantity,
    },
    /// A number that is not finite or is out of its range: `value` is not above `above` (or,
    /// for an angle or a distance, outside what the quantity allows).
    Number {
        /// The number.
        quantity: SplineQuantity,
        /// Its value.
        value: f64,
    },
    /// A hub's outside diameter that leaves no rim: it must exceed `above`.
    NoRim {
        /// The diameter it must exceed.
        above: f64,
    },
    /// The cutter is too small to reach past the depth it cuts: its diameter must exceed
    /// `above`.
    CutterTooSmall {
        /// The diameter it must exceed.
        above: f64,
    },
    /// No joint of the shaft's pieces lies on the circle a master spline of a tooth left out
    /// needs.
    MasterToothOut,
    /// No joint lies on the circle a master spline of a wide tooth needs.
    MasterWideTooth,
}

/// Why a shaft spline could not be planned.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum PlanError {
    /// The planner refuses a number.
    Refused(PlanRefusal),
    /// The tooth modules refused or could not finish: `change` is the number of the spline to
    /// change, where one is to blame.
    Teeth {
        /// The number to change.
        change: Option<SplineQuantity>,
        /// The cause, as the tooth modules give it.
        cause: TeethError,
    },
}

impl PlanError {
    /// The kind of failure.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Refused(_) => ErrorKind::Refused,
            Self::Teeth { cause, .. } => cause.kind(),
        }
    }

    /// The number to change, where one is to blame.
    #[must_use]
    pub const fn change(&self) -> Option<SplineQuantity> {
        match self {
            Self::Refused(
                PlanRefusal::Required { quantity } | PlanRefusal::Number { quantity, .. },
            ) => Some(*quantity),
            Self::Refused(PlanRefusal::NoRim { .. }) => Some(SplineQuantity::HubDiameter),
            Self::Refused(PlanRefusal::CutterTooSmall { .. }) => {
                Some(SplineQuantity::CutterDiameter)
            }
            Self::Refused(PlanRefusal::MasterToothOut | PlanRefusal::MasterWideTooth) => {
                Some(SplineQuantity::Teeth)
            }
            Self::Teeth { change, .. } => *change,
        }
    }
}

impl From<PlanRefusal> for PlanError {
    fn from(r: PlanRefusal) -> Self {
        Self::Refused(r)
    }
}

impl fmt::Display for PlanError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Refused(PlanRefusal::Required { quantity }) => {
                write!(f, "{} is required here", quantity.name())
            }
            Self::Refused(PlanRefusal::Number { quantity, value }) => {
                write!(f, "{} {value} is not allowed", quantity.name())
            }
            Self::Refused(PlanRefusal::NoRim { above }) => {
                write!(f, "the hub's diameter must exceed {above} to leave a rim")
            }
            Self::Refused(PlanRefusal::CutterTooSmall { above }) => {
                write!(f, "the cutter's diameter must exceed {above}")
            }
            Self::Refused(PlanRefusal::MasterToothOut) => {
                f.write_str("no master spline of a tooth left out fits these teeth")
            }
            Self::Refused(PlanRefusal::MasterWideTooth) => {
                f.write_str("no master spline of a wide tooth fits these teeth")
            }
            Self::Teeth { cause, .. } => cause.fmt(f),
        }
    }
}

impl std::error::Error for PlanError {}

/// Where in the planning a tooth module refused, which decides which number of the spline its
/// cause names.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Stage {
    InvoluteShaft,
    InvoluteHub,
    StraightShaft,
    SerrationShaft,
    StraightHub,
}

/// The number of the spline a tooth module's cause names.
fn blame(stage: Stage, cause: &TeethError) -> Option<SplineQuantity> {
    use SplineQuantity as S;
    let shaft = |c: &TeethError| match stage {
        Stage::InvoluteShaft | Stage::InvoluteHub => involute_shaft_blame(c),
        _ => straight_shaft_blame(c, stage == Stage::SerrationShaft),
    };
    match (stage, cause) {
        (_, TeethError::TooMany(_)) => Some(S::Teeth),
        (Stage::InvoluteHub, TeethError::Refused(r)) => match r {
            TeethRefusal::OutOfRange { what, .. } => match what {
                Quantity::SideClearance | Quantity::SpaceWidth => Some(S::SideClearance),
                Quantity::HubAddendum | Quantity::MinorRadius => Some(S::HubAddendum),
                Quantity::TipClearance | Quantity::MajorRadius => Some(S::TipClearance),
                Quantity::FormClearance => Some(S::FormClearance),
                Quantity::FilletRadius => Some(S::HubRootRound),
                _ => shaft(cause),
            },
            TeethRefusal::HubReachesFillet | TeethRefusal::TipsBelowBase => Some(S::HubAddendum),
            TeethRefusal::HubRoundsReachTips
            | TeethRefusal::RootsInsideRound
            | TeethRefusal::RootRoundsOverlap => Some(S::HubRootRound),
            TeethRefusal::SpacesAsWideAsPitch | TeethRefusal::SpacesMeetAtTips => {
                Some(S::SideClearance)
            }
            _ => shaft(cause),
        },
        (Stage::StraightHub, TeethError::Refused(r)) => match r {
            TeethRefusal::OutOfRange { what, .. } => match what {
                Quantity::SideClearance | Quantity::SpaceWidth => Some(S::SideClearance),
                Quantity::MajorClearance => Some(S::MajorClearance),
                Quantity::MinorClearance => Some(S::MinorClearance),
                Quantity::FilletRadius => Some(S::HubRootRound),
                Quantity::TipRound => Some(S::HubTipRound),
                _ => shaft(cause),
            },
            TeethRefusal::MinorClearanceTooLarge => Some(S::MinorClearance),
            TeethRefusal::HubRootRoundsTooClose | TeethRefusal::OuterRoundTooLarge => {
                Some(S::HubRootRound)
            }
            TeethRefusal::HubTipsTooClose | TeethRefusal::PointedBelowTip => Some(S::HubTipRound),
            TeethRefusal::TeethMeetAtRoot
            | TeethRefusal::FlankMissesCircles
            | TeethRefusal::TurnsFreely
            | TeethRefusal::PartsOverlap => Some(S::SideClearance),
            _ => shaft(cause),
        },
        _ => shaft(cause),
    }
}

fn involute_shaft_blame(cause: &TeethError) -> Option<SplineQuantity> {
    use SplineQuantity as S;
    match cause {
        TeethError::Refused(TeethRefusal::OutOfRange { what, .. }) => match what {
            Quantity::Module => Some(S::Module),
            Quantity::Teeth => Some(S::Teeth),
            Quantity::PressureAngle => Some(S::PressureAngle),
            Quantity::Addendum => Some(S::Addendum),
            Quantity::Dedendum => Some(S::Dedendum),
            Quantity::Shift => Some(S::ProfileShift),
            Quantity::TipRound => Some(S::RootFillet),
            Quantity::Thinning => Some(S::Thinning),
            _ => None,
        },
        TeethError::Refused(r) => match r {
            TeethRefusal::PointedBelowTip | TeethRefusal::NoFlankLeft => Some(S::Addendum),
            TeethRefusal::TipRoundsOverlap
            | TeethRefusal::RootAboveTipRound
            | TeethRefusal::FilletsCross
            | TeethRefusal::NoJoin => Some(S::RootFillet),
            TeethRefusal::CutThrough => Some(S::ProfileShift),
            TeethRefusal::RootInsideAxis => Some(S::Dedendum),
            TeethRefusal::ToothThickness => Some(S::Thinning),
            _ => None,
        },
        TeethError::NotProved(Proof::Join | Proof::FilletSeparation) => Some(S::RootFillet),
        _ => None,
    }
}

fn straight_shaft_blame(cause: &TeethError, serration: bool) -> Option<SplineQuantity> {
    use SplineQuantity as S;
    let flank = if serration {
        S::FlankAngle
    } else {
        S::ToothWidth
    };
    match cause {
        TeethError::Refused(TeethRefusal::OutOfRange { what, .. }) => match what {
            Quantity::Teeth => Some(S::Teeth),
            Quantity::MajorDiameter => Some(S::MajorDiameter),
            Quantity::MinorDiameter => Some(S::MinorDiameter),
            Quantity::ToothWidth => Some(S::ToothWidth),
            Quantity::FlankAngle => Some(S::FlankAngle),
            Quantity::FilletRadius => Some(S::RootRound),
            Quantity::ChamferSize | Quantity::TipRound => Some(S::TipSize),
            _ => None,
        },
        TeethError::Refused(r) => match r {
            TeethRefusal::FlankMissesCircles | TeethRefusal::TeethMeetAtRoot => Some(flank),
            TeethRefusal::ChamferTooLarge
            | TeethRefusal::OuterRoundTooLarge
            | TeethRefusal::PointedBelowTip => Some(S::TipSize),
            TeethRefusal::MinorNotBelowMajor => Some(S::MinorDiameter),
            _ => None,
        },
        _ => None,
    }
}

/// A tooth module's failure as the plan's, naming the number to change.
fn teeth(stage: Stage, cause: TeethError) -> PlanError {
    PlanError::Teeth {
        change: blame(stage, &cause),
        cause,
    }
}

fn at(stage: Stage) -> impl Fn(TeethError) -> PlanError {
    move |cause| teeth(stage, cause)
}

fn bad(quantity: SplineQuantity, value: f64) -> PlanError {
    PlanRefusal::Number { quantity, value }.into()
}

// ------------------------------------------------------------------------------------------
// Sizes, fits to a shaft, margins
// ------------------------------------------------------------------------------------------

/// The module that puts the tips of involute teeth on the circle of radius `radius`: the tips
/// lie at half the module times the teeth, and the addendum and the profile shift in modules,
/// so the module is `2 radius / (teeth + 2 (addendum + profile_shift))`. None where that divisor
/// or the module is not a positive finite number.
#[must_use]
pub fn module_for_major_radius(
    teeth: u32,
    addendum: f64,
    profile_shift: f64,
    radius: f64,
) -> Option<f64> {
    let across = f64::from(teeth) + 2.0 * (addendum + profile_shift);
    if across.is_finite() && across > 0.0 {
        let module = 2.0 * radius / across;
        if module.is_finite() && module > 0.0 {
            return Some(module);
        }
    }
    None
}

/// The rack the involute numbers describe for `module`: the standard's, with every number the
/// caller gave.
fn rack_of(i: &InvoluteNumbers, module: f64, teeth: u32) -> InvoluteRack {
    let mut rack = InvoluteRack::standard(module, teeth);
    if let Some(a) = i.pressure_angle {
        rack.pressure_angle = a.to_radians();
    }
    rack.addendum = i.addendum.unwrap_or(rack.addendum);
    rack.dedendum = i.dedendum.unwrap_or(rack.dedendum);
    rack.shift = i.profile_shift.unwrap_or(rack.shift);
    rack.tip_round = i.root_fillet.unwrap_or(rack.tip_round);
    rack.thinning = i.thinning.unwrap_or(rack.thinning);
    rack
}

/// How far a radius of the spline may be from the radius of the shaft or bore it is cut on and
/// still be taken as the same: this share of the radius.
pub const SAME_SIZE_SHARE: f64 = 1e-3;
/// The least that [`same_size`] is, in the caller's length unit.
pub const LEAST_SAME_SIZE: f64 = 1e-3;

/// How far a radius of the spline may be from the radius `radius` of the shaft or bore it is
/// cut on and still be taken as the same: a thousandth of the radius, and a thousandth of a
/// length unit at least.
#[must_use]
pub fn same_size(radius: f64) -> f64 {
    (SAME_SIZE_SHARE * radius).max(LEAST_SAME_SIZE)
}

/// The major radius the numbers ask for, where they give the size: for involute teeth half the
/// module times the teeth, and the addendum and the profile shift in modules; for
/// straight-sided teeth and serrations half the major diameter. `None` where the size is left
/// out (the shaft's own, [`fit_to_shaft_within`]).
#[must_use]
pub fn asked_major_radius(n: &SplineNumbers) -> Option<f64> {
    match &n.form {
        SplineForm::Involute(i) => {
            let rack = rack_of(i, i.module?, n.teeth);
            Some(rack.module * (f64::from(n.teeth) / 2.0 + rack.addendum + rack.shift))
        }
        SplineForm::Straight(s) => s.major_diameter.map(|d| d / 2.0),
        SplineForm::Serration(s) => s.major_diameter.map(|d| d / 2.0),
    }
}

/// The numbers of a spline cut on a shaft that is there, whose radius is `radius`: the size
/// left out is the shaft's own (for involute teeth the module that puts the tips on the
/// shaft's surface, for straight-sided teeth and serrations the major diameter), and a size
/// given that is within [`same_size`] of the shaft's own is the shaft's own too. A module
/// given to a few places means the shaft as it is, and the spline is then made to the shaft
/// exactly, with nothing left between the tops of its teeth and the shaft's surface. Any other
/// size given stays: the numbers then win over the shaft. The numbers given are left as they
/// are; the fitted ones are returned, alike but for the size.
#[must_use]
pub fn fit_to_shaft_within(n: &SplineNumbers, radius: f64) -> SplineNumbers {
    let same =
        asked_major_radius(n).is_some_and(|major| (major - radius).abs() <= same_size(radius));
    let mut fitted = *n;
    match &mut fitted.form {
        SplineForm::Involute(i) => {
            if same {
                i.module = None;
            }
            if i.module.is_none() {
                let rack = rack_of(i, 1.0, n.teeth);
                i.module = module_for_major_radius(n.teeth, rack.addendum, rack.shift, radius);
            }
        }
        SplineForm::Straight(StraightNumbers { major_diameter, .. })
        | SplineForm::Serration(SerrationNumbers { major_diameter, .. }) => {
            if same || major_diameter.is_none() {
                *major_diameter = Some(2.0 * radius);
            }
        }
    }
    fitted
}

/// The share of the teeth's depth that the tools which cut a spline reach past the faces they
/// would otherwise only touch.
pub const TOOL_MARGIN_SHARE: f64 = 0.1;
/// The least that [`tool_margin`] is, in the caller's length unit.
pub const LEAST_TOOL_MARGIN: f64 = 1e-3;

/// How far the tools that cut a spline reach past the faces they would otherwise only touch,
/// for teeth `depth` deep.
#[must_use]
pub fn tool_margin(depth: f64) -> f64 {
    (TOOL_MARGIN_SHARE * depth.max(0.0)).max(LEAST_TOOL_MARGIN)
}

/// The radius of the cutter of diameter `diameter` that ends the tooth spaces of a shaft, or
/// why there is none. The cutter's section (the tooth space from `root` out to `out_to`) must
/// lie on one side of the cutter's axis with `margin` to spare, so the radius must reach past
/// the depth it cuts.
///
/// # Errors
/// [`PlanRefusal::Number`] for a diameter that is not finite; [`PlanRefusal::CutterTooSmall`]
/// for one that does not reach past the depth.
pub fn cutter_radius(
    diameter: f64,
    root: f64,
    out_to: f64,
    margin: f64,
) -> Result<f64, PlanRefusal> {
    if !diameter.is_finite() {
        return Err(PlanRefusal::Number {
            quantity: SplineQuantity::CutterDiameter,
            value: diameter,
        });
    }
    let least = out_to - root + margin;
    if diameter / 2.0 > least {
        Ok(diameter / 2.0)
    } else {
        Err(PlanRefusal::CutterTooSmall { above: 2.0 * least })
    }
}

// ------------------------------------------------------------------------------------------
// The plan
// ------------------------------------------------------------------------------------------

/// What the numbers make before the master spline: the pair, the numbers so far, and the
/// shaft's root and tip radii.
struct Built {
    shaft: Outline,
    hub: Outline,
    pair: Pair,
    made: SplineMade,
    root: f64,
    top: f64,
}

/// A report with the numbers every kind has, the rest left empty.
fn made_of(teeth: u32) -> SplineMade {
    SplineMade {
        teeth,
        positions: teeth,
        ..SplineMade::default()
    }
}

/// An involute shaft and its hub: the pair of exact outlines, and the numbers.
fn involute_pair(
    teeth: u32,
    i: &InvoluteNumbers,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Built, PlanError> {
    let module = i.module.ok_or(PlanRefusal::Required {
        quantity: SplineQuantity::Module,
    })?;
    let cut = rack_of(i, module, teeth)
        .cut(budget, stop)
        .map_err(at(Stage::InvoluteShaft))?;
    let mut fit = HubFit::standard(i.side_clearance, i.tip_clearance);
    fit.hub_addendum = i.hub_addendum.unwrap_or(fit.hub_addendum);
    fit.hub_fillet_radius = i.hub_root_round.unwrap_or(fit.hub_fillet_radius);
    fit.form_clearance = i.form_clearance.unwrap_or(fit.form_clearance);
    let hub = hub_for(&cut, &fit).map_err(at(Stage::InvoluteHub))?;
    let shaft_outline = cut.outline().map_err(at(Stage::InvoluteShaft))?;
    let hub_outline = hub
        .form()
        .and_then(|f| f.outline())
        .map_err(at(Stage::InvoluteHub))?;
    let pair = Pair::shaft_and_hub(&shaft_outline, &hub_outline);
    let (r, ra, rf) = (cut.pitch_radius(), cut.tip_radius(), cut.root_radius());
    let mut made = made_of(teeth);
    made.module = Some(module);
    made.shaft_major_diameter = 2.0 * ra;
    made.shaft_minor_diameter = 2.0 * rf;
    made.hub_major_diameter = 2.0 * hub.major_radius;
    made.hub_minor_diameter = 2.0 * hub.minor_radius;
    made.pitch_diameter = Some(2.0 * r);
    made.base_diameter = Some(2.0 * cut.base_radius());
    made.form_diameter = Some(2.0 * cut.form_radius());
    made.undercut = Some(cut.is_undercut());
    made.side_clearance_each = fit.side_clearance / 2.0;
    made.tip_gap = hub.major_radius - ra;
    made.root_gap = hub.minor_radius - rf;
    made.form_gap = Some(hub.minor_radius - cut.form_radius());
    // Involute flanks moved apart along the pitch circle: the hub turns by that arc before they
    // touch.
    made.turning_play = Some(fit.side_clearance / (2.0 * r));
    Ok(Built {
        shaft: shaft_outline,
        hub: hub_outline,
        pair,
        made,
        root: rf,
        top: ra,
    })
}

/// The major diameter a straight-sided or serrated spline needs.
fn major_of(d: Option<f64>) -> Result<f64, PlanError> {
    d.ok_or_else(|| {
        PlanRefusal::Required {
            quantity: SplineQuantity::MajorDiameter,
        }
        .into()
    })
}

/// The numbers a straight-sided or serrated shaft and its hub come to.
fn straight_made(
    teeth: u32,
    major: f64,
    minor: f64,
    hub: (f64, f64),
    fit: &StraightFit,
) -> SplineMade {
    let mut made = made_of(teeth);
    made.shaft_major_diameter = major;
    made.shaft_minor_diameter = minor;
    made.hub_major_diameter = hub.0;
    made.hub_minor_diameter = hub.1;
    made.side_clearance_each = fit.side_clearance;
    made.tip_gap = (hub.0 - major) / 2.0;
    made.root_gap = (hub.1 - minor) / 2.0;
    made
}

/// A straight-sided shaft and its hub, all exact lines and arcs, and the numbers.
fn straight_pair(teeth: u32, s: &StraightNumbers) -> Result<Built, PlanError> {
    let major = major_of(s.major_diameter)?;
    let shaft = StraightSpline {
        teeth,
        major_diameter: major,
        minor_diameter: s.minor_diameter,
        tooth_width: s.tooth_width,
        root_round: s.root_round,
        tip: s.tip,
    };
    let shaft_outline = shaft.outline().map_err(at(Stage::StraightShaft))?;
    let hub = straight_hub_for(&shaft, &s.fit).map_err(at(Stage::StraightHub))?;
    let hub_outline = hub.outline().map_err(at(Stage::StraightHub))?;
    let made = straight_made(
        teeth,
        major,
        s.minor_diameter,
        (hub.major_diameter, hub.minor_diameter),
        &s.fit,
    );
    Ok(Built {
        pair: Pair::shaft_and_hub(&shaft_outline, &hub_outline),
        shaft: shaft_outline,
        hub: hub_outline,
        made,
        root: s.minor_diameter / 2.0,
        top: major / 2.0,
    })
}

/// A serrated shaft and its hub, and the numbers.
fn serration_pair(teeth: u32, s: &SerrationNumbers) -> Result<Built, PlanError> {
    let major = major_of(s.major_diameter)?;
    let shaft = Serration {
        teeth,
        major_diameter: major,
        minor_diameter: s.minor_diameter,
        flank_angle: s.flank_angle.unwrap_or(Serration::DEFAULT_FLANK_ANGLE),
        tip: s.tip,
        root_round: s.root_round,
    };
    let shaft_outline = shaft.outline().map_err(at(Stage::SerrationShaft))?;
    let hub = serration_hub_for(&shaft, &s.fit).map_err(at(Stage::StraightHub))?;
    let hub_outline = hub.outline().map_err(at(Stage::StraightHub))?;
    let diameters = (
        hub.major_diameter().map_err(at(Stage::StraightHub))?,
        hub.minor_diameter().map_err(at(Stage::StraightHub))?,
    );
    let mut made = straight_made(teeth, major, s.minor_diameter, diameters, &s.fit);
    made.sharp_tip_diameter = shaft.sharp_tip_radius().ok().map(|r| 2.0 * r);
    Ok(Built {
        pair: Pair::shaft_and_hub(&shaft_outline, &hub_outline),
        shaft: shaft_outline,
        hub: hub_outline,
        made,
        root: s.minor_diameter / 2.0,
        top: major / 2.0,
    })
}

/// The chamfer that `c` makes: `size` along the round face, and across the end as the shape
/// says. None for no chamfer (a size of 0).
fn chamfer_size(
    c: Option<Chamfer>,
    size: SplineQuantity,
    distance2: SplineQuantity,
    angle: SplineQuantity,
) -> Result<Option<ChamferSize>, PlanError> {
    let Some(Chamfer { size: axial, shape }) = c else {
        return Ok(None);
    };
    if !(axial.is_finite() && axial >= 0.0) {
        return Err(bad(size, axial));
    }
    let radial = match shape {
        ChamferShape::Equal => axial,
        ChamferShape::Across(across) => {
            if !(across.is_finite() && across > 0.0) {
                return Err(bad(distance2, across));
            }
            across
        }
        ChamferShape::Angle(degrees) => {
            if !(degrees.is_finite() && degrees > 0.0 && degrees < 90.0) {
                return Err(bad(angle, degrees));
            }
            let (sin, cos) = fmath::sincosd(degrees);
            axial * sin / cos
        }
    };
    Ok((axial > 0.0).then_some(ChamferSize { axial, radial }))
}

/// The seams and the spaced teeth of the plan: where a tool turned once about the axis may have
/// its seam on the shaft and on the hub, and each tooth of the shaft with a space of its own
/// after it. `teeth` is the count of teeth (at least 1); `master` the tooth the master spline
/// changed and how far it turned the whole spline, where there is one.
fn seams_and_spaces(teeth: u32, master: Option<(u32, f64)>) -> (f64, f64, Vec<SpacedTooth>) {
    let pitch = TAU / f64::from(teeth);
    let (turn, skip) = master.map_or((0.0, None), |(tooth, turn)| (turn, Some(tooth)));
    // The tooth left out has no space after it of its own (the gap from the tooth before runs
    // on over it), and the space after a wide tooth's first tooth is left uncut.
    let spaced_teeth: Vec<SpacedTooth> = (0..teeth)
        .filter(|k| Some(*k) != skip)
        .map(|k| SpacedTooth {
            tooth: k,
            angle: turn + pitch * f64::from(k),
        })
        .collect();
    // A tooth of the shaft that stands, with a space of its own after it: the shaft's spaces
    // lie half a pitch on from its teeth, and the hub's spaces lie over the shaft's teeth.
    let k = spaced_teeth.first().map_or(0, |t| t.tooth);
    let shaft_seam = turn + pitch * (f64::from(k) + 0.5);
    let hub_seam = turn + pitch * f64::from(k);
    (shaft_seam, hub_seam, spaced_teeth)
}

/// What the numbers make, or why they make nothing: the checks of the values and the tooth
/// modules' work, on `budget` until `stop`. The budget is charged two units per tooth for the
/// pair of outlines and the list of spaced teeth, and what the tooth proofs use.
///
/// # Errors
/// [`PlanError::Refused`] for a number the planner refuses; [`PlanError::Teeth`] for a refusal
/// of the tooth modules, naming the number to change where one is to blame, for their
/// exhausted budgets and stops, and for more teeth than a plan may list
/// ([`MOST_ITEMS`](crate::MOST_ITEMS)).
pub fn plan(n: &SplineNumbers, budget: &mut Budget, stop: &Stop) -> Result<SplinePlan, PlanError> {
    use SplineQuantity as S;
    if !(n.length.is_finite() && n.length > 0.0) {
        return Err(bad(S::Length, n.length));
    }
    if let Some(d) = n.make.hub_diameter().filter(|d| !d.is_finite()) {
        return Err(bad(S::HubDiameter, d));
    }
    for angle in [n.master].into_iter().filter_map(|m| match m {
        SplineMaster::None => None,
        SplineMaster::ToothOut { angle } | SplineMaster::WideTooth { angle } => Some(angle),
    }) {
        if !angle.is_finite() {
            return Err(bad(S::MasterAngle, angle));
        }
    }
    if let Some(d) = n.cutter_diameter.filter(|d| !d.is_finite()) {
        return Err(bad(S::CutterDiameter, d));
    }
    // The pair holds every tooth and the plan lists every spaced one: work, and memory, in
    // proportion to the count, so the count is on the budget before any of it is made.
    budget
        .charge(2 * u64::from(n.teeth))
        .map_err(|e| teeth(Stage::InvoluteShaft, e.into()))?;
    stop.check()
        .map_err(|e| teeth(Stage::InvoluteShaft, e.into()))?;
    const { assert!(listed::<SpacedTooth>()) };
    let [_] = lengths(n.teeth, [1]).map_err(|e| teeth(Stage::InvoluteShaft, e.into()))?;
    let end_chamfer = chamfer_size(
        n.end_chamfer,
        S::EndChamfer,
        S::EndChamferDistance2,
        S::EndChamferAngle,
    )?;
    let entry_chamfer = chamfer_size(
        n.entry_chamfer,
        S::EntryChamfer,
        S::EntryChamferDistance2,
        S::EntryChamferAngle,
    )?;

    let Built {
        shaft,
        hub,
        mut pair,
        mut made,
        root,
        top,
    } = match &n.form {
        SplineForm::Involute(i) => involute_pair(n.teeth, i, budget, stop)?,
        SplineForm::Straight(s) => straight_pair(n.teeth, s)?,
        SplineForm::Serration(s) => serration_pair(n.teeth, s)?,
    };
    // A cutter that ends the tooth spaces must reach past the depth of the teeth, whatever
    // shaft it meets.
    if let Some(diameter) = n.cutter_diameter {
        let margin = tool_margin(top - root);
        cutter_radius(diameter, root, top + margin, margin)?;
    }
    if let Some(od) = n.make.hub_diameter() {
        let (hub_major, shaft_minor) = (
            made.hub_major_diameter / 2.0,
            made.shaft_minor_diameter / 2.0,
        );
        // The hub keeps at least this share of the teeth's depth outside the bottoms of its
        // spaces.
        let least = hub_major + LEAST_RIM * (hub_major - shaft_minor).max(0.0);
        if od / 2.0 <= least {
            return Err(PlanRefusal::NoRim { above: 2.0 * least }.into());
        }
    }
    let form = match n.master {
        SplineMaster::None => None,
        SplineMaster::ToothOut { angle } => Some((Form::ToothLeftOut, angle)),
        SplineMaster::WideTooth { angle } => Some((Form::WideTooth, angle)),
    };
    let mut placed = None;
    let mut hub_arc_on_shaft = None;
    if let Some((form, angle)) = form {
        let MasterSpline {
            pair: keyed,
            placement,
            middle,
            shaft_arc,
            hub_arc,
        } = master_spline(&pair, form, angle).map_err(|cause| match cause {
            TeethError::Refused(TeethRefusal::NoCornerOnCircle) => PlanError::Refused(match form {
                Form::ToothLeftOut => PlanRefusal::MasterToothOut,
                Form::WideTooth => PlanRefusal::MasterWideTooth,
            }),
            other => PlanError::Teeth {
                change: match other {
                    TeethError::Refused(TeethRefusal::OutOfRange {
                        what: Quantity::Teeth,
                        ..
                    }) => Some(S::Teeth),
                    TeethError::Refused(TeethRefusal::OutOfRange {
                        what: Quantity::Angle,
                        ..
                    }) => Some(S::MasterAngle),
                    _ => None,
                },
                cause: other,
            },
        })?;
        pair = keyed;
        made.positions = 1;
        made.master_tooth = Some(placement.tooth);
        made.master_turn = Some(placement.turn);
        hub_arc_on_shaft = Some(Span {
            radius: hub_arc.radius,
            start: hub_arc.start + pair.second_start,
            end: hub_arc.end + pair.second_start,
        });
        placed = Some(MasterPlaced {
            placement,
            middle,
            shaft_arc,
            hub_arc,
        });
    }
    // The teeth as counted, a tooth to a pitch: with a master spline the outline is one period
    // of the whole ring, a full turn, so its own pitch angle is not this.
    let tooth_pitch = TAU / f64::from(n.teeth);
    let tooth_at = placed.as_ref().map_or(0.0, |m| {
        let opposite = (u64::from(m.placement.tooth) + u64::from(n.teeth / 2)) % u64::from(n.teeth);
        // Below the count of teeth, so it is exact in an `f64`.
        m.placement.turn + tooth_pitch * opposite as f64
    });
    let (shaft_seam, hub_seam, spaced_teeth) = seams_and_spaces(
        n.teeth,
        placed
            .as_ref()
            .map(|m| (m.placement.tooth, m.placement.turn)),
    );
    Ok(SplinePlan {
        shaft,
        hub,
        pair,
        made,
        master: placed,
        tooth_pitch,
        tooth_at,
        hub_arc_on_shaft,
        end_chamfer,
        entry_chamfer,
        shaft_seam,
        hub_seam,
        spaced_teeth,
    })
}

/// The rim a hub keeps outside the bottoms of its spaces, at least, as a share of the depth of
/// the teeth.
pub const LEAST_RIM: f64 = 0.5;
