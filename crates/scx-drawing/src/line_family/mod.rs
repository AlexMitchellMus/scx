// Written for solidcorex. Apache-2.0.
//! Families of parallel lines with a repeating dash sequence, clipped to a planar region:
//! the geometry under a drawing's hatch pattern, lengths in millimetres and angles in
//! radians (research 88 PT23, the pin's `prism::profile::line_family`).
//!
//! A [`LineFamily`]'s origin is in the region's frame. With tangent `u` at its angle and
//! left normal `n`, member `k` passes through `origin + k (along u + across n)`: the signed
//! steps keep both the spacing and the dash phase between members.
//!
//! [`clip`] runs every family, in turn, over a [`Region`] whose loops are all lines (a
//! polygon with polygon holes) or that is one whole circle with at most one concentric
//! circle hole (a disk or an annulus). Every decision is certified: a member's normal offset,
//! its dash phase, prefixes and periods are exact dyadic values of the stored doubles
//! (`phase`), and every contact between a member and the boundary is decided on intervals
//! with open or closed ends (`bound`), never on a rounded value. An undecided contact
//! refuses the whole result ([`HatchError::Undecided`]); there is no tolerance.
//!
//! Output follows family order, ascending signed member index, and ascending dash cycles
//! within each clipped span. A hole or boundary contact does not restart the dash phase.
//! Strokes keep their clipped endpoints; a dot is kept only when certified strictly inside.
//! Every [`Dash::Dot`] gives its own dot, coincident ones too.
//!
//! The work is charged to the caller's [`Budget`] in the pin's units, and the counts the
//! pin caps (input pieces, candidate members, boundary events, dash visits, marks) are
//! capped by [`Caps`]; [`Caps::default`] is the pin's. The pin's own work limit is
//! [`PIN_WORK`].
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `LineFamily` with public fields and `validate()` | [`LineFamily::new`] checks once; the fields are read through methods |
//! | signed dash lengths (positive draws, negative gaps, zero a dot) | [`Dash`]; [`Dash::from_signed`] reads the pin's form |
//! | `Region2` of loose `Seg2`, checked here for closure, simplicity and nesting | a [`Region`], which [`Region::new`] already proved closed, simple, apart and nested |
//! | a circle as one full-turn arc or two semicircles, exactly | [`Segment::Circle`](scx_planar::Segment::Circle) |
//! | `Invalid(&'static str)` | [`HatchError`] and [`LineFamilyError`], typed |
//! | `Limits` internal, one cumulative budget | [`Caps`] public; the work on the caller's [`Budget`]; [`Stop`] polled per member |
//! | `dot_region(at, width) -> Option<Region2>` | [`dot_region`] gives a [`Region`] at a resolution |
//! | `std` `cos`/`sin` of the angle | [`scx_num::fmath::sin_cos`]: the same bits on every platform |

mod bound;
mod clip;
mod generate;
mod phase;

use core::fmt;

use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Sense;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;

use scx_planar::Region;
use scx_planar::Segment;
use scx_planar::SegmentRef;

pub use generate::clip;

/// The most line families one [`clip`] takes.
pub const MAX_FAMILIES: usize = 64;
/// The most entries in one family's repeating dash sequence.
pub const MAX_DASHES: usize = 6;
/// The largest coordinate, step or dash length, in millimetres.
pub const MAX_LENGTH: f64 = 1e5;
/// The largest angle magnitude, in radians.
pub const MAX_ANGLE: f64 = 1e6;
/// The pin's work limit for one clip, in [`Budget`] units.
pub const PIN_WORK: u64 = 2_000_000;

/// One entry of a dash sequence.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Dash {
    /// A drawn stroke of this positive length.
    Draw(f64),
    /// A gap of this positive length.
    Gap(f64),
    /// A dot, which takes no length.
    Dot,
}

impl Dash {
    /// The pin's signed form: a positive length draws, a negative one is a gap of its
    /// magnitude, and zero (either sign) is a dot. A NaN is a [`Dash::Draw`] that
    /// [`LineFamily::new`] refuses.
    #[must_use]
    pub fn from_signed(length: f64) -> Self {
        if length == 0.0 {
            Self::Dot
        } else if length < 0.0 {
            Self::Gap(-length)
        } else {
            Self::Draw(length)
        }
    }

    /// The length it advances along the line: 0 for a dot.
    #[must_use]
    pub const fn length(self) -> f64 {
        match self {
            Self::Draw(l) | Self::Gap(l) => l,
            Self::Dot => 0.0,
        }
    }
}

/// One family of parallel lines and its repeating dash sequence, checked.
#[derive(Debug, Clone, PartialEq)]
pub struct LineFamily {
    angle: f64,
    origin: Point2,
    along: f64,
    across: f64,
    dashes: Vec<Dash>,
}

impl LineFamily {
    /// The family at `angle` (counter-clockwise, radians, kept as given: not wrapped) through
    /// `origin`, each member shifted `along` the lines and `across` them (signed, the left
    /// normal positive) from the one before, drawn with `dashes` repeating (none: continuous).
    ///
    /// # Errors
    ///
    /// [`LineFamilyError`], the first in this order: more than [`MAX_DASHES`] dashes; an
    /// angle not finite within [`MAX_ANGLE`]; an origin, `along` or `across` not finite
    /// within [`MAX_LENGTH`]; `across` zero; a draw or gap not finite, positive and within
    /// [`MAX_LENGTH`]; dashes that are all dots. A tiny `across` has no cutoff here: [`clip`]
    /// bounds the work it makes.
    pub fn new(
        angle: f64,
        origin: Point2,
        along: f64,
        across: f64,
        dashes: &[Dash],
    ) -> Result<Self, LineFamilyError> {
        if dashes.len() > MAX_DASHES {
            return Err(LineFamilyError::TooManyDashes {
                count: dashes.len(),
            });
        }
        if !(angle.is_finite() && angle.abs() <= MAX_ANGLE) {
            return Err(LineFamilyError::Angle(angle));
        }
        if !(length(origin.x) && length(origin.y)) {
            return Err(LineFamilyError::Origin(origin));
        }
        if !(length(along) && length(across)) {
            return Err(LineFamilyError::Step { along, across });
        }
        if across == 0.0 {
            return Err(LineFamilyError::ZeroSpacing);
        }
        for (index, d) in dashes.iter().enumerate() {
            if let Dash::Draw(l) | Dash::Gap(l) = *d
                && !(length(l) && l > 0.0)
            {
                return Err(LineFamilyError::Dash { index, length: l });
            }
        }
        if !dashes.is_empty() && dashes.iter().all(|d| *d == Dash::Dot) {
            return Err(LineFamilyError::NoPeriod);
        }
        Ok(Self {
            angle,
            origin,
            along,
            across,
            dashes: dashes.to_vec(),
        })
    }

    /// The lines' direction, counter-clockwise in radians, as given.
    #[must_use]
    pub const fn angle(&self) -> f64 {
        self.angle
    }

    /// A point on member zero.
    #[must_use]
    pub const fn origin(&self) -> Point2 {
        self.origin
    }

    /// The signed shift along the lines from one member to the next.
    #[must_use]
    pub const fn along(&self) -> f64 {
        self.along
    }

    /// The signed spacing across the lines from one member to the next (never zero).
    #[must_use]
    pub const fn across(&self) -> f64 {
        self.across
    }

    /// The repeating dash sequence: empty for a continuous line.
    #[must_use]
    pub fn dashes(&self) -> &[Dash] {
        &self.dashes
    }
}

fn length(value: f64) -> bool {
    value.is_finite() && value.abs() <= MAX_LENGTH
}

/// Why a [`LineFamily`] cannot be made.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum LineFamilyError {
    /// More than [`MAX_DASHES`] dashes.
    TooManyDashes {
        /// The number given.
        count: usize,
    },
    /// The angle is not finite within [`MAX_ANGLE`].
    Angle(f64),
    /// The origin is not finite within [`MAX_LENGTH`].
    Origin(Point2),
    /// A step is not finite within [`MAX_LENGTH`].
    Step {
        /// The shift along.
        along: f64,
        /// The spacing across.
        across: f64,
    },
    /// The spacing across is zero.
    ZeroSpacing,
    /// A draw or gap is not finite, positive and within [`MAX_LENGTH`].
    Dash {
        /// Its index.
        index: usize,
        /// Its length.
        length: f64,
    },
    /// Every dash is a dot: the sequence cannot advance.
    NoPeriod,
}

impl LineFamilyError {
    /// Always [`ErrorKind::Refused`].
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::TooManyDashes { .. } => "line_family_dashes",
            Self::Angle(_) => "line_family_angle",
            Self::Origin(_) => "line_family_origin",
            Self::Step { .. } => "line_family_step",
            Self::ZeroSpacing => "line_family_zero_spacing",
            Self::Dash { .. } => "line_family_dash",
            Self::NoPeriod => "line_family_no_period",
        }
    }
}

impl fmt::Display for LineFamilyError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::TooManyDashes { count } => {
                write!(f, "{count} dashes, more than {MAX_DASHES}")
            }
            Self::Angle(a) => write!(f, "the angle {a} is not finite within {MAX_ANGLE}"),
            Self::Origin(p) => write!(
                f,
                "the origin ({}, {}) is not finite within {MAX_LENGTH}",
                p.x, p.y
            ),
            Self::Step { along, across } => write!(
                f,
                "the steps ({along}, {across}) are not finite within {MAX_LENGTH}"
            ),
            Self::ZeroSpacing => f.write_str("the spacing across the lines is zero"),
            Self::Dash { index, length } => write!(
                f,
                "dash {index} of length {length} is not positive within {MAX_LENGTH}"
            ),
            Self::NoPeriod => f.write_str("every dash is a dot: the sequence has no period"),
        }
    }
}

impl core::error::Error for LineFamilyError {}

/// One generated mark. A dot stays a point, not a degenerate line.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Mark {
    /// A stroke between its clipped ends, `a` before `b` along the family's direction.
    Line {
        /// First end.
        a: Point2,
        /// Last end.
        b: Point2,
    },
    /// A dot at its centre.
    Dot {
        /// The centre.
        at: Point2,
    },
}

/// The counts [`clip`] caps. [`Caps::default`] is the pin's.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Caps {
    /// Boundary segments.
    pub input_pieces: usize,
    /// Members visited, inside the region or not, over every family.
    pub candidate_lines: usize,
    /// Boundary events (crossings and contacts) over every member.
    pub events: usize,
    /// Dash entries visited, gaps and cycles outside a span included.
    pub dash_steps: usize,
    /// Output marks.
    pub marks: usize,
}

impl Default for Caps {
    fn default() -> Self {
        Self {
            input_pieces: 8192,
            candidate_lines: 10_000,
            events: 65_536,
            dash_steps: 200_000,
            marks: 40_000,
        }
    }
}

/// Which of the [`Caps`] ran out.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Cap {
    /// [`Caps::input_pieces`].
    InputPieces,
    /// [`Caps::candidate_lines`].
    CandidateLines,
    /// [`Caps::events`].
    Events,
    /// [`Caps::dash_steps`].
    DashSteps,
    /// [`Caps::marks`].
    Marks,
}

/// Which step lost numeric progress: the next value rounds onto, or behind, the last.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Progress {
    /// One member's offset to the next.
    Spacing,
    /// A dash's end within its cycle.
    DashInCycle,
    /// One cycle's start to the next on a line.
    Cycle,
    /// A dash or gap on its line.
    Dash,
    /// A stroke's ends in the plane.
    Stroke,
}

impl fmt::Display for Cap {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::InputPieces => "input pieces",
            Self::CandidateLines => "candidate lines",
            Self::Events => "events",
            Self::DashSteps => "dash steps",
            Self::Marks => "marks",
        })
    }
}

impl fmt::Display for Progress {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Spacing => "one member's offset to the next",
            Self::DashInCycle => "a dash's end within its cycle",
            Self::Cycle => "one cycle's start to the next on a line",
            Self::Dash => "a dash or gap on its line",
            Self::Stroke => "a stroke's ends in the plane",
        })
    }
}

/// Why [`clip`] gave no marks.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum HatchError {
    /// More than [`MAX_FAMILIES`] families.
    TooManyFamilies {
        /// The number given.
        count: usize,
    },
    /// A boundary point (or a circle's reach) beyond [`MAX_LENGTH`].
    OutOfRange {
        /// The segment.
        at: SegmentRef,
    },
    /// A segment the clip does not take here: an arc, an ellipse arc or a cubic, a circle
    /// beside lines, or a second circle hole.
    Boundary {
        /// The segment.
        at: SegmentRef,
    },
    /// A circle hole not centred on the outer circle.
    EccentricHole,
    /// A contact or an order the certified arithmetic cannot settle.
    Undecided,
    /// An exact phase value beyond the fixed integer envelope.
    Envelope,
    /// A member or cycle index beyond the exactly representable integers.
    Index,
    /// A step lost numeric progress.
    Progress(Progress),
    /// An output point beyond [`MAX_LENGTH`].
    OutputRange,
    /// A count ran past its cap.
    Cap(Cap),
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The stop was raised.
    Stopped,
}

impl HatchError {
    /// [`ErrorKind::Refused`] for the caller's input ([`HatchError::TooManyFamilies`],
    /// [`HatchError::OutOfRange`]); [`ErrorKind::Exhausted`] for a cap or the budget;
    /// [`ErrorKind::Cancelled`] for the stop; else [`ErrorKind::Unsupported`].
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::TooManyFamilies { .. } | Self::OutOfRange { .. } => ErrorKind::Refused,
            Self::Cap(_) | Self::Exhausted(_) => ErrorKind::Exhausted,
            Self::Stopped => ErrorKind::Cancelled,
            _ => ErrorKind::Unsupported,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::TooManyFamilies { .. } => "hatch_families",
            Self::OutOfRange { .. } => "hatch_out_of_range",
            Self::Boundary { .. } => "hatch_boundary",
            Self::EccentricHole => "hatch_eccentric_hole",
            Self::Undecided => "hatch_undecided",
            Self::Envelope => "hatch_envelope",
            Self::Index => "hatch_index",
            Self::Progress(_) => "hatch_progress",
            Self::OutputRange => "hatch_output_range",
            Self::Cap(_) => "hatch_cap",
            Self::Exhausted(_) => "budget_exhausted",
            Self::Stopped => "stopped",
        }
    }
}

impl fmt::Display for HatchError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::TooManyFamilies { count } => {
                write!(f, "{count} line families, more than {MAX_FAMILIES}")
            }
            Self::OutOfRange { .. } => write!(f, "a segment reaches beyond {MAX_LENGTH}"),
            Self::Boundary { .. } => f.write_str("a segment is not a hatch boundary here"),
            Self::EccentricHole => f.write_str("the circle hole is not concentric"),
            Self::Undecided => f.write_str("a boundary contact is not decided"),
            Self::Envelope => f.write_str("an exact phase exceeds its integer envelope"),
            Self::Index => f.write_str("a member or cycle index is not exactly representable"),
            Self::Progress(p) => write!(f, "{p} loses numeric progress"),
            Self::OutputRange => write!(f, "an output point lies beyond {MAX_LENGTH}"),
            Self::Cap(c) => write!(f, "the {c} cap ran out"),
            Self::Exhausted(e) => write!(f, "{e}"),
            Self::Stopped => f.write_str("stopped"),
        }
    }
}

impl core::error::Error for HatchError {}

/// The caller's budget and stop, and the capped counts used so far.
pub(crate) struct Tally<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
    caps: Caps,
    used: [usize; 5],
}

impl<'a> Tally<'a> {
    pub(crate) const fn new(caps: Caps, budget: &'a mut Budget, stop: &'a Stop) -> Self {
        Self {
            budget,
            stop,
            caps,
            used: [0; 5],
        }
    }

    /// Charges `n` work units.
    pub(crate) fn work(&mut self, n: usize) -> Result<(), HatchError> {
        self.budget.charge(n as u64).map_err(HatchError::Exhausted)
    }

    /// Counts `n` against `cap`.
    pub(crate) fn count(&mut self, cap: Cap, n: usize) -> Result<(), HatchError> {
        let (slot, limit) = match cap {
            Cap::InputPieces => (0, self.caps.input_pieces),
            Cap::CandidateLines => (1, self.caps.candidate_lines),
            Cap::Events => (2, self.caps.events),
            Cap::DashSteps => (3, self.caps.dash_steps),
            Cap::Marks => (4, self.caps.marks),
        };
        let used = self.used.get_mut(slot).ok_or(HatchError::Cap(cap))?;
        let next = used
            .checked_add(n)
            .filter(|&m| m <= limit)
            .ok_or(HatchError::Cap(cap))?;
        *used = next;
        Ok(())
    }

    /// The stop, polled once per member.
    pub(crate) fn poll(&self) -> Result<(), HatchError> {
        self.stop.check().map_err(|_| HatchError::Stopped)
    }
}

/// The filled disk of a dot drawn by a pen `width` across, centred at `at`, at `res`: `None`
/// unless the radius is positive and finite, changes both coordinates of `at` when added or
/// taken away (so the disk is representable there), and is above `res` (so
/// [`Region::new`] takes it).
#[must_use]
pub fn dot_region(at: Point2, width: f64, res: Resolution) -> Option<Region> {
    let radius = width * 0.5;
    if !(at.x.is_finite() && at.y.is_finite() && radius.is_finite())
        || radius <= 0.0
        || at.x + radius <= at.x
        || at.x - radius >= at.x
        || at.y + radius <= at.y
        || at.y - radius >= at.y
    {
        return None;
    }
    Region::new(
        vec![Segment::circle(at, radius, Sense::Forward)],
        Vec::new(),
        res,
    )
    .ok()
}

#[cfg(test)]
mod clip_tests;
#[cfg(test)]
mod phase_tests;
