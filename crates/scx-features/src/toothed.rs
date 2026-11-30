// Written for solidcorex. Apache-2.0.
//! [`gear`] and [`spline_body`]: a toothed part as the extrusion of a tooth outline (research
//! 86 §3.1, task `FE6c`; the pin has no gears and its spline body is a profile of chords).
//!
//! Both are one construction, [`scx_make::extrude`] of a [`Region`] bounded by the outline's
//! whole loop ([`scx_teeth::section::outline_loop`]), then the contract:
//!
//! - an outline's lines and arcs (tips, roots, straight flanks, rounds) are extruded exactly,
//!   each to its own plane or cylinder;
//! - an involute flank or a root fillet is not a conic: it is drawn as the cubic spans of a
//!   certified fit within `within` ([`scx_teeth::Piece::draw`]), whose walls `scx_make::extrude`
//!   does not yet make (MK18). Until it does, an outline with such a piece is refused by name,
//!   [`ToothedCause::CurvedPieces`], before anything is drawn; nothing is approximated by
//!   other means.
//!
//! What fills the outline is the caller's [`Fill`]: the part inside it (a gear, a shaft, with
//! an optional bore) or the part outside it (an internal gear, a hub, out to a circle). The
//! outline says which way the teeth point, not which side is material: a hub's outline with
//! [`Fill::Within`] is the plug that fits its opening.

use scx_boolean::NoItems;
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, Changes};
use scx_check::Contacts;
use scx_make::{MakeError, Span, extrude};
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};
use scx_teeth::gear::InternalGear;
use scx_teeth::section::outline_loop;
use scx_teeth::{Outline, Piece, RackCut, TeethError, ViewError};

use crate::error::{Caused, FeatureError, Stage, StepName};
use crate::exit::{Featured, exit};
use crate::params::Feature;

/// What fills a tooth outline.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Fill {
    /// The part inside the outline, with a round bore of this radius through it if given
    /// (a gear, a shaft). The bore lies inside the outline's smallest circle.
    Within {
        /// The bore's radius, in mm.
        bore: Option<f64>,
    },
    /// The part outside the outline, out to a circle of this radius about the axis (an
    /// internal gear, a hub). The circle lies outside the outline's largest circle.
    Around {
        /// The outer radius, in mm.
        outer: f64,
    },
}

/// The teeth of a gear: which wheel's outline.
#[derive(Debug, Clone, Copy)]
#[non_exhaustive]
pub enum Teeth<'a> {
    /// An external gear a rack cut ([`scx_teeth::InvoluteRack::cut`]).
    External(&'a RackCut),
    /// An internal gear ([`scx_teeth::InvoluteRack::internal`]); its outline is its spaces'
    /// opening, so its [`Fill`] is usually [`Fill::Around`].
    Internal(&'a InternalGear),
}

/// A gear body: the gear's outline extruded along `frame`'s z axis from `0` to `width`.
#[derive(Debug, Clone, Copy)]
pub struct Gear<'a> {
    /// The wheel.
    pub teeth: Teeth<'a>,
    /// What fills it.
    pub fill: Fill,
    /// The frame whose x, y plane the outline lies in, its origin on the axis.
    pub frame: Frame,
    /// The face width along the axis, in mm (above the document's resolution).
    pub width: f64,
    /// How closely the curved flanks are drawn, in mm: the distance bound of each cubic span
    /// from the exact curve.
    pub within: f64,
}

/// A spline body: any [`Outline`] (an involute shaft or hub, a straight-sided spline, a
/// serration) extruded along `frame`'s z axis from `0` to `width`.
#[derive(Debug, Clone, Copy)]
pub struct SplineBody<'a> {
    /// The outline.
    pub outline: &'a Outline,
    /// What fills it.
    pub fill: Fill,
    /// The frame whose x, y plane the outline lies in, its origin on the axis.
    pub frame: Frame,
    /// The length along the axis, in mm (above the document's resolution).
    pub width: f64,
    /// As [`Gear::within`].
    pub within: f64,
}

/// A number the feature was given, for the causes that name it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Measure {
    /// The width of the body.
    Width,
    /// The aim of the curve drawing.
    Within,
    /// The bore's radius.
    Bore,
    /// The outer radius.
    Outer,
}

impl Measure {
    const fn name(self) -> &'static str {
        match self {
            Self::Width => "width",
            Self::Within => "within",
            Self::Bore => "bore",
            Self::Outer => "outer",
        }
    }
}

/// Why a toothed body was not made.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum ToothedCause {
    /// A number that is not finite and above the bound it must pass (the document's
    /// resolution zone for a length, 0 for the aim). [`ErrorKind::Refused`].
    Size {
        /// Which number.
        what: Measure,
        /// What was given.
        value: f64,
    },
    /// The gear's own numbers have no outline (a refusal of [`scx_teeth`]).
    Teeth(TeethError),
    /// The outline has involute or fillet pieces, whose cubic walls `extrude` does not make
    /// yet (MK18). [`ErrorKind::Unsupported`].
    CurvedPieces {
        /// How many pieces of one tooth are curves.
        count: usize,
    },
    /// The outline could not be drawn as profile segments within the aim.
    View(ViewError),
    /// The profile or the extrusion was refused, with the constructor's own cause (a bore or
    /// an outer circle that meets the outline is the planar layer's `Region` refusal).
    Make(MakeError),
}

impl Caused for ToothedCause {
    fn kind(&self) -> ErrorKind {
        match self {
            Self::Size { .. } => ErrorKind::Refused,
            Self::CurvedPieces { .. } => ErrorKind::Unsupported,
            Self::Teeth(e) => e.kind(),
            Self::View(e) => e.kind(),
            Self::Make(e) => e.kind(),
        }
    }

    fn name(&self) -> &'static str {
        match self {
            Self::Size { what, .. } => what.name(),
            Self::CurvedPieces { .. } => "curved_pieces",
            Self::Teeth(_) => "teeth",
            Self::View(_) => "view",
            Self::Make(e) => e.name(),
        }
    }
}

type ToothedError = FeatureError<ToothedCause>;

/// A toothed body and what is known of how close it is to the exact outline.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct ToothedBody {
    /// The body, proved by the contract.
    pub body: Featured<NoItems>,
    /// An upper bound of the distance, at the same parameter, between the body's outline and
    /// the exact one turned the same way: 0 while only outlines of lines and arcs are made.
    pub bound: f64,
    /// The count of teeth.
    pub teeth: u32,
    /// The segments of one tooth's profile (each a line or an arc).
    /// The body has `teeth * segments` walls and two caps (and one more wall for a bore, or
    /// the outer circle).
    pub segments: usize,
}

/// The body of `gear`, then the contract: the gear's outline extruded, `width` long.
///
/// # Errors
///
/// [`FeatureError::Op`] with a [`ToothedCause`]: a size that is not a size
/// (`Stage::Params`); the wheel's outline refused ([`ToothedCause::Teeth`]), the outline not
/// drawn within the aim ([`ToothedCause::View`]) or the profile or extrusion refused
/// ([`ToothedCause::Make`]) at `Stage::Make`. [`FeatureError::Contract`] when the result
/// fails the contract.
pub fn gear(gear: &Gear<'_>, cx: &mut Cx<'_>) -> Result<ToothedBody, ToothedError> {
    let outline = match gear.teeth {
        Teeth::External(cut) => cut.outline(),
        Teeth::Internal(internal) => internal.outline(),
    }
    .map_err(|e| fail(Feature::Gear, Stage::Make, ToothedCause::Teeth(e)))?;
    toothed(
        Feature::Gear,
        &outline,
        gear.fill,
        &gear.frame,
        [gear.width, gear.within],
        cx,
    )
}

/// The body of `spline`, then the contract: the outline extruded, `width` long.
///
/// # Errors
///
/// As [`gear`], less the wheel's own refusal.
pub fn spline_body(spline: &SplineBody<'_>, cx: &mut Cx<'_>) -> Result<ToothedBody, ToothedError> {
    toothed(
        Feature::SplineBody,
        spline.outline,
        spline.fill,
        &spline.frame,
        [spline.width, spline.within],
        cx,
    )
}

fn fail(feature: Feature, stage: Stage, cause: ToothedCause) -> ToothedError {
    FeatureError::Op {
        step: StepName::new(feature, stage),
        cause,
    }
}

/// `value` as a number above `floor`.
fn above(feature: Feature, what: Measure, value: f64, floor: f64) -> Result<f64, ToothedError> {
    if value.is_finite() && value > floor {
        Ok(value)
    } else {
        Err(fail(
            feature,
            Stage::Params,
            ToothedCause::Size { what, value },
        ))
    }
}

/// The one construction: the outline's loop with its fill, extruded.
fn toothed(
    feature: Feature,
    outline: &Outline,
    fill: Fill,
    frame: &Frame,
    [width, within]: [f64; 2],
    cx: &mut Cx<'_>,
) -> Result<ToothedBody, ToothedError> {
    let floor = cx.doc.resolution().zone().mm();
    let width = above(feature, Measure::Width, width, floor)?;
    let within = above(feature, Measure::Within, within, 0.0)?;
    let fill = match fill {
        Fill::Within { bore } => Fill::Within {
            bore: bore
                .map(|r| above(feature, Measure::Bore, r, floor))
                .transpose()?,
        },
        Fill::Around { outer } => Fill::Around {
            outer: above(feature, Measure::Outer, outer, floor)?,
        },
    };
    let curved = outline
        .tooth()
        .iter()
        .filter(|p| !matches!(p, Piece::Segment(_)))
        .count();
    if curved > 0 {
        return Err(fail(
            feature,
            Stage::Params,
            ToothedCause::CurvedPieces { count: curved },
        ));
    }
    let make = |cause: ToothedCause| fail(feature, Stage::Make, cause);
    let mut budget = cx.budget();
    let ring = outline_loop(outline, 0.0, within, &mut budget, cx.stop)
        .map_err(|e| make(ToothedCause::View(e)))?;
    let segments = ring.segments.len() / outline.teeth() as usize;
    let circle = |radius: f64| Segment::circle(Point2::new(0.0, 0.0), radius, Sense::Forward);
    let region = match fill {
        Fill::Within { bore } => Region::new(
            ring.segments,
            bore.map_or_default(|r| vec![vec![circle(r)]]),
            cx.doc.resolution(),
        ),
        Fill::Around { outer } => Region::new(
            vec![circle(outer)],
            vec![ring.segments],
            cx.doc.resolution(),
        ),
    }
    .map_err(|e| make(ToothedCause::Make(e.into())))?;
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(width));
    let body: Brep = extrude(&region, frame, span, cx.doc)
        .map_err(|e| make(ToothedCause::Make(e)))?
        .body;
    let changes = Changes::made(&body);
    let done = Done::new(body, changes, Report::empty(budget.used()));
    let body = exit(feature, done, cx, Contacts::Refused)?;
    Ok(ToothedBody {
        body,
        bound: ring.bound,
        teeth: outline.teeth(),
        segments,
    })
}
