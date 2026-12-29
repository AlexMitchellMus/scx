// Written for solidcorex. Apache-2.0.
//! [`gear`]: a toothed wheel as the extrusion of a tooth outline (research
//! 86 §3.1, task `FE6c`; the pin has no gears and its spline body is a profile of chords).
//!
//! The construction is shared with FE4's `spline_body` (`solid`): [`Kernel::extrude`] of a [`Region`] bounded by the outline's
//! whole loop ([`scx_teeth::section::outline_loop`]), then the contract:
//!
//! - an outline's lines and arcs (tips, roots, straight flanks, rounds) are extruded exactly,
//!   each to its own plane or cylinder;
//! - an involute flank or a root fillet is not a conic: it is drawn as the cubic spans of a
//!   certified fit within `within` ([`scx_teeth::Piece::draw`]), each extruded to its exact
//!   NURBS wall (research 72 MK18).
//!
//! What fills the outline is the caller's [`Fill`]: the part inside it (a gear, a shaft, with
//! an optional bore) or the part outside it (an internal gear, a hub, out to a circle). The
//! outline says which way the teeth point, not which side is material.

use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};
use scx_teeth::gear::InternalGear;
use scx_teeth::section::outline_loop;
use scx_teeth::{Outline, RackCut, TeethError, ViewError};

use crate::error::{Caused, FeatureError, Stage, StepName};
use crate::exit::exit;
use crate::gear_record::{GearForm, GearParams};
use crate::kernel::{Kernel, KernelError};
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

/// A gear body: the wheel's outline extruded along `frame`'s z axis from `0` to `width`.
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

/// Why a toothed body was not made, on the kernel `K`.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum ToothedCause<K: Kernel> {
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
    /// The outline could not be drawn as profile segments within the aim.
    View(ViewError),
    /// The profile or the extrusion was refused, with the constructor's own cause (a bore or
    /// an outer circle that meets the outline is the planar layer's `Region` refusal).
    Make(K::MakeError),
}

impl<K: Kernel> Caused for ToothedCause<K> {
    fn kind(&self) -> ErrorKind {
        match self {
            Self::Size { .. } => ErrorKind::Refused,
            Self::Teeth(e) => e.kind(),
            Self::View(e) => e.kind(),
            Self::Make(e) => K::classify(KernelError::Make(e)).0,
        }
    }

    fn name(&self) -> &'static str {
        match self {
            Self::Size { what, .. } => what.name(),
            Self::Teeth(_) => "teeth",
            Self::View(_) => "view",
            Self::Make(e) => K::classify(KernelError::Make(e)).1,
        }
    }
}

/// A toothed body's failure on the kernel `K`.
pub type ToothedError<K> = FeatureError<K, ToothedCause<K>>;

/// A toothed body and what is known of how close it is to the exact outline.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct ToothedBody<K: Kernel> {
    /// The body, proved by the contract.
    pub body: K::Featured,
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

impl GearParams {
    /// Work out the teeth afresh and build the [`gear`] in the supplied frame.
    /// Its z axis gives the extrusion direction. Its x axis runs through the middle of a tooth
    /// of an external gear, and through the middle of a space of an internal one.
    ///
    /// A saved record may give any `u32` as its count of teeth. One whose outline would pass
    /// [`scx_teeth::MOST_ITEMS`] is refused before memory is taken for it, whatever the budget.
    /// Under that the work still grows with the count, and the context's budget, which bounds
    /// each step, has no limit by default: set one before building from an unknown source.
    ///
    /// # Errors
    ///
    /// [`ToothedCause::Teeth`] at [`Stage::Params`] if the rack cannot make the requested
    /// teeth. Once the teeth are known, the same errors as [`gear`], among them
    /// [`ViewError::TooMany`] in [`ToothedCause::View`] for too many teeth.
    pub fn build<K: Kernel>(
        &self,
        frame: Frame,
        cx: &mut K::Cx<'_>,
    ) -> Result<ToothedBody<K>, ToothedError<K>> {
        let bad_rack = |e| fail(Feature::Gear, Stage::Params, ToothedCause::Teeth(e));
        let (cut, ring);
        let teeth = match self.form {
            GearForm::External => {
                cut = self
                    .rack
                    .cut(&mut K::budget(cx), K::stop(cx))
                    .map_err(bad_rack)?;
                Teeth::External(&cut)
            }
            GearForm::Internal => {
                ring = self.rack.internal().map_err(bad_rack)?;
                Teeth::Internal(&ring)
            }
        };
        gear::<K>(
            &Gear {
                teeth,
                fill: self.fill,
                frame,
                width: self.width,
                within: self.within,
            },
            cx,
        )
    }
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
pub fn gear<K: Kernel>(
    gear: &Gear<'_>,
    cx: &mut K::Cx<'_>,
) -> Result<ToothedBody<K>, ToothedError<K>> {
    let outline = match gear.teeth {
        Teeth::External(cut) => cut.outline(),
        Teeth::Internal(internal) => internal.outline(),
    }
    .map_err(|e| fail(Feature::Gear, Stage::Make, ToothedCause::Teeth(e)))?;
    toothed::<K>(
        Feature::Gear,
        &outline,
        gear.fill,
        &gear.frame,
        [gear.width, gear.within],
        cx,
    )
}

fn fail<K: Kernel>(feature: Feature, stage: Stage, cause: ToothedCause<K>) -> ToothedError<K> {
    FeatureError::Op {
        step: StepName::new(feature, stage),
        cause,
    }
}

/// `value` as a number above `floor`.
fn above<K: Kernel>(
    feature: Feature,
    what: Measure,
    value: f64,
    floor: f64,
) -> Result<f64, ToothedError<K>> {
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

/// The one construction behind [`gear`]: any tooth outline's loop with its fill, extruded
/// along `frame`'s z axis from 0 to `width`, the curved pieces drawn within `within`, then
/// the contract. `feature` names the steps of a failure.
///
/// # Errors
///
/// As [`gear`], less the wheel's own refusal.
pub fn toothed<K: Kernel>(
    feature: Feature,
    outline: &Outline,
    fill: Fill,
    frame: &Frame,
    [width, within]: [f64; 2],
    cx: &mut K::Cx<'_>,
) -> Result<ToothedBody<K>, ToothedError<K>> {
    let floor = K::resolution(cx).zone().mm();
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
    let make = |cause: ToothedCause<K>| fail(feature, Stage::Make, cause);
    let (body, bound, segments, work) = solid::<K>(outline, fill, frame, [width, within], cx)
        .map_err(|e| match e {
            SolidError::View(e) => make(ToothedCause::View(e)),
            SolidError::Make(e) => make(ToothedCause::Make(e)),
        })?;
    let body = exit(feature, K::prove_made(body, work, cx))?;
    Ok(ToothedBody {
        body,
        bound,
        teeth: outline.teeth(),
        segments,
    })
}

/// Why [`solid`] made no body.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum SolidError<K: Kernel> {
    View(ViewError),
    Make(K::MakeError),
}

/// The one builder of a toothed solid, shared by [`gear`] and FE4's `spline_body`: the
/// outline's whole loop (each tooth turned by the exact turn) with the fill, extruded along
/// `frame`'s z axis from 0 to `width`. Sizes are the caller's to have checked. Returns the body,
/// the outline's bound, the segments of one tooth and the work counted.
pub(crate) fn solid<K: Kernel>(
    outline: &Outline,
    fill: Fill,
    frame: &Frame,
    [width, within]: [f64; 2],
    cx: &mut K::Cx<'_>,
) -> Result<(K::Body, f64, usize, u64), SolidError<K>> {
    let mut budget = K::budget(cx);
    let ring =
        outline_loop(outline, 0.0, within, &mut budget, K::stop(cx)).map_err(SolidError::View)?;
    let segments = ring.segments.len() / outline.teeth() as usize;
    let circle = |radius: f64| Segment::circle(Point2::new(0.0, 0.0), radius, Sense::Forward);
    let region = match fill {
        Fill::Within { bore } => Region::new(
            ring.segments,
            bore.map_or_default(|r| vec![vec![circle(r)]]),
            K::resolution(cx),
        ),
        Fill::Around { outer } => {
            Region::new(vec![circle(outer)], vec![ring.segments], K::resolution(cx))
        }
    }
    .map_err(|e| SolidError::Make(K::region_error(e)))?;
    let body = K::extrude(&region, frame, [0.0, width], cx).map_err(SolidError::Make)?;
    Ok((body, ring.bound, segments, budget.used()))
}
