// Written for solidcorex. Apache-2.0.
//! [`shaft_spline`] and [`spline_body`]: a splined shaft or hub, cut into a part that is there
//! or made new, over `scx-teeth`'s plan (research 86 §3.6, task `FE4`; the pin's
//! `O/shaft_spline.rs` cut and body).
//!
//! The plan ([`scx_teeth::shaft_spline::plan`]) holds the exact outlines of the shaft and its
//! hub. A cut is one tool and one subtraction, then the contract: on a shaft the tool is a ring
//! out to just past the shaft's surface with the shaft's outline as its hole (what it removes
//! is the tooth spaces); in a bore it is the hub's opening as a plug. A body is the outline
//! extruded (the hub with its outside circle).
//!
//! What is done is [`Fit`]: the plan's size is the shaft's own where the caller left it out,
//! and the feature says so, never silently. Not built here, each refused with a named
//! [`Unbuilt`]: a master spline, a cutter that ends the spaces, the spline's own chamfers, and
//! involute teeth cut into a part. Every kind's body extrudes exactly: lines and arcs as
//! planes and cylinders, the cubic spans of involute flanks as exact NURBS walls
//! (`scx_make::extrude`); the subtraction of an involute tool from a round part is not yet
//! certified where the flank walls meet the round face at the tips.

use scx_boolean::{BooleanError, BooleanOp, NoItems, boolean};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, Changes};
use scx_check::Contacts;
use scx_make::{MakeError, Span, extrude};
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_teeth::Outline;
use scx_teeth::ViewError;
use scx_teeth::seat::{RoundFace, SeatFrame};
use scx_teeth::section::outline_loop;
use scx_teeth::shaft_spline::tool_margin;
use scx_teeth::shaft_spline::{
    PlanError, SplineForm, SplineMake, SplineMaster, SplineNumbers, SplinePlan, asked_major_radius,
    fit_to_shaft_within, plan, same_size,
};

use crate::error::{Caused, FeatureError, Stage, StepName};
use crate::exit::{Featured, exit, exit_since};
use crate::params::Feature;
use crate::spline_record::Spline;
use crate::toothed::{Fill, SolidError, solid};

/// A round face of the part and where the teeth start on it.
#[derive(Debug, Clone, Copy)]
pub struct Seat {
    /// The shaft's cylinder or the bore's.
    pub face: RoundFace,
    /// The plane at the free end and the side the face runs on to.
    pub frame: SeatFrame,
}

/// Where a spline is cut.
#[derive(Debug, Clone, Copy)]
#[non_exhaustive]
pub enum Place {
    /// The tooth spaces cut into a shaft, from the seat's free end for the spline's length.
    Shaft(Seat),
    /// The hub's opening cut into a bore.
    Bore(Seat),
}

/// What the plan did with the size the caller gave.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Fit {
    /// The numbers were used as given.
    Exact,
    /// The numbers left out the size, or gave the shaft's own to a few places: the shaft's
    /// radius was used. Radii of the spline's tips, in mm.
    Adjusted {
        /// The radius the numbers asked for; `None` where they left the size out.
        asked: Option<f64>,
        /// The radius used: the shaft's own.
        used: f64,
    },
}

/// What a spline feature does not build yet.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Unbuilt {
    /// Involute teeth cut into a part ([`shaft_spline`]): the subtraction does not yet
    /// certify the flanks' exact NURBS walls where they meet the part's round face at the
    /// tips. [`spline_body`] builds involute bodies.
    InvoluteWalls,
    /// A master spline.
    Master,
    /// A cutter diameter that ends the tooth spaces.
    Cutter,
    /// The spline's own chamfers.
    Chamfer,
}

/// Why a spline feature gave no body.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SplineCause {
    /// The numbers make no plan; [`PlanError::change`] names the number.
    Plan(PlanError),
    /// An outline did not become a profile.
    Outline(ViewError),
    /// Not built yet: see [`Unbuilt`]. [`ErrorKind::Unsupported`].
    Unbuilt(Unbuilt),
    /// The teeth run past the round face's length. [`ErrorKind::Refused`].
    TooLong {
        /// The face's length.
        room: f64,
    },
    /// The numbers give a size other than the shaft's own. [`ErrorKind::Refused`]: the
    /// shaft would have to be turned or built up first.
    SizeMismatch {
        /// The shaft's radius.
        shaft: f64,
        /// The spline's tip radius.
        spline: f64,
    },
    /// The bore is wider than the tips of the hub's teeth. [`ErrorKind::Refused`].
    BoreTooWide {
        /// The bore's radius.
        bore: f64,
        /// The radius of the tips of the hub's teeth.
        tips: f64,
    },
    /// The numbers make a part the place does not cut (a hub's numbers for a shaft's seat is
    /// fine; a `make` that names no shaft or no hub for a body is not).
    /// [`ErrorKind::Refused`].
    NoPart,
    /// The seat's frame has no usable axes. [`ErrorKind::Refused`].
    Frame,
    /// The tool was not made, with the constructor's own cause.
    Make(MakeError),
    /// The Boolean subtraction failed, with its own cause.
    Boolean(BooleanError),
    /// The tool does not meet the body: the cut would remove nothing. [`ErrorKind::Refused`].
    Misses,
}

impl Caused for SplineCause {
    fn kind(&self) -> ErrorKind {
        match self {
            Self::Plan(e) => e.kind(),
            Self::Outline(e) => e.kind(),
            Self::Unbuilt(_) => ErrorKind::Unsupported,
            Self::TooLong { .. }
            | Self::SizeMismatch { .. }
            | Self::BoreTooWide { .. }
            | Self::NoPart
            | Self::Frame
            | Self::Misses => ErrorKind::Refused,
            Self::Make(e) => e.kind(),
            Self::Boolean(e) => e.kind(),
        }
    }

    fn name(&self) -> &'static str {
        match self {
            Self::Plan(_) => "plan",
            Self::Outline(_) => "outline",
            Self::Unbuilt(Unbuilt::InvoluteWalls) => "involute_walls",
            Self::Unbuilt(Unbuilt::Master) => "master",
            Self::Unbuilt(Unbuilt::Cutter) => "cutter",
            Self::Unbuilt(Unbuilt::Chamfer) => "chamfer",
            Self::TooLong { .. } => "too_long",
            Self::SizeMismatch { .. } => "size_mismatch",
            Self::BoreTooWide { .. } => "bore_too_wide",
            Self::NoPart => "no_part",
            Self::Frame => "frame",
            Self::Make(e) => e.name(),
            Self::Boolean(e) => e.name(),
            Self::Misses => "misses",
        }
    }
}

type Error = FeatureError<SplineCause>;

fn fail(stage: Stage, cause: SplineCause) -> Error {
    FeatureError::Op {
        step: StepName::new(Feature::ShaftSpline, stage),
        cause,
    }
}

/// `target` less `tool`, then the contract. A tool that changes nothing is
/// [`SplineCause::Misses`].
fn subtract(target: &Brep, tool: &Brep, cx: &mut Cx<'_>) -> Result<Featured<NoItems>, Error> {
    let done = boolean(target, tool, BooleanOp::Subtract, cx)
        .map_err(|e| fail(Stage::Boolean, SplineCause::Boolean(e)))?;
    if done.changes.is_empty() {
        return Err(fail(Stage::Boolean, SplineCause::Misses));
    }
    exit_since(Feature::ShaftSpline, target, done, cx, Contacts::Refused)
}

/// What the feature builds, refused before any work.
fn check_built(n: &SplineNumbers) -> Result<(), Error> {
    let un = |u| Err(fail(Stage::Params, SplineCause::Unbuilt(u)));
    if n.master != SplineMaster::None {
        return un(Unbuilt::Master);
    }
    if n.cutter_diameter.is_some() {
        return un(Unbuilt::Cutter);
    }
    if n.end_chamfer.is_some() || n.entry_chamfer.is_some() {
        return un(Unbuilt::Chamfer);
    }
    Ok(())
}

fn planned(n: &SplineNumbers, cx: &Cx<'_>) -> Result<SplinePlan, Error> {
    let mut budget = cx.budget();
    plan(n, &mut budget, cx.stop).map_err(|e| fail(Stage::Params, SplineCause::Plan(e)))
}

/// The outline's closed loop as segments, counter-clockwise.
fn loop_of(outline: &Outline, cx: &Cx<'_>) -> Result<Vec<Segment>, Error> {
    let mut budget = cx.budget();
    let within = cx.doc.resolution().approx().mm();
    outline_loop(outline, 0.0, within, &mut budget, cx.stop)
        .map(|l| l.segments)
        .map_err(|e| fail(Stage::Make, SplineCause::Outline(e)))
}

fn circle(radius: f64) -> Segment {
    Segment::circle(Point2::new(0.0, 0.0), radius, Sense::Forward)
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>, cx: &Cx<'_>) -> Result<Region, Error> {
    Region::new(outer, holes, cx.doc.resolution())
        .map_err(|e| fail(Stage::Make, SplineCause::Make(MakeError::from(e))))
}

fn tool(
    region: &Region,
    plane: &Frame,
    [from, to]: [f64; 2],
    cx: &mut Cx<'_>,
) -> Result<Brep, Error> {
    extrude(
        region,
        plane,
        Span::new(Length::from_mm(from), Length::from_mm(to)),
        cx,
    )
    .map(|m| m.body)
    .map_err(|e| fail(Stage::Make, SplineCause::Make(e)))
}

/// `body` with the spline cut: one tool, one subtraction, then the contract. Returns what the
/// numbers came to as [`Fit`].
///
/// # Errors
///
/// [`FeatureError::Op`] with a [`SplineCause`]: the plan's refusal, a feature not built
/// ([`Unbuilt`]), a length past the face, a size other than the shaft's own, a bore wider than
/// the hub's tips at [`Stage::Params`]; the tool's at [`Stage::Make`]; the subtraction's at
/// [`Stage::Boolean`], where a cut that removes nothing is [`SplineCause::Misses`].
/// [`FeatureError::Contract`] when the result fails the contract.
pub fn shaft_spline(
    body: &Brep,
    spline: &Spline,
    place: Place,
    cx: &mut Cx<'_>,
) -> Result<(Featured<NoItems>, Fit), Error> {
    let numbers = spline.numbers;
    if matches!(numbers.form, SplineForm::Involute(_)) {
        return Err(fail(
            Stage::Params,
            SplineCause::Unbuilt(Unbuilt::InvoluteWalls),
        ));
    }
    check_built(&numbers)?;
    let (seat, on_shaft) = match place {
        Place::Shaft(s) => (s, true),
        Place::Bore(s) => (s, false),
    };
    let radius = seat.face.radius();
    let (numbers, fit) = if on_shaft {
        let fitted = fit_to_shaft_within(&numbers, radius);
        let asked = asked_major_radius(&numbers);
        let fit = if fitted == numbers {
            Fit::Exact
        } else {
            Fit::Adjusted {
                asked,
                used: radius,
            }
        };
        (fitted, fit)
    } else {
        (numbers, Fit::Exact)
    };
    let p = planned(&numbers, cx)?;
    let room = seat.frame.room;
    if numbers.length > room {
        return Err(fail(Stage::Params, SplineCause::TooLong { room }));
    }
    // The tool reaches past the end and past the surface by a tenth of the teeth's depth.
    let depth = (p.made.shaft_major_diameter - p.made.shaft_minor_diameter) / 2.0;
    let margin = tool_margin(depth);
    let sign = seat.frame.inward.sign();
    // Heights along the plane's z axis: from `margin` before the free end to the teeth's end.
    let span = |before: f64, to: f64| {
        let (a, b) = (-before, to);
        if sign > 0.0 { [a, b] } else { [-b, before] }
    };
    let (outer, hole_of) = if on_shaft {
        let tip = p.made.shaft_major_diameter / 2.0;
        if (tip - radius).abs() > same_size(radius) {
            return Err(fail(
                Stage::Params,
                SplineCause::SizeMismatch {
                    shaft: radius,
                    spline: tip,
                },
            ));
        }
        (Some(radius.max(tip) + margin), &p.shaft)
    } else {
        let tips = p.made.hub_minor_diameter / 2.0;
        if radius > tips + same_size(tips) {
            return Err(fail(
                Stage::Params,
                SplineCause::BoreTooWide { bore: radius, tips },
            ));
        }
        (None, &p.hub)
    };
    let segs = loop_of(hole_of, cx)?;
    let region = match outer {
        Some(r) => region(vec![circle(r)], vec![segs], cx)?,
        None => region(segs, Vec::new(), cx)?,
    };
    let t = tool(&region, &seat.frame.plane, span(margin, numbers.length), cx)?;
    let featured = subtract(body, &t, cx)?;
    Ok((featured, fit))
}

/// The new parts a spline makes.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct SplineBody {
    /// The splined shaft, where the numbers make one.
    pub shaft: Option<Featured<NoItems>>,
    /// The hub, where the numbers make one.
    pub hub: Option<Featured<NoItems>>,
}

/// The new shaft and/or hub the numbers make, from `z = 0` to the length along `z`, at the
/// origin: the shaft's outline extruded, the hub's outside circle extruded with the opening
/// as its hole.
///
/// # Errors
///
/// As [`shaft_spline`]; [`SplineCause::NoPart`] for `make` naming a hub whose diameter the
/// plan does not give back.
pub fn spline_body(spline: &Spline, cx: &mut Cx<'_>) -> Result<SplineBody, Error> {
    let n = spline.numbers;
    check_built(&n)?;
    let p = planned(&n, cx)?;
    let plane = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .ok_or_else(|| fail(Stage::Params, SplineCause::Frame))?;
    let within = cx.doc.resolution().approx().mm();
    // The one toothed-solid builder (`toothed::solid`), shared with `gear`.
    let part =
        |outline: &Outline, fill: Fill, cx: &mut Cx<'_>| -> Result<Featured<NoItems>, Error> {
            let (body, _, _, work) =
                solid(outline, fill, &plane, [n.length, within], cx).map_err(|e| match e {
                    SolidError::View(e) => fail(Stage::Make, SplineCause::Outline(e)),
                    SolidError::Make(e) => fail(Stage::Make, SplineCause::Make(e)),
                })?;
            let changes = Changes::made(&body);
            exit(
                Feature::ShaftSpline,
                Done::new(body, changes, Report::empty(work)),
                cx,
                Contacts::Refused,
            )
        };
    let shaft = if matches!(n.make, SplineMake::Shaft | SplineMake::Both { .. }) {
        Some(part(&p.shaft, Fill::Within { bore: None }, cx)?)
    } else {
        None
    };
    let hub = match n.make.hub_diameter() {
        Some(od) => Some(part(&p.hub, Fill::Around { outer: od / 2.0 }, cx)?),
        None => None,
    };
    if shaft.is_none() && hub.is_none() {
        return Err(fail(Stage::Params, SplineCause::NoPart));
    }
    Ok(SplineBody { shaft, hub })
}
