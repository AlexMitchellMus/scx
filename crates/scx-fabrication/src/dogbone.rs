// Written for solidcorex. Apache-2.0.
//! [`dogbone`]: relief cut into the inside corners of a pocket, so a square tab seats in a
//! slot milled with a round bit (PT1200).
//!
//! Each concave straight corner edge gets a cylinder of the bit's radius along it, set off
//! from the edge so it bites into both walls. All of them are cut in one n-ary Boolean.
//!
//! The corners come from the edges picked and from the faces picked. A face's corners are
//! the straight edges that touch the face without bounding it and run along its outward
//! normal: picking a pocket's floor relieves the pocket's vertical corners.
//!
//! An edge gets a relief when it is a line between two planar faces that meet concave,
//! at an angle no wider than `max_angle`. Its cylinder is placed by `style`:
//! - [`Style::Normal`]: the circle through the corner, its centre on the bisector of the walls.
//! - [`Style::Minimal`]: the same circle moved `gap` further out along the bisector.
//! - [`Style::TBone`]: the circle centred on one wall, the longer or the shorter as `side` asks.
//!
//! At each end the cylinder either stops or runs on:
//! - When every face there is planar and faces out along the edge (an open end), the
//!   cylinder runs on far enough to leave the body.
//! - Otherwise (a blind end, such as the floor) it stops at the edge's end. It is pulled
//!   back further where a blind face leans and the circle would cut under it.
//!
//! An edge that gets no relief is reported in the [`Report`]'s `skipped`, with why. When no
//! edge gets one, the feature refuses ([`DogboneCause::NoRelief`]).
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `solidcore::dogbone::{Side, Style}` | [`Side`], [`Style`] |
//! | `solidcore::dogbone::Options` + `checked` | [`Dogbone`]'s `radius`, `style`, `max_angle`; checked by [`dogbone`] ([`DogboneCause::Radius`], [`DogboneCause::Gap`], [`DogboneCause::MaxAngle`]) |
//! | `solidcore::dogbone::Skip` | [`Corner`] |
//! | `solidcore::dogbone::{wedge_relief, up, bites}` | private `wedge`, `up`, `bites` |
//! | `solidcore::dogbone::Edge::lean` | private `lean` |
//! | `solidcore::dogbone::outward` | `scx_bodyq::outward_plane` |
//! | `solidcore::dogbone::{Wall, edge_relief, edge_corner, wall_length, extension, end_slope, pull_back, relief_cylinder}` | private `Wall`, `edge_relief`, `extension`, `end_slope`, `pull_back`; `edge_corner` is `relieve`'s check of the edge's two faces, `wall_length` is `Wall`'s `length`, `relief_cylinder` is `edge_relief`'s height and base |
//! | `solidcore::dogbone::{ReliefCylinder, EdgeRelief}` | private `Relief`; `Smooth` is [`Why::Smooth`], a skip is [`Why::Corner`] |
//! | `solidcore_ops::dogbone::{AXIS_TOLERANCE, MAX_PICKS}` | [`AXIS_TOLERANCE`], [`MAX_PICKS`] |
//! | `solidcore_ops::dogbone::BodyOptions` | [`Dogbone`] (`along`, and the picks) |
//! | `solidcore_ops::dogbone::{Why, Skipped}` | [`Why`], [`DogboneSkip`] in the report's `skipped` |
//! | `solidcore_ops::dogbone::{plan, relieve}` | private `plan`, `relieve` |
//! | `solidcore_ops::dogbone::{Plan, Tool, Cylinder}` | the cylinders, cut at once by [`dogbone`] |
//! | `solidcore_ops::dogbone::{wall, wall_sides, face_outward, shell_sense, loop_sense}` | private `wall`; the sense from the edge's fin and the face's material side |
//! | `solidcore_ops::dogbone::{end_faces, faces_at_vertex}` | private `end_faces`: the faces of the edges at the vertex |
//! | `solidcore_ops::dogbone::face_corners` | private `face_corners`: the edges at the face's vertices, not a scan of every edge |
//! | `solidcore_ops::dogbone::{faces_at, face_point}` | not ported: picking by point is the caller's (`scx_bodyq::pick_at`); a skip names the face by id |
//!
//! The pin's `ZONE_TOL_3D` is the document's resolution zone here (the default zone is the
//! same `1e-5` mm).

use std::collections::BTreeSet;

use core::fmt;
use scx_bodyq::outward_plane;
use scx_boolean::{BooleanError, BooleanOp, boolean, boolean_all};

use scx_brep::op::{Cx, Done, Event, Report, Skipped, Trace};
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, FaceId, VertexId};
use scx_check::ContractError;
use scx_curve::Curve;
use scx_make::{MakeError, cylinder};
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::math::EFF_ZERO;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_record::{ReadError, Record, Sink, Source, WriteError, tags};
use scx_surface::{Cylinder, Surface};

use crate::slopes::greatest;
use crate::{Fabricated, Kind, Parameters, Stage, prove};

/// The largest radius, gap or run-on, in mm.
pub const MAX_SIZE: f64 = 1.0e6;

/// How far, in radians, an edge may lean from the axis it must run along.
pub const AXIS_TOLERANCE: f64 = 1.0e-6;

/// The most edges, and the most faces, one call may pick.
pub const MAX_PICKS: usize = 10_000;

/// Below this, a cosine between two directions is zero: the faces are in line.
const STRAIGHT: f64 = 1.0e-9;

/// Two walls whose lengths differ by less than this, relative, are the same length.
const EQUAL_LENGTHS: f64 = 1.0e-9;

/// How far past `max_angle`, in radians, a corner still counts as within it.
const ANGLE_SLACK: f64 = 1.0e-6;

/// Which wall a T-bone's circle sits on.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Side {
    /// The longer wall.
    Longer,
    /// The shorter wall.
    Shorter,
}

/// Where the relief circle sits in the corner.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Style {
    /// Through the corner, its centre on the bisector of the walls.
    Normal,
    /// As [`Style::Normal`], moved `gap` mm further along the bisector.
    Minimal {
        /// The extra distance, in mm.
        gap: f64,
    },
    /// Centred on one wall, a radius from the corner.
    TBone {
        /// Which wall.
        side: Side,
    },
}

/// The dogbone's parameters (R24): what to relieve and how.
#[derive(Debug, Clone, PartialEq)]
pub struct Dogbone {
    /// Edges to relieve, each a corner.
    pub edges: Vec<EdgeId>,
    /// Faces whose corners to relieve (a pocket's floor: its vertical corners).
    pub faces: Vec<FaceId>,
    /// The bit's radius, in mm: more than 0 and at most [`MAX_SIZE`].
    pub radius: f64,
    /// Where the circle sits.
    pub style: Style,
    /// The widest corner relieved, in radians: more than 0 and at most π.
    pub max_angle: f64,
    /// When given, a picked edge must run along this direction (within
    /// [`AXIS_TOLERANCE`]); one that does not is skipped as [`Why::NotAlong`].
    pub along: Option<Vec3>,
}

tags! {
    /// A style's kind, for the parameter record.
    enum StyleKind: "dogbone_style" {
        Normal = 0, "normal";
        Minimal = 1, "minimal";
        TBone = 2, "t_bone";
    }
}

tags! {
    /// A T-bone's side, for the parameter record.
    enum SideKind: "dogbone_side" {
        Longer = 0, "longer";
        Shorter = 1, "shorter";
    }
}

impl Record for Dogbone {
    fn put<S: Sink>(&self, w: &mut S) -> Result<(), WriteError> {
        w.list(&self.edges, |w, e| {
            w.u32(e.raw());
            Ok(())
        })?;
        w.list(&self.faces, |w, f| {
            w.u32(f.raw());
            Ok(())
        })?;
        w.f64(self.radius)?;
        match self.style {
            Style::Normal => w.tag(StyleKind::Normal),
            Style::Minimal { gap } => {
                w.tag(StyleKind::Minimal);
                w.f64(gap)?;
            }
            Style::TBone { side } => {
                w.tag(StyleKind::TBone);
                w.tag(match side {
                    Side::Longer => SideKind::Longer,
                    Side::Shorter => SideKind::Shorter,
                });
            }
        }
        w.f64(self.max_angle)?;
        w.bool(self.along.is_some());
        if let Some(a) = self.along {
            for v in a.to_array() {
                w.f64(v)?;
            }
        }
        Ok(())
    }

    fn take<R: Source>(r: &mut R) -> Result<Self, ReadError> {
        let edges = r.list(|r| r.u32().map(EdgeId::from_raw))?;
        let faces = r.list(|r| r.u32().map(FaceId::from_raw))?;
        let radius = r.f64()?;
        let style = match r.tag::<StyleKind>()? {
            StyleKind::Normal => Style::Normal,
            StyleKind::Minimal => Style::Minimal { gap: r.f64()? },
            StyleKind::TBone => Style::TBone {
                side: match r.tag::<SideKind>()? {
                    SideKind::Longer => Side::Longer,
                    SideKind::Shorter => Side::Shorter,
                },
            },
        };
        let max_angle = r.f64()?;
        let along = if r.bool()? {
            Some(Vec3::new(r.f64()?, r.f64()?, r.f64()?))
        } else {
            None
        };
        Ok(Self {
            edges,
            faces,
            radius,
            style,
            max_angle,
            along,
        })
    }
}

impl Parameters for Dogbone {
    const KIND: Kind = Kind::Dogbone;
}

/// Why a concave-or-not corner got no relief (the pin's `dogbone::Skip`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Corner {
    /// The faces meet convex: there is no inside corner.
    Convex,
    /// The corner is wider than `max_angle`.
    TooOpen,
    /// The circle bites neither wall.
    Unreached,
    /// What the ends' pull-backs leave of the cylinder lies past the body: it cuts nothing.
    Overhang,
    /// The run-on past an open end is over [`MAX_SIZE`].
    TooLong,
}

/// Why a pick got no relief.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Why {
    /// The corner itself.
    Corner(Corner),
    /// The two faces meet in line.
    Smooth,
    /// The edge is not a line.
    NotStraight,
    /// The edge does not lie between two faces.
    NotTwoFaces,
    /// A face is not planar.
    NotPlanar,
    /// The edge does not run along [`Dogbone::along`].
    NotAlong,
    /// The face has no corner edge along its normal.
    NoCorners,
}

/// What was picked.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Pick {
    /// An edge, picked or found at a picked face.
    Edge(EdgeId),
    /// A face picked.
    Face(FaceId),
}

/// One pick that got no relief: the report's skip cause. The skip's `item` is the pick's
/// raw id.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct DogboneSkip {
    /// The pick.
    pub pick: Pick,
    /// Why.
    pub why: Why,
}

/// Why [`dogbone`] gave no body.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum DogboneCause {
    /// The radius is not finite, not above 0 or over [`MAX_SIZE`].
    Radius,
    /// The minimal style's gap is not finite, below 0 or over [`MAX_SIZE`].
    Gap,
    /// `max_angle` is not in (0, π].
    MaxAngle,
    /// `along` has no direction.
    Along,
    /// More than [`MAX_PICKS`] edges or faces.
    TooMany,
    /// The body has no such edge.
    NoEdge(EdgeId),
    /// The body has no such face.
    NoFace(FaceId),
    /// No frame for the relief at this edge: its geometry is degenerate.
    Frame(EdgeId),
    /// A relief cylinder was refused.
    Make(MakeError),
    /// The Boolean failed.
    Boolean(BooleanError),
    /// The cut changed nothing.
    Misses,
    /// No pick got a relief; each pick's reason, in pick order.
    NoRelief(Vec<DogboneSkip>),
    /// The result does not keep the contract.
    Contract(ContractError),
    /// The work budget ran out while the corners were read.
    Exhausted(Exhausted),
    /// Stopped while the corners were read.
    Cancelled,
}

impl From<Exhausted> for DogboneCause {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted(e)
    }
}

impl From<Stopped> for DogboneCause {
    fn from(_: Stopped) -> Self {
        Self::Cancelled
    }
}

impl DogboneCause {
    /// What the caller can do about it.
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::Make(e) => e.kind(),
            Self::Boolean(e) => e.kind(),
            Self::Contract(e) => e.kind(),
            Self::Frame(_) => ErrorKind::Defect,
            Self::Exhausted(e) => e.kind(),
            Self::Cancelled => ErrorKind::Cancelled,
            _ => ErrorKind::Refused,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub fn name(&self) -> &'static str {
        match self {
            Self::Radius => "radius",
            Self::Gap => "gap",
            Self::MaxAngle => "max_angle",
            Self::Along => "along",
            Self::TooMany => "too_many",
            Self::NoEdge(_) => "no_edge",
            Self::NoFace(_) => "no_face",
            Self::Frame(_) => "frame",
            Self::Make(e) => e.name(),
            Self::Boolean(e) => e.name(),
            Self::Misses => "misses",
            Self::NoRelief(_) => "no_relief",
            Self::Contract(e) => e.name(),
            Self::Exhausted(_) => "exhausted",
            Self::Cancelled => "cancelled",
        }
    }
}

impl fmt::Display for DogboneCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Radius => write!(f, "the radius is not in (0, {MAX_SIZE}] mm"),
            Self::Gap => write!(f, "the gap is not in [0, {MAX_SIZE}] mm"),
            Self::MaxAngle => f.write_str("the largest angle is not in (0, pi]"),
            Self::Along => f.write_str("the direction to keep to has no length"),
            Self::TooMany => write!(f, "more than {MAX_PICKS} edges or faces"),
            Self::NoEdge(e) => write!(f, "the body has no edge {}", e.raw()),
            Self::NoFace(x) => write!(f, "the body has no face {}", x.raw()),
            Self::Frame(e) => write!(f, "no frame for the relief at edge {}", e.raw()),
            Self::Make(e) => write!(f, "a relief cylinder was refused: {e}"),
            Self::Boolean(e) => write!(f, "the cut failed: {e}"),
            Self::Misses => f.write_str("the cut changed nothing"),
            Self::NoRelief(s) => write!(f, "none of the {} picks got a relief", s.len()),
            Self::Contract(e) => write!(f, "the result fails the contract: {e}"),
            Self::Exhausted(e) => write!(f, "{e}"),
            Self::Cancelled => f.write_str("stopped"),
        }
    }
}

/// A dogbone failure: the stage it stopped at, and why.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct DogboneError {
    /// Where.
    pub stage: Stage,
    /// Why.
    pub cause: DogboneCause,
}

impl DogboneError {
    /// What the caller can do about it.
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        self.cause.kind()
    }
}

impl fmt::Display for DogboneError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "dogbone ({}): {}", self.stage, self.cause)
    }
}

impl std::error::Error for DogboneError {}

fn fail(stage: Stage, cause: DogboneCause) -> DogboneError {
    DogboneError { stage, cause }
}

/// `body` with every corner of `params` relieved, in one subtraction of all the cylinders.
///
/// # Errors
///
/// At [`Stage::Params`]: [`DogboneCause::Radius`], [`DogboneCause::Gap`],
/// [`DogboneCause::MaxAngle`], [`DogboneCause::Along`], [`DogboneCause::TooMany`],
/// [`DogboneCause::NoEdge`], [`DogboneCause::NoFace`]. At [`Stage::Make`]:
/// [`DogboneCause::NoRelief`] when no pick got a relief, [`DogboneCause::Exhausted`] or
/// [`DogboneCause::Cancelled`] while the corners are read, [`DogboneCause::Frame`] or
/// [`DogboneCause::Make`] for a cylinder. At [`Stage::Boolean`]: the Boolean's failure, or
/// [`DogboneCause::Misses`]. At [`Stage::Contract`]: [`DogboneCause::Contract`].
///
/// The corners read, the cut and what tells the reliefs that took nothing spend one budget: the
/// report's work, or, of a refusal, what the scratch has as unreported.
pub fn dogbone(
    body: &Brep,
    params: &Dogbone,
    cx: &mut Cx<'_>,
) -> Result<Fabricated<DogboneSkip>, DogboneError> {
    let opts = checked(body, params)?;
    cx.own_budget(|budget, cx| dogbone_on(body, params, &opts, budget, cx))
}

/// [`dogbone`] of the checked options, on `budget`.
fn dogbone_on(
    body: &Brep,
    params: &Dogbone,
    opts: &Opts,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Fabricated<DogboneSkip>, DogboneError> {
    let zone = cx.doc.resolution().zone().mm();
    let mut meter = Meter {
        budget: &mut *budget,
        stop: cx.stop,
        trace: cx.trace,
    };
    let Plan { reliefs, mut skips } =
        plan(body, params, opts, zone, &mut meter).map_err(|e| fail(Stage::Make, e))?;
    if reliefs.is_empty() {
        return Err(fail(Stage::Make, DogboneCause::NoRelief(skips)));
    }
    let mut tools = Vec::with_capacity(reliefs.len());
    for (e, r) in &reliefs {
        let frame = Frame::new(r.base, r.axis, r.across)
            .ok_or_else(|| fail(Stage::Make, DogboneCause::Frame(*e)))?;
        let made = cylinder(
            &frame,
            Length::from_mm(opts.radius),
            Length::from_mm(r.height),
            cx,
        )
        .map_err(|e| fail(Stage::Make, DogboneCause::Make(e)))?;
        tools.push(made.body);
    }
    let refs: Vec<&Brep> = tools.iter().collect();
    let failed = |e| fail(Stage::Boolean, DogboneCause::Boolean(e));
    let settings = cx.settings.with_budget(budget.remaining());
    let mut rest = Cx::new(cx.doc, &settings, cx.scratch, cx.stop, cx.trace);
    let done = boolean_all(body, &refs, BooleanOp::Subtract, &mut rest)
        .map_err(|e| failed(of_all(e, budget)))?;
    budget.record(done.report.work);
    if done.changes.is_empty() {
        return Err(fail(Stage::Boolean, DogboneCause::Misses));
    }
    let Done {
        body: result,
        changes,
        report,
    } = done;
    let cut = Cut {
        body,
        result: &result,
        changes: &changes,
        radius: opts.radius,
        zone,
    };
    let idle = cut.idle(&reliefs, &tools, budget, cx).map_err(failed)?;
    skips.extend(idle.into_iter().map(|e| DogboneSkip {
        pick: Pick::Edge(e),
        why: Why::Corner(Corner::Overhang),
    }));
    let skipped = skips
        .into_iter()
        .map(|s| Skipped {
            item: match s.pick {
                Pick::Edge(e) => e.index(),
                Pick::Face(f) => f.index(),
            },
            round: 0,
            cause: s,
        })
        .collect();
    let report = Report::new(report.warnings, skipped, report.raised, budget.used());
    prove(body, Done::new(result, changes, report), cx)
        .map_err(|e| fail(Stage::Contract, DogboneCause::Contract(e)))
}

/// The failure of a Boolean run on what was left of `budget`: one that ran out names the limit of the
/// whole.
fn of_all(cause: BooleanError, budget: &Budget) -> BooleanError {
    match cause {
        BooleanError::Exhausted { .. } => BooleanError::Exhausted {
            limit: budget.limit(),
        },
        cause => cause,
    }
}

/// Why a corner has no relief to give: a reason of its own, or the end of the reading.
enum Left {
    Skip(Why),
    End(DogboneCause),
}

impl From<Why> for Left {
    fn from(why: Why) -> Self {
        Self::Skip(why)
    }
}

impl From<DogboneCause> for Left {
    fn from(cause: DogboneCause) -> Self {
        Self::End(cause)
    }
}

/// A pick's relief, or the reason it is skipped for; the end of the reading ends the operation.
fn asked(relief: Result<Relief, Left>) -> Result<Result<Relief, Why>, DogboneCause> {
    match relief {
        Ok(relief) => Ok(Ok(relief)),
        Err(Left::Skip(why)) => Ok(Err(why)),
        Err(Left::End(cause)) => Err(cause),
    }
}

/// The operation's budget and stop, for the reading of the corners.
struct Meter<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
    trace: &'a dyn Trace,
}

impl Meter<'_> {
    /// `work` units, before they are done.
    fn pay(&mut self, work: usize) -> Result<(), DogboneCause> {
        self.stop.check()?;
        Ok(self.budget.charge(work as u64)?)
    }
}

/// The checked options: the pin's `Options::checked` and the ops' argument checks.
struct Opts {
    radius: f64,
    style: Style,
    max_angle: f64,
    along: Option<Vec3>,
}

fn checked(body: &Brep, p: &Dogbone) -> Result<Opts, DogboneError> {
    let refuse = |c| fail(Stage::Params, c);
    if !(p.radius.is_finite() && p.radius > 0.0 && p.radius <= MAX_SIZE) {
        return Err(refuse(DogboneCause::Radius));
    }
    if let Style::Minimal { gap } = p.style
        && !(gap.is_finite() && (0.0..=MAX_SIZE).contains(&gap))
    {
        return Err(refuse(DogboneCause::Gap));
    }
    if !(p.max_angle.is_finite() && p.max_angle > 0.0 && p.max_angle <= core::f64::consts::PI) {
        return Err(refuse(DogboneCause::MaxAngle));
    }
    let along = match p.along {
        Some(a) => Some(
            a.normalized()
                .filter(|_| a.is_finite())
                .ok_or_else(|| refuse(DogboneCause::Along))?
                .as_vec(),
        ),
        None => None,
    };
    if p.edges.len() > MAX_PICKS || p.faces.len() > MAX_PICKS {
        return Err(refuse(DogboneCause::TooMany));
    }
    if let Some(e) = p.edges.iter().find(|e| body.edge(**e).is_none()) {
        return Err(refuse(DogboneCause::NoEdge(*e)));
    }
    if let Some(f) = p.faces.iter().find(|f| body.face(**f).is_none()) {
        return Err(refuse(DogboneCause::NoFace(*f)));
    }
    Ok(Opts {
        radius: p.radius,
        style: p.style,
        max_angle: p.max_angle,
        along,
    })
}

/// A relief cylinder: from `base` along unit `axis` for `height`; `across` is square to
/// the axis (the frame's x hint).
#[derive(Debug, Clone, Copy)]
struct Relief {
    base: Point3,
    axis: Vec3,
    across: Vec3,
    height: f64,
}

/// A wall of the cut on a cylinder, and two places on it as far apart along its axis as any read
/// of its edges.
struct CutWall<'a> {
    on: &'a Cylinder,
    ends: [Point3; 2],
}

impl Relief {
    /// Whether `wall` lies on this relief's cylinder, of radius `r`, to within `zone`, over some of
    /// its length: another relief's may lie on the same cylinder past its ends.
    fn holds(&self, wall: &CutWall<'_>, r: f64, zone: f64) -> bool {
        let frame = wall.on.frame();
        let (axis, off) = (frame.z().as_vec(), frame.origin() - self.base);
        let [a, b] = wall.ends.map(|p| (p - self.base).dot(self.axis));
        axis.cross(self.axis).length() * self.height <= zone
            && off.cross(axis).length() <= zone
            && (wall.on.radius().mm() - r).abs() <= zone
            && a.max(b).min(self.height) - a.min(b).max(0.0) > zone
    }
}

/// What the reliefs of radius `radius` made of `body` in one cut.
struct Cut<'a> {
    body: &'a Brep,
    result: &'a Brep,
    changes: &'a Changes,
    radius: f64,
    zone: f64,
}

impl Cut<'_> {
    /// The reliefs that took nothing, in the order of `reliefs`. One that left a wall in the cut took
    /// what was there. One that left none took nothing, as where another opening is beside the
    /// corner, or only what the others took: cut alone, it tells which. Every wall read and every
    /// cut is on `budget`.
    fn idle(
        &self,
        reliefs: &[(EdgeId, Relief)],
        tools: &[Brep],
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Vec<EdgeId>, BooleanError> {
        cx.trace.event(Event::Phase("dogbone.idle"));
        let stop = cx.stop;
        let pay = |budget: &mut Budget| -> Result<(), BooleanError> {
            stop.check()?;
            Ok(budget.charge(1)?)
        };
        let mut walls = Vec::new();
        for &(f, _) in &self.changes.faces.created {
            pay(budget)?;
            let Some(face) = self.result.face(f) else {
                continue;
            };
            let Surface::Cylinder(on) = face.surface() else {
                continue;
            };
            let axis = on.frame().z().as_vec();
            let mut ends: Option<[Point3; 2]> = None;
            for u in face.uses() {
                pay(budget)?;
                let edge = u.edge();
                let middle = match edge.shape() {
                    EdgeShape::Curve { curve, interval } => Some(curve.point(interval.mid())),
                    EdgeShape::Collapsed => None,
                };
                for p in [edge.start().point(), edge.end().point()]
                    .into_iter()
                    .chain(middle)
                {
                    let [low, high] = ends.unwrap_or([p; 2]);
                    let along = |q: Point3| (p - q).dot(axis);
                    ends = Some([
                        if along(low) < 0.0 { p } else { low },
                        if along(high) > 0.0 { p } else { high },
                    ]);
                }
            }
            if let Some(ends) = ends {
                walls.push(CutWall { on, ends });
            }
        }
        let mut idle = Vec::new();
        for ((e, relief), tool) in reliefs.iter().zip(tools) {
            let mut own = false;
            for wall in &walls {
                pay(budget)?;
                if relief.holds(wall, self.radius, self.zone) {
                    own = true;
                    break;
                }
            }
            if own {
                continue;
            }
            stop.check()?;
            let settings = cx.settings.with_budget(budget.remaining());
            let mut alone = Cx::new(cx.doc, &settings, cx.scratch, cx.stop, cx.trace);
            let made = boolean(self.body, tool, BooleanOp::Subtract, &mut alone);
            let made = made.map_err(|e| of_all(e, budget))?;
            budget.record(made.report.work);
            if made.changes.is_empty() {
                idle.push(*e);
            }
        }
        Ok(idle)
    }
}

/// What the picks come to: the reliefs to cut, and the picks that get none.
struct Plan {
    reliefs: Vec<(EdgeId, Relief)>,
    skips: Vec<DogboneSkip>,
}

/// The pin's `plan`: the picked edges first (one off the `along` axis is left for the
/// faces), then each picked face's corners along its normal, each edge once. A `NotAlong`
/// skip of an edge a face later relieved is dropped.
fn plan(
    body: &Brep,
    p: &Dogbone,
    o: &Opts,
    zone: f64,
    meter: &mut Meter<'_>,
) -> Result<Plan, DogboneCause> {
    let mut reliefs = Vec::new();
    let mut skips = Vec::new();
    let mut seen = BTreeSet::new();
    let mut off_axis = BTreeSet::new();
    let mut put = |e: EdgeId, r: Result<Relief, Why>, skips: &mut Vec<DogboneSkip>| match r {
        Ok(r) => reliefs.push((e, r)),
        Err(why) => skips.push(DogboneSkip {
            pick: Pick::Edge(e),
            why,
        }),
    };
    for &e in &p.edges {
        if seen.contains(&e) || off_axis.contains(&e) {
            continue;
        }
        let r = asked(relieve(body, e, o.along, o, zone, meter))?;
        if r.as_ref().err() == Some(&Why::NotAlong) {
            off_axis.insert(e);
        } else {
            seen.insert(e);
        }
        put(e, r, &mut skips);
    }
    for &f in &p.faces {
        let Ok(plane) = outward_plane(body, f) else {
            skips.push(DogboneSkip {
                pick: Pick::Face(f),
                why: Why::NotPlanar,
            });
            continue;
        };
        let corners = face_corners(body, f, plane.outward, meter)?;
        if corners.is_empty() {
            skips.push(DogboneSkip {
                pick: Pick::Face(f),
                why: Why::NoCorners,
            });
        }
        for e in corners {
            if !seen.insert(e) {
                continue;
            }
            let r = asked(relieve(body, e, Some(plane.outward), o, zone, meter))?;
            put(e, r, &mut skips);
        }
    }
    skips.retain(|s| {
        !(s.why == Why::NotAlong && matches!(s.pick, Pick::Edge(e) if seen.contains(&e)))
    });
    Ok(Plan { reliefs, skips })
}

/// The straight edges at `f`'s vertices that do not bound `f` and run along `axis`, in id
/// order.
fn face_corners(
    body: &Brep,
    f: FaceId,
    axis: Vec3,
    meter: &mut Meter<'_>,
) -> Result<BTreeSet<EdgeId>, DogboneCause> {
    let mut out = BTreeSet::new();
    let Some(face) = body.face(f) else {
        return Ok(out);
    };
    let (mut own, mut vertices) = (BTreeSet::new(), BTreeSet::new());
    for u in face.uses() {
        meter.pay(1)?;
        own.insert(u.edge().id());
        vertices.insert(u.start().id());
    }
    for v in vertices {
        let Some(vertex) = body.vertex(v) else {
            continue;
        };
        for edge in vertex.edges() {
            meter.pay(1)?;
            let id = edge.id();
            if own.contains(&id) || !is_line(edge.shape()) {
                continue;
            }
            let (a, b) = (edge.start().point(), edge.end().point());
            if lean(b - a, axis).is_some_and(|l| l <= AXIS_TOLERANCE) {
                out.insert(id);
            }
        }
    }
    Ok(out)
}

fn is_line(shape: &EdgeShape) -> bool {
    matches!(
        shape,
        EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        }
    )
}

/// The angle between the line of `along` and the line of `axis`, in [0, π/2]; `None` for a
/// direction of zero length.
fn lean(along: Vec3, axis: Vec3) -> Option<f64> {
    let off = along.angle_between(axis).ok()?;
    Some(off.min(core::f64::consts::PI - off))
}

/// One face at a corner edge: its outward normal, the direction from the edge into the
/// face, and its longest straight side edge at the corner (the pin's `wall_length`).
#[derive(Debug, Clone, Copy)]
struct Wall {
    outward: Vec3,
    into: Vec3,
    length: f64,
}

/// The pin's `relieve`: the relief of edge `e`, or why there is none.
fn relieve(
    body: &Brep,
    e: EdgeId,
    along: Option<Vec3>,
    o: &Opts,
    zone: f64,
    meter: &mut Meter<'_>,
) -> Result<Relief, Left> {
    let edge = body.edge(e).ok_or(Why::NotTwoFaces)?;
    if !is_line(edge.shape()) {
        return Err(Why::NotStraight.into());
    }
    let (start, end) = (edge.start(), edge.end());
    let (p0, p1) = (start.point(), end.point());
    let t = (p1 - p0).normalized().ok_or(Why::NotStraight)?.as_vec();
    if let Some(axis) = along
        && lean(t, axis).is_none_or(|l| l > AXIS_TOLERANCE)
    {
        return Err(Why::NotAlong.into());
    }
    let fins: Vec<_> = edge.fins().collect();
    let [fa, fb] = fins.as_slice() else {
        return Err(Why::NotTwoFaces.into());
    };
    if fa.face == fb.face {
        return Err(Why::NotTwoFaces.into());
    }
    let wa = wall(body, e, fa.face, fa.sense, t, meter)?.ok_or(Why::NotPlanar)?;
    let wb = wall(body, e, fb.face, fb.sense, t, meter)?.ok_or(Why::NotPlanar)?;
    let walls = [fa.face, fb.face];
    let ends = [
        end_faces(body, start.id(), walls, meter)?,
        end_faces(body, end.id(), walls, meter)?,
    ];
    meter.trace.event(Event::Phase("dogbone.ends"));
    edge_relief([p0, p1], t, [wa, wb], &ends, o, zone, meter)
}

/// Face `f` as a wall of edge `e` (unit direction `t`), the face's use of the edge running
/// in `sense`; `None` when the face is not planar or has no single material side.
fn wall(
    body: &Brep,
    e: EdgeId,
    f: FaceId,
    sense: Sense,
    t: Vec3,
    meter: &mut Meter<'_>,
) -> Result<Option<Wall>, DogboneCause> {
    let (Ok(plane), Some(face), Some(edge)) = (outward_plane(body, f), body.face(f), body.edge(e))
    else {
        return Ok(None);
    };
    let Surface::Plane(p) = face.surface() else {
        return Ok(None);
    };
    // A face lies left of its loops seen from its natural normal: the direction into the
    // face is natural × (the use's direction).
    let natural = p.frame().z().as_vec();
    let run = match sense {
        Sense::Forward => t,
        Sense::Reversed => -t,
    };
    let Some(into) = natural.cross(run).normalized() else {
        return Ok(None);
    };
    let (a, b) = (edge.start().id(), edge.end().id());
    let mut length = 0.0_f64;
    for u in face.uses() {
        meter.pay(1)?;
        let side = u.edge();
        let ends = side.ends();
        if side.id() != e && is_line(side.shape()) && ends.iter().any(|v| *v == a || *v == b) {
            length = length.max(side.start().point().distance(side.end().point()));
        }
    }
    Ok(Some(Wall {
        outward: plane.outward,
        into: into.as_vec(),
        length,
    }))
}

/// The outward normals of the faces at vertex `v` other than the two walls, in face id
/// order; `None` for a face that is not planar.
fn end_faces(
    body: &Brep,
    v: VertexId,
    walls: [FaceId; 2],
    meter: &mut Meter<'_>,
) -> Result<Vec<Option<Vec3>>, DogboneCause> {
    let Some(vertex) = body.vertex(v) else {
        return Ok(Vec::new());
    };
    let mut faces = BTreeSet::new();
    for edge in vertex.edges() {
        for fin in edge.fins() {
            meter.pay(1)?;
            if !walls.contains(&fin.face) {
                faces.insert(fin.face);
            }
        }
    }
    Ok(faces
        .into_iter()
        .map(|f| outward_plane(body, f).ok().map(|p| p.outward))
        .collect())
}

/// The pin's `edge_relief` (with `edge_corner` and `relief_cylinder`) for the edge from
/// `p[0]` to `p[1]`, unit direction `t`.
fn edge_relief(
    p: [Point3; 2],
    t: Vec3,
    walls: [Wall; 2],
    ends: &[Vec<Option<Vec3>>; 2],
    o: &Opts,
    zone: f64,
    meter: &mut Meter<'_>,
) -> Result<Relief, Left> {
    let [wa, wb] = walls;
    let side = wa.into.dot(wb.outward);
    if side.abs() <= STRAIGHT {
        return Err(Why::Smooth.into());
    }
    if side < 0.0 {
        return Err(Why::Corner(Corner::Convex).into());
    }
    let r = o.radius;
    let reach = r + match o.style {
        Style::Minimal { gap } => r + gap,
        Style::Normal | Style::TBone { .. } => r,
    };
    let [at_start, at_end] = ends;
    let [p0, p1] = p;
    let extend = [
        extension(-t, at_start, r, reach),
        extension(t, at_end, r, reach),
    ];
    if extend.iter().any(|e| *e > MAX_SIZE) {
        return Err(Why::Corner(Corner::TooLong).into());
    }
    let centre = wedge(wa, wb, t, o).map_err(Why::Corner)?;
    let [past_start, past_end] = extend;
    let short_of = |past: f64, out: Vec3, faces: &[Option<Vec3>]| {
        if past > 0.0 {
            0.0
        } else {
            pull_back(out, faces, centre, r)
        }
    };
    let before = short_of(past_start, -t, at_start);
    let after = short_of(past_end, t, at_end);
    let height = p0.distance(p1) + past_start + past_end - before - after;
    // How much of the cylinder's length lies in the body, at most, where it runs beyond the walls:
    // from its own end where it stops, to the end face where it runs out. The places the body has
    // there are the same for any slope, so the slopes that count are the furthest ones.
    let mut inside = height - past_start - past_end;
    if past_start > 0.0 || past_end > 0.0 {
        let mut slopes = |past: f64, out: Vec3, faces: &[Option<Vec3>]| {
            let mut all = Vec::new();
            if past > 0.0 {
                meter.pay(faces.len())?;
                all = rises(out, faces);
            }
            if all.is_empty() {
                all.push(Vec3::new(0.0, 0.0, 0.0));
            }
            Ok::<_, DogboneCause>(all)
        };
        let low = slopes(past_start, -t, at_start)?;
        let high = slopes(past_end, t, at_end)?;
        let across = [wa.into, t.cross(wa.into)];
        let most = greatest(
            &low,
            &high,
            across,
            |work| meter.pay(work),
            |g| furthest(g, walls, centre, r),
        )?;
        inside += most.unwrap_or(0.0);
    }
    if height <= zone || inside <= zone {
        return Err(Why::Corner(Corner::Overhang).into());
    }
    Ok(Relief {
        base: p0 + centre - t * past_start + t * before,
        axis: t,
        across: wa.into,
        height,
    })
}

/// The pin's `wedge_relief`: the circle's centre from the corner, square to the edge.
fn wedge(wa: Wall, wb: Wall, axis: Vec3, o: &Opts) -> Result<Vec3, Corner> {
    let (a, b) = (wa.into, wb.into);
    let angle = a.angle_between(b).map_err(|_| Corner::Unreached)?;
    if angle > o.max_angle + ANGLE_SLACK {
        return Err(Corner::TooOpen);
    }
    let r = o.radius;
    let bisector = (a + b).normalized().ok_or(Corner::Unreached)?.as_vec();
    let centre = match o.style {
        Style::Normal => bisector * r,
        Style::Minimal { gap } => bisector * (r + gap),
        Style::TBone { side } => {
            let (la, lb) = (wa.length, wb.length);
            let longer_is_a = if (la - lb).abs() <= EQUAL_LENGTHS * la.max(lb) {
                a.cross(b).dot(up(axis)) > 0.0
            } else {
                la > lb
            };
            let a_first = match side {
                Side::Longer => longer_is_a,
                Side::Shorter => !longer_is_a,
            };
            (if a_first { a } else { b }) * r
        }
    };
    if !bites(centre, a, r) && !bites(centre, b, r) {
        return Err(Corner::Unreached);
    }
    Ok(centre)
}

/// `axis` turned so its largest component (the first of equals) is positive.
fn up(axis: Vec3) -> Vec3 {
    let c = axis.to_array();
    let mut big = c[0];
    for v in &c[1..] {
        if v.abs() > big.abs() {
            big = *v;
        }
    }
    if big < 0.0 { -axis } else { axis }
}

/// Whether the circle of radius `r` about `centre` cuts the ray from the corner along unit
/// `d` over more than a rounding's chord.
fn bites(centre: Vec3, d: Vec3, r: f64) -> bool {
    let h = centre.dot(d);
    let disc = h * h - (centre.length_squared() - r * r);
    if disc < 0.0 {
        return false;
    }
    let root = disc.sqrt();
    let far = h + root;
    let near = (h - root).max(0.0);
    far - near > (8.0 * r * EFF_ZERO).sqrt()
}

/// How far past an end the cylinder runs: 0 at a blind end (a face not planar, or one not
/// facing out along `out`, the edge's direction out of this end); otherwise the radius
/// and `reach` up the steepest end face.
fn extension(out: Vec3, faces: &[Option<Vec3>], radius: f64, reach: f64) -> f64 {
    let mut steepest: Option<f64> = None;
    for outward in faces {
        let Some(slope) = outward.and_then(|n| end_slope(out, n)) else {
            return 0.0;
        };
        steepest = Some(steepest.map_or(slope, |s| s.max(slope)));
    }
    steepest.map_or(0.0, |slope| radius + reach * slope)
}

/// How the end faces rise along `out` over an open end, each as the vector whose product with a
/// place square to the edge is the face's height there over the corner.
fn rises(out: Vec3, faces: &[Option<Vec3>]) -> Vec<Vec3> {
    faces
        .iter()
        .flatten()
        .filter_map(|outward| {
            let n = outward.normalized()?.as_vec();
            let rise = out.dot(n);
            (rise > STRAIGHT).then(|| (out * rise - n) * (1.0 / rise))
        })
        .collect()
}

/// The largest product with `g` of a place in the circle of radius `r` about `centre` and beyond
/// either wall, where the body's stock is: at the circle's own furthest point, or, where that is
/// in the opening, at an end of what the circle has of a wall.
fn furthest(g: Vec3, walls: [Wall; 2], centre: Vec3, r: f64) -> f64 {
    let Some(way) = g.normalized() else {
        return 0.0;
    };
    let rim = centre + *way * r;
    if walls.iter().any(|w| rim.dot(w.outward) < 0.0) {
        return rim.dot(g);
    }
    walls
        .iter()
        .flat_map(|w| {
            let h = centre.dot(w.into);
            let root = (h * h - (centre.length_squared() - r * r)).max(0.0).sqrt();
            [h - root, h + root].map(|s| (w.into * s.max(0.0)).dot(g))
        })
        .fold(f64::NEG_INFINITY, f64::max)
}

/// The slope of an end face facing out along unit `out`: run over rise. `None` when the
/// face does not face out (it closes the end).
fn end_slope(out: Vec3, outward: Vec3) -> Option<f64> {
    let n = outward.normalized()?.as_vec();
    let rise = out.dot(n);
    if rise <= STRAIGHT {
        return None;
    }
    Some((n - out * rise).length() / rise)
}

/// How far to stop short of a blind end so the circle about `centre` does not cut under a
/// leaning closing face.
fn pull_back(out: Vec3, faces: &[Option<Vec3>], centre: Vec3, radius: f64) -> f64 {
    let mut back: f64 = 0.0;
    for outward in faces.iter().flatten() {
        if end_slope(out, *outward).is_some() {
            continue;
        }
        let Some(n) = outward.normalized().map(Vec3::from) else {
            continue;
        };
        let rise = out.dot(n);
        if rise.abs() <= STRAIGHT {
            continue;
        }
        let tilt = n - out * rise;
        let lift = radius * tilt.length() - tilt.dot(centre);
        back = back.max(lift.max(0.0) / rise.abs());
    }
    back
}

impl scx_brep::Located for DogboneCause {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NoEdge(c0) | Self::Frame(c0) => c0.loci(),
            Self::NoFace(c0) => c0.loci(),
            Self::Make(c0) => c0.loci(),
            Self::Boolean(c0) => c0.loci(),
            Self::NoRelief(c0) => c0.loci(),
            Self::Contract(c0) => c0.loci(),
            Self::Radius
            | Self::Gap
            | Self::MaxAngle
            | Self::Along
            | Self::TooMany
            | Self::Misses
            | Self::Exhausted(_)
            | Self::Cancelled => Vec::new(),
        }
    }
}

impl scx_brep::Located for DogboneError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        self.cause.loci()
    }
}

impl scx_brep::Located for DogboneSkip {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        self.pick.loci()
    }
}

impl scx_brep::Located for Pick {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Edge(c0) => c0.loci(),
            Self::Face(c0) => c0.loci(),
        }
    }
}
