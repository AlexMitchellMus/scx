// Written for solidcorex. Apache-2.0.
//! [`finger_joint`]: interlocking fingers cut where two plates cross (PT1201).
//!
//! Each plate's axis is its dominant pair of opposed planar faces. The joint line runs
//! along both plates' faces (the cross product of the two axes). Each solid region of the
//! plates' intersection is split along the line into `2 count + 1` equal segments.
//! The first plate keeps the even segments and the second keeps the odd ones (the other
//! way round when `inverted`). Every segment a plate does not keep becomes a box tool:
//! - along the line, the segment widened by the clearance;
//! - across the plate, its whole thickness;
//! - along the other plate, the overlap's depth.
//!
//! `edge_offset` moves the inner cuts in from the ends of the overlap. The two outer
//! segments grow by the offset.
//!
//! Each plate's tools are cut in one n-ary Boolean, so the result is two bodies whose
//! fingers mesh. For square plates with no clearance, an overlap that is not its own box
//! (a stepped footprint) clips the tools to the overlap first. All of a plate's tools are
//! clipped in one union and one intersection.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `solidcore::finger_joint::{ANGULAR_TOLERANCE, MINIMUM_SEGMENT}` | private `ANGULAR_TOLERANCE`; the shortest segment is the document's zone (the pin's `1e-6` mm is under it) |
//! | `solidcore::finger_joint::Interval` | private `Interval` |
//! | `solidcore::finger_joint::{normal_dot, joint_line}` | in [`finger_joint`] ([`FingerCause::Parallel`]) |
//! | `solidcore::finger_joint::plate_axis` | private `plate_axis` ([`FingerCause::Axis`]), the sign made canonical |
//! | `solidcore::finger_joint::frame` | private `frame`: `scx_num::frame::Frame` |
//! | `solidcore::finger_joint::{bounds_center, bounds_size}` | private `Span`, the region's exact extent from its vertices |
//! | `solidcore::finger_joint::cutter_box` | private `cutter`: a `scx_make::block`; the margin across the plate is ten zones |
//! | `solidcore::finger_joint::{pattern, allowances}` | private `pattern` ([`FingerCause::Short`], [`FingerCause::Offset`], [`FingerCause::ClearanceWidth`]); `allowances` returns the segments, nothing is changed in place |
//! | `solidcore_ops::finger_joint::pair_tools` | [`finger_joint`]: the tools, and the cuts the caller made |
//! | `solidcore_ops::finger_joint::{pattern_in_frame, cutters_in_frame}` | private `region_tools` |
//! | `solidcore_ops::finger_joint::compound_tools` | one `scx_boolean::boolean_all` per plate |
//! | `solidcore_ops::finger_joint::pair_intersects` | not ported: `scx_boolean::boolean` with `Intersect` is the check |
//! | `solidcore_ops::finger_joint::Failure` | [`FingerError`]: the step and a typed cause |
//! | world transforms (`first_world`, `second_world`, `feature_world`) | not taken: both plates are given in one frame |
//! | `Ok(None)` for parallel or apart plates | refused: [`FingerCause::Parallel`], [`FingerCause::Apart`] |

use core::fmt;

use scx_bodyq::outward_plane;
use scx_boolean::{BooleanError, BooleanOp, NoItems, boolean, boolean_all};
use scx_brep::op::Cx;
use scx_brep::{Brep, Region};
use scx_check::ContractError;
use scx_make::{MakeError, block};
use scx_mass::{MassError, RelAccuracy, face_area};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_record::{ReadError, Record, Sink, Source, WriteError};
use scx_surface::Surface;

use crate::{Fabricated, Kind, Parameters, Stage, prove};

/// The most fingers per plate.
pub const MAX_FINGERS: u32 = 64;

/// The pin's angle test, as a cosine's distance from 1: plate faces count as one direction,
/// and two plates as square, within it.
const ANGULAR_TOLERANCE: f64 = 1.0e-6;

/// Below this the two plate axes are parallel (the length of their cross product).
const PARALLEL: f64 = 1.0e-4;

/// The relative accuracy of the face areas that choose a plate's axis.
const AREA_ACCURACY: f64 = 1.0e-9;

/// The finger joint's parameters (R24).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FingerJoint {
    /// Fingers on the first plate: 1 to [`MAX_FINGERS`]. The overlap is split into
    /// `2 count + 1` segments.
    pub count: u32,
    /// The gap between meshing fingers, in mm: at least 0 and less than a segment.
    pub clearance: f64,
    /// How far the inner cuts sit in from the overlap's ends, in mm: at least 0.
    pub edge_offset: f64,
    /// Whether the first plate keeps the odd segments instead of the even ones.
    pub inverted: bool,
}

impl Record for FingerJoint {
    fn put<S: Sink>(&self, w: &mut S) -> Result<(), WriteError> {
        w.u32(self.count);
        w.f64(self.clearance)?;
        w.f64(self.edge_offset)?;
        w.bool(self.inverted);
        Ok(())
    }

    fn take<R: Source>(r: &mut R) -> Result<Self, ReadError> {
        Ok(Self {
            count: r.u32()?,
            clearance: r.f64()?,
            edge_offset: r.f64()?,
            inverted: r.bool()?,
        })
    }
}

impl Parameters for FingerJoint {
    const KIND: Kind = Kind::FingerJoint;
}

/// Which plate.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Plate {
    /// The first.
    First,
    /// The second.
    Second,
}

/// Why [`finger_joint`] gave no bodies.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum FingerCause {
    /// `count` is 0 or over [`MAX_FINGERS`].
    Count,
    /// The clearance is not finite or below 0.
    Clearance,
    /// The edge offset is not finite or below 0, or leaves a segment no longer than the
    /// zone.
    Offset,
    /// A plate has no single dominant pair of opposed planar faces.
    Axis(Plate),
    /// A face's area was not measured.
    Area(MassError),
    /// The plates are parallel: no joint line.
    Parallel,
    /// The plates do not overlap.
    Apart,
    /// The overlap has a face that is not planar: its extent along the line is not read
    /// exactly (owed).
    Curved,
    /// The overlap is too short for the fingers: a segment no longer than the zone.
    Short,
    /// The clearance is a segment wide or wider.
    ClearanceWidth,
    /// No frame along the joint line.
    Frame,
    /// A tool block was refused.
    Make(MakeError),
    /// A Boolean failed.
    Boolean(BooleanError),
    /// The cut changed nothing on this plate.
    Misses(Plate),
    /// A plate's result does not keep the contract.
    Contract(Plate, ContractError),
}

impl FingerCause {
    /// What the caller can do about it.
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::Area(e) => e.kind(),
            Self::Contract(_, e) => e.kind(),
            Self::Make(e) => e.kind(),
            Self::Boolean(e) => e.kind(),
            Self::Curved => ErrorKind::Unsupported,
            Self::Frame => ErrorKind::Defect,
            _ => ErrorKind::Refused,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub fn name(&self) -> &'static str {
        match self {
            Self::Count => "count",
            Self::Clearance => "clearance",
            Self::Offset => "offset",
            Self::Axis(_) => "axis",
            Self::Area(e) => e.name(),
            Self::Parallel => "parallel",
            Self::Apart => "apart",
            Self::Curved => "curved",
            Self::Short => "short",
            Self::ClearanceWidth => "clearance_width",
            Self::Frame => "frame",
            Self::Make(e) => e.name(),
            Self::Boolean(e) => e.name(),
            Self::Misses(_) => "misses",
            Self::Contract(_, e) => e.name(),
        }
    }
}

impl fmt::Display for Plate {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::First => "the first plate",
            Self::Second => "the second plate",
        })
    }
}

impl fmt::Display for FingerCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Count => write!(f, "the finger count is not in 1 to {MAX_FINGERS}"),
            Self::Clearance => f.write_str("the clearance is not finite and at least 0"),
            Self::Offset => {
                f.write_str("the edge offset is not finite and at least 0, or leaves no segment")
            }
            Self::Axis(p) => write!(f, "{p} has no one dominant pair of opposed planar faces"),
            Self::Area(e) => write!(f, "a face's area was not measured: {e}"),
            Self::Parallel => f.write_str("the plates are parallel"),
            Self::Apart => f.write_str("the plates do not overlap"),
            Self::Curved => f.write_str("the overlap has a face that is not planar"),
            Self::Short => f.write_str("the overlap is too short for the fingers"),
            Self::ClearanceWidth => f.write_str("the clearance is a segment wide or wider"),
            Self::Frame => f.write_str("no frame along the joint line"),
            Self::Make(e) => write!(f, "a tool block was refused: {e}"),
            Self::Boolean(e) => write!(f, "a cut failed: {e}"),
            Self::Misses(p) => write!(f, "the cut changed nothing on {p}"),
            Self::Contract(p, e) => write!(f, "{p} fails the contract: {e}"),
        }
    }
}

/// A finger joint failure: the stage it stopped at, and why.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct FingerError {
    /// Where.
    pub stage: Stage,
    /// Why.
    pub cause: FingerCause,
}

impl FingerError {
    /// What the caller can do about it.
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        self.cause.kind()
    }
}

impl fmt::Display for FingerError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "finger joint ({}): {}", self.stage, self.cause)
    }
}

impl std::error::Error for FingerError {}

fn fail(stage: Stage, cause: FingerCause) -> FingerError {
    FingerError { stage, cause }
}

/// The two plates with their fingers cut.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct Jointed {
    /// The first plate.
    pub first: Fabricated<NoItems>,
    /// The second plate.
    pub second: Fabricated<NoItems>,
}

/// One segment along the joint line, in the frame's x.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Interval {
    start: f64,
    end: f64,
    retained_by_first: bool,
}

/// Plates `first` and `second`, given in one frame, with fingers cut where they cross: one
/// intersection, then one subtraction per plate (with one union and one intersection more
/// per plate when the tools are clipped to a stepped overlap).
///
/// # Errors
///
/// At [`Stage::Params`]: [`FingerCause::Count`], [`FingerCause::Clearance`],
/// [`FingerCause::Offset`], [`FingerCause::Axis`], [`FingerCause::Area`],
/// [`FingerCause::Parallel`]. At [`Stage::Select`]: [`FingerCause::Apart`],
/// [`FingerCause::Curved`], [`FingerCause::Short`], [`FingerCause::Offset`],
/// [`FingerCause::ClearanceWidth`]. At [`Stage::Make`]: [`FingerCause::Frame`],
/// [`FingerCause::Make`]. At [`Stage::Boolean`]: the Boolean's failure, or
/// [`FingerCause::Misses`]. At [`Stage::Contract`]: [`FingerCause::Contract`].
pub fn finger_joint(
    first: &Brep,
    second: &Brep,
    params: &FingerJoint,
    cx: &mut Cx<'_>,
) -> Result<Jointed, FingerError> {
    let p = *params;
    let refuse = |c| fail(Stage::Params, c);
    if p.count == 0 || p.count > MAX_FINGERS {
        return Err(refuse(FingerCause::Count));
    }
    if !(p.clearance.is_finite() && p.clearance >= 0.0) {
        return Err(refuse(FingerCause::Clearance));
    }
    if !(p.edge_offset.is_finite() && p.edge_offset >= 0.0) {
        return Err(refuse(FingerCause::Offset));
    }
    let n1 = plate_axis(first, cx)?.ok_or_else(|| refuse(FingerCause::Axis(Plate::First)))?;
    let n2 = plate_axis(second, cx)?.ok_or_else(|| refuse(FingerCause::Axis(Plate::Second)))?;
    let cross = n1.cross(n2);
    if cross.length() <= PARALLEL {
        return Err(refuse(FingerCause::Parallel));
    }
    let line = up(cross
        .normalized()
        .ok_or_else(|| refuse(FingerCause::Parallel))?
        .as_vec());
    let square = n1.dot(n2).abs() <= ANGULAR_TOLERANCE;
    let clip = p.clearance == 0.0 && square;
    let zone = cx.doc.resolution().zone().mm();

    let overlap = boolean(first, second, BooleanOp::Intersect, cx)
        .map_err(|e| fail(Stage::Boolean, FingerCause::Boolean(e)))?;
    let mut plates = [
        Tools::new(first, n1, !p.inverted),
        Tools::new(second, n2, p.inverted),
    ];
    let mut any = false;
    for region in overlap.body.regions().filter(|r| r.is_solid()) {
        any = true;
        let points = region_points(region)?;
        let Some(world) = Span::of(points.iter().copied(), Point3::to_vec) else {
            return Err(fail(Stage::Select, FingerCause::Apart));
        };
        let origin = world.mid();
        for plate in &mut plates {
            region_tools(plate, region, &points, origin, line, &p, clip, zone, cx)?;
        }
    }
    if !any {
        return Err(fail(Stage::Select, FingerCause::Apart));
    }
    let [a, b] = plates;
    let first = cut(first, a, &overlap.body, Plate::First, cx)?;
    let second = cut(second, b, &overlap.body, Plate::Second, cx)?;
    Ok(Jointed { first, second })
}

/// One plate's tools: those cut as they are, and those clipped to the overlap first.
struct Tools<'a> {
    body: &'a Brep,
    normal: Vec3,
    /// Whether this plate keeps the segments the first plate keeps.
    keeps_first: bool,
    plain: Vec<Brep>,
    clipped: Vec<Brep>,
}

impl<'a> Tools<'a> {
    fn new(body: &'a Brep, normal: Vec3, keeps_first: bool) -> Self {
        Self {
            body,
            normal,
            keeps_first,
            plain: Vec::new(),
            clipped: Vec::new(),
        }
    }
}

/// The corners of the box `[lo, hi]` of some points along three axes.
#[derive(Debug, Clone, Copy)]
struct Span {
    lo: [f64; 3],
    hi: [f64; 3],
}

impl Span {
    /// The extent of `points` mapped to coordinates by `at`; `None` for no points.
    fn of<I: Iterator<Item = Point3>>(points: I, at: impl Fn(Point3) -> Vec3) -> Option<Self> {
        let mut s: Option<Self> = None;
        for q in points {
            let c = at(q).to_array();
            s = Some(match s {
                None => Self { lo: c, hi: c },
                Some(mut s) => {
                    for (i, v) in c.into_iter().enumerate() {
                        if let (Some(lo), Some(hi)) = (s.lo.get_mut(i), s.hi.get_mut(i)) {
                            *lo = lo.min(v);
                            *hi = hi.max(v);
                        }
                    }
                    s
                }
            });
        }
        s
    }

    fn mid(&self) -> Point3 {
        let [a, b, c] = self.lo;
        let [x, y, z] = self.hi;
        Point3::new(a + (x - a) * 0.5, b + (y - b) * 0.5, c + (z - c) * 0.5)
    }
}

/// The vertices of a solid region of the overlap, refused when a face is not planar (its
/// extent is then not its vertices').
fn region_points(region: Region<'_>) -> Result<Vec<Point3>, FingerError> {
    let mut points = Vec::new();
    for shell in region.shells() {
        for (face, _) in shell.faces() {
            if !matches!(face.surface(), Surface::Plane(_)) {
                return Err(fail(Stage::Select, FingerCause::Curved));
            }
            points.extend(face.uses().map(|u| u.start().point()));
        }
    }
    Ok(points)
}

/// The pin's `pattern_in_frame` and `cutters_in_frame` for one region and one plate.
fn region_tools(
    plate: &mut Tools<'_>,
    region: Region<'_>,
    points: &[Point3],
    origin: Point3,
    line: Vec3,
    p: &FingerJoint,
    clip: bool,
    zone: f64,
    cx: &mut Cx<'_>,
) -> Result<(), FingerError> {
    let frame = frame(line, plate.normal, origin)?;
    let axes = [frame.x().as_vec(), frame.y().as_vec(), frame.z().as_vec()];
    let local = |q: Point3| {
        let d = q - origin;
        Vec3::new(d.dot(axes[0]), d.dot(axes[1]), d.dot(axes[2]))
    };
    let Some(over) = Span::of(points.iter().copied(), local) else {
        return Ok(());
    };
    // Across the plate: its whole thickness. The body's axis box is wider than the plate
    // when the plate leans, which only carries the tool further into the air.
    let Some(bx) = plate.body.bounding_box() else {
        return Err(fail(Stage::Select, FingerCause::Apart));
    };
    let [y0, y1] = bx.span_along(origin, axes[1]);
    let span = [over.lo[0], over.hi[0]];
    let intervals = pattern(span, p.count, p.edge_offset, p.clearance, zone)?;
    let clip = clip && !is_box(region, &axes, origin, &over, zone);
    let margin = 10.0 * zone;
    let half = p.clearance * 0.5;
    for i in intervals {
        if i.retained_by_first == plate.keeps_first {
            continue;
        }
        let lo = [i.start - half, y0 - margin, over.lo[2] - half];
        let hi = [i.end + half, y1 + margin, over.hi[2] + half];
        let corner = origin + axes[0] * lo[0] + axes[1] * lo[1] + axes[2] * lo[2];
        let at = Frame::new(corner, axes[2], axes[0])
            .ok_or_else(|| fail(Stage::Make, FingerCause::Frame))?;
        let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]].map(Length::from_mm);
        let tool = block(&at, size, cx)
            .map_err(|e| fail(Stage::Make, FingerCause::Make(e)))?
            .body;
        if clip {
            plate.clipped.push(tool);
        } else {
            plate.plain.push(tool);
        }
    }
    Ok(())
}

/// The pin's `frame`: x along the joint line, y along the plate's normal made square to it,
/// z = x × y, at `origin`.
fn frame(line: Vec3, normal: Vec3, origin: Point3) -> Result<Frame, FingerError> {
    let bad = || fail(Stage::Make, FingerCause::Frame);
    let x = line.normalized().ok_or_else(bad)?.as_vec();
    let y = (normal - x * normal.dot(x))
        .normalized()
        .ok_or_else(bad)?
        .as_vec();
    let z = x.cross(y);
    Frame::new(origin, z, x).ok_or_else(bad)
}

/// Whether the region is its own box in the frame `axes` at `origin`: every face planar,
/// square to an axis and on the box's bound (the pin subtracts the region from its box and
/// asks whether anything is left).
fn is_box(region: Region<'_>, axes: &[Vec3; 3], origin: Point3, over: &Span, zone: f64) -> bool {
    for shell in region.shells() {
        for (face, _) in shell.faces() {
            let Surface::Plane(plane) = face.surface() else {
                return false;
            };
            let n = plane.frame().z().as_vec();
            let on = plane.frame().origin() - origin;
            let flat =
                axes.iter().enumerate().any(|(k, a)| {
                    let at = on.dot(*a);
                    n.dot(*a).abs() >= 1.0 - ANGULAR_TOLERANCE
                        && over.lo.get(k).zip(over.hi.get(k)).is_some_and(|(lo, hi)| {
                            (at - lo).abs() <= zone || (at - hi).abs() <= zone
                        })
                });
            if !flat {
                return false;
            }
        }
    }
    true
}

/// The pin's `pattern` then `allowances`: `2 count + 1` segments over `span`, the inner
/// ones moved in by `offset`, each checked against the zone and the clearance.
fn pattern(
    span: [f64; 2],
    count: u32,
    offset: f64,
    clearance: f64,
    zone: f64,
) -> Result<Vec<Interval>, FingerError> {
    let refuse = |c| fail(Stage::Select, c);
    let [start, end] = span;
    let slots = 2 * count + 1;
    let n = f64::from(slots);
    let plain = (end - start) / n;
    if !plain.is_finite() || plain <= zone {
        return Err(refuse(FingerCause::Short));
    }
    let width = (end - start - offset * 2.0) / n;
    if !width.is_finite() || width <= zone {
        return Err(refuse(FingerCause::Offset));
    }
    if clearance >= width {
        return Err(refuse(FingerCause::ClearanceWidth));
    }
    Ok((0..slots)
        .map(|i| {
            let k = f64::from(i);
            Interval {
                start: start + width * k + if i > 0 { offset } else { 0.0 },
                end: start + width * (k + 1.0) + offset + if i + 1 == slots { offset } else { 0.0 },
                retained_by_first: i % 2 == 0,
            }
        })
        .collect())
}

/// The pin's `plate_axis`: the direction whose same-facing and opposite-facing planar
/// areas have the largest lesser sum; `None` when none has area on both sides or a
/// direction not along it does as well. The sign is made canonical ([`up`]).
fn plate_axis(body: &Brep, cx: &mut Cx<'_>) -> Result<Option<Vec3>, FingerError> {
    let accuracy =
        RelAccuracy::new(AREA_ACCURACY).map_err(|e| fail(Stage::Params, FingerCause::Area(e)))?;
    let mut planar: Vec<(Vec3, f64)> = Vec::new();
    for face in body.faces() {
        let Ok(plane) = outward_plane(body, face.id()) else {
            continue;
        };
        let Some(n) = plane.outward.normalized() else {
            continue;
        };
        let mut budget = cx.budget();
        let area = face_area(face, accuracy, cx.scratch, &mut budget, cx.stop)
            .map_err(|e| fail(Stage::Params, FingerCause::Area(e)))?;
        if let Some(owed) = area.owed {
            // scx's own integration retry made the area (PF1222).
            cx.scratch.owe(owed, None);
        }
        let area = area.value;
        planar.push((n.as_vec(), area));
    }
    let score = |normal: Vec3| {
        let (mut same, mut opposite) = (0.0, 0.0);
        for (other, area) in &planar {
            let cosine = normal.dot(*other);
            if cosine > 1.0 - ANGULAR_TOLERANCE {
                same += area;
            } else if cosine < -1.0 + ANGULAR_TOLERANCE {
                opposite += area;
            }
        }
        f64::min(same, opposite)
    };
    let Some((best, best_score)) = planar
        .iter()
        .map(|(n, _)| (*n, score(*n)))
        .max_by(|a, b| a.1.total_cmp(&b.1))
    else {
        return Ok(None);
    };
    if best_score <= 0.0 {
        return Ok(None);
    }
    let rival = planar.iter().any(|(n, _)| {
        n.dot(best).abs() < 1.0 - ANGULAR_TOLERANCE
            && score(*n) >= best_score * (1.0 - ANGULAR_TOLERANCE)
    });
    Ok((!rival).then(|| up(best)))
}

/// `v` turned so its largest component (the first of equals) is positive.
fn up(v: Vec3) -> Vec3 {
    let c = v.to_array();
    let mut big = c[0];
    for x in &c[1..] {
        if x.abs() > big.abs() {
            big = *x;
        }
    }
    if big < 0.0 { -v } else { v }
}

/// Plate `body` less its tools, in one subtraction; the clipped tools first united and
/// intersected with the overlap.
fn cut(
    body: &Brep,
    tools: Tools<'_>,
    overlap: &Brep,
    plate: Plate,
    cx: &mut Cx<'_>,
) -> Result<Fabricated<NoItems>, FingerError> {
    let boolean_fail = |e| fail(Stage::Boolean, FingerCause::Boolean(e));
    let Tools { plain, clipped, .. } = tools;
    let mut all = plain;
    let mut work = 0u64;
    if let Some((head, rest)) = clipped.split_first() {
        let rest: Vec<&Brep> = rest.iter().collect();
        let united = boolean_all(head, &rest, BooleanOp::Union, cx).map_err(boolean_fail)?;
        let within =
            boolean(overlap, &united.body, BooleanOp::Intersect, cx).map_err(boolean_fail)?;
        work = united.report.work.saturating_add(within.report.work);
        if within.body.regions().any(Region::is_solid) {
            all.push(within.body);
        }
    }
    if all.is_empty() {
        return Err(fail(Stage::Boolean, FingerCause::Misses(plate)));
    }
    let refs: Vec<&Brep> = all.iter().collect();
    let mut done = boolean_all(body, &refs, BooleanOp::Subtract, cx).map_err(boolean_fail)?;
    if done.changes.is_empty() {
        return Err(fail(Stage::Boolean, FingerCause::Misses(plate)));
    }
    done.report.work = done.report.work.saturating_add(work);
    prove(body, done, cx).map_err(|e| fail(Stage::Contract, FingerCause::Contract(plate, e)))
}
