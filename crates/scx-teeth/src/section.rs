// Derived from solidcore `solidcore/crates/solidcore/src/teeth/section.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (its own note, verbatim): Not upstream: SolidCraft's shaft spline, a kernel
// primitive because it computes geometry any client could use (docs/layers.md §1). No recursion.
// Inputs are hostile: a count of teeth no outline has, a curve that is not a spline, numbers that
// are not finite give a refusal or a plain answer, never a panic.
// Changes: segments are `scx_planar::Segment` (the pin's `Seg2`); a curve of the outline is the
// cubic spans of its certified fit ([`Piece::draw`]), not Bezier pieces of any degree to a
// tolerance (`fit::profile_pieces_typed`), and the whole loop's pieces come from an exact
// [`Outline`], turned by its exact [`Outline::turn`]. The floor is given as drawn pieces and the
// two corners are its ends (the pin passed both, and they could disagree); no `MAX_TEETH` or
// `MAX_LENGTH`; `outline_loop`'s `top` and `tolerance` arguments are gone (the largest circle is
// read off the arcs about the axis, the aim is `within`); a space too wide for a cutter is the
// refusal [`SectionRefusal::TooWide`], not `Ok(None)`; a piece is never dropped for being short
// (the pin's `1e-12` and `1e-9` floors on lines and arcs); `tooth_at` is `None` for no teeth or
// a number that is not one. The chamfer's section and `chamfer_plane` are the pin's, with a
// frame from `scx-num`. `Role` is a piece's [`Kind`] (a tip or a root is the caller's word for
// an arc; the outline knows a circle).
//! Tooth outlines as profiles a caller sweeps into tools: a whole outline as one closed loop of
//! profile segments ([`outline_loop`]), the section a cutter takes out of one tooth space where
//! it leaves a shaft ([`cutter_section`]), the whole cross-section of one tooth space out to a
//! circle about the axis ([`space_region`]), and the section of a chamfer's tool at the end of a
//! round face with the plane it is drawn in ([`chamfer_section`], [`chamfer_plane`]).
//!
//! A profile here is [`scx_planar::Segment`]: lines, arcs and cubic spans. An arc of an outline
//! stays an arc and a curve is the spans of its certified fit ([`Piece::draw`]); where two spans
//! of one curve meet is given with the profile ("joints") so a caller can sweep a run of them
//! into one face.

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, FrameError, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

use crate::error::{lengths, listed};
use crate::outline::{Outline, Piece};
use crate::spline::Drawn;
use crate::view::{SectionRefusal, ViewError};

/// The widest tooth space (radians, 170 degrees) one cutter's section reaches round: the
/// section's walls stand on the space's two corners along its middle line, which a space near
/// half a turn wide has no room for. A wider space has no cutter's section; it ends square
/// ([`space_region`]).
pub const MOST_SPACE: f64 = 170.0 * PI / 180.0;

/// What a piece of an outline is, by its geometry.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Kind {
    /// A straight piece.
    Line,
    /// A circular arc (a tip, a root, a hub's round).
    Arc,
    /// An external tooth's involute flank.
    Flank,
    /// An external tooth's root fillet.
    Fillet,
    /// A hub space's involute flank.
    HubFlank,
}

impl Piece {
    /// What the piece is, or `None` for a segment that is not a line or an arc.
    #[must_use]
    pub const fn kind(&self) -> Option<Kind> {
        match self {
            Self::Segment(Segment::Line { .. }) => Some(Kind::Line),
            Self::Segment(Segment::Arc { .. }) => Some(Kind::Arc),
            Self::Segment(_) => None,
            Self::Flank(..) => Some(Kind::Flank),
            Self::Fillet(..) => Some(Kind::Fillet),
            Self::HubFlank(..) => Some(Kind::HubFlank),
        }
    }
}

/// The number of the tooth whose top is nearest the angle `at` (radians), for a caller that
/// numbers a loop's pieces by their teeth ([`LoopPiece::middle`], [`LoopPiece::corner`]):
/// `teeth` teeth spaced evenly round the axis, tooth 0's top at the angle `zero`; the nearest
/// whole number of pitches from `zero`, counted round the axis. `None` where there are no teeth
/// or the angles are not numbers.
#[must_use]
pub fn tooth_at(teeth: u32, zero: f64, at: f64) -> Option<u32> {
    if teeth == 0 {
        return None;
    }
    let count = f64::from(teeth);
    let k = ((at - zero) / (TAU / count)).round().rem_euclid(count);
    if k.is_finite() {
        // Whole and below the count: the cast loses nothing.
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        Some((k as u32).min(teeth - 1))
    } else {
        None
    }
}

/// A piece of an outline as it lies in the whole loop.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LoopPiece {
    /// What the piece is.
    pub kind: Kind,
    /// An arc about the axis on the outline's largest circle (within the rounding of its
    /// radius).
    pub top: bool,
    /// The angle of its middle where it is a top; else 0, turned with its tooth.
    pub middle: f64,
    /// The angle of its start, where its first segment is a free-form curve that starts on the
    /// largest circle.
    pub corner: Option<f64>,
    /// The first of the loop's segments that are its.
    pub first: usize,
    /// How many of the loop's segments are its.
    pub segments: usize,
}

/// A whole outline as one closed loop of profile segments.
#[derive(Clone, Debug, PartialEq)]
pub struct OutlineLoop {
    /// The segments, counter-clockwise.
    pub segments: Vec<Segment>,
    /// Where two segments of one curve meet.
    pub joints: Vec<Point2>,
    /// The pieces of the outline, in the loop's order.
    pub pieces: Vec<LoopPiece>,
    /// A bound of the distance, at the same parameter, between the loop and the exact outline
    /// turned the same way: the drawn pieces' bounds, [`Outline::gap`] and the rounding of the
    /// turns.
    pub bound: f64,
}

/// `p` turned by `(cos, sin) = (c, s)`.
fn turn_point(p: Point2, c: f64, s: f64) -> Point2 {
    Point2::new(p.x * c - p.y * s, p.x * s + p.y * c)
}

/// A segment turned about the origin; `None` for a kind with no turn here.
fn turned(seg: &Segment, c: f64, s: f64) -> Option<Segment> {
    let t = |p| turn_point(p, c, s);
    Some(match *seg {
        Segment::Line { start, end } => Segment::line(t(start), t(end)),
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => Segment::arc(t(centre), t(start), t(end), sense),
        Segment::Cubic { start, c1, c2, end } => Segment::cubic(t(start), t(c1), t(c2), t(end)),
        _ => return None,
    })
}

/// The angle of `p` from the axis.
fn angle(p: Point2) -> f64 {
    fmath::atan2(p.y, p.x)
}

/// An arc's start angle, and its signed sweep.
fn arc_angles(seg: &Segment) -> Option<(f64, f64)> {
    let Segment::Arc {
        centre,
        start,
        end,
        sense,
    } = *seg
    else {
        return None;
    };
    let ts = angle(Point2::new(start.x - centre.x, start.y - centre.y));
    let te = angle(Point2::new(end.x - centre.x, end.y - centre.y));
    let sign = sense.sign();
    let w = if start == end {
        0.0
    } else {
        (sign * (te - ts)).rem_euclid(TAU)
    };
    Some((ts, sign * w))
}

/// The whole outline of `outline`, every tooth turned to its place by the exact
/// [`Outline::turn`] and the whole turned by `turn` radians, as one closed loop of profile
/// segments; each curve is drawn within `within` ([`Piece::draw`]).
///
/// The largest circle is the largest radius of the arcs about the axis: an arc about the axis
/// within the rounding of its radius of that is a top ([`LoopPiece::top`]).
///
/// # Errors
/// As [`Piece::draw`]; [`ViewError::NotDrawable`] for a piece that is a segment other than a line
/// or an arc; [`ViewError::NotFinite`] for a turn that is not a number; [`ViewError::TooMany`]
/// where the segments, joints and pieces of all the teeth together pass
/// [`MOST_ITEMS`](crate::MOST_ITEMS), before memory is taken for them.
pub fn outline_loop(
    outline: &Outline,
    turn: f64,
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<OutlineLoop, ViewError> {
    if !turn.is_finite() {
        return Err(ViewError::NotFinite);
    }
    let mut drawn = Vec::with_capacity(outline.tooth().len());
    let mut bound = outline.gap();
    for piece in outline.tooth() {
        let d = piece.draw(within, budget, stop)?;
        bound = bound.max(d.bound());
        drawn.push((piece.kind().ok_or(ViewError::NotDrawable)?, d));
    }
    // The arcs about the axis, and the largest radius among them.
    let on_axis = |s: &Segment| match s {
        Segment::Arc { centre, start, .. } if centre.x == 0.0 && centre.y == 0.0 => {
            Some(fmath::hypot(start.x, start.y))
        }
        _ => None,
    };
    let top = drawn
        .iter()
        .flat_map(|(_, d)| d.segments())
        .filter_map(on_axis)
        .fold(0.0_f64, f64::max);
    let near_top = |r: f64| (top - r).abs() <= 16.0 * f64::EPSILON * top;
    // One tooth's pieces, once: the segments, and each piece's place in them.
    let mut template: Vec<Segment> = Vec::new();
    let mut joints: Vec<Point2> = Vec::new();
    let mut one: Vec<LoopPiece> = Vec::new();
    for (kind, d) in &drawn {
        let first = template.len();
        let seg0 = d.segments().first();
        let is_top = matches!(kind, Kind::Arc) && seg0.and_then(on_axis).is_some_and(near_top);
        let middle = match seg0.and_then(arc_angles) {
            Some((ts, sweep)) if is_top => ts + sweep / 2.0,
            _ => 0.0,
        };
        let corner = seg0
            .map(Segment::start)
            .filter(|p| !matches!(kind, Kind::Line | Kind::Arc) && near_top(fmath::hypot(p.x, p.y)))
            .map(angle);
        template.extend_from_slice(d.segments());
        joints.extend(d.joints());
        one.push(LoopPiece {
            kind: *kind,
            top: is_top,
            middle,
            corner,
            first,
            segments: template.len() - first,
        });
    }
    let (st, ct) = fmath::sin_cos(turn);
    let radius = template
        .iter()
        .flat_map(|s| [s.start(), s.end()])
        .map(|p| fmath::hypot(p.x, p.y))
        .fold(0.0_f64, f64::max);
    // Each tooth is turned by the exact turn, then by `turn`: two rotations.
    bound = (bound + 2.0 * 16.0 * f64::EPSILON * radius).next_up();
    let teeth = outline.teeth();
    budget.charge(u64::from(teeth) * template.len() as u64)?;
    stop.check()?;
    const { assert!(listed::<Segment>() && listed::<Point2>() && listed::<LoopPiece>()) };
    let [all_segments, all_joints, all_pieces] =
        lengths(teeth, [template.len(), joints.len(), one.len()])?;
    let mut segments = Vec::with_capacity(all_segments);
    let mut turned_joints = Vec::with_capacity(all_joints);
    let mut pieces = Vec::with_capacity(all_pieces);
    for k in 0..teeth {
        stop.check()?;
        let [ck, sk] = outline.turn(k);
        let (c, s) = (ck * ct - sk * st, sk * ct + ck * st);
        let by = angle(Point2::new(c, s));
        let start = segments.len();
        for g in &template {
            segments.push(turned(g, c, s).ok_or(ViewError::NotDrawable)?);
        }
        turned_joints.extend(joints.iter().map(|&p| turn_point(p, c, s)));
        pieces.extend(one.iter().map(|p| LoopPiece {
            middle: p.middle + by,
            corner: p.corner.map(|a| a + by),
            first: start + p.first,
            ..*p
        }));
    }
    if !bound.is_finite() {
        return Err(ViewError::NotFinite);
    }
    Ok(OutlineLoop {
        segments,
        joints: turned_joints,
        pieces,
        bound,
    })
}

/// The floor of a tooth space as profile segments: each piece's segments in the floor's order,
/// how many each became, and where two segments of one curve meet.
fn floor_parts(floor: &[Drawn]) -> (Vec<Segment>, Vec<usize>, Vec<Point2>) {
    let mut segs = Vec::new();
    let mut spans = Vec::new();
    let mut joints = Vec::new();
    for d in floor {
        segs.extend_from_slice(d.segments());
        spans.push(d.segments().len());
        joints.extend(d.joints());
    }
    (segs, spans, joints)
}

/// The corners of a floor: where it starts (`after`, the corner of the tooth after the space)
/// and where it ends (`before`, the corner of the tooth before it).
fn corners(floor: &[Drawn]) -> Result<(Point2, Point2), SectionRefusal> {
    let after = floor
        .first()
        .and_then(|d| d.segments().first())
        .map(Segment::start);
    let before = floor
        .last()
        .and_then(|d| d.segments().last())
        .map(Segment::end);
    after.zip(before).ok_or(SectionRefusal::EmptyFloor)
}

/// The angle of the corner `before` about the axis and how wide the space is from it round to
/// the corner `after`, counter-clockwise (above 0, up to a full turn).
fn space_width(after: Point2, before: Point2) -> Result<(f64, f64), SectionRefusal> {
    let from = angle(before);
    let wide = (angle(after) - from).rem_euclid(TAU);
    if !(from.is_finite() && wide.is_finite()) {
        return Err(SectionRefusal::NotFinite);
    }
    if wide > 0.0 {
        Ok((from, wide))
    } else {
        Err(SectionRefusal::NoWidth)
    }
}

/// The section a cutter takes out of one tooth space where it leaves the shaft.
#[derive(Clone, Debug, PartialEq)]
pub struct CutterSection {
    /// The floor's segments in the floor's order, then three lines: the wall above the tooth
    /// before the space, the top, the wall above the tooth after it.
    pub segments: Vec<Segment>,
    /// How many of `segments` each piece of the space's floor became, in the floor's order.
    pub spans: Vec<usize>,
    /// The angle of the space's middle line.
    pub middle: f64,
    /// The corner of the tooth before the space, as it lies with the middle line on angle 0.
    pub from: [f64; 2],
    /// The corner of the tooth after the space, as it lies with the middle line on angle 0.
    pub to: [f64; 2],
    /// Where two spans of one curve meet.
    pub joints: Vec<Point2>,
    /// A point of the cutter's axis in the section's plane.
    pub axis_at: Point2,
    /// The direction of the cutter's axis in the section's plane.
    pub axis_dir: [f64; 2],
}

/// The section a cutter takes out of one tooth space where it leaves the shaft, on the plane
/// where the full depth ends: the space's own sides and bottom (`floor`: from the corner of the
/// tooth after the space, down its side, along the bottom and up to the corner of the tooth
/// before), then from those corners two walls along the space's middle line up to `out_to` from
/// the shaft's axis, and a top square to that line. Turned about the cutter's axis the walls are
/// flat, the top a cylinder, straight sides cones, arcs tori and each other curve a surface of
/// its own. With it: the angle of the middle line, the two corners as they lie with that line on
/// angle 0, and the cutter's axis in the section's plane, square to the middle line at `root`
/// plus `cutter_radius` from the shaft's axis.
///
/// # Errors
/// [`SectionRefusal::EmptyFloor`], [`SectionRefusal::NotFinite`] for corners whose angles are
/// not numbers, [`SectionRefusal::NoWidth`], and [`SectionRefusal::TooWide`] for a space as
/// wide as [`MOST_SPACE`] or more, which ends square ([`space_region`]).
pub fn cutter_section(
    floor: &[Drawn],
    root: f64,
    cutter_radius: f64,
    out_to: f64,
) -> Result<CutterSection, SectionRefusal> {
    let (after, before) = corners(floor)?;
    let (from, wide) = space_width(after, before)?;
    if wide >= MOST_SPACE {
        return Err(SectionRefusal::TooWide);
    }
    let middle = from + 0.5 * wide;
    let (s, c) = fmath::sin_cos(middle);
    let (mut segments, spans, joints) = floor_parts(floor);
    // Up from a corner along the middle line to `out_to` from the axis.
    let up = |p: Point2| {
        let rise = out_to - (p.x * c + p.y * s);
        Point2::new(p.x + rise * c, p.y + rise * s)
    };
    let (high_before, high_after) = (up(before), up(after));
    segments.push(Segment::line(before, high_before));
    segments.push(Segment::line(high_before, high_after));
    segments.push(Segment::line(high_after, after));
    // The corners as they lie with the middle line on angle 0: equal spaces are equal there.
    let local = |p: Point2| [p.x * c + p.y * s, p.y * c - p.x * s];
    Ok(CutterSection {
        segments,
        spans,
        middle,
        from: local(before),
        to: local(after),
        joints,
        axis_at: Point2::new((root + cutter_radius) * c, (root + cutter_radius) * s),
        axis_dir: [-s, c],
    })
}

/// The whole cross-section of one tooth space out to a circle about the axis,
/// counter-clockwise.
#[derive(Clone, Debug, PartialEq)]
pub struct SpaceRegion {
    /// The floor's segments in the floor's order, then three: the line out from the corner of
    /// the tooth before the space, the arc of the circle, the line in to the corner of the tooth
    /// after it.
    pub segments: Vec<Segment>,
    /// How many of `segments` each piece of the space's floor became, in the floor's order.
    pub spans: Vec<usize>,
    /// Where two spans of one curve meet.
    pub joints: Vec<Point2>,
}

/// The whole cross-section of one tooth space, for a space of any width below a full turn: the
/// space's own sides and bottom (`floor`, from the corner of the tooth after the space round to
/// the corner of the tooth before), a line from the last corner straight out from the axis to
/// the circle of radius `out_to` about it, that circle's arc round to the line out to the first
/// corner, and that line back in. Counter-clockwise. Swept along the axis it is what a space
/// that ends square takes out of the shaft.
///
/// # Errors
/// [`SectionRefusal::EmptyFloor`], [`SectionRefusal::NotFinite`], [`SectionRefusal::NoWidth`],
/// and [`SectionRefusal::CircleInside`] for a circle that does not lie outside both corners.
pub fn space_region(floor: &[Drawn], out_to: f64) -> Result<SpaceRegion, SectionRefusal> {
    let (after, before) = corners(floor)?;
    let (from, wide) = space_width(after, before)?;
    let corner = fmath::hypot(before.x, before.y).max(fmath::hypot(after.x, after.y));
    if !(out_to.is_finite() && out_to > corner) {
        return Err(SectionRefusal::CircleInside);
    }
    let (mut segments, spans, joints) = floor_parts(floor);
    // The circle's points straight out from each corner: the arc starts and ends there.
    let (s0, c0) = fmath::sin_cos(from);
    let (s1, c1) = fmath::sin_cos(from + wide);
    let out_before = Point2::new(out_to * c0, out_to * s0);
    let out_after = Point2::new(out_to * c1, out_to * s1);
    segments.push(Segment::line(before, out_before));
    segments.push(Segment::arc(
        Point2::new(0.0, 0.0),
        out_before,
        out_after,
        Sense::Forward,
    ));
    segments.push(Segment::line(out_after, after));
    Ok(SpaceRegion {
        segments,
        spans,
        joints,
    })
}

/// A chamfer at an end of a round face: the corner it takes off lies at `radius`, `past`
/// beyond the face's own end (the body's own end, where that lies further out).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct EndChamfer {
    /// The radius of the round face: the tops of a shaft's teeth, of a hub's.
    pub radius: f64,
    /// How far the chamfer runs across the end.
    pub radial: f64,
    /// How far the chamfer runs along the face.
    pub axial: f64,
    /// How far past the face's end the body's own end lies.
    pub past: f64,
    /// At a step, where the body runs on past the end: the tool stops at the end, and at this
    /// radius (a shaft's neck) where the chamfer would run deeper than the step.
    pub flush: Option<f64>,
}

/// The section of a chamfer's tool in a plane through the axis, counter-clockwise, and which of
/// its sides is the slope.
#[derive(Clone, Debug, PartialEq)]
pub struct ChamferSection {
    /// The corners of the section.
    pub points: Vec<Point2>,
    /// The side from `points[slope]` to the next corner is the slope.
    pub slope: usize,
}

/// Why a chamfer at the end of a round face has no tool's section.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum ChamferRefusal {
    /// A number of the chamfer, or the margin, is not finite.
    NotFinite,
    /// The chamfer runs no distance across the end or along the face, or the face has no
    /// radius.
    NoSize,
    /// At a step, the body past the end stands as high as the face (a shaft's neck at or above
    /// its radius, a bore's at or inside it): there is no corner to take off.
    NoCorner,
    /// The section would reach the axis or past it: the chamfer runs too far across the end.
    ReachesAxis,
}

impl core::fmt::Display for ChamferRefusal {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(match self {
            Self::NotFinite => "a number of the chamfer is not finite",
            Self::NoSize => "the chamfer or the face has no size",
            Self::NoCorner => "the step leaves no corner to take off",
            Self::ReachesAxis => "the chamfer's section reaches the axis",
        })
    }
}

impl std::error::Error for ChamferRefusal {}

/// The section of a chamfer's tool in a plane through the axis (x across from the axis, y along
/// the face from its end), counter-clockwise, and which of its sides is the slope. On a shaft
/// (`outside`) the tool takes the corner off the end, in from the radius; in a bore it widens
/// the entry, out from the radius. It reaches `margin` past the end and past the face, but for a
/// step, where it stops at the end.
///
/// # Errors
/// [`ChamferRefusal`]: a number that is not finite, a chamfer or face of no size, a step that
/// leaves no corner, and a section that would reach the axis.
pub fn chamfer_section(
    c: &EndChamfer,
    margin: f64,
    outside: bool,
) -> Result<ChamferSection, ChamferRefusal> {
    if !(c.radial.is_finite()
        && c.axial.is_finite()
        && c.past.is_finite()
        && c.radius.is_finite()
        && margin.is_finite())
    {
        return Err(ChamferRefusal::NotFinite);
    }
    if !(c.radial > 0.0 && c.axial > 0.0 && c.radius > 0.0) {
        return Err(ChamferRefusal::NoSize);
    }
    let more = margin / c.radial.min(c.axial);
    let sign = if outside { 1.0 } else { -1.0 };
    let pt = Point2::new;
    // The slope's two ends: on the end's plane, and on the face.
    let on_end = pt(c.radius - sign * c.radial, -c.past);
    let on_face = pt(c.radius, -c.past + c.axial);
    let along = [on_face.x - on_end.x, on_face.y - on_end.y];
    let top = pt(on_face.x + along[0] * more, on_face.y + along[1] * more);
    let low = if c.flush.is_some() {
        on_end
    } else {
        pt(on_end.x - along[0] * more, on_end.y - along[1] * more)
    };
    let corner = pt(top.x, low.y);
    // Where the body runs on past the end nearer than the slope comes to, the tool stops at its
    // surface.
    let stop = c.flush.filter(|neck| {
        if outside {
            *neck > low.x
        } else {
            *neck < low.x
        }
    });
    let (points, slope) = match (stop, outside) {
        (None, true) => (vec![low, corner, top], 2),
        (None, false) => (vec![corner, low, top], 1),
        (Some(neck), true) => {
            if neck >= c.radius {
                return Err(ChamferRefusal::NoCorner);
            }
            (
                vec![
                    pt(neck, low.y),
                    corner,
                    top,
                    pt(neck, low.y + c.axial * (neck - low.x) / c.radial),
                ],
                2,
            )
        }
        (Some(neck), false) => {
            if neck <= c.radius {
                return Err(ChamferRefusal::NoCorner);
            }
            (
                vec![
                    corner,
                    pt(neck, low.y),
                    pt(neck, low.y + c.axial * (low.x - neck) / c.radial),
                    top,
                ],
                2,
            )
        }
    };
    if !points.iter().all(|p| p.x.is_finite() && p.y.is_finite()) {
        return Err(ChamferRefusal::NotFinite);
    }
    if !points.iter().all(|p| p.x > 0.0) {
        return Err(ChamferRefusal::ReachesAxis);
    }
    Ok(ChamferSection { points, slope })
}

/// The plane through the axis a chamfer's section is drawn in, as a right-handed frame: its
/// origin that of `plane` (the plane square to the axis at the face's end), its x axis across
/// the shaft at the angle `seam` from the plane's x towards its y, its y axis along the axis
/// into the face (the plane's normal for [`Sense::Forward`], against it for
/// [`Sense::Reversed`]), so its z is `x × y`: the section's coordinates `(x, y)` are the frame's.
///
/// # Errors
/// [`FrameError`] where `seam` is not finite (the axes are then not a frame).
pub fn chamfer_plane(plane: &Frame, inward: Sense, seam: f64) -> Result<Frame, FrameError> {
    let (s, c) = fmath::sin_cos(seam);
    let (px, py) = (Vec3::from(plane.x()), Vec3::from(plane.y()));
    let x = px * c + py * s;
    let y = Vec3::from(plane.z()) * inward.sign();
    let o = plane.origin();
    Frame::from_axes(Point3::new(o.x, o.y, o.z), x, x.cross(y))
}

/// Half a turn: the width of a space past which a cutter's section reaches no further.
const _: () = assert!(MOST_SPACE < PI && MOST_SPACE > FRAC_PI_2);
