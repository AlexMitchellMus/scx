// Written for solidcorex. Apache-2.0.
//! The screw: a planar region turned about an axis in its plane while it rises along it,
//! and moved radially by a law, with one wall per profile segment and a planar cap at each
//! end (research 75 §3.6, task MK6; the pin's screw sweep).
//!
//! The region is in the frame's `x, y` plane and the axis is the frame's y axis through its
//! origin, as for [`revolve`](crate::revolve). A point `(x, y)` of the region is at radius
//! `rho = |x|` and height `h = y`. At the angle `theta` (right-handed about the axis, zero
//! at the region's own plane) it is at radius `rho + delta(theta)` and height
//! `h + pitch theta / (2 pi)`, where `delta` is the radial law.
//!
//! - **One motion for every wall.** The walls are procedural sweeps
//!   ([`scx_surface::Sweep`]) of one [`scx_surface::Screw`]. The screw chooses its own
//!   stations to hold its net within the resolution, so every wall's net has the same `u`
//!   knots. A profile vertex's path, the net's row through it
//!   ([`scx_surface::Screw::path`]), is the one edge that both walls beside it share.
//! - **Built exactly where it can be.** A line along the axis (its ends' radii within the
//!   resolution) sweeps a cylinder wherever the law holds its offset: the path rows lie on
//!   the cylinder exactly and the lines are its rulings. Every other wall is the procedural
//!   sweep, whose net turns exactly and lifts to within `approx` of the definition.
//! - **Faces.** A wall's face is a `uv` rectangle of its surface between two stations. It is
//!   bounded by the profile placed at each station (an exact line, or the arc's or circle's
//!   rational form) and by the paths of its two vertices. Every wall breaks at the law's
//!   angles, because the surface creases there. A cylinder face must stay under one turn.
//!   So when there are cylinders, every wall of [`Walls::Pieces`] and each cylinder wall of
//!   [`Walls::Joined`] also breaks at the station nearest each half turn. The other walls of
//!   [`Walls::Joined`] run on, their paths split where a cylinder's are.
//! - **Caps** are the region placed at each end of the turn, in the meridian planes there.
//! - **The fronts face away from the solid.** A hole sweeps an inner wall of the same
//!   shell, which the caps join to the outer walls.

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI, TAU};
use core::fmt;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::{Document, EdgeId, EdgeUse, FaceId, LoopRecord, UseGeom, VertexId};
use scx_curve::{Circle, Curve, Curve2, CurveError, Line, Line2};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{LoopId, Region, Segment, SegmentRef};
use scx_surface::{
    Cylinder, Plane, Procedural, ProceduralError, RadialLaw, Surface, SurfaceError, Sweep,
};

use crate::Made;
use crate::assembly::Assembly;
use crate::error::{Defect, MakeError, Refusal, Unsupported};

/// How a screw's walls are cut into faces along the turn.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Walls {
    /// Every wall breaks wherever any wall does: at the law's angles, and at each half turn
    /// when some wall is a cylinder.
    Pieces,
    /// A wall breaks only where it must: at the law's angles, and a cylinder wall also at
    /// each half turn (the app's joined spline walls).
    Joined,
}

/// A point of a screw's radial law.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LawPoint {
    /// Where the point is, in whole turns from the start, in `[0, turns]`.
    pub turn: f64,
    /// The offset (mm) away from the axis, along the radial direction.
    pub offset: f64,
}

/// The motion of a [`screw`].
#[derive(Debug, Clone, PartialEq)]
pub struct Screw {
    /// The rise along the axis per whole turn (mm). It is signed: positive is a right-hand
    /// screw about the frame's y axis.
    pub pitch: f64,
    /// How many turns (whole or not) the profile makes, above zero.
    pub turns: f64,
    /// The radial law: the offset is linear in the turn between its points and held beyond
    /// its ends. With no points there is no offset.
    pub law: Vec<LawPoint>,
    /// How the walls are cut into faces.
    pub walls: Walls,
}

/// Why a screw's motion is refused.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum ScrewFault {
    /// The pitch is not finite, or it is zero with no offset: that is a revolve.
    Pitch {
        /// The pitch given (mm).
        pitch: f64,
    },
    /// The turns are not finite or not above zero, or they move the profile's farthest
    /// point no more than the resolution.
    Turns {
        /// The turns given.
        turns: f64,
    },
    /// Law point `index` is not finite, lies outside `[0, turns]`, or does not come after
    /// the point before it.
    Law {
        /// The point.
        index: usize,
    },
    /// The profile, moved by the law, comes within the resolution of the axis or crosses
    /// it, at the segment `at`.
    Axis {
        /// The segment.
        at: SegmentRef,
    },
    /// The turn is a whole turn or more, and the profile is no less tall along the axis
    /// than the pitch by more than the resolution, so its coils would meet.
    Coils {
        /// The profile's extent along the axis (mm).
        height: f64,
        /// The pitch (mm).
        pitch: f64,
    },
    /// Holding the walls within the resolution needs more spans of the turn than are built.
    TooFine {
        /// The spans the turn needed when it stopped.
        spans: usize,
    },
}

impl ScrewFault {
    /// The stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Pitch { .. } => "pitch",
            Self::Turns { .. } => "turns",
            Self::Law { .. } => "law",
            Self::Axis { .. } => "axis",
            Self::Coils { .. } => "coils",
            Self::TooFine { .. } => "too_fine",
        }
    }
}

impl fmt::Display for ScrewFault {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::Pitch { pitch } => write!(
                f,
                "the pitch {pitch} mm is not finite, or is zero with no offset (a revolve)"
            ),
            Self::Turns { turns } => write!(
                f,
                "{turns} turns is not finite and above zero, or moves the profile no more than the resolution"
            ),
            Self::Law { index } => write!(
                f,
                "law point {index} is not finite, outside the turns, or not after the one before"
            ),
            Self::Axis { at } => write!(
                f,
                "{at} comes within the resolution of the axis, or crosses it"
            ),
            Self::Coils { height, pitch } => write!(
                f,
                "the profile is {height} mm tall along the axis, not less than the pitch {pitch} mm: the coils would meet"
            ),
            Self::TooFine { spans } => write!(
                f,
                "the turn needs more than {spans} spans to hold the walls within the resolution"
            ),
        }
    }
}

/// The faces of a [`screw`], by role.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ScrewFaces {
    /// The cap at the turn's start, its front facing back along the turn.
    pub start: FaceId,
    /// The cap at the turn's end.
    pub end: FaceId,
    /// The faces of each segment's wall along the turn, `[loop][segment][piece]`. Loop 0 is
    /// the outer loop and loop `1 + k` is hole `k`. Each segment is at its index as given
    /// to [`Region::new`], whichever way the region turned the loop, and its pieces run in
    /// the order of the turn.
    pub walls: Vec<Vec<Vec<FaceId>>>,
}

/// Turns `region`, placed in `frame`'s `x, y` plane, about `frame`'s y axis by `motion`: a
/// solid whose walls are the segments' screw sweeps and whose caps are the region at each
/// end.
///
/// The region lies on one side of the axis, and stays more than the resolution from it as
/// the law moves it.
///
/// # Errors
///
/// - [`Refusal::Resolution`] when the region was built at a resolution other than `doc`'s.
/// - [`Refusal::Screw`] for a motion that is refused ([`ScrewFault`]).
/// - [`Unsupported::Segment`] for a segment kind other than a line, an arc or a circle.
/// - A [`Defect`] when the body does not finish, or [`MakeError::Full`].
pub fn screw(
    region: &Region,
    frame: &Frame,
    motion: &Screw,
    doc: &Document,
) -> Result<Made<ScrewFaces>, MakeError> {
    let plan = Plan::new(region, frame, motion, *doc)?;
    let mut build = Build {
        plan: &plan,
        asm: Assembly::new(doc)?,
        vertices: BTreeMap::new(),
        profiles: BTreeMap::new(),
        paths: BTreeMap::new(),
    };
    let walls = build.walls()?;
    let start = build.cap(false)?;
    let end = build.cap(true)?;
    Ok(Made {
        body: build.asm.finish()?,
        faces: ScrewFaces { start, end, walls },
    })
}

const fn refused(fault: ScrewFault) -> MakeError {
    MakeError::Refused(Refusal::Screw(fault))
}

/// A procedural error from a motion already validated: only the spans' limit is the
/// caller's; anything else is our defect.
fn procedural(e: ProceduralError) -> MakeError {
    match e {
        ProceduralError::TooFine { spans } => refused(ScrewFault::TooFine { spans }),
        e => MakeError::Defect(Defect::Surface(SurfaceError::Procedural(e))),
    }
}

/// How a wall's profile is placed: its edge at a station.
#[derive(Debug, Clone)]
enum Form {
    /// The line from `a` to `b`, over `[0, 1]`.
    Line { a: Point3, b: Point3 },
    /// A rational form over `[0, 1]`: an arc's, or a circle's quarter arcs.
    Nurbs(NurbsCurve<3>),
}

/// One segment's wall, its generator running so the wall's front faces away from the
/// solid.
#[derive(Debug, Clone)]
struct WallPlan {
    /// The generator for the sweep and its range; its `v` runs over `[0, 1]`.
    generator: Curve,
    range: Extent1d,
    form: Form,
    /// The generator's start: the wall's first vertex, at angle zero.
    start: Point3,
    /// For a line along the axis, the cylinder's radius and sense.
    axial: Option<(f64, Sense)>,
}

/// The screw decided before anything is built.
struct Plan {
    origin: Point3,
    axis: Vec3,
    /// The radial direction at angle zero: the frame's x times the side.
    radial: Vec3,
    /// The rise per radian.
    lambda: f64,
    law: Option<RadialLaw>,
    motion: scx_surface::Screw,
    /// Each loop's walls, in the order the generators run.
    loops: Vec<Vec<WallPlan>>,
    /// Each loop's walls' given segment indices.
    given: Vec<Vec<usize>>,
    walls: Walls,
    /// The station indices every wall breaks at, and those a wall that also breaks at half
    /// turns breaks at.
    law_breaks: Vec<usize>,
    all_breaks: Vec<usize>,
}

/// The least and greatest of `x` (`dir` 0) or `y` (`dir` 1) a segment reaches; `None` for a
/// kind not swept here.
fn reach(s: &Segment, dir: usize) -> Option<(f64, f64)> {
    let coord = |p: Point2| if dir == 0 { p.x } else { p.y };
    match *s {
        Segment::Line { start, end } => {
            let (a, b) = (coord(start), coord(end));
            Some((a.min(b), a.max(b)))
        }
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let (first, last) = match sense {
                Sense::Forward => (start, end),
                Sense::Reversed => (end, start),
            };
            let r = 0.5 * (dist(first, centre) + dist(last, centre));
            let a0 = fmath::atan2(first.y - centre.y, first.x - centre.x);
            let sweep = ccw_sweep(first - centre, last - centre);
            let (lo_at, hi_at) = if dir == 0 {
                (PI, 0.0)
            } else {
                (-FRAC_PI_2, FRAC_PI_2)
            };
            let c = coord(centre);
            let (mut lo, mut hi) = (coord(first).min(coord(last)), coord(first).max(coord(last)));
            if within(hi_at, a0, sweep) {
                hi = hi.max(c + r);
            }
            if within(lo_at, a0, sweep) {
                lo = lo.min(c - r);
            }
            Some((lo, hi))
        }
        Segment::Circle { centre, radius, .. } => {
            let c = coord(centre);
            Some((c - radius, c + radius))
        }
        _ => None,
    }
}

fn dist(p: Point2, q: Point2) -> f64 {
    fmath::hypot(p.x - q.x, p.y - q.y)
}

/// The counter-clockwise angle from `u` to `w`, in `(0, 2 pi]`.
fn ccw_sweep(u: Vec2, w: Vec2) -> f64 {
    let s = fmath::atan2(u.x * w.y - u.y * w.x, u.x * w.x + u.y * w.y);
    if s <= 0.0 { s + TAU } else { s }
}

/// Whether the direction at angle `phi` lies strictly inside the counter-clockwise arc from
/// angle `a0` over `sweep`.
fn within(phi: f64, a0: f64, sweep: f64) -> bool {
    let off = (phi - a0).rem_euclid(TAU);
    off > 0.0 && off < sweep
}

impl Plan {
    #[allow(clippy::too_many_lines)]
    fn new(
        region: &Region,
        frame: &Frame,
        motion: &Screw,
        doc: Document,
    ) -> Result<Self, MakeError> {
        if region.resolution() != doc.resolution() {
            return Err(MakeError::Refused(Refusal::Resolution {
                region: region.resolution(),
                document: doc.resolution(),
            }));
        }
        let zone = doc.resolution().zone().mm();
        let Screw {
            pitch,
            turns,
            ref law,
            walls,
        } = *motion;
        if !pitch.is_finite() {
            return Err(refused(ScrewFault::Pitch { pitch }));
        }
        if !(turns.is_finite() && turns > 0.0) {
            return Err(refused(ScrewFault::Turns { turns }));
        }
        let mut before = f64::NEG_INFINITY;
        for (index, p) in law.iter().enumerate() {
            let ok = p.turn.is_finite()
                && p.offset.is_finite()
                && p.turn >= 0.0
                && p.turn <= turns
                && p.turn > before;
            if !ok {
                return Err(refused(ScrewFault::Law { index }));
            }
            before = p.turn;
        }
        if pitch == 0.0 && law.iter().all(|p| p.offset == 0.0) {
            return Err(refused(ScrewFault::Pitch { pitch }));
        }
        // The law's least and greatest offsets (held beyond its ends, so these bound it).
        let first = law.first().map_or(0.0, |p| p.offset);
        let (least, most) = law.iter().fold((first, first), |(lo, hi), p| {
            (lo.min(p.offset), hi.max(p.offset))
        });

        let loops: Vec<_> = core::iter::once(region.outer())
            .chain(region.holes())
            .collect();
        let turned: Vec<bool> = core::iter::once(region.outer_reversed())
            .chain(region.holes_reversed().iter().copied())
            .collect();
        let ids: Vec<LoopId> = core::iter::once(LoopId::Outer)
            .chain((0..region.holes().len()).map(LoopId::Hole))
            .collect();
        let refs = |l: usize, i: usize| {
            let n = loops.get(l).map_or(0, |lp| lp.segments().len());
            SegmentRef {
                in_loop: ids.get(l).copied().unwrap_or(LoopId::Outer),
                segment: if turned.get(l).copied().unwrap_or(false) {
                    n - 1 - i
                } else {
                    i
                },
            }
        };
        // Which side of the axis the region is on, how near and far it reaches, and its
        // height along the axis.
        let mut reaches = Vec::new();
        let (mut h_lo, mut h_hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for (l, lp) in loops.iter().enumerate() {
            for (i, s) in lp.segments().iter().enumerate() {
                let at = refs(l, i);
                let unsupported = MakeError::Unsupported(Unsupported::Segment(at));
                let x = reach(s, 0).ok_or_else(|| unsupported.clone())?;
                let y = reach(s, 1).ok_or(unsupported)?;
                h_lo = h_lo.min(y.0);
                h_hi = h_hi.max(y.1);
                reaches.push((at, x));
            }
        }
        let far = reaches.iter().fold(f64::MIN, |m, (_, (_, hi))| m.max(*hi));
        let side = if far > zone { 1.0 } else { -1.0 };
        let mut rho_max = 0.0_f64;
        for &(at, (lo, hi)) in &reaches {
            let (near, out) = if side > 0.0 { (lo, hi) } else { (-hi, -lo) };
            if near + least <= zone {
                return Err(refused(ScrewFault::Axis { at }));
            }
            rho_max = rho_max.max(out);
        }
        let total = TAU * turns;
        if total * (rho_max + most) <= zone {
            return Err(refused(ScrewFault::Turns { turns }));
        }
        let height = h_hi - h_lo;
        if total >= TAU && height >= pitch.abs() - zone {
            return Err(refused(ScrewFault::Coils { height, pitch }));
        }

        let origin = frame.origin();
        let axis = *frame.y();
        let radial = *frame.x() * side;
        let law = if law.is_empty() {
            None
        } else {
            Some(
                RadialLaw::new(
                    radial,
                    law.iter().map(|p| TAU * p.turn).collect(),
                    law.iter().map(|p| p.offset).collect(),
                )
                .map_err(procedural)?,
            )
        };
        let turn = Extent1d::new(0.0, total).ok_or(refused(ScrewFault::Turns { turns }))?;
        let screw =
            scx_surface::Screw::new(origin, axis, pitch, turn, law.clone(), doc.resolution())
                .map_err(procedural)?;

        // The walls, in the order the generators run: the loop's own on the `+x` side, the
        // other way round (each segment reversed) on the `-x` side, so the front of the
        // sweep faces away from the solid either way.
        let lift = |p: Point2| origin + *frame.x() * p.x + axis * p.y;
        let mut plans = Vec::with_capacity(loops.len());
        let mut given = Vec::with_capacity(loops.len());
        for (l, lp) in loops.iter().enumerate() {
            let n = lp.segments().len();
            let mut out = Vec::with_capacity(n);
            let mut idx = Vec::with_capacity(n);
            for w in 0..n {
                let i = if side > 0.0 { w } else { n - 1 - w };
                let at = refs(l, i);
                let s = lp
                    .segments()
                    .get(i)
                    .ok_or(MakeError::Defect(Defect::Interval))?;
                out.push(wall(s, at, side, zone, frame, &lift)?);
                idx.push(at.segment);
            }
            plans.push(out);
            given.push(idx);
        }

        // The breaks: the turn's ends and the law's angles inside it, which are stations;
        // with a cylinder, also the station nearest each half turn, unless it is within an
        // eighth of a turn of a law break.
        let stations = screw.stations();
        let last = stations.len().saturating_sub(1);
        let mut law_set = BTreeSet::from([0, last]);
        if let Some(l) = &law {
            for &a in l.angles() {
                if let Some(i) = stations.iter().position(|&s| s == a) {
                    law_set.insert(i);
                }
            }
        }
        let mut all_set = law_set.clone();
        if plans.iter().flatten().any(|w| w.axial.is_some()) {
            let mut k = 1.0;
            while k * PI < total {
                let half = k * PI;
                let near = (0..=last).min_by(|&a, &b| {
                    let d = |i: usize| (stations.get(i).copied().unwrap_or(f64::NAN) - half).abs();
                    d(a).total_cmp(&d(b))
                });
                if let Some(i) = near {
                    let s = stations.get(i).copied().unwrap_or(f64::NAN);
                    let clear = law_set.iter().all(|&j| {
                        (stations.get(j).copied().unwrap_or(f64::NAN) - s).abs() >= TAU / 16.0
                    });
                    if clear {
                        all_set.insert(i);
                    }
                }
                k += 1.0;
            }
        }
        Ok(Self {
            origin,
            axis,
            radial,
            lambda: pitch / TAU,
            law,
            motion: screw,
            loops: plans,
            given,
            walls,
            law_breaks: law_set.into_iter().collect(),
            all_breaks: all_set.into_iter().collect(),
        })
    }

    /// The station `i`'s angle.
    fn station(&self, i: usize) -> Result<f64, MakeError> {
        self.motion
            .stations()
            .get(i)
            .copied()
            .ok_or(MakeError::Defect(Defect::Interval))
    }

    /// Where the motion takes `p` (at angle zero) at the angle `t`.
    fn place(&self, p: Point3, t: f64) -> Point3 {
        let k = self.axis;
        let w = p - self.origin;
        let z = w.dot(k);
        let r = w - k * z;
        let (s, c) = fmath::sin_cos(t);
        let mut turned = r * c + k.cross(r) * s;
        if let Some(l) = &self.law {
            let e = self.radial;
            turned = turned + (e * c + k.cross(e) * s) * l.offset(t);
        }
        self.origin + k * (z + self.lambda * t) + turned
    }

    /// The radial direction at the angle `t`.
    fn radial_at(&self, t: f64) -> Vec3 {
        let (s, c) = fmath::sin_cos(t);
        self.radial * c + self.axis.cross(self.radial) * s
    }

    fn wall(&self, l: usize, w: usize) -> Result<&WallPlan, MakeError> {
        self.loops
            .get(l)
            .and_then(|lp| lp.get(w))
            .ok_or(MakeError::Defect(Defect::Interval))
    }

    fn count(&self, l: usize) -> usize {
        self.loops.get(l).map_or(0, Vec::len)
    }

    /// The stations wall `w` of loop `l` breaks at.
    fn breaks(&self, l: usize, w: usize) -> Result<&[usize], MakeError> {
        let wall = self.wall(l, w)?;
        Ok(if self.walls == Walls::Pieces || wall.axial.is_some() {
            &self.all_breaks
        } else {
            &self.law_breaks
        })
    }

    /// The stations the path of vertex `w` (the start of wall `w`, the end of the wall
    /// before it) breaks at: where either wall does.
    fn vertex_breaks(&self, l: usize, w: usize) -> Result<Vec<usize>, MakeError> {
        let n = self.count(l);
        let before = (w + n - 1) % n.max(1);
        let mut set: BTreeSet<usize> = self.breaks(l, w)?.iter().copied().collect();
        set.extend(self.breaks(l, before)?.iter().copied());
        Ok(set.into_iter().collect())
    }

    /// The cylinder of wall `wall` between stations `a` and `b`: a line along the axis
    /// where the law's offset is the same at both (the piece is within one stretch of it).
    fn cylinder(&self, wall: &WallPlan, a: f64, b: f64) -> Result<Option<Surface>, MakeError> {
        let Some((r, sense)) = wall.axial else {
            return Ok(None);
        };
        let d = match &self.law {
            None => 0.0,
            Some(l) => {
                let (d0, d1) = (l.offset(a), l.offset(b));
                if d0 != d1 {
                    return Ok(None);
                }
                d0
            }
        };
        let frame = Frame::new(self.origin, self.axis, self.radial)
            .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
        Ok(Some(Surface::Cylinder(Cylinder::new(
            frame,
            Length::from_mm(r + d),
            sense,
        )?)))
    }
}

/// Segment `s`'s wall, its generator run along the loop on the `+x` side (`side > 0`) and
/// against it on the `-x` side.
fn wall(
    s: &Segment,
    at: SegmentRef,
    side: f64,
    zone: f64,
    frame: &Frame,
    lift: &impl Fn(Point2) -> Point3,
) -> Result<WallPlan, MakeError> {
    let along = side > 0.0;
    let unit = Extent1d::new(0.0, 1.0).ok_or(MakeError::Defect(Defect::Interval))?;
    match *s {
        Segment::Line { start, end } => {
            let (p, q) = if along { (start, end) } else { (end, start) };
            let (a, b) = (lift(p), lift(q));
            let (rp, rq) = (side * p.x, side * q.x);
            let axial = ((rp - rq).abs() <= zone).then(|| {
                let sense = if q.y > p.y {
                    Sense::Forward
                } else {
                    Sense::Reversed
                };
                (0.5 * (rp + rq), sense)
            });
            Ok(WallPlan {
                generator: Curve::Line(Line::new(a, b - a)?),
                range: unit,
                form: Form::Line { a, b },
                start: a,
                axial,
            })
        }
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let (p, q, sense) = if along {
                (start, end, sense)
            } else {
                (end, start, sense.reversed())
            };
            let arc = arc_nurbs(centre, p, q, sense, lift)?;
            Ok(WallPlan {
                generator: Curve::Nurbs(Arc::new(arc.clone())),
                range: unit,
                form: Form::Nurbs(arc),
                start: lift(p),
                axial: None,
            })
        }
        Segment::Circle {
            centre,
            radius,
            sense,
        } => {
            let sense = if along { sense } else { sense.reversed() };
            let o = lift(centre);
            let cf = Frame::new(o, *frame.z(), *frame.x())
                .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
            let circle = Circle::new(cf, Length::from_mm(radius), sense)?;
            let a = *cf.x() * radius;
            let b = *cf.y() * (radius * sense.sign());
            let range = Extent1d::new(0.0, TAU).ok_or(MakeError::Defect(Defect::Interval))?;
            Ok(WallPlan {
                generator: Curve::Circle(circle),
                range,
                form: Form::Nurbs(circle_nurbs(o, a, b)?),
                start: o + a,
                axial: None,
            })
        }
        _ => Err(MakeError::Unsupported(Unsupported::Segment(at))),
    }
}

fn nurbs(knots: Vec<f64>, pts: Vec<Point3>, w: Vec<f64>) -> Result<NurbsCurve<3>, MakeError> {
    let k = KnotVector::new(2, knots)
        .map_err(|e| MakeError::Defect(Defect::Curve(CurveError::Nurbs(e))))?;
    NurbsCurve::new(k, pts.iter().map(|p| p.to_array()).collect(), Some(w))
        .map_err(|e| MakeError::Defect(Defect::Curve(CurveError::Nurbs(e))))
}

/// The arc about `c` from `p` to `q` in `sense`, lifted to space: rational quadratic pieces
/// of equal angle, at most a quarter turn each, over `[0, 1]`, its ends `p` and `q`
/// exactly.
fn arc_nurbs(
    c: Point2,
    p: Point2,
    q: Point2,
    sense: Sense,
    lift: &impl Fn(Point2) -> Point3,
) -> Result<NurbsCurve<3>, MakeError> {
    let r = 0.5 * (dist(p, c) + dist(q, c));
    let a0 = fmath::atan2(p.y - c.y, p.x - c.x);
    let ccw = ccw_sweep(p - c, q - c);
    let sweep = match sense {
        Sense::Forward => ccw,
        Sense::Reversed => ccw - TAU,
    };
    let n = ((sweep.abs() / FRAC_PI_2) - 1e-9).ceil().max(1.0) as usize;
    let d = sweep / n as f64;
    let h = fmath::cos(0.5 * d);
    let at = |a: f64, s: f64| {
        let (sn, cs) = fmath::sin_cos(a);
        lift(Point2::new(c.x + s * cs, c.y + s * sn))
    };
    let mut knots = vec![0.0; 3];
    let mut pts = Vec::with_capacity(2 * n + 1);
    let mut w = Vec::with_capacity(2 * n + 1);
    for i in 0..n {
        let a = a0 + d * i as f64;
        pts.push(if i == 0 { lift(p) } else { at(a, r) });
        w.push(1.0);
        pts.push(at(a + 0.5 * d, r / h));
        w.push(h);
        if i > 0 {
            let k = i as f64 / n as f64;
            knots.extend([k, k]);
        }
    }
    pts.push(lift(q));
    w.push(1.0);
    knots.extend([1.0; 3]);
    nurbs(knots, pts, w)
}

/// The circle `o + a cos + b sin` as its four standard rational quarter arcs over `[0, 1]`:
/// a procedural sweep's own form of a circle generator, the parameter its quarter-arc one.
fn circle_nurbs(o: Point3, a: Vec3, b: Vec3) -> Result<NurbsCurve<3>, MakeError> {
    let cs = [
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
        (-1.0, 1.0),
        (-1.0, 0.0),
        (-1.0, -1.0),
        (0.0, -1.0),
        (1.0, -1.0),
        (1.0, 0.0),
    ];
    let pts = cs.iter().map(|&(c, s)| o + a * c + b * s).collect();
    let w = (0..9)
        .map(|i| if i % 2 == 0 { 1.0 } else { FRAC_1_SQRT_2 })
        .collect();
    let knots = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    nurbs(knots, pts, w)
}

/// The body being written from a plan.
struct Build<'p, 'd> {
    plan: &'p Plan,
    asm: Assembly<'d>,
    /// By `(loop, wall, station)`: the vertex at the start of a wall's profile.
    vertices: BTreeMap<(usize, usize, usize), VertexId>,
    /// By `(loop, wall, station)`: a wall's profile placed at a station, running with its
    /// generator.
    profiles: BTreeMap<(usize, usize, usize), EdgeId>,
    /// By `(loop, wall)`: the path of the wall's first vertex, its edges by the station
    /// each starts at, with the station it ends at.
    paths: BTreeMap<(usize, usize), BTreeMap<usize, (EdgeId, usize)>>,
}

impl Build<'_, '_> {
    fn vertex(&mut self, l: usize, w: usize, i: usize) -> Result<VertexId, MakeError> {
        let w = w % self.plan.count(l).max(1);
        if let Some(&v) = self.vertices.get(&(l, w, i)) {
            return Ok(v);
        }
        let t = self.plan.station(i)?;
        let p = self.plan.place(self.plan.wall(l, w)?.start, t);
        let v = self.asm.vertex(p)?;
        self.vertices.insert((l, w, i), v);
        Ok(v)
    }

    /// Wall `w`'s profile at station `i`.
    fn profile(&mut self, l: usize, w: usize, i: usize) -> Result<EdgeId, MakeError> {
        if let Some(&e) = self.profiles.get(&(l, w, i)) {
            return Ok(e);
        }
        let t = self.plan.station(i)?;
        let ends = [self.vertex(l, w, i)?, self.vertex(l, w + 1, i)?];
        let plan = self.plan;
        let curve = match &plan.wall(l, w)?.form {
            Form::Line { a, b } => {
                let (a, b) = (plan.place(*a, t), plan.place(*b, t));
                Curve::Line(Line::new(a, b - a)?)
            }
            Form::Nurbs(n) => {
                let pts = n
                    .points()
                    .iter()
                    .map(|&p| plan.place(Point3::from_array(p), t).to_array())
                    .collect();
                let c = NurbsCurve::new(
                    n.knot_vector().clone(),
                    pts,
                    n.weights().map(<[f64]>::to_vec),
                )
                .map_err(CurveError::Nurbs)?;
                Curve::Nurbs(Arc::new(c))
            }
        };
        let unit = Extent1d::new(0.0, 1.0).ok_or(MakeError::Defect(Defect::Interval))?;
        let e = self.asm.edge(curve, unit, ends)?;
        self.profiles.insert((l, w, i), e);
        Ok(e)
    }

    /// The path edges of vertex `w` from station `a` to station `b`, in order, with their
    /// intervals.
    fn path(
        &mut self,
        l: usize,
        w: usize,
        a: usize,
        b: usize,
    ) -> Result<Vec<(EdgeId, Extent1d)>, MakeError> {
        let w = w % self.plan.count(l).max(1);
        if !self.paths.contains_key(&(l, w)) {
            let plan = self.plan;
            let row = plan
                .motion
                .path(plan.wall(l, w)?.start)
                .map_err(procedural)?;
            let row = Curve::Nurbs(Arc::new(row));
            let breaks = plan.vertex_breaks(l, w)?;
            let mut edges = BTreeMap::new();
            for pair in breaks.windows(2) {
                let &[i, j] = pair else { continue };
                let ends = [self.vertex(l, w, i)?, self.vertex(l, w, j)?];
                let interval = Extent1d::new(plan.station(i)?, plan.station(j)?)
                    .ok_or(MakeError::Defect(Defect::Interval))?;
                let e = self.asm.edge(row.clone(), interval, ends)?;
                edges.insert(i, (e, j));
            }
            self.paths.insert((l, w), edges);
        }
        let edges = self
            .paths
            .get(&(l, w))
            .ok_or(MakeError::Defect(Defect::Interval))?;
        let mut out = Vec::new();
        let mut at = a;
        while at < b {
            let &(e, next) = edges.get(&at).ok_or(MakeError::Defect(Defect::Interval))?;
            let interval = Extent1d::new(self.plan.station(at)?, self.plan.station(next)?)
                .ok_or(MakeError::Defect(Defect::Interval))?;
            out.push((e, interval));
            at = next;
        }
        Ok(out)
    }

    /// Every wall's faces, `[loop][given segment][piece]`.
    fn walls(&mut self) -> Result<Vec<Vec<Vec<FaceId>>>, MakeError> {
        let plan = self.plan;
        let mut out = Vec::with_capacity(plan.loops.len());
        for l in 0..plan.loops.len() {
            let n = plan.count(l);
            let mut faces = vec![Vec::new(); n];
            for w in 0..n {
                let pieces = self.wall_faces(l, w)?;
                let given = plan
                    .given
                    .get(l)
                    .and_then(|g| g.get(w))
                    .copied()
                    .ok_or(MakeError::Defect(Defect::Interval))?;
                if let Some(slot) = faces.get_mut(given) {
                    *slot = pieces;
                }
            }
            out.push(faces);
        }
        Ok(out)
    }

    /// Wall `w`'s faces along the turn.
    fn wall_faces(&mut self, l: usize, w: usize) -> Result<Vec<FaceId>, MakeError> {
        let plan = self.plan;
        let wall = plan.wall(l, w)?;
        let breaks = plan.breaks(l, w)?.to_vec();
        let mut sweep: Option<Surface> = None;
        let mut out = Vec::with_capacity(breaks.len().saturating_sub(1));
        for pair in breaks.windows(2) {
            let &[a, b] = pair else { continue };
            let (ta, tb) = (plan.station(a)?, plan.station(b)?);
            let bottom = self.path(l, w, a, b)?;
            let top = self.path(l, w + 1, a, b)?;
            let right = self.profile(l, w, b)?;
            let left = self.profile(l, w, a)?;
            if let Some(cyl) = plan.cylinder(wall, ta, tb)? {
                let mut uses: Vec<(EdgeId, Sense)> =
                    bottom.iter().map(|&(e, _)| (e, Sense::Forward)).collect();
                uses.push((right, Sense::Forward));
                uses.extend(top.iter().rev().map(|&(e, _)| (e, Sense::Reversed)));
                uses.push((left, Sense::Reversed));
                out.push(self.asm.face(cyl, &[uses])?);
                continue;
            }
            let surface = match &sweep {
                Some(s) => s.clone(),
                None => {
                    let s = Sweep::new(&wall.generator, wall.range, plan.motion.clone())
                        .and_then(Procedural::new)
                        .map_err(procedural)?;
                    let s = Surface::Procedural(Arc::new(s));
                    sweep = Some(s.clone());
                    s
                }
            };
            // The rectangle `[ta, tb] x [0, 1]` counter-clockwise in uv.
            let along_u = |v: f64| Line2::new(Point2::new(0.0, v), Vec2::new(1.0, 0.0));
            let along_v = |u: f64| Line2::new(Point2::new(u, 0.0), Vec2::new(0.0, 1.0));
            let unit = Extent1d::new(0.0, 1.0).ok_or(MakeError::Defect(Defect::Interval))?;
            let pc = |curve: Line2, interval: Extent1d| UseGeom::Pcurve {
                curve: Curve2::Line(curve),
                interval,
            };
            let mut uses = Vec::with_capacity(bottom.len() + top.len() + 2);
            for &(e, iv) in &bottom {
                uses.push(EdgeUse::new(e, Sense::Forward, pc(along_u(0.0)?, iv)));
            }
            uses.push(EdgeUse::new(right, Sense::Forward, pc(along_v(tb)?, unit)));
            for &(e, iv) in top.iter().rev() {
                uses.push(EdgeUse::new(e, Sense::Reversed, pc(along_u(1.0)?, iv)));
            }
            uses.push(EdgeUse::new(left, Sense::Reversed, pc(along_v(ta)?, unit)));
            out.push(
                self.asm
                    .face_records(surface, vec![LoopRecord::new(uses)])?,
            );
        }
        Ok(out)
    }

    /// The cap at the turn's start (`end` false) or its end: the region placed there, in
    /// the meridian plane, its front facing back along the turn at the start and on along
    /// it at the end.
    fn cap(&mut self, end: bool) -> Result<FaceId, MakeError> {
        let plan = self.plan;
        let i = if end {
            plan.all_breaks.last().copied().unwrap_or(0)
        } else {
            0
        };
        let radial = plan.radial_at(plan.station(i)?);
        let normal = if end {
            plan.axis.cross(radial)
        } else {
            radial.cross(plan.axis)
        };
        let frame =
            Frame::new(plan.origin, normal, radial).ok_or(MakeError::Defect(Defect::PlaneFrame))?;
        // Seen from the start cap's front the half-plane's `(rho, h)` turn
        // counter-clockwise, so its loops run with the generators; the end cap's against.
        let mut loops = Vec::with_capacity(plan.loops.len());
        for l in 0..plan.loops.len() {
            let mut uses = Vec::with_capacity(plan.count(l));
            for w in 0..plan.count(l) {
                uses.push((self.profile(l, w, i)?, Sense::Forward));
            }
            if end {
                uses.reverse();
                for u in &mut uses {
                    u.1 = u.1.reversed();
                }
            }
            loops.push(uses);
        }
        self.asm.face(Surface::Plane(Plane::new(frame)), &loops)
    }
}
