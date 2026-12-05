// Written for solidcorex. Apache-2.0.
//! [`sweep_point_path`]: a planar region swept along a [`PointPath`], free-form spans included
//! (research 88 `PT41c`; the pin's `point_path::sweep_point_path_with`).
//!
//! A path of lines and arcs only is `scx_make::sweep` along [`PointPath::path`], exact. A path
//! with a free-form span (a drawn spline's Catmull-Rom spans, an edge's ellipse or NURBS spans)
//! has no closed form of its frame (`scx_surface::frames`), and goes the pin's way: the pin
//! joins the path into one B-spline and hands it to SMLib's curve sweep
//! (`nurbs::srf_adv::create_sweep_scale`), which samples the path, carries a frame from sample
//! to sample, places the profile at stations and skins the sections. Here:
//!
//! - **The frame** is the path's rotation-minimising frame integrated by double reflection
//!   (Wang, Juettler, Zheng and Liu, ACM TOG 27, 2008; the rule `scx_surface::frames` uses in
//!   closed form) over [`SUBSTEPS`] steps between stations, starting from the profile plane's
//!   own axes.
//! - **The stations** are `scx_make::fractions`' convention: one per degree of the tangent's
//!   turn plus the twist, between `MIN_SKIN_STATIONS` and `MAX_SKIN_STATIONS`, evenly in arc
//!   length, every joint of the path included. Each is placed by the sweep's own shape laws
//!   (`scx_make::placement_at`: orientation, twist, end scale).
//! - **The walls** are the loft through the placed sections (`scx_make::loft::loft`), whose
//!   certificate bounds the skin's distance from each section; the holes of the region are
//!   lofted the same way and subtracted in one Boolean each.
//! - **A closed path** (its end within the zone of its start; the pin's `ends_meet` and
//!   `sweep_ends_coincide`) must close smoothly, or its closing join is a
//!   [`PathSweepCause::Corner`]. Its last section must come back onto its first: the frame
//!   carried round a path that does not lie in a plane comes back turned about the tangent,
//!   and that turn is spread evenly over the path before the laws place the profile
//!   (`scx_surface::frames::spread_closing`, the pin's `create_b_vectors_closing`, #18117).
//!   A twist or end scale law that leaves the profile off itself by more than the zone is
//!   `Refusal::ClosedTurned` (the pin has no such law here; its stitch would leave those ends
//!   free). The last section is then the first one, each loop's tube the
//!   sheet lofted round through them (`scx_make::loft::loft_sheet`, which closes a sheet whose
//!   last section is its first) and sewn into a solid (`scx_stitch::sew`, the pin's
//!   `stitch_faces`), and no caps.
//!
//! The answer is [`Basis::Sampled`] with [`Owed::PathSkin`]: nothing bounds the integrated
//! frame's drift or the skin between stations (the pin's sweep returns no bound either).
//!
//! | pin | here |
//! |---|---|
//! | `point_path::sweep_point_path_with`, `sweep_path::smlib_sweep_points` | [`sweep_point_path`] (1 to 1000 segments) |
//! | `build::sweep_with` -> `smlib_sweep` -> `smlib_sweeps::sweep` along lines and arcs | `scx_make::sweep` (exact) |
//! | `smlib_sweeps::sweep` along a free-form path: `Brep::sweep_placed` -> `sweep::joined`, `create_curve_sweep_with_placements`, `prepare_curve_sweep`, `create_sweep_scale` | the free-form route above, Sampled [`Owed::PathSkin`] |
//! | the curve sweep's closed-path stitch (`curve_swept`'s `stitch_faces`, `sweep_ends_coincide`, `path_leaves_its_start`) | the closed route above |
//! | a corner between free-form runs (`smooth_runs`, `cornered`) | [`PathSweepCause::Corner`] (Open, 88 `PT41c` as built) |
//! | guide rails on a free-form path (`smlib_sweeps::sweep_controlled`) | [`PathSweepCause::Rails`] (Open) |

use core::f64::consts::TAU;

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::Brep;
use scx_brep::op::Cx;
use scx_curve::{Circle, Curve, Line};
use scx_make::loft::{Leave, Loft, Section, loft, loft_sheet};
use scx_make::{
    G1_TANGENTS, MAX_SKIN_STATIONS, MIN_SKIN_STATIONS, Made, MakeError, PatchSide, PathFrame,
    Refusal, Shape, Station, placement_at,
};
use scx_num::budget::Budget;
use scx_num::cert::{Basis, Owed};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};
use scx_stitch::{StitchError, Want, sew};
use scx_surface::frames::{CurveStation, frame_rotation, reflect, spread_closing};

use crate::error::Caused;
use crate::point_path::{PathCause, PointPath};
use crate::space_path::PathSeg;

/// The most segments a swept path has (the pin's).
pub const MAX_PATH_SEGMENTS: usize = 1000;
/// Double-reflection steps between neighbouring stations.
pub const SUBSTEPS: usize = 8;
/// Samples of a free-form span's tangent for its turn (the station count).
const TURN_SAMPLES: usize = 64;
/// The degree of a closed path's tube across its sections (the solid loft's, `loft`'s
/// `MAX_DEGREE`).
const ROUND_DEGREE: usize = 3;

/// Why [`sweep_point_path`] made nothing.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum PathSweepCause {
    /// The path did not convert ([`PointPath::segs`], [`PointPath::path`]).
    Path(PathCause),
    /// The path has this many segments: none, or more than [`MAX_PATH_SEGMENTS`].
    Segments(usize),
    /// A free-form path turns by a corner at this join (segment `join` to `join + 1`, the
    /// last segment to the first where a closed path closes): the mitred runs of the pin's
    /// curve sweep are not built for free-form runs.
    Corner {
        /// The join.
        join: usize,
    },
    /// Guide rails along a free-form path.
    Rails,
    /// A profile segment other than a line, arc or circle with an end scale.
    Segment,
    /// A station's placement gives no frame (axes not finite or degenerate).
    Station,
    /// The constructor's own refusal (the placement, the laws, the loft).
    Make(MakeError),
    /// Subtracting a hole's sweep failed.
    Boolean(BooleanError),
    /// Sewing a closed path's tube into a solid failed.
    Stitch(StitchError),
}

impl Caused for PathSweepCause {
    fn kind(&self) -> ErrorKind {
        match self {
            Self::Path(c) => c.kind(),
            Self::Segments(_) => ErrorKind::Refused,
            Self::Corner { .. } | Self::Rails | Self::Segment => ErrorKind::Unsupported,
            Self::Station => ErrorKind::Defect,
            Self::Make(e) => e.kind(),
            Self::Boolean(e) => e.kind(),
            Self::Stitch(e) => e.kind(),
        }
    }

    fn name(&self) -> &'static str {
        match self {
            Self::Path(c) => c.name(),
            Self::Segments(_) => "segments",
            Self::Corner { .. } => "corner",
            Self::Rails => "rails",
            Self::Segment => "segment",
            Self::Station => "station",
            Self::Make(e) => e.name(),
            Self::Boolean(e) => e.name(),
            Self::Stitch(e) => e.name(),
        }
    }
}

impl From<PathCause> for PathSweepCause {
    fn from(e: PathCause) -> Self {
        Self::Path(e)
    }
}

impl From<MakeError> for PathSweepCause {
    fn from(e: MakeError) -> Self {
        Self::Make(e)
    }
}

/// What [`sweep_point_path`] made, besides the body.
#[derive(Debug, Clone, PartialEq)]
pub struct PathSwept {
    /// `Some(Basis::Sampled { owed: Owed::PathSkin })` for a free-form path; `None` for one of
    /// lines and arcs (exact).
    pub basis: Option<Basis>,
    /// The stations the sections were placed at (0 for the exact sweep).
    pub stations: usize,
}

/// The planar `region` of `plane` swept along `path` by `frame` (module docs). `plane`'s
/// origin is the path's start; for a perpendicular or direction orientation its z axis is
/// the start's tangent.
///
/// # Errors
///
/// [`PathSweepCause::Path`] for a path that does not convert, [`PathSweepCause::Segments`]
/// for none or more than [`MAX_PATH_SEGMENTS`]; along lines and arcs, `scx_make::sweep`'s
/// refusals as [`PathSweepCause::Make`]; along a free-form path, [`PathSweepCause::Rails`],
/// [`PathSweepCause::Corner`], `Refusal::Placement` and the laws' refusals
/// (`scx_make::placement_at`), [`PathSweepCause::Segment`], the loft's refusals, and
/// [`PathSweepCause::Boolean`] for a hole; along a closed one, `Refusal::ClosedTurned` and
/// [`PathSweepCause::Stitch`] too.
pub fn sweep_point_path(
    region: &Region,
    plane: &Frame,
    path: &PointPath,
    frame: &PathFrame,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<PathSwept>, PathSweepCause> {
    let doc = *cx.doc;
    let segs = path.segs()?;
    if segs.is_empty() || segs.len() > MAX_PATH_SEGMENTS {
        return Err(PathSweepCause::Segments(segs.len()));
    }
    if !segs.iter().any(|s| matches!(s, PathSeg::Bezier(_))) {
        let p = scx_make::sweep_path(&path.pieces()?, region, doc.resolution())
            .map_err(PathCause::from)?;
        let made = scx_make::sweep(region, plane, &p, frame, cx)?;
        return Ok(Made {
            body: made.body,
            faces: PathSwept {
                basis: None,
                stations: 0,
            },
        });
    }
    let PathFrame::Shaped(shape) = frame else {
        return Err(PathSweepCause::Rails);
    };
    let zone = doc.resolution().zone().mm();
    let walk = Walk::new(&segs, zone)?;
    let mut stations = walk.stations(plane, shape, zone)?;
    let loops: Vec<&[Segment]> = core::iter::once(region.outer().segments())
        .chain(region.holes().iter().map(scx_planar::Loop::segments))
        .collect();
    if walk.closed {
        close(&mut stations, &loops, zone)?;
    }
    let mut tube = |segments: &[Segment], cx: &mut Cx<'_>| -> Result<Brep, PathSweepCause> {
        if walk.closed {
            let sections = stations
                .iter()
                .map(|(f, k, _)| sides(f, *k, segments))
                .collect::<Result<Vec<_>, _>>()?;
            let sheet = cx
                .metered(budget, |cx| {
                    loft_sheet(&sections, ROUND_DEGREE, [Leave::default(); 2], cx)
                })?
                .body;
            let sewn = cx
                .metered(budget, |cx| sew(&sheet, Want::Solid, cx))
                .map_err(PathSweepCause::Stitch)?;
            Ok(sewn.done.body)
        } else {
            let sections = stations
                .iter()
                .map(|(f, k, _)| Ok(Section::new(*f, scaled(segments, *k)?)))
                .collect::<Result<Vec<_>, PathSweepCause>>()?;
            Ok(cx
                .metered(budget, |cx| loft(&sections, &Loft::new(), cx))?
                .body)
        }
    };
    let mut body = tube(region.outer().segments(), cx)?;
    for hole in region.holes() {
        let tool = tube(hole.segments(), cx)?;
        body = boolean(&body, &tool, BooleanOp::Subtract, cx)
            .map_err(PathSweepCause::Boolean)?
            .body;
    }
    Ok(Made {
        body,
        faces: PathSwept {
            basis: Some(Basis::Sampled {
                owed: Owed::PathSkin,
            }),
            stations: stations.len(),
        },
    })
}

/// `segments` scaled by `k` about the plane's origin.
fn scaled(segments: &[Segment], k: f64) -> Result<Vec<Segment>, PathSweepCause> {
    if k == 1.0 {
        return Ok(segments.to_vec());
    }
    let p = |q: Point2| Point2::new(q.x * k, q.y * k);
    segments
        .iter()
        .map(|s| match *s {
            Segment::Line { start, end } => Ok(Segment::Line {
                start: p(start),
                end: p(end),
            }),
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => Ok(Segment::Arc {
                centre: p(centre),
                start: p(start),
                end: p(end),
                sense,
            }),
            Segment::Circle {
                centre,
                radius,
                sense,
            } => Ok(Segment::Circle {
                centre: p(centre),
                radius: radius * k,
                sense,
            }),
            _ => Err(PathSweepCause::Segment),
        })
        .collect()
}

/// A free-form path's segments with their lengths, and whether it ends where it starts.
struct Walk<'a> {
    segs: &'a [PathSeg],
    lengths: Vec<f64>,
    total: f64,
    closed: bool,
}

impl<'a> Walk<'a> {
    fn new(segs: &'a [PathSeg], zone: f64) -> Result<Self, PathSweepCause> {
        let lengths: Vec<f64> = segs
            .iter()
            .map(|s| s.length().ok_or(PathCause::Interval))
            .collect::<Result<_, _>>()?;
        let total: f64 = lengths.iter().sum();
        if !(total > 0.0 && total.is_finite()) {
            return Err(PathCause::Interval.into());
        }
        for (join, w) in segs.windows(2).enumerate() {
            let [a, b] = w else { continue };
            let (Some((_, ta)), Some((tb, _))) = (a.tangents(), b.tangents()) else {
                return Err(PathCause::Interval.into());
            };
            if (ta - tb).length() > G1_TANGENTS {
                return Err(PathSweepCause::Corner { join });
            }
        }
        let (Some(first), Some(last)) = (segs.first(), segs.last()) else {
            return Err(PathCause::Interval.into());
        };
        let closed = first.start().distance(last.end()) <= zone;
        if closed {
            let (Some((t0, _)), Some((_, t1))) = (first.tangents(), last.tangents()) else {
                return Err(PathCause::Interval.into());
            };
            if (t1 - t0).length() > G1_TANGENTS {
                return Err(PathSweepCause::Corner {
                    join: segs.len() - 1,
                });
            }
        }
        Ok(Self {
            segs,
            lengths,
            total,
            closed,
        })
    }

    /// The point and unit tangent a fraction `f` of the way along by arc length.
    fn at(&self, f: f64) -> Result<(Point3, Vec3), PathSweepCause> {
        let mut left = f.clamp(0.0, 1.0) * self.total;
        let last = self.segs.len().saturating_sub(1);
        for (i, (seg, &l)) in self.segs.iter().zip(&self.lengths).enumerate() {
            if left <= l || i == last {
                let x = if l > 0.0 { (left / l).min(1.0) } else { 0.0 };
                return seg.along(x).ok_or_else(|| PathCause::Interval.into());
            }
            left -= l;
        }
        Err(PathCause::Interval.into())
    }

    /// The joints' fractions, after the start.
    fn joints(&self) -> impl Iterator<Item = f64> + '_ {
        self.lengths
            .iter()
            .scan(0.0, |run, l| {
                *run += l;
                Some(*run / self.total)
            })
            .take(self.lengths.len().saturating_sub(1))
    }

    /// The tangent's turn (radians): arcs in closed form, spans by sampled tangents.
    fn turn(&self) -> f64 {
        self.segs
            .iter()
            .map(|s| match *s {
                PathSeg::Line { .. } => 0.0,
                PathSeg::Arc { angle, .. } => angle.abs(),
                PathSeg::Bezier(b) => {
                    let ts: Vec<Vec3> = (0..=TURN_SAMPLES)
                        .filter_map(|i| b.derivative(i as f64 / TURN_SAMPLES as f64))
                        .filter_map(|d| d.normalized().map(UnitVec3::as_vec))
                        .collect();
                    ts.windows(2)
                        .map(|w| match w {
                            [a, c] => fmath::atan2(a.cross(*c).length(), a.dot(*c)),
                            _ => 0.0,
                        })
                        .sum()
                }
            })
            .sum()
    }

    /// The section frames and scales at the stations, with their fractions of the path
    /// (module docs).
    fn stations(
        &self,
        plane: &Frame,
        shape: &Shape,
        zone: f64,
    ) -> Result<Vec<(Frame, f64, f64)>, PathSweepCause> {
        let (p0, t0v) = self.at(0.0)?;
        let t0 = t0v.normalized().ok_or(PathCause::Interval)?;
        let offset = plane.origin().distance(p0);
        let tilt = (plane.z().as_vec() - t0v).length();
        let square = !matches!(shape.orientation, scx_make::Orientation::Parallel { .. });
        if !(offset <= zone && (!square || tilt <= G1_TANGENTS)) {
            return Err(MakeError::Refused(Refusal::Placement { offset, tilt }).into());
        }
        let turn = shape.twist.abs() + self.turn();
        let by_turn = (turn.to_degrees()).ceil();
        let n = if by_turn.is_finite() && by_turn >= 0.0 {
            by_turn as usize
        } else {
            MAX_SKIN_STATIONS
        }
        .clamp(MIN_SKIN_STATIONS, MAX_SKIN_STATIONS);
        let mut at: Vec<f64> = (0..=n).map(|j| j as f64 / n as f64).collect();
        at.extend(self.joints());
        at.sort_by(f64::total_cmp);
        at.dedup();

        // The frame chain: the reference axis r carried by double reflection, and round a
        // closed path its closing turn spread over the path (module docs).
        let mut r = plane.x().as_vec();
        let (mut x, mut t) = (p0, t0v);
        let mut prev = 0.0;
        let mut chain = Vec::with_capacity(at.len());
        for &u in &at {
            for j in 1..=SUBSTEPS {
                let f = prev + (u - prev) * (j as f64 / SUBSTEPS as f64);
                let (x1, t1) = self.at(f)?;
                (r, x, t) = (reflect(r, x, t, x1, t1).unwrap_or(r), x1, t1);
            }
            prev = u;
            chain.push(CurveStation {
                param: u,
                at: x,
                tangent: t.normalized().ok_or(PathSweepCause::Station)?,
                normal: r.normalized().ok_or(PathSweepCause::Station)?,
            });
        }
        if self.closed {
            spread_closing(&mut chain);
        }
        let mut out = Vec::with_capacity(chain.len());
        for c in chain {
            let u = c.param;
            let station = Station {
                at: c.at,
                tangent: c.tangent,
                turn: frame_rotation((t0, plane.x().as_vec()), (c.tangent, c.normal.as_vec()))
                    .ok_or(PathSweepCause::Station)?,
            };
            let placed = placement_at(&station, plane.z(), shape, (p0, t0), u)?;
            let mx = placed.apply(plane.x().as_vec());
            let my = placed.apply(plane.y().as_vec());
            let origin = placed.place(plane.origin());
            let f = Frame::new(origin, mx.cross(my), mx).ok_or(PathSweepCause::Station)?;
            let k = mx.length();
            out.push((f, k, u));
        }
        Ok(out)
    }
}

/// Brings a closed path's last section onto its first (module docs): the profile, placed on
/// the closed frame by the laws, must come back within `zone` of itself, or it is
/// `Refusal::ClosedTurned`. The last station is then the first.
fn close(
    stations: &mut [(Frame, f64, f64)],
    loops: &[&[Segment]],
    zone: f64,
) -> Result<(), PathSweepCause> {
    let (Some(&first), Some(&last)) = (stations.first(), stations.last()) else {
        return Err(PathSweepCause::Station);
    };
    let off = gap(&first, &last, loops)?;
    if off > zone {
        return Err(MakeError::Refused(Refusal::ClosedTurned { off }).into());
    }
    if let Some(end) = stations.last_mut() {
        *end = first;
    }
    Ok(())
}

/// The farthest a point that fixes a loop segment (its ends, its centre, a circle's start) lies
/// at station `b` from where it lies at station `a`.
fn gap(
    a: &(Frame, f64, f64),
    b: &(Frame, f64, f64),
    loops: &[&[Segment]],
) -> Result<f64, PathSweepCause> {
    let mut off: f64 = 0.0;
    for segments in loops {
        for s in *segments {
            let points = match *s {
                Segment::Line { start, end } => vec![start, end],
                Segment::Arc {
                    centre, start, end, ..
                } => vec![centre, start, end],
                Segment::Circle { centre, radius, .. } => {
                    vec![centre, Point2::new(centre.x + radius, centre.y)]
                }
                _ => return Err(PathSweepCause::Segment),
            };
            for q in points {
                off = off.max(world(a, q).distance(world(b, q)));
            }
        }
    }
    Ok(off)
}

/// The profile point `q` at a station: scaled by its `k` about the plane's origin, in its frame.
fn world((f, k, _): &(Frame, f64, f64), q: Point2) -> Point3 {
    f.origin() + (f.x().as_vec() * q.x + f.y().as_vec() * q.y) * *k
}

/// A loop placed at a station in space, as the curves of a lofted sheet's section, each
/// running the way the segment does.
fn sides(f: &Frame, k: f64, segments: &[Segment]) -> Result<Vec<PatchSide>, PathSweepCause> {
    let at = (*f, k, 0.0);
    let to = |q: Point2| world(&at, q);
    let z = f.z().as_vec();
    let circle = |centre: Point2, from: Point3, radius: f64, sense: Sense, span: f64| {
        let c = to(centre);
        let frame = Frame::new(c, z, from - c).ok_or(PathSweepCause::Station)?;
        let curve = Circle::new(frame, Length::from_mm(radius * k), sense)
            .map_err(|e| PathSweepCause::Make(e.into()))?;
        let interval = Extent1d::new(0.0, span).ok_or(PathSweepCause::Station)?;
        Ok(PatchSide::new(Curve::Circle(curve), interval))
    };
    segments
        .iter()
        .map(|s| match *s {
            Segment::Line { start, end } => {
                let (a, b) = (to(start), to(end));
                let line = Line::new(a, b - a).map_err(|e| PathSweepCause::Make(e.into()))?;
                let interval = Extent1d::new(0.0, 1.0).ok_or(PathSweepCause::Station)?;
                Ok(PatchSide::new(Curve::Line(line), interval))
            }
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let (u, w) = (start - centre, end - centre);
                let ccw = fmath::atan2(u.x * w.y - u.y * w.x, u.x * w.x + u.y * w.y);
                let along = if sense == Sense::Forward { ccw } else { -ccw };
                let span = if along <= 0.0 { along + TAU } else { along };
                circle(centre, to(start), u.length(), sense, span)
            }
            Segment::Circle {
                centre,
                radius,
                sense,
            } => circle(
                centre,
                to(Point2::new(centre.x + radius, centre.y)),
                radius,
                sense,
                TAU,
            ),
            _ => Err(PathSweepCause::Segment),
        })
        .collect()
}
