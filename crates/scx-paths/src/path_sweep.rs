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
//!
//! The answer is [`Basis::Sampled`] with [`Owed::PathSkin`]: nothing bounds the integrated
//! frame's drift or the skin between stations (the pin's sweep returns no bound either).
//!
//! | pin | here |
//! |---|---|
//! | `point_path::sweep_point_path_with`, `sweep_path::smlib_sweep_points` | [`sweep_point_path`] (1 to 1000 segments) |
//! | `build::sweep_with` -> `smlib_sweep` -> `smlib_sweeps::sweep` along lines and arcs | `scx_make::sweep` (exact) |
//! | `smlib_sweeps::sweep` along a free-form path: `Brep::sweep_placed` -> `sweep::joined`, `create_curve_sweep_with_placements`, `prepare_curve_sweep`, `create_sweep_scale` | the free-form route above, Sampled [`Owed::PathSkin`] |
//! | the curve sweep's closed-path stitch, a corner between free-form runs (`smooth_runs`, `cornered`) | [`PathSweepCause::Closed`], [`PathSweepCause::Corner`] (Open, 88 `PT41c` as built) |
//! | guide rails on a free-form path (`smlib_sweeps::sweep_controlled`) | [`PathSweepCause::Rails`] (Open) |

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::Cx;
use scx_make::loft::{Loft, Section, loft};
use scx_make::{
    G1_TANGENTS, MAX_SKIN_STATIONS, MIN_SKIN_STATIONS, Made, MakeError, PathFrame, Refusal,
    Rotation, Shape, Station, placement_at,
};
use scx_num::budget::Budget;
use scx_num::cert::{Basis, Owed};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};

use crate::error::Caused;
use crate::point_path::{PathCause, PointPath};
use crate::space_path::PathSeg;

/// The most segments a swept path has (the pin's).
pub const MAX_PATH_SEGMENTS: usize = 1000;
/// Double-reflection steps between neighbouring stations.
pub const SUBSTEPS: usize = 8;
/// Samples of a free-form span's tangent for its turn (the station count).
const TURN_SAMPLES: usize = 64;

/// Why [`sweep_point_path`] made nothing.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum PathSweepCause {
    /// The path did not convert ([`PointPath::segs`], [`PointPath::path`]).
    Path(PathCause),
    /// The path has this many segments: none, or more than [`MAX_PATH_SEGMENTS`].
    Segments(usize),
    /// A free-form path turns by a corner at this join (segment `join` to `join + 1`): the
    /// mitred runs of the pin's curve sweep are not built for free-form runs.
    Corner {
        /// The join.
        join: usize,
    },
    /// A free-form path whose ends meet: the pin stitches the walls round onto themselves.
    Closed,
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
}

impl Caused for PathSweepCause {
    fn kind(&self) -> ErrorKind {
        match self {
            Self::Path(c) => c.kind(),
            Self::Segments(_) | Self::Closed => ErrorKind::Refused,
            Self::Corner { .. } | Self::Rails | Self::Segment => ErrorKind::Unsupported,
            Self::Station => ErrorKind::Defect,
            Self::Make(e) => e.kind(),
            Self::Boolean(e) => e.kind(),
        }
    }

    fn name(&self) -> &'static str {
        match self {
            Self::Path(c) => c.name(),
            Self::Segments(_) => "segments",
            Self::Corner { .. } => "corner",
            Self::Closed => "closed",
            Self::Rails => "rails",
            Self::Segment => "segment",
            Self::Station => "station",
            Self::Make(e) => e.name(),
            Self::Boolean(e) => e.name(),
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
/// [`PathSweepCause::Corner`], [`PathSweepCause::Closed`], `Refusal::Placement` and the
/// laws' refusals (`scx_make::placement_at`), [`PathSweepCause::Segment`], the loft's
/// refusals, and [`PathSweepCause::Boolean`] for a hole.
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
        let p = path.path(doc.resolution())?;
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
    let walk = Walk::new(&segs)?;
    let stations = walk.stations(plane, shape, doc.resolution().zone().mm())?;
    let loop_sections = |segments: &[Segment]| -> Result<Vec<Section>, PathSweepCause> {
        stations
            .iter()
            .map(|(f, k)| Ok(Section::new(*f, scaled(segments, *k)?)))
            .collect()
    };
    let outer = loop_sections(region.outer().segments())?;
    let limit = cx.settings.with_budget(budget.remaining());
    let mut body = loft(&outer, &Loft::new(), &mut cx.under(&limit))?.body;
    for hole in region.holes() {
        let sections = loop_sections(hole.segments())?;
        let tool = loft(&sections, &Loft::new(), &mut cx.under(&limit))?.body;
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

/// A free-form path's segments with their lengths.
struct Walk<'a> {
    segs: &'a [PathSeg],
    lengths: Vec<f64>,
    total: f64,
}

impl<'a> Walk<'a> {
    fn new(segs: &'a [PathSeg]) -> Result<Self, PathSweepCause> {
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
        Ok(Self {
            segs,
            lengths,
            total,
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
                            [a, c] => scx_num::fmath::atan2(a.cross(*c).length(), a.dot(*c)),
                            _ => 0.0,
                        })
                        .sum()
                }
            })
            .sum()
    }

    /// The section frames and scales at the stations (module docs).
    fn stations(
        &self,
        plane: &Frame,
        shape: &Shape,
        zone: f64,
    ) -> Result<Vec<(Frame, f64)>, PathSweepCause> {
        let (p0, t0v) = self.at(0.0)?;
        let (end, _) = self.at(1.0)?;
        if p0.distance(end) <= zone {
            return Err(PathSweepCause::Closed);
        }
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

        // The frame chain: the reference axis r carried by double reflection.
        let mut r = plane.x().as_vec();
        let (mut x, mut t) = (p0, t0v);
        let mut prev = 0.0;
        let mut out = Vec::with_capacity(at.len());
        for &u in &at {
            for j in 1..=SUBSTEPS {
                let f = prev + (u - prev) * (j as f64 / SUBSTEPS as f64);
                let (x1, t1) = self.at(f)?;
                (r, x, t) = (reflect(r, x, t, x1, t1), x1, t1);
            }
            prev = u;
            let tu = t.normalized().ok_or(PathSweepCause::Station)?;
            let station = Station {
                at: x,
                tangent: tu,
                turn: rotation((t0, plane.x().as_vec()), (tu, r)).ok_or(PathSweepCause::Station)?,
            };
            let placed = placement_at(&station, plane.z(), shape, (p0, t0), u)?;
            let mx = placed.apply(plane.x().as_vec());
            let my = placed.apply(plane.y().as_vec());
            let origin = placed.place(plane.origin());
            let f = Frame::new(origin, mx.cross(my), mx).ok_or(PathSweepCause::Station)?;
            let k = mx.length();
            out.push((f, k));
        }
        Ok(out)
    }
}

/// The double reflection step (module docs): the reference axis `r` at `x` with tangent `t`
/// carried to `x1` with tangent `t1`.
fn reflect(r: Vec3, x: Point3, t: Vec3, x1: Point3, t1: Vec3) -> Vec3 {
    let v1 = x1 - x;
    let c1 = v1.dot(v1);
    if c1 == 0.0 {
        return r;
    }
    let rl = r - v1 * (2.0 / c1 * v1.dot(r));
    let tl = t - v1 * (2.0 / c1 * v1.dot(t));
    let v2 = t1 - tl;
    let c2 = v2.dot(v2);
    let r1 = if c2 == 0.0 {
        rl
    } else {
        rl - v2 * (2.0 / c2 * v2.dot(rl))
    };
    // back onto the plane square to t1, unit
    let r1 = r1 - t1 * r1.dot(t1);
    r1.normalized().map_or(r, UnitVec3::as_vec)
}

/// The rotation taking the frame `(t0, r0, t0 x r0)` onto `(t, r, t x r)`, `r0` and `r` taken
/// square to their tangents.
fn rotation((t0, r0): (UnitVec3, Vec3), (t, r): (UnitVec3, Vec3)) -> Option<Rotation> {
    let frame = |t: UnitVec3, r: Vec3| -> Option<[Vec3; 3]> {
        let tv = t.as_vec();
        let r = (r - tv * r.dot(tv)).normalized()?.as_vec();
        Some([tv, r, tv.cross(r)])
    };
    let f0 = frame(t0, r0)?;
    let f1 = frame(t, r)?;
    // f1 f0^T applied to each axis
    let col = |e: Vec3| f1[0] * f0[0].dot(e) + f1[1] * f0[1].dot(e) + f1[2] * f0[2].dot(e);
    Some(Rotation([col(Vec3::X), col(Vec3::Y), col(Vec3::Z)]))
}
