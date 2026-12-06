// Written for solidcorex. Apache-2.0.
//! The checked forms of loose profile data (docs/07 §11, PF1589): [`Segment::from_loose`] and
//! [`Region::from_loose`] build a [`Segment`] and a [`Region`] from scx-profile's [`Seg2`] and
//! [`Region2`], the one path from what a sketch or file gives to what the kernel builds on.
//!
//! The loose data holds any value; here each value is decided, with a typed refusal:
//!
//! | loose | checked |
//! |---|---|
//! | `Seg2::Line { a, b }` | [`Segment::line`] |
//! | `Seg2::Arc` ending within the resolution of its start (a whole turn) | [`Segment::circle_from`], its seam at the start angle |
//! | `Seg2::Arc` past a whole turn by more than the resolution at its end | refused, [`Degenerate::PastTurn`] |
//! | `Seg2::Arc`, otherwise | [`Segment::arc`] between its end points |
//! | `Seg2::Cubic` | [`Segment::cubic`] |
//! | `Seg2::Conic` | [`Segment::conic`]: an ellipse arc, the parabola's cubic or the rational form ([`Segment::Conic`]: a hyperbola's arc, or an ellipse's whose axes are not certified) |
//! | `Seg2::Bezier` of degree 1, 2, 3 | the line, the parabola's cubic, the cubic: one form per curve |
//! | `Seg2::Bezier` of degree 4 to 9 | [`Segment::Bezier`] |
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `check_regions`: an arc whose `|sweep|` is past `largest_arc_sweep` (`TAU + zone / radius`) is refused | the same rule: [`Degenerate::PastTurn`] |
//! | `arc_build`: within 0.01 degrees of a whole turn (SMLib's circle builder closes it) the arc is the closed circle when its end is within the zone of its start, else refused | the closed circle when its end is within the zone of its start; otherwise the arc, however near a turn (the 0.01 degree window is SMLib's, not the geometry's) |
//! | `arc_build`: `|sweep|` at most `smallest_arc_sweep` is refused | [`Region::new`]'s [`Degenerate::Short`] (ends within the resolution) |
//! | `check_regions`: a radius not above 0, a conic weight not above 1e-9 | [`Degenerate::Radius`], [`Degenerate::Weight`] for a weight not above 1e-9 ([`crate::MIN_CONIC_WEIGHT`]); a weight [`Segment::conic`] cannot certify is held as [`Segment::Conic`] |

use core::f64::consts::TAU;

use scx_num::frame::Sense;
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};
use scx_profile::{Loop2, Region2, Seg2};

use crate::error::{Degenerate, LoopId, PlanarError, SegmentRef};
use crate::region::Region;
use crate::segment::Segment;

/// Why a loose segment makes no [`Segment`] ([`Segment::from_loose`]). In a region it becomes
/// the [`PlanarError`] that names the segment ([`LooseFault::at`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum LooseFault {
    /// A number the segment's shape is decided from (an arc's centre, radius or angles, a
    /// conic's points or weight) is not finite: [`PlanarError::NotFinite`].
    NotFinite,
    /// The segment is no segment: [`PlanarError::Degenerate`].
    Degenerate(Degenerate),
}

impl LooseFault {
    /// The region's cause for this fault in the segment `at`.
    #[must_use]
    pub const fn at(self, at: SegmentRef) -> PlanarError {
        match self {
            Self::NotFinite => PlanarError::NotFinite { at },
            Self::Degenerate(why) => PlanarError::Degenerate { at, why },
        }
    }
}

fn finite(p: Point2) -> bool {
    p.x.is_finite() && p.y.is_finite()
}

/// The point at `angle` on the circle about `centre` of `radius`.
fn arc_point(centre: Point2, radius: f64, angle: f64) -> Point2 {
    let (s, c) = scx_num::fmath::sin_cos(angle);
    Point2::new(centre.x + radius * c, centre.y + radius * s)
}

impl Segment {
    /// The checked segment of the loose `seg` at resolution `res`, by the table in this
    /// module's docs. A coordinate that is not finite or out of range, and a segment too short,
    /// are left to [`Region::new`] (its checks are the region's); what is refused here is
    /// what decides the segment's kind.
    ///
    /// An arc is a whole circle when its end lies within the resolution of its start: the
    /// chord between them is at most `radius | |sweep| - TAU |` (the pin's `largest_arc_sweep`
    /// rule).
    ///
    /// # Errors
    ///
    /// [`LooseFault::NotFinite`] for an arc's centre, radius, start or sweep, or a conic's
    /// point or weight, not finite; [`LooseFault::Degenerate`] with [`Degenerate::Radius`] for
    /// an arc's radius not above 0, [`Degenerate::PastTurn`] for an arc past a whole turn by
    /// more than the resolution, [`Degenerate::Weight`] for a conic's weight not above
    /// [`crate::MIN_CONIC_WEIGHT`] (the pin's `check_regions` bar). A
    /// conic below weight 1 whose ellipse is not certified is held as its rational form
    /// ([`Segment::Conic`], PF1614), not refused.
    pub fn from_loose(seg: &Seg2, res: Resolution) -> Result<Self, LooseFault> {
        match *seg {
            Seg2::Line { a, b } => Ok(Self::line(a, b)),
            Seg2::Arc {
                centre,
                radius,
                start,
                sweep,
            } => {
                if !(finite(centre) && radius.is_finite() && start.is_finite() && sweep.is_finite())
                {
                    return Err(LooseFault::NotFinite);
                }
                if radius <= 0.0 {
                    return Err(LooseFault::Degenerate(Degenerate::Radius));
                }
                let sense = if sweep < 0.0 {
                    Sense::Reversed
                } else {
                    Sense::Forward
                };
                let over = sweep.abs() - TAU;
                if radius * over.abs() <= res.zone().mm() {
                    let (s, c) = scx_num::fmath::sin_cos(start);
                    let seam = Vec2::new(c, s).normalized().ok_or(LooseFault::NotFinite)?;
                    return Ok(Self::circle_from(centre, radius, seam, sense));
                }
                if over > 0.0 {
                    return Err(LooseFault::Degenerate(Degenerate::PastTurn));
                }
                Ok(Self::arc(
                    centre,
                    arc_point(centre, radius, start),
                    arc_point(centre, radius, start + sweep),
                    sense,
                ))
            }
            Seg2::Cubic { p0, p1, p2, p3 } => Ok(Self::cubic(p0, p1, p2, p3)),
            Seg2::Conic { a, apex, b, w } => {
                if !(finite(a) && finite(apex) && finite(b) && w.is_finite()) {
                    return Err(LooseFault::NotFinite);
                }
                // finite points and a finite weight above the floor always make a segment
                Self::conic(a, apex, b, w).ok_or(LooseFault::Degenerate(Degenerate::Weight))
            }
            Seg2::Bezier(ref bezier) => Ok(match *bezier.controls() {
                [a, b] => Self::line(a, b),
                [a, apex, b] => Self::parabola(a, apex, b),
                [p0, p1, p2, p3] => Self::cubic(p0, p1, p2, p3),
                _ => Self::Bezier(*bezier),
            }),
        }
    }
}

/// The checked segments of the loose loop `lp`, the loop `id`.
fn loop_segments(lp: &Loop2, id: LoopId, res: Resolution) -> Result<Vec<Segment>, PlanarError> {
    lp.segs
        .iter()
        .enumerate()
        .map(|(segment, s)| {
            Segment::from_loose(s, res).map_err(|f| {
                f.at(SegmentRef {
                    in_loop: id,
                    segment,
                })
            })
        })
        .collect()
}

impl Region {
    /// The region of the loose `region` at resolution `res`: each segment made checked by
    /// [`Segment::from_loose`] (the outer loop first, then the holes, each segment in order),
    /// then the region by [`Region::new`].
    ///
    /// # Errors
    ///
    /// The first segment's [`LooseFault`] as its [`PlanarError`] ([`LooseFault::at`]), else
    /// [`Region::new`]'s cause.
    pub fn from_loose(region: &Region2, res: Resolution) -> Result<Self, PlanarError> {
        let outer = loop_segments(&region.outer, LoopId::Outer, res)?;
        let holes = region
            .holes
            .iter()
            .enumerate()
            .map(|(i, h)| loop_segments(h, LoopId::Hole(i), res))
            .collect::<Result<Vec<_>, _>>()?;
        Self::new(outer, holes, res)
    }
}
