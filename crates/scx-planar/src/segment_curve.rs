// Written for solidcorex. Apache-2.0.
//! A checked [`Segment`] as the curve layer's [`Curve2`] and the extent of it the segment is
//! (PF1638): [`Segment::to_curve`], for a caller that hands a tidied outline piece to code on
//! curves (evaluation, closest points, crossings).
//!
//! | segment | curve | extent |
//! |---|---|---|
//! | [`Segment::Line`] | [`Line2`] through its ends | `[0, 1]` |
//! | [`Segment::Arc`] | [`Circle2`] about its centre, its x axis through the start, the mean of its ends' radii, its sense | `[0, s]`, `s` the size of its sweep |
//! | [`Segment::Circle`] | [`Circle2`], its x axis through the seam, its sense | `[0, 2π]` |
//! | [`Segment::Ellipse`] | [`Ellipse2`], its x axis along `major`, its semi-axes `a`, the length of `major`, and `ratio a`, its sense | from its start's angle over the size of its sweep (the angle negated for a reversed one, as [`Ellipse2`] runs clockwise there) |
//! | [`Segment::Cubic`], [`Segment::Conic`], [`Segment::Bezier`] | its one Bézier span as a NURBS curve (the conic rational, weights `1, w, 1`) | `[0, 1]` |
//!
//! The curve at the extent's start is the segment's start, and at a fraction `s` of the
//! extent the segment's [`Segment::point_at`] `s`, within rounding.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | outline pieces are records the application reads field by field | the same records are [`Segment`]'s fields; this is the way into the curve layer |

use std::sync::Arc;

use scx_curve::{Circle2, Curve2, CurveError, Ellipse2, Line2};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame2;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_nurbs::{KnotVector, NurbsCurve};

use crate::segment::Segment;

/// The frame at `centre` with its x axis along `x`, or the degenerate radius `x`'s length.
fn frame(centre: Point2, x: Vec2) -> Result<Frame2, CurveError> {
    Frame2::new(centre, x)
        .ok_or_else(|| CurveError::Degenerate(scx_curve::Degenerate::Radius { radius: x.length() }))
}

/// The extent `[min, max]`: an end not finite is the size it came from not finite.
fn extent(min: f64, max: f64) -> Result<Extent1d, CurveError> {
    Extent1d::new(min, max).ok_or(CurveError::NotFinite(scx_curve::Part::Radius))
}

/// The one Bézier span of `points` (weights `weights`, all 1 when `None`) over `[0, 1]`.
fn bezier(points: &[Point2], weights: Option<Vec<f64>>) -> Result<(Curve2, Extent1d), CurveError> {
    let degree = points.len().saturating_sub(1);
    let mut knots = vec![0.0; degree + 1];
    knots.extend(vec![1.0; degree + 1]);
    let knots = KnotVector::new(degree, knots)?;
    let nurbs = NurbsCurve::new(knots, points.iter().map(|p| [p.x, p.y]).collect(), weights)?;
    Ok((Curve2::Nurbs(Arc::new(nurbs)), extent(0.0, 1.0)?))
}

impl Segment {
    /// The curve this segment lies on and the extent of it the segment is, by the table in
    /// this module's docs.
    ///
    /// # Errors
    ///
    /// The curve's [`CurveError`]: a line whose ends coincide, an arc whose start is its
    /// centre, a radius or semi-axis not above `EFF_ZERO`, a number not finite; a free
    /// curve's NURBS cause.
    pub fn to_curve(&self) -> Result<(Curve2, Extent1d), CurveError> {
        match *self {
            Self::Line { start, end } => {
                Ok((Curve2::Line(Line2::through(start, end)?), extent(0.0, 1.0)?))
            }
            Self::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let (u, v) = (start - centre, end - centre);
                let turn = scx_num::fmath::atan2(u.cross(v), u.dot(v)) * sense.sign();
                // the sweep in the arc's sense, in [0, 2π): equal ends sweep nothing
                let sweep = if start == end || turn > 0.0 {
                    turn.max(0.0)
                } else {
                    turn + core::f64::consts::TAU
                };
                let radius = Length::from_mm(0.5 * (u.length() + v.length()));
                let circle = Circle2::new(frame(centre, u)?, radius, sense)?;
                Ok((Curve2::Circle(circle), extent(0.0, sweep)?))
            }
            Self::Circle {
                centre,
                radius,
                seam,
                sense,
            } => {
                let circle = Circle2::new(frame(centre, *seam)?, Length::from_mm(radius), sense)?;
                Ok((Curve2::Circle(circle), extent(0.0, core::f64::consts::TAU)?))
            }
            Self::Ellipse {
                centre,
                major,
                ratio,
                sense,
                ..
            } => {
                let (phi, sweep) = self
                    .ellipse_angles()
                    .ok_or(CurveError::NotFinite(scx_curve::Part::Origin))?;
                let a = scx_num::fmath::hypot(major.x, major.y);
                let ellipse = Ellipse2::new(
                    frame(centre, major)?,
                    Length::from_mm(a),
                    Length::from_mm(a * ratio),
                    sense,
                )?;
                let t0 = phi * sense.sign();
                Ok((Curve2::Ellipse(ellipse), extent(t0, t0 + sweep.abs())?))
            }
            Self::Cubic { start, c1, c2, end } => bezier(&[start, c1, c2, end], None),
            Self::Conic {
                start,
                apex,
                end,
                weight,
            } => bezier(&[start, apex, end], Some(vec![1.0, weight, 1.0])),
            Self::Bezier(ref b) => bezier(b.controls(), None),
        }
    }
}
