// Written for solidcorex. Apache-2.0.
//! A circular arc in 3-D given by its definition: a centre, an axis, a reference direction,
//! a radius and a start and end angle (research 88 PT45). It is ported from the pin's
//! `curve/arc.rs`.
//!
//! The arc is the circle `centre + r (cos t x + sin t y)` over `[start, end]`. Here `x` is
//! the reference made unit, and `y = z × x` with `z` the axis made unit. An arc through two
//! points about a centre is [`ArcDefinition::from_points`]. A run of arcs on one circle is
//! joined into one by [`join_arcs`]. Each check is a [`Verdict`] with every rounding
//! bounded.
//!
//! Deviations from the pin:
//!
//! - **The curve.** The pin's `Ellipse::arc` built a circle whose frame was turned to the
//!   arc's start, over `[0, sweep]` in degrees, because its kernel took intervals in
//!   degrees. [`ArcDefinition::circle`] gives the scx [`Circle`] in the definition's own
//!   frame, with the extent `[start, end]` in radians.
//! - **The frame.** The pin's `Axis2Placement::set_step_canonical` is
//!   [`Frame::new`] here.
//! - **The join.** The pin's `join_arcs` took path pieces, and read each piece's end from
//!   its built curve. Here [`join_arcs`] takes the definitions, and each end is the
//!   definition's own point there, with its bound ([`ArcDefinition::point_at_bounded`]).
//! - **`curves_meet`.** This is [`distance`]`(a, b).at_most(tol)` on those ends, with their
//!   bounds added.

use core::fmt;
use std::f64::consts::{PI, TAU};

use scx_num::certified::{
    Bounded, Verdict, above, difference, distance, dot, gamma, scaled, unit, unit_error,
};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

use crate::Circle;

/// The smallest radius and sweep of an arc.
pub const MIN_ARC: f64 = 1e-9;

/// How far from square to the axis a reference may be: `|z · x|` of the two made unit.
pub const SQUARE_TOL: f64 = 1e-9;

/// An upper bound of how far each axis of the frame [`Frame::new`] builds is from the exact
/// unit axis, per component. This is the pin's `frame_error`: 32 times [`unit_error`].
#[must_use]
pub fn frame_error() -> f64 {
    32.0 * unit_error()
}

/// An arc's definition (module docs).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ArcDefinition {
    /// The centre.
    pub centre: Point3,
    /// The axis: the arc runs counter-clockwise about it.
    pub axis: Vec3,
    /// The direction of angle 0, square to the axis.
    pub reference: Vec3,
    /// The radius.
    pub radius: f64,
    /// The start angle, in radians.
    pub start: f64,
    /// The end angle, in radians.
    pub end: f64,
}

/// Which end of an arc lies on its axis ([`ArcError::OnAxis`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum End {
    /// The start.
    Start,
    /// The end.
    End,
}

/// Why a run of arcs is not joined ([`join_arcs`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum JoinRefusal {
    /// The run has no arcs.
    Empty,
    /// The arc at `index` is not proved to lie on the first's circle where the run reaches.
    OffCircle {
        /// The arc's index.
        index: usize,
    },
    /// The arc at `index` is not proved to end where the next one starts.
    Apart {
        /// The arc's index.
        index: usize,
    },
    /// A closed run does not turn once.
    NotOneTurn,
}

/// Why an arc's definition gives no arc.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum ArcError {
    /// A coordinate, the radius or an angle is infinite or NaN.
    NotFinite,
    /// The axis or the reference has no length.
    NoDirection,
    /// The reference is not proved square to the axis within [`SQUARE_TOL`].
    NotSquare,
    /// An end given to [`ArcDefinition::from_points`] lies within [`MIN_ARC`] of the axis.
    OnAxis(End),
    /// The radius is not above [`MIN_ARC`].
    Radius {
        /// The radius.
        radius: f64,
    },
    /// The sweep is not above [`MIN_ARC`], or is more than a turn.
    Sweep {
        /// The sweep.
        sweep: f64,
    },
    /// A run of arcs is not joined.
    Join(JoinRefusal),
}

impl ArcError {
    /// The error's kind: [`ErrorKind::Refused`], since the data is the caller's.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotFinite => "arc_not_finite",
            Self::NoDirection => "arc_no_direction",
            Self::NotSquare => "arc_not_square",
            Self::OnAxis(_) => "arc_on_axis",
            Self::Radius { .. } => "arc_radius",
            Self::Sweep { .. } => "arc_sweep",
            Self::Join(JoinRefusal::Empty) => "arc_join_empty",
            Self::Join(JoinRefusal::OffCircle { .. }) => "arc_join_off_circle",
            Self::Join(JoinRefusal::Apart { .. }) => "arc_join_apart",
            Self::Join(JoinRefusal::NotOneTurn) => "arc_join_not_one_turn",
        }
    }
}

impl fmt::Display for ArcError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::NotFinite => f.write_str("an arc's definition is not finite"),
            Self::NoDirection => f.write_str("an arc's axis or reference has no length"),
            Self::NotSquare => f.write_str("an arc's reference is not square to its axis"),
            Self::OnAxis(End::Start) => f.write_str("the arc's start lies on its axis"),
            Self::OnAxis(End::End) => f.write_str("the arc's end lies on its axis"),
            Self::Radius { radius } => write!(f, "an arc radius of {radius} is too small"),
            Self::Sweep { sweep } => write!(f, "an arc sweep of {sweep} is out of range"),
            Self::Join(JoinRefusal::Empty) => f.write_str("a run of no arcs"),
            Self::Join(JoinRefusal::OffCircle { index }) => {
                write!(f, "arc {index} is not proved on the first arc's circle")
            }
            Self::Join(JoinRefusal::Apart { index }) => {
                write!(f, "arc {index} is not proved to meet the next")
            }
            Self::Join(JoinRefusal::NotOneTurn) => {
                f.write_str("a closed run of arcs does not turn once")
            }
        }
    }
}

impl std::error::Error for ArcError {}

impl ArcDefinition {
    /// The sweep: `end - start`.
    #[must_use]
    pub fn sweep(&self) -> f64 {
        self.end - self.start
    }

    /// The arc's frame: the centre, `z` the axis made unit, and `x` the reference made unit.
    ///
    /// # Errors
    ///
    /// [`ArcError::NotFinite`] for a centre not finite, [`ArcError::NoDirection`] for an
    /// axis or reference without a length, and [`ArcError::NotSquare`] for a reference not
    /// proved square to the axis within [`SQUARE_TOL`].
    pub fn frame(&self) -> Result<Frame, ArcError> {
        let c = self.centre;
        if !(c.x.is_finite() && c.y.is_finite() && c.z.is_finite()) {
            return Err(ArcError::NotFinite);
        }
        let (Some(k), Some(r)) = (unit(self.axis), unit(self.reference)) else {
            return Err(ArcError::NoDirection);
        };
        // |k . r| of two vectors made unit
        let square = dot(k, r, unit_error(), unit_error());
        let square = Bounded {
            value: square.value.abs(),
            ..square
        };
        if !square.at_most(SQUARE_TOL).is_yes() {
            return Err(ArcError::NotSquare);
        }
        Frame::new(c, self.axis, self.reference).ok_or(ArcError::NoDirection)
    }

    /// The arc's point at angle `t`.
    ///
    /// # Errors
    ///
    /// Those of [`ArcDefinition::frame`].
    pub fn point_at(&self, t: f64) -> Result<Point3, ArcError> {
        Ok(self.point_at_bounded(t, 0.0)?.0)
    }

    /// The arc's point at angle `t`, and an upper bound of its distance from the exact point
    /// at any angle within `t_bound` of `t`. The bound counts the centre's and the radius's
    /// rounding, [`frame_error`] on each axis, and `r t_bound` along the rim.
    ///
    /// # Errors
    ///
    /// Those of [`ArcDefinition::frame`].
    pub fn point_at_bounded(&self, t: f64, t_bound: f64) -> Result<(Point3, f64), ArcError> {
        let frame = self.frame()?;
        let r = self.radius;
        let (sin, cos) = fmath::sin_cos(t);
        let p = frame.origin() + frame.x().as_vec() * (r * cos) + frame.y().as_vec() * (r * sin);
        let c = self.centre;
        let size = c.x.abs().max(c.y.abs()).max(c.z.abs()) + 2.0 * r.abs();
        let bound = (2.0 * gamma(4) * size
            + 2.0 * gamma(3) * r.abs()
            + 2.0 * r.abs() * frame_error()
            + r.abs() * t_bound)
            * (1.0 + gamma(2));
        Ok((p, bound))
    }

    /// The arc about `centre` and `axis` from `start` round to the direction of `end`,
    /// counter-clockwise about the axis. The radius is `start`'s distance from the axis.
    /// `end` gives only a direction: its distance from the axis and its height along it
    /// are not used. When `end`'s direction is that of `start` (within [`MIN_ARC`]), the
    /// arc is a full turn.
    ///
    /// # Errors
    ///
    /// [`ArcError::NotFinite`] for data not finite, [`ArcError::NoDirection`] for an axis
    /// without a length, and [`ArcError::OnAxis`] for an end within [`MIN_ARC`] of the
    /// axis.
    pub fn from_points(
        centre: Point3,
        axis: Vec3,
        start: Point3,
        end: Point3,
    ) -> Result<Self, ArcError> {
        if !(centre.is_finite() && axis.is_finite() && start.is_finite() && end.is_finite()) {
            return Err(ArcError::NotFinite);
        }
        let n = axis.normalized().ok_or(ArcError::NoDirection)?.as_vec();
        let across = |p: Point3| {
            let d = p - centre;
            d - n * d.dot(n)
        };
        let reference = across(start);
        let radius = reference.length();
        // past the smallest arc, and a number (a NaN from an overflow is no length)
        let off_axis = |d: f64| d > MIN_ARC;
        if !off_axis(radius) {
            return Err(ArcError::OnAxis(End::Start));
        }
        let towards = across(end);
        if !off_axis(towards.length()) {
            return Err(ArcError::OnAxis(End::End));
        }
        let mut arc = Self {
            centre,
            axis: n,
            reference,
            radius,
            start: 0.0,
            end: TAU,
        };
        let angle = arc.angle_of(centre + towards)?;
        if angle > MIN_ARC {
            arc.end = angle;
        }
        Ok(arc)
    }

    /// The angle of `p` about the axis from the reference, in `[0, 2 pi)`. A tiny negative
    /// angle, which would round up to `2 pi`, is 0.
    ///
    /// # Errors
    ///
    /// Those of [`ArcDefinition::frame`].
    pub fn angle_of(&self, p: Point3) -> Result<f64, ArcError> {
        let frame = self.frame()?;
        let d = p - self.centre;
        let t = fmath::atan2(d.dot(frame.y().as_vec()), d.dot(frame.x().as_vec()));
        if t >= 0.0 {
            return Ok(t);
        }
        let up = t + TAU;
        Ok(if up < TAU { up } else { 0.0 })
    }

    /// The arc as a [`Circle`] in its own frame, with its extent `[start, end]`.
    ///
    /// # Errors
    ///
    /// [`ArcError::NotFinite`] for a radius or an angle not finite, [`ArcError::Radius`]
    /// for a radius not above [`MIN_ARC`], [`ArcError::Sweep`] for a sweep not above
    /// [`MIN_ARC`] or past a turn (to `1e-12` of it), and those of
    /// [`ArcDefinition::frame`].
    pub fn circle(&self) -> Result<(Circle, Extent1d), ArcError> {
        if ![self.radius, self.start, self.end]
            .iter()
            .all(|x| x.is_finite())
        {
            return Err(ArcError::NotFinite);
        }
        let frame = self.frame()?;
        let sweep = self.sweep();
        if !above(self.radius, MIN_ARC) {
            return Err(ArcError::Radius {
                radius: self.radius,
            });
        }
        if !(sweep > MIN_ARC && sweep <= TAU * (1.0 + 1e-12)) {
            return Err(ArcError::Sweep { sweep });
        }
        let circle =
            Circle::new(frame, Length::from_mm(self.radius), Sense::Forward).map_err(|_| {
                ArcError::Radius {
                    radius: self.radius,
                }
            })?;
        let extent = Extent1d::new(self.start, self.end).ok_or(ArcError::Sweep { sweep })?;
        Ok((circle, extent))
    }
}

/// Whether two arcs lie on one circle, and whether they share one frame ([`arcs_on_one_circle`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct OnOneCircle {
    /// One centre, one radius, axes the same way, and planes within the tolerance at the
    /// rim.
    pub circle: Verdict,
    /// The references within the tolerance at the rim.
    pub frame: Verdict,
}

/// Whether `a` and `b` lie on one circle within `tol`, and whether their references agree
/// within it at the rim.
///
/// # Errors
///
/// Those of [`ArcDefinition::frame`], for either arc.
pub fn arcs_on_one_circle(
    a: &ArcDefinition,
    b: &ArcDefinition,
    tol: f64,
) -> Result<OnOneCircle, ArcError> {
    let (fa, fb) = (a.frame()?, b.frame()?);
    // Each z is the cross of its x and y: within twice the frame error and the cross's own
    // rounding (4 gamma_2) of the exact unit axis.
    let (ka, kb) = (fa.z().as_vec(), fb.z().as_vec());
    let ez = 2.0 * frame_error() + 4.0 * gamma(2);
    let centres = distance(a.centre, b.centre).at_most(tol);
    let radii = difference(a.radius, b.radius).at_most(tol);
    let same_way = dot(ka, kb, ez, ez).above(0.0);
    // The rim's move between the two planes: 2 R sin(theta / 2) = R |kb - ka|.
    let turn = (kb - ka).length();
    let rim = Bounded {
        value: turn,
        bound: (2.0 * ez + 2.0 * gamma(1)) * (1.0 + gamma(5)) + gamma(5) * turn,
    };
    let tilt = scaled(rim, a.radius.max(b.radius)).at_most(tol);
    let gap = (fb.x().as_vec() - fa.x().as_vec()).length();
    let references = Bounded {
        value: gap,
        bound: (2.0 * frame_error() + 2.0 * gamma(1)) * (1.0 + gamma(5)) + gamma(5) * gap,
    };
    Ok(OnOneCircle {
        circle: centres.and(radii).and(same_way).and(tilt),
        frame: scaled(references, a.radius).at_most(tol),
    })
}

/// Whether `p` lies within `tol` of `circle`'s point at the angle `t`, known to `t_bound`.
///
/// # Errors
///
/// Those of [`ArcDefinition::frame`].
pub fn at_angle(
    circle: &ArcDefinition,
    t: f64,
    t_bound: f64,
    p: Point3,
    tol: f64,
) -> Result<Verdict, ArcError> {
    let (q, bound) = circle.point_at_bounded(t, t_bound)?;
    let d = distance(p, q);
    Ok(Bounded {
        value: d.value,
        bound: d.bound + bound,
    }
    .at_most(tol))
}

/// The angle each arc of `run` ends at on a circle running on from `start`, with its
/// rounding bound.
fn running(run: &[ArcDefinition], start: f64) -> Vec<(f64, f64)> {
    let mut out = Vec::with_capacity(run.len());
    let (mut t, mut size) = (start, start.abs());
    for (i, a) in run.iter().enumerate() {
        let s = a.sweep();
        t += s;
        size += s.abs();
        out.push((t, gamma(i.saturating_add(2)) * size));
    }
    out
}

/// How a run of arcs is joined ([`join_arcs`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Join {
    /// An open arc from the first's start to the last's end.
    Open,
    /// A full circle with its seam at the frame's reference.
    ClosedAtFrameStart,
    /// A full circle with its seam at the middle of the longest arc.
    ClosedAtMiddleOfLongest,
}

/// The end of `a`, and the bound of its distance from the exact one.
fn end_of(a: &ArcDefinition, start: bool) -> Result<(Point3, f64), ArcError> {
    a.point_at_bounded(if start { a.start } else { a.end }, 0.0)
}

/// The arcs of `run`, end to end on one circle, joined into one arc. Each arc must be
/// proved on the first's circle and end where the run has reached on it, and each must
/// meet the next (the last meets the first for a closed join). A closed run must turn
/// once. Returns the joined definition, with its circle and extent.
///
/// # Errors
///
/// [`ArcError::Join`] with the refusal, those of [`ArcDefinition::frame`] for any arc, and
/// those of [`ArcDefinition::circle`] for the joined arc.
pub fn join_arcs(
    run: &[ArcDefinition],
    join: Join,
    tol: f64,
) -> Result<(ArcDefinition, Circle, Extent1d), ArcError> {
    let refuse = |why| Err(ArcError::Join(why));
    let Some(first) = run.first() else {
        return refuse(JoinRefusal::Empty);
    };
    let angles = running(run, first.start);
    for (index, (a, &(t, t_bound))) in run.iter().zip(&angles).enumerate() {
        let (end, end_bound) = end_of(a, false)?;
        let on = arcs_on_one_circle(first, a, tol)?.circle;
        let (q, q_bound) = first.point_at_bounded(t, t_bound)?;
        let d = distance(end, q);
        let reached = Bounded {
            value: d.value,
            bound: d.bound + q_bound + end_bound,
        };
        if !(on.is_yes() && reached.at_most(tol).is_yes()) {
            return refuse(JoinRefusal::OffCircle { index });
        }
        // the next arc round the run: the first after the last, for a closed join
        let next = if index + 1 < run.len() {
            run.get(index + 1)
        } else if join != Join::Open {
            run.first()
        } else {
            None
        };
        if let Some(q) = next {
            let (start, start_bound) = end_of(q, true)?;
            let d = distance(end, start);
            let meet = Bounded {
                value: d.value,
                bound: d.bound + end_bound + start_bound,
            };
            if !meet.at_most(tol).is_yes() {
                return refuse(JoinRefusal::Apart { index });
            }
        }
    }
    let Some(&(total, total_bound)) = angles.last() else {
        return refuse(JoinRefusal::Empty);
    };
    let sweep = total - first.start;
    if join != Join::Open {
        let turn = Bounded {
            value: (sweep - TAU).abs(),
            bound: total_bound + gamma(2) * (total.abs() + first.start.abs() + TAU),
        };
        if !turn.at_most(PI).is_yes() {
            return refuse(JoinRefusal::NotOneTurn);
        }
    }
    let (start, end) = match join {
        Join::Open => (first.start, total),
        Join::ClosedAtFrameStart => (0.0, TAU),
        Join::ClosedAtMiddleOfLongest => {
            // the first arc, unless another is proved longer at the rim than the
            // tolerance: arcs equal to within it keep the earliest
            let mut longest = (0, first);
            for (i, a) in run.iter().enumerate() {
                let l = longest.1;
                let longer = Bounded {
                    value: a.sweep() - l.sweep(),
                    bound: gamma(2) * (a.sweep().abs() + l.sweep().abs()),
                };
                if scaled(longer, first.radius).above(tol).is_yes() {
                    longest = (i, a);
                }
            }
            let from = match longest.0.checked_sub(1).and_then(|j| angles.get(j)) {
                Some(&(t, _)) => t,
                None => first.start,
            };
            let seam = from + 0.5 * longest.1.sweep();
            (seam, seam + TAU)
        }
    };
    let joined = ArcDefinition {
        start,
        end,
        ..*first
    };
    let (circle, extent) = joined.circle()?;
    Ok((joined, circle, extent))
}
