// Written for solidcorex. Apache-2.0.
//! [`EllipseArc2`]: an arc of an ellipse as DXF's `ELLIPSE` gives it (research 79, DX6).
//!
//! The centre, the major axis as a vector from the centre to the end of the major axis, the
//! ratio of minor to major axis length, and a parameter range in radians. The point at
//! parameter `t` is
//!
//! ```text
//! P(t) = centre + major cos t + ratio perp(major) sin t,      perp(x, y) = (-y, x)
//! ```
//!
//! counter-clockwise from `start` through `sweep`. Everything is held as given; nothing is
//! normalised, so what the file says is what is evaluated.
//!
//! - **Evaluation** by [`scx_num::fmath`] (the same bits on every platform), one rounding per
//!   operation: each coordinate is within a few units in the last place of the true point.
//! - **The box** is the hull of the two ends and of the arc's extreme points in `x` and `y`
//!   (where the derivative vanishes: at `t = atan2(-ratio my, mx)` and `+ pi` for `x`, at
//!   `atan2(ratio mx, my)` and `+ pi` for `y`, when the arc reaches them), their values
//!   `centre +- hypot(mx, ratio my)` and `centre +- hypot(my, ratio mx)`, widened outward by
//!   8 units in the last place of the arc's scale, covering the roundings.
//! - **[`EllipseArc2::residual`]** is `(u/a)^2 + (v/b)^2 - 1` for the point's coordinates `u`,
//!   `v` along the axes: zero on the ellipse.

use core::fmt;

use scx_curve::Ellipse2;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::{Extent2d, Hull2d};
use scx_num::fmath;
use scx_num::frame::{Frame2, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};

/// `2 pi`.
const TAU: f64 = core::f64::consts::TAU;

/// Why an ellipse arc cannot be made.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum EllipseArcError {
    /// A number given is NaN or infinite.
    NotFinite,
    /// The major axis has no length (or its square overflows).
    ZeroMajor,
    /// The ratio is not above 0 and at most 1.
    Ratio,
    /// The end parameter equals the start: an arc of no length (a whole ellipse is written
    /// `0` to `2 pi`).
    ZeroSweep,
    /// The sweep is not in `(0, 2 pi]` ([`EllipseArc2::from_sweep`]).
    SweepRange,
    /// The curve's ellipse cannot be made from it (a semi-axis too small to be a length).
    Curve,
}

impl EllipseArcError {
    /// Always [`ErrorKind::Refused`]: the arc given is not one.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotFinite => "not_finite",
            Self::ZeroMajor => "zero_major",
            Self::Ratio => "ratio",
            Self::ZeroSweep => "zero_sweep",
            Self::SweepRange => "sweep_range",
            Self::Curve => "curve",
        }
    }
}

impl fmt::Display for EllipseArcError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::NotFinite => "an ellipse arc number is not finite",
            Self::ZeroMajor => "the major axis has no length",
            Self::Ratio => "the axis ratio is not in (0, 1]",
            Self::ZeroSweep => "the end parameter equals the start",
            Self::SweepRange => "the sweep is not in (0, 2 pi]",
            Self::Curve => "the curve's ellipse cannot be made from the arc",
        })
    }
}

impl std::error::Error for EllipseArcError {}

/// An arc of an ellipse, as DXF's `ELLIPSE` gives it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EllipseArc2 {
    centre: Point2,
    major: Vec2,
    ratio: f64,
    start: f64,
    sweep: f64,
}

impl EllipseArc2 {
    /// The arc about `centre` whose major semi-axis is the vector `major`, minor over major
    /// `ratio`, from parameter `start` counter-clockwise to `end` (both radians).
    ///
    /// The sweep is `end - start` taken modulo a turn into `(0, 2 pi]`: an `end` below
    /// `start` runs through `2 pi`, and a difference of a whole number of turns is one turn.
    ///
    /// # Errors
    ///
    /// [`EllipseArcError`]: [`NotFinite`](EllipseArcError::NotFinite) for a NaN or infinite
    /// number, [`ZeroMajor`](EllipseArcError::ZeroMajor) when `major` has no length,
    /// [`Ratio`](EllipseArcError::Ratio) outside `(0, 1]`,
    /// [`ZeroSweep`](EllipseArcError::ZeroSweep) when `end == start`.
    pub fn new(
        centre: Point2,
        major: Vec2,
        ratio: f64,
        start: f64,
        end: f64,
    ) -> Result<Self, EllipseArcError> {
        let nums = [centre.x, centre.y, major.x, major.y, ratio, start, end];
        if !nums.iter().all(|v| v.is_finite()) {
            return Err(EllipseArcError::NotFinite);
        }
        let len = fmath::hypot(major.x, major.y);
        if !(len > 0.0 && len.is_finite()) {
            return Err(EllipseArcError::ZeroMajor);
        }
        if !(ratio > 0.0 && ratio <= 1.0) {
            return Err(EllipseArcError::Ratio);
        }
        let d = end - start;
        if d == 0.0 {
            return Err(EllipseArcError::ZeroSweep);
        }
        let m = d.rem_euclid(TAU);
        let sweep = if m == 0.0 { TAU } else { m };
        Ok(Self {
            centre,
            major,
            ratio,
            start,
            sweep,
        })
    }

    /// The arc about `centre` whose major semi-axis is the vector `major`, minor over major
    /// `ratio`, from parameter `start` counter-clockwise through `sweep` (radians), held as
    /// given: a whole ellipse is a `sweep` of exactly `2 pi` from any `start`, which
    /// [`EllipseArc2::new`] cannot say for a `start` other than 0 (`start + 2 pi - start`
    /// need not round to `2 pi`).
    ///
    /// # Errors
    ///
    /// [`EllipseArcError`]: as [`EllipseArc2::new`], and
    /// [`SweepRange`](EllipseArcError::SweepRange) for a `sweep` not in `(0, 2 pi]`.
    pub fn from_sweep(
        centre: Point2,
        major: Vec2,
        ratio: f64,
        start: f64,
        sweep: f64,
    ) -> Result<Self, EllipseArcError> {
        if !(sweep > 0.0 && sweep <= TAU) {
            return if sweep.is_finite() {
                Err(EllipseArcError::SweepRange)
            } else {
                Err(EllipseArcError::NotFinite)
            };
        }
        // `new` validates the rest; its sweep is replaced by the one given.
        let mut a = Self::new(centre, major, ratio, start, start + 1.0)?;
        a.sweep = sweep;
        Ok(a)
    }

    /// The centre.
    #[must_use]
    pub const fn centre(&self) -> Point2 {
        self.centre
    }

    /// The major semi-axis as a vector from the centre.
    #[must_use]
    pub const fn major(&self) -> Vec2 {
        self.major
    }

    /// The minor semi-axis over the major.
    #[must_use]
    pub const fn ratio(&self) -> f64 {
        self.ratio
    }

    /// The parameter the arc starts at, as given.
    #[must_use]
    pub const fn start(&self) -> f64 {
        self.start
    }

    /// How far the parameter runs, in `(0, 2 pi]`.
    #[must_use]
    pub const fn sweep(&self) -> f64 {
        self.sweep
    }

    /// The point at parameter `t`.
    #[must_use]
    pub fn point(&self, t: f64) -> Point2 {
        let (s, c) = fmath::sin_cos(t);
        let k = self.ratio * s;
        Point2::new(
            self.centre.x + (self.major.x * c - self.major.y * k),
            self.centre.y + (self.major.y * c + self.major.x * k),
        )
    }

    /// The first end.
    #[must_use]
    pub fn start_point(&self) -> Point2 {
        self.point(self.start)
    }

    /// The second end.
    #[must_use]
    pub fn end_point(&self) -> Point2 {
        self.point(self.start + self.sweep)
    }

    /// Whether parameter `t` lies on the arc (modulo a turn), with `slack` radians either
    /// side.
    fn reaches(&self, t: f64, slack: f64) -> bool {
        let d = (t - self.start).rem_euclid(TAU);
        d <= self.sweep + slack || d >= TAU - slack
    }

    /// A box that contains the arc: see the [module](self) for what it is made of. `None`
    /// when a coordinate overflows.
    #[must_use]
    pub fn bounding_box(&self) -> Option<Extent2d> {
        let (mx, my) = (self.major.x, self.major.y);
        let (rx, ry) = (self.ratio * mx, self.ratio * my);
        let mut hull = Hull2d::EMPTY;
        hull.add(self.start_point());
        hull.add(self.end_point());
        let t_x = fmath::atan2(-ry, mx);
        let t_y = fmath::atan2(rx, my);
        let (ax, ay) = (fmath::hypot(mx, ry), fmath::hypot(my, rx));
        // A hair of slack in the parameter: at an extreme the curve is flat, so a point
        // that close beyond an end moves the box by far less than the widening below.
        let slack = 1e-9;
        for k in 0..2 {
            let sign = if k == 0 { 1.0 } else { -1.0 };
            let off = if k == 0 { 0.0 } else { core::f64::consts::PI };
            if self.reaches(t_x + off, slack) {
                hull.add(Point2::new(self.centre.x + sign * ax, self.start_point().y));
            }
            if self.reaches(t_y + off, slack) {
                hull.add(Point2::new(self.start_point().x, self.centre.y + sign * ay));
            }
        }
        let scale = self.centre.x.abs().max(self.centre.y.abs()) + ax.max(ay);
        // `hull` holds the ends and the extremes: the extremes' other coordinate was a
        // stand-in (the start's), inside the box already.
        hull.finish()?.expanded(8.0 * f64::EPSILON * scale)
    }

    /// `(u/a)^2 + (v/b)^2 - 1` for `p`, `u` and `v` its coordinates along the major and
    /// minor axes about the centre: zero on the ellipse, negative inside, positive outside.
    #[must_use]
    pub fn residual(&self, p: Point2) -> f64 {
        let d = Vec2::new(p.x - self.centre.x, p.y - self.centre.y);
        let a2 = self.major.length_squared();
        let u = d.dot(self.major) / a2;
        let v = d.dot(Vec2::new(-self.major.y, self.major.x)) / (a2 * self.ratio);
        u * u + v * v - 1.0
    }

    /// The same arc as the curve layer's ellipse and its parameter interval, for the
    /// intersection and projection code there: [`Ellipse2::point`] at `t` is [`point`]
    /// (`Self::point`) up to rounding.
    ///
    /// # Errors
    ///
    /// [`EllipseArcError::Curve`] when a semi-axis is not a length the curve accepts.
    pub fn to_curve(&self) -> Result<(Ellipse2, Extent1d), EllipseArcError> {
        let a = fmath::hypot(self.major.x, self.major.y);
        let frame = Frame2::new(self.centre, self.major).ok_or(EllipseArcError::Curve)?;
        let ellipse = Ellipse2::new(
            frame,
            Length::from_mm(a),
            Length::from_mm(a * self.ratio),
            Sense::Forward,
        )
        .map_err(|_| EllipseArcError::Curve)?;
        let range =
            Extent1d::new(self.start, self.start + self.sweep).ok_or(EllipseArcError::Curve)?;
        Ok((ellipse, range))
    }
}
