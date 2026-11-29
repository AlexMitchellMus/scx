// Written for solidcorex. Apache-2.0.
//! The profile pieces arc conversion and recognition read (research 79 DX8): a boundary
//! segment as a path gives it ([`Seg2`]) and a closed loop of them ([`Loop2`]).
//!
//! These are the pin's `prism::profile::{Seg2, Loop2}` as data. A [`Seg2`] is not checked
//! when made: an arc may have a NaN radius, a conic a weight of any size. The readers that
//! build one decide what is admitted (DX3), and [`loop_circle`](crate::loop_circle),
//! [`loop_ellipse`](crate::loop_ellipse) and [`conic_ellipse`](crate::conic_ellipse) answer
//! `None` for any such value. [`Region`](crate::Region) and [`Segment`](crate::Segment) are
//! the checked, certified form of a profile; these are the loose one.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `Seg2::Bezier { n: u8, p: [Point2; 10] }`, any `n`, tail unused | [`Bezier`]: `n` checked at construction ([`ProfileError::BezierDegree`]), the tail kept zero, so equality is the controls' |
//! | `Seg2::end()` of a bad Bezier is `Vec2::UNDEF` | none: a [`Bezier`] has an end |
//! | points are `Vec2` | [`Point2`] |
//! | `Loop2::{signed_area, ..}`, `Region2` | none here (areas are [`Region`](crate::Region)'s) |

use core::fmt;

use scx_num::error::ErrorKind;
use scx_num::vector2d::Point2;

/// Highest degree of a [`Bezier`].
pub const MAX_BEZIER_DEGREE: usize = 9;

/// Control points a [`Bezier`] holds at most: its highest degree plus one.
pub const MAX_BEZIER_CTRL: usize = MAX_BEZIER_DEGREE + 1;

/// Why a profile piece cannot be made.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ProfileError {
    /// A Bézier of this degree (one less than its control points) is not made: the degree
    /// is `1` to [`MAX_BEZIER_DEGREE`].
    BezierDegree {
        /// The degree asked for.
        degree: usize,
    },
}

impl ProfileError {
    /// Always [`ErrorKind::Refused`]: the piece given is not one.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::BezierDegree { .. } => "profile_bezier_degree",
        }
    }
}

impl fmt::Display for ProfileError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::BezierDegree { degree } => write!(
                f,
                "a Bezier of degree {degree} is not one (1 to {MAX_BEZIER_DEGREE})"
            ),
        }
    }
}

impl core::error::Error for ProfileError {}

/// A polynomial Bézier of degree `1` to [`MAX_BEZIER_DEGREE`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Bezier {
    degree: u8,
    /// The controls, the tail past `degree` zero.
    controls: [Point2; MAX_BEZIER_CTRL],
    end: Point2,
}

impl Bezier {
    /// The Bézier over `controls`, one more than its degree.
    ///
    /// # Errors
    ///
    /// [`ProfileError::BezierDegree`] unless there are 2 to [`MAX_BEZIER_CTRL`] controls.
    pub fn new(controls: &[Point2]) -> Result<Self, ProfileError> {
        let degree = controls.len().saturating_sub(1);
        let bad = ProfileError::BezierDegree { degree };
        let (Ok(small), Some(&end)) = (u8::try_from(degree), controls.last()) else {
            return Err(bad);
        };
        if !(1..=MAX_BEZIER_DEGREE).contains(&degree) {
            return Err(bad);
        }
        let mut all = [Point2::new(0.0, 0.0); MAX_BEZIER_CTRL];
        for (slot, &c) in all.iter_mut().zip(controls) {
            *slot = c;
        }
        Ok(Self {
            degree: small,
            controls: all,
            end,
        })
    }

    /// The degree.
    #[must_use]
    pub const fn degree(&self) -> usize {
        self.degree as usize
    }

    /// The control points, `degree + 1` of them.
    #[must_use]
    pub fn controls(&self) -> &[Point2] {
        let n = self.degree();
        self.controls.get(..=n).unwrap_or(&[])
    }

    /// The first control.
    #[must_use]
    pub const fn start(&self) -> Point2 {
        let [first, ..] = self.controls;
        first
    }

    /// The last control.
    #[must_use]
    pub const fn end(&self) -> Point2 {
        self.end
    }

    /// The same curve traversed the other way.
    #[must_use]
    pub fn reversed(&self) -> Self {
        let mut all = [Point2::new(0.0, 0.0); MAX_BEZIER_CTRL];
        for (slot, &c) in all.iter_mut().zip(self.controls().iter().rev()) {
            *slot = c;
        }
        Self {
            degree: self.degree,
            controls: all,
            end: self.start(),
        }
    }
}

/// One boundary segment, in a frame's coordinates, as a path gives it.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Seg2 {
    /// The line from `a` to `b`.
    Line {
        /// Its start.
        a: Point2,
        /// Its end.
        b: Point2,
    },
    /// The arc about `centre` from angle `start` sweeping `sweep` radians (positive:
    /// counter-clockwise). Stored as given: the end is not computed.
    Arc {
        /// Its centre.
        centre: Point2,
        /// Its radius.
        radius: f64,
        /// Its start angle.
        start: f64,
        /// Its signed sweep.
        sweep: f64,
    },
    /// The cubic Bézier of `p0` to `p3`.
    Cubic {
        /// Its start.
        p0: Point2,
        /// The first inner control.
        p1: Point2,
        /// The second inner control.
        p2: Point2,
        /// Its end.
        p3: Point2,
    },
    /// The rational quadratic Bézier from `a` to `b` with control `apex` of weight `w` (end
    /// weights 1): a conic arc.
    Conic {
        /// Its start.
        a: Point2,
        /// The apex, where the end tangents meet.
        apex: Point2,
        /// Its end.
        b: Point2,
        /// The apex's weight.
        w: f64,
    },
    /// A Bézier of degree 1 to [`MAX_BEZIER_DEGREE`].
    Bezier(Bezier),
}

impl Seg2 {
    /// Where it starts, or `None` for an arc whose centre, radius or start is not finite
    /// (its end point is not worked out here).
    #[must_use]
    pub fn start(&self) -> Option<Point2> {
        match *self {
            Self::Line { a, .. } | Self::Conic { a, .. } => Some(a),
            Self::Arc {
                centre,
                radius,
                start,
                ..
            } => arc_point(centre, radius, start),
            Self::Cubic { p0, .. } => Some(p0),
            Self::Bezier(b) => Some(b.start()),
        }
    }

    /// Where it ends: as [`Seg2::start`], an arc's is `centre + radius (cos, sin)` at
    /// `start + sweep`.
    #[must_use]
    pub fn end(&self) -> Option<Point2> {
        match *self {
            Self::Line { b, .. } | Self::Conic { b, .. } => Some(b),
            Self::Arc {
                centre,
                radius,
                start,
                sweep,
            } => arc_point(centre, radius, start + sweep),
            Self::Cubic { p3, .. } => Some(p3),
            Self::Bezier(b) => Some(b.end()),
        }
    }

    /// The same curve traversed the other way.
    #[must_use]
    pub fn reversed(&self) -> Self {
        match *self {
            Self::Line { a, b } => Self::Line { a: b, b: a },
            Self::Arc {
                centre,
                radius,
                start,
                sweep,
            } => Self::Arc {
                centre,
                radius,
                start: start + sweep,
                sweep: -sweep,
            },
            Self::Cubic { p0, p1, p2, p3 } => Self::Cubic {
                p0: p3,
                p1: p2,
                p2: p1,
                p3: p0,
            },
            Self::Conic { a, apex, b, w } => Self::Conic {
                a: b,
                apex,
                b: a,
                w,
            },
            Self::Bezier(b) => Self::Bezier(b.reversed()),
        }
    }

    /// Whether it is a line or an arc: the pieces a polyline with bulges holds.
    #[must_use]
    pub const fn is_line_or_arc(&self) -> bool {
        matches!(self, Self::Line { .. } | Self::Arc { .. })
    }
}

fn arc_point(centre: Point2, radius: f64, angle: f64) -> Option<Point2> {
    let (s, c) = scx_num::fmath::sin_cos(angle);
    let p = Point2::new(centre.x + radius * c, centre.y + radius * s);
    (p.x.is_finite() && p.y.is_finite()).then_some(p)
}

/// A closed loop of segments, each starting where the one before ends (not checked: the
/// recognitions decide what they accept).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Loop2 {
    /// The segments in order.
    pub segs: Vec<Seg2>,
}

impl Loop2 {
    /// The loop traversed the other way: the segments in reverse order, each reversed.
    #[must_use]
    pub fn reversed(&self) -> Self {
        Self {
            segs: self.segs.iter().rev().map(Seg2::reversed).collect(),
        }
    }
}
