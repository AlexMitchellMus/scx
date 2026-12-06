// Written for solidcorex. Apache-2.0.
//! Conservative planar bounds (research 79 DX3): of points, of a whole circle, of a whole
//! ellipse and of a polyline with bulged edges, each rounded outwards.
//!
//! Ported from the pin's `prism/bounds.rs` and `prism/bounds/bulges.rs` with the outward
//! bounds and the refusal domains unchanged. The bulged-polyline bounds use no trigonometry
//! and no sampling: every number is an interval of real arithmetic on the stored `f64`s, and
//! a nonzero subnormal input or intermediate refuses. No recursion.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `PathRefusal { reason: String }` shared with conversion | [`BoundsRefusal`] `{ cause: BoundsCause }`, kind `Refused` or `Exhausted` |
//! | points are `Vec2` | [`Point2`] |

use core::fmt;

use scx_num::error::ErrorKind;
use scx_num::vector2d::{Point2, Vec2};

use crate::arc_conversion::{MAX_PATH_ITEMS, Vertex};
use crate::recognition::Vector2;

/// Why bounds cannot be made.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum BoundsCause {
    /// A box's corners are not finite and ordered.
    NotOrdered,
    /// A point is not finite.
    NonFinitePoint,
    /// A dimension is not finite and above zero.
    DimensionNotPositive,
    /// No points were given.
    NoPoints,
    /// An ellipse's support or parameters are not valid.
    EllipseSupport,
    /// A polyline needs 2 to the admitted number of vertices.
    VertexCount,
    /// The work count of a polyline overflows.
    WorkOverflow,
    /// The work a polyline's bounds take is past the budget, found before any vertex is read.
    WorkBudget,
    /// A vertex or bulge is not finite, or a bulge is past a half turn.
    NonFiniteVertex,
    /// The last vertex of an open polyline has a bulge.
    OpenTerminalBulge,
    /// A closed polyline repeats its first vertex at the seam.
    ClosedDuplicate,
    /// An edge of no length carries a bulge.
    ZeroChordBulge,
    /// An interval is not finite, or is subnormal (not representable as a support interval).
    IntervalRange,
    /// A support's arithmetic overflows or underflows.
    SupportArithmetic,
    /// A support divisor interval contains zero.
    SupportDivisor,
    /// A support radius has collapsed.
    SupportRadius,
    /// Chord coordinates need finite points and a finite positive chord.
    ChordInputs,
    /// Chord coordinates are not finite.
    ChordResult,
}

impl BoundsCause {
    /// What the caller does next: the work budget is `Exhausted`, the rest `Refused`.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::WorkBudget | Self::WorkOverflow => ErrorKind::Exhausted,
            _ => ErrorKind::Refused,
        }
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotOrdered => "bounds_not_ordered",
            Self::NonFinitePoint => "bounds_non_finite_point",
            Self::DimensionNotPositive => "bounds_dimension_not_positive",
            Self::NoPoints => "bounds_no_points",
            Self::EllipseSupport => "bounds_ellipse_support",
            Self::VertexCount => "bounds_vertex_count",
            Self::WorkOverflow => "bounds_work_overflow",
            Self::WorkBudget => "bounds_work_budget",
            Self::NonFiniteVertex => "bounds_non_finite_vertex",
            Self::OpenTerminalBulge => "bounds_open_terminal_bulge",
            Self::ClosedDuplicate => "bounds_closed_duplicate",
            Self::ZeroChordBulge => "bounds_zero_chord_bulge",
            Self::IntervalRange => "bounds_interval_range",
            Self::SupportArithmetic => "bounds_support_arithmetic",
            Self::SupportDivisor => "bounds_support_divisor",
            Self::SupportRadius => "bounds_support_radius",
            Self::ChordInputs => "bounds_chord_inputs",
            Self::ChordResult => "bounds_chord_result",
        }
    }
}

impl fmt::Display for BoundsCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::NotOrdered => "bounds must be finite and ordered",
            Self::NonFinitePoint => "nonfinite point",
            Self::DimensionNotPositive => "dimension must be finite and positive",
            Self::NoPoints => "point array is empty",
            Self::EllipseSupport => "invalid ellipse support or parameters",
            Self::VertexCount => "vertex count exceeds admission or needs at least two vertices",
            Self::WorkOverflow => "work count overflow",
            Self::WorkBudget => "work budget exceeded before vertex scan",
            Self::NonFiniteVertex => "nonfinite vertex/bulge or more than a half turn",
            Self::OpenTerminalBulge => "open terminal bulge must be zero",
            Self::ClosedDuplicate => {
                "closed polyline must not duplicate its first vertex at the seam"
            }
            Self::ZeroChordBulge => "zero chord cannot carry a nonzero bulge",
            Self::IntervalRange => "nonfinite or subnormal support interval is not representable",
            Self::SupportArithmetic => "support arithmetic overflow or underflow",
            Self::SupportDivisor => "support divisor contains zero",
            Self::SupportRadius => "support radius has collapsed",
            Self::ChordInputs => {
                "coordinates must be finite and the chord must have finite positive length"
            }
            Self::ChordResult => "coordinates in chord units must be finite",
        })
    }
}

/// Bounds or a planar transform refused.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BoundsRefusal {
    /// Why.
    pub cause: BoundsCause,
}

impl BoundsRefusal {
    /// The cause's kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        self.cause.kind()
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        self.cause.name()
    }
}

impl fmt::Display for BoundsRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.cause.fmt(f)
    }
}

impl core::error::Error for BoundsRefusal {}

pub(crate) const fn refuse(cause: BoundsCause) -> BoundsRefusal {
    BoundsRefusal { cause }
}

type Result<T> = core::result::Result<T, BoundsRefusal>;

/// Bounds with conservative extrema in planar coordinates.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bounds {
    /// Minimum coordinates.
    pub min: Point2,
    /// Maximum coordinates.
    pub max: Point2,
}

impl Bounds {
    /// Validate bounds without changing either corner.
    ///
    /// # Errors
    ///
    /// [`BoundsCause::NotOrdered`] unless both are finite with `min <= max` in each axis.
    pub fn new(min: Point2, max: Point2) -> Result<Self> {
        if !min.to_vec().is_finite() || !max.to_vec().is_finite() || min.x > max.x || min.y > max.y
        {
            return Err(refuse(BoundsCause::NotOrdered));
        }
        Ok(Self { min, max })
    }

    /// The enclosure of two boxes.
    #[must_use]
    pub fn union(self, other: Self) -> Self {
        Self {
            min: Point2::new(self.min.x.min(other.min.x), self.min.y.min(other.min.y)),
            max: Point2::new(self.max.x.max(other.max.x), self.max.y.max(other.max.y)),
        }
    }
}

pub(crate) fn finite_point(point: Point2) -> Result<Point2> {
    if point.to_vec().is_finite() {
        Ok(point)
    } else {
        Err(refuse(BoundsCause::NonFinitePoint))
    }
}

pub(crate) fn positive(value: f64) -> Result<f64> {
    if value.is_finite() && value > 0.0 {
        Ok(value)
    } else {
        Err(refuse(BoundsCause::DimensionNotPositive))
    }
}

fn up(x: f64) -> f64 {
    x.next_up()
}

/// Enclose a complete circular support, rounded outwards.
///
/// # Errors
///
/// [`BoundsRefusal`] for a non-finite centre, a radius that is not positive and finite, or a
/// box that overflows.
pub fn supporting_circle(c: Point2, r: f64) -> Result<Bounds> {
    finite_point(c)?;
    positive(r)?;
    // One outward ulp encloses each correctly rounded sum and difference, subnormal results
    // included. An overflowing outward bound is refused.
    Bounds::new(
        Point2::new(-up(-(c.x - r)), -up(-(c.y - r))),
        Point2::new(up(c.x + r), up(c.y + r)),
    )
}

/// Enclose stored points without reconstructing geometry.
///
/// # Errors
///
/// [`BoundsRefusal`] for no points or a non-finite one.
pub fn point_bounds(points: &[Point2]) -> Result<Bounds> {
    let first = finite_point(
        *points
            .first()
            .ok_or_else(|| refuse(BoundsCause::NoPoints))?,
    )?;
    let mut bounds = Bounds::new(first, first)?;
    for point in points.iter().skip(1) {
        let point = finite_point(*point)?;
        bounds = bounds.union(Bounds::new(point, point)?);
    }
    Ok(bounds)
}

/// Enclose the supporting ellipse by outward L1 axis bounds.
///
/// # Errors
///
/// [`BoundsRefusal`] for a non-finite centre or axis, a ratio outside `(0, 1]`, non-finite
/// parameters, or a box that overflows.
pub fn ellipse_bounds(c: Point2, major: Vec2, ratio: f64, t0: f64, t1: f64) -> Result<Bounds> {
    finite_point(c)?;
    if !major.is_finite() {
        return Err(refuse(BoundsCause::NonFinitePoint));
    }
    if major == Vec2::ZERO
        || !ratio.is_finite()
        || ratio <= 0.0
        || ratio > 1.0
        || !t0.is_finite()
        || !t1.is_finite()
    {
        return Err(refuse(BoundsCause::EllipseSupport));
    }
    // |x - cx| <= |major.x| + ratio |major.y|, likewise for y. Each nonnegative product and sum
    // is rounded outward on its own; abs is exact. No hypot or trig accuracy is assumed.
    let x = up(major.x.abs() + up(ratio * major.y.abs()));
    let y = up(major.y.abs() + up(ratio * major.x.abs()));
    Bounds::new(
        Point2::new(-up(-(c.x - x)), -up(-(c.y - y))),
        Point2::new(up(c.x + x), up(c.y + y)),
    )
}

// ---- a polyline with bulged edges --------------------------------------------------------

const MAX_WORK: usize = 64 << 20;
const EDGE_WORK: usize = 512;

fn iv_refuse(cause: BoundsCause) -> BoundsRefusal {
    refuse(cause)
}

// Intervals enclose REAL arithmetic on the supplied binary64 ends and bulge. Nonzero subnormal
// inputs and intermediates and infinite outward ends refuse. This is conservative admission,
// not a tolerance or an ulp promise for any transcendental function.
#[derive(Clone, Copy)]
struct Interval {
    lo: f64,
    hi: f64,
}

impl Interval {
    fn checked(lo: f64, hi: f64) -> Result<Self> {
        if lo > hi
            || !lo.is_finite()
            || !hi.is_finite()
            || (lo != 0.0 && !lo.is_normal())
            || (hi != 0.0 && !hi.is_normal())
        {
            return Err(iv_refuse(BoundsCause::IntervalRange));
        }
        Ok(Self { lo, hi })
    }

    fn exact(value: f64) -> Result<Self> {
        Self::checked(value, value)
    }

    fn rounded(value: f64) -> Result<Self> {
        if value == 0.0 || !value.is_normal() {
            return Err(iv_refuse(BoundsCause::SupportArithmetic));
        }
        Self::checked(-up(-value), up(value))
    }

    fn neg(self) -> Self {
        Self {
            lo: -self.hi,
            hi: -self.lo,
        }
    }

    fn sum(a: f64, b: f64) -> Result<Self> {
        if a == 0.0 {
            return Self::exact(b);
        }
        if b == 0.0 {
            return Self::exact(a);
        }
        if a == -b {
            return Self::exact(0.0);
        }
        Self::rounded(a + b)
    }

    fn product(a: f64, b: f64) -> Result<Self> {
        if a == 0.0 || b == 0.0 {
            return Self::exact(0.0);
        }
        if a.abs() == 1.0 {
            return Self::exact(if a < 0.0 { -b } else { b });
        }
        if b.abs() == 1.0 {
            return Self::exact(if b < 0.0 { -a } else { a });
        }
        Self::rounded(a * b)
    }

    fn quotient(a: f64, b: f64) -> Result<Self> {
        if b == 0.0 {
            return Err(iv_refuse(BoundsCause::SupportDivisor));
        }
        if a == 0.0 {
            return Self::exact(0.0);
        }
        if b.abs() == 1.0 {
            return Self::exact(if b < 0.0 { -a } else { a });
        }
        Self::rounded(a / b)
    }

    fn hull(self, other: Self) -> Result<Self> {
        Self::checked(self.lo.min(other.lo), self.hi.max(other.hi))
    }

    fn add(self, rhs: Self) -> Result<Self> {
        let lo = Self::sum(self.lo, rhs.lo)?.lo;
        let hi = Self::sum(self.hi, rhs.hi)?.hi;
        Self::checked(lo, hi)
    }

    fn sub(self, rhs: Self) -> Result<Self> {
        self.add(rhs.neg())
    }

    fn mul(self, rhs: Self) -> Result<Self> {
        Self::product(self.lo, rhs.lo)?
            .hull(Self::product(self.lo, rhs.hi)?)?
            .hull(Self::product(self.hi, rhs.lo)?)?
            .hull(Self::product(self.hi, rhs.hi)?)
    }

    fn div(self, rhs: Self) -> Result<Self> {
        if rhs.lo <= 0.0 && rhs.hi >= 0.0 {
            return Err(iv_refuse(BoundsCause::SupportDivisor));
        }
        Self::quotient(self.lo, rhs.lo)?
            .hull(Self::quotient(self.lo, rhs.hi)?)?
            .hull(Self::quotient(self.hi, rhs.lo)?)?
            .hull(Self::quotient(self.hi, rhs.hi)?)
    }

    fn abs(self) -> Result<Self> {
        let hi = self.lo.abs().max(self.hi.abs());
        let lo = if self.lo <= 0.0 && self.hi >= 0.0 {
            0.0
        } else {
            self.lo.abs().min(self.hi.abs())
        };
        Self::checked(lo, hi)
    }
}

fn supporting_arc(from: Vertex, to: Point2) -> Result<Bounds> {
    let (x0, y0) = (Interval::exact(from.at.x)?, Interval::exact(from.at.y)?);
    let (x1, y1) = (Interval::exact(to.x)?, Interval::exact(to.y)?);
    let b = Interval::exact(from.bulge)?;
    let b2 = b.mul(b)?;
    let one = Interval::exact(1.0)?;
    let two = Interval::exact(2.0)?;
    let four = Interval::exact(4.0)?;
    let (dx, dy) = (x1.sub(x0)?, y1.sub(y0)?);
    // Centre = midpoint + perp(chord / (4 b)) (1 - b^2). The chord's components are divided
    // first, so no standalone 1/b is formed.
    let divisor = four.mul(b)?;
    let (qx, qy) = (dx.div(divisor)?, dy.div(divisor)?);
    let factor = one.sub(b2)?;
    let cx = x0.div(two)?.add(x1.div(two)?)?.sub(qy.mul(factor)?)?;
    let cy = y0.div(two)?.add(y1.div(two)?)?.add(qx.mul(factor)?)?;
    // r = |chord / (4 b)|_2 (1 + b^2) <= its L1 analogue. Every term is enclosed before the
    // upper radius is chosen, so no libm rounding bound is hidden here.
    let radius = qx.abs()?.add(qy.abs()?)?.mul(one.add(b2)?)?.hi;
    if radius <= 0.0 {
        return Err(iv_refuse(BoundsCause::SupportRadius));
    }
    let radius = Interval::exact(radius)?;
    let x = cx.sub(radius)?.hull(cx.add(radius)?)?;
    let y = cy.sub(radius)?.hull(cy.add(radius)?)?;
    Bounds::new(Point2::new(x.lo, y.lo), Point2::new(x.hi, y.hi))
}

fn edge(from: Vertex, to: Point2) -> Result<Bounds> {
    if from.at == to && from.bulge != 0.0 {
        return Err(refuse(BoundsCause::ZeroChordBulge));
    }
    let endpoints = Bounds::new(
        Point2::new(from.at.x.min(to.x), from.at.y.min(to.y)),
        Point2::new(from.at.x.max(to.x), from.at.y.max(to.y)),
    )?;
    if from.bulge == 0.0 {
        return Ok(endpoints);
    }
    let support = supporting_arc(from, to)?;
    // The stored ends are included even for an extremely wide support interval: neither a
    // support reconstruction nor a hull may discard them.
    Ok(endpoints.union(support))
}

/// Validate and bound the vertices of a polyline with bulges, whole supporting circles
/// included (not only the directed arcs), without copying. `max_vertices` and `max_work` may
/// only tighten the hard limits. The work is `len + 512 edges`, checked BEFORE any value is
/// scanned; a caller that wants a whole-file budget charges that same cost cumulatively.
///
/// # Errors
///
/// [`BoundsRefusal`]: the vertex count or work budget, a non-finite vertex or bulge, a bulge
/// past a half turn, a terminal bulge on an open polyline, a duplicated seam on a closed one,
/// a zero chord with a bulge, or arithmetic that overflows, underflows or is subnormal.
pub fn bulged_bounds(
    vertices: &[Vertex],
    closed: bool,
    max_vertices: usize,
    max_work: usize,
) -> Result<Bounds> {
    let count = vertices.len();
    if !(2..=max_vertices.min(MAX_PATH_ITEMS)).contains(&count) {
        return Err(refuse(BoundsCause::VertexCount));
    }
    let edges = if closed { count } else { count - 1 };
    let work = edges
        .checked_mul(EDGE_WORK)
        .and_then(|cost| cost.checked_add(count))
        .ok_or_else(|| refuse(BoundsCause::WorkOverflow))?;
    if work > max_work.min(MAX_WORK) {
        return Err(refuse(BoundsCause::WorkBudget));
    }
    if vertices
        .iter()
        .any(|v| !v.at.to_vec().is_finite() || !v.bulge.is_finite() || v.bulge.abs() > 1.0)
    {
        return Err(refuse(BoundsCause::NonFiniteVertex));
    }
    if !closed && vertices.last().is_some_and(|v| v.bulge != 0.0) {
        return Err(refuse(BoundsCause::OpenTerminalBulge));
    }
    // Zero-bulge coincident points are valid authored LINE geometry, but must not silently
    // admit the duplicated terminal vertex of a closed polyline.
    if closed
        && vertices
            .first()
            .zip(vertices.last())
            .is_some_and(|(first, last)| first.at == last.at)
    {
        return Err(refuse(BoundsCause::ClosedDuplicate));
    }
    let mut pairs = vertices.iter().zip(vertices.iter().skip(1));
    let (first, second) = pairs
        .next()
        .ok_or_else(|| refuse(BoundsCause::VertexCount))?;
    let mut total = edge(*first, second.at)?;
    for (from, to) in pairs {
        total = total.union(edge(*from, to.at)?);
    }
    if closed {
        let (last, first) = vertices
            .last()
            .zip(vertices.first())
            .ok_or_else(|| refuse(BoundsCause::VertexCount))?;
        total = total.union(edge(*last, first.at)?);
    }
    Ok(total)
}

/// The squared distance from `q` to the box of `segment`'s control points, rounded down: a
/// lower bound on the squared distance from `q` to any point of the segment, which lies in
/// their hull (pin `fit_projection::seg_ctrl_aabb_dist2`, new at 303f928276, by which a sketch
/// takes a curve's pieces nearest first). A line's are its ends, a cubic's and a Bézier's
/// their controls, a hyperbola arc's its ends and apex. An arc, circle or ellipse arc has no
/// control polygon here: 0, the bound that holds for any curve, as the pin gives an arc (the
/// pin's ellipse quarters are conics with an apex; scx holds an ellipse arc by its axes).
#[must_use]
pub fn segment_control_box_dist2(segment: &crate::Segment, q: Point2) -> f64 {
    use crate::Segment as S;
    let box_dist2 = |points: &[Point2]| {
        let Some(&first) = points.first() else {
            return 0.0;
        };
        let (mut lo, mut hi) = (first, first);
        for p in points {
            lo = Point2::new(lo.x.min(p.x), lo.y.min(p.y));
            hi = Point2::new(hi.x.max(p.x), hi.y.max(p.y));
        }
        let gap = |q: f64, lo: f64, hi: f64| {
            if q < lo {
                lo - q
            } else if q > hi {
                q - hi
            } else {
                0.0
            }
        };
        let (dx, dy) = (gap(q.x, lo.x, hi.x), gap(q.y, lo.y, hi.y));
        // a difference, two products and a sum, each rounded once: kept below the exact value
        (dx * dx + dy * dy) * (1.0 - 8.0 * f64::EPSILON)
    };
    match segment {
        S::Line { start, end } => box_dist2(&[*start, *end]),
        S::Cubic { start, c1, c2, end } => box_dist2(&[*start, *c1, *c2, *end]),
        S::Hyperbola {
            start, apex, end, ..
        } => box_dist2(&[*start, *apex, *end]),
        S::Bezier(b) => box_dist2(b.controls()),
        S::Arc { .. } | S::Circle { .. } | S::Ellipse { .. } => 0.0,
    }
}
