// Written for solidcorex. Apache-2.0.
//! The residual library (research 79 §1.3): each residual written once over a [`Scalar`]
//! and evaluated in `f64`, [`Ivl`](scx_num::interval::Ivl) and [`Grad`](crate::Grad).
//!
//! The same body runs in every ring, so the `f64` residual equals a `Grad`'s value bit for
//! bit and lies inside the interval residual at a point (and at every point of a box) of
//! the operands. Degeneracy is decided exactly on the operands' values when every operand is
//! a point (`f64`, a `Grad`'s value, an interval of one number); on ranges the decision is
//! skipped and the enclosure stays sound.
//!
//! A residual's weight is a [`Weight`], a plain number frozen for the iteration (research 79
//! §1.2 R6, §7 Q3): it scales the residual and carries no derivative, the scaling of a
//! Gauss-Newton step rather than part of the function solved.
//!
//! | Residual | pin `eval/constraint.rs` |
//! |---|---|
//! | [`unit()`] | `unit`, without its `1e-12` floor |
//! | [`circumcenter`], [`circumradius`] | `circumcenter`, `circumradius` |
//! | [`point_on_line`] | `point_on_line`, without its `1e-12` floor |
//! | [`point_on_circle`] | `point_on_circle` |
//! | [`point_on_curve`] | ops `point_on_curve`, operands typed |
//! | [`plane_distance`] | `plane_distance` |
//! | [`plane_angle`] | `plane_angle` |
//! | [`plane_reversed`] | `plane_reversed`, exact, any ring |
//! | [`plane_angle_residual`] | `plane_angle_residual`, one shape, exact switch |
//! | [`Weight`] | `weight`, `size`, frozen |

use core::cmp::Ordering;
use core::f64::consts::FRAC_PI_2;

use scx_num::predicates::{FILTER_FLOOR, cross_is_zero, dot_sign, orient2d};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};

use crate::error::{Degenerate, ResidualError};
use crate::scalar::Scalar;

/// A residual's result.
pub type Result<T> = core::result::Result<T, ResidualError>;

/// A residual's weight: a positive finite length, frozen for one solver iteration (taken from
/// the iterate's values, never differentiated).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Weight(f64);

impl Weight {
    /// The weight `length`.
    ///
    /// # Errors
    /// [`Degenerate::ZeroVector`] for a length that is not positive;
    /// [`ResidualError::Unrepresentable`] for one that is not finite.
    pub fn new(length: f64) -> Result<Self> {
        if !length.is_finite() {
            return Err(ResidualError::Unrepresentable);
        }
        if length > 0.0 {
            Ok(Self(length))
        } else {
            Err(Degenerate::ZeroVector.into())
        }
    }

    /// The weight of a vector's length (the pin's `weight(v.len())`).
    ///
    /// # Errors
    /// As [`Weight::new`]: a zero vector is [`Degenerate::ZeroVector`].
    pub fn of_vector(v: Vec3) -> Result<Self> {
        Self::new(f64::hypot3(v.x, v.y, v.z))
    }

    /// The geometric mean of two weights, `sqrt(a) sqrt(b)` (the pin's `size`, the scale of a
    /// residual between two lengths), which neither overflows nor underflows where `a b`
    /// would.
    #[must_use]
    pub fn mean(a: Self, b: Self) -> Self {
        Self(a.0.sqrt() * b.0.sqrt())
    }

    /// The weight's value.
    #[must_use]
    pub const fn get(self) -> f64 {
        self.0
    }
}

/// The two points of a line, or the three of a circle, that a point is held on
/// ([`point_on_curve`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum CurveOperands<T> {
    /// The line through `a` and `b`.
    Line {
        /// A point of the line.
        a: Point3<T>,
        /// Another point of the line.
        b: Point3<T>,
    },
    /// The circle through `a`, `b` and `c`.
    Circle {
        /// A point of the circle.
        a: Point3<T>,
        /// A second point of the circle.
        b: Point3<T>,
        /// A third point of the circle.
        c: Point3<T>,
    },
}

/// A point-on-curve residual, by the curve's kind.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum OnCurve<T> {
    /// [`point_on_line`]'s three components.
    Line([T; 3]),
    /// [`point_on_circle`]'s height and radial error.
    Circle([T; 2]),
}

/// The values of a point's coordinates, when each is a finite point of its ring.
fn value<T: Scalar>(p: Point3<T>) -> Option<Point3> {
    let one = |t: T| {
        let (lo, hi) = t.bounds();
        (lo == hi && lo.is_finite()).then_some(lo)
    };
    Some(Point3::new(one(p.x)?, one(p.y)?, one(p.z)?))
}

/// The values of a vector's components, when each is a finite point of its ring.
fn value_vec<T: Scalar>(v: Vec3<T>) -> Option<Vec3> {
    value(v.to_point()).map(Point3::to_vec)
}

/// Whether a scalar is exactly the point zero.
fn is_zero<T: Scalar>(t: T) -> bool {
    t.bounds() == (0.0, 0.0)
}

fn len<T: Scalar>(v: Vec3<T>) -> T {
    T::hypot3(v.x, v.y, v.z)
}

/// `r`, when every component is representable.
fn finish<T: Scalar, const K: usize>(r: [T; K]) -> Result<[T; K]> {
    if r.iter().all(|t| t.representable()) {
        Ok(r)
    } else {
        Err(ResidualError::Unrepresentable)
    }
}

/// Refuses three point operands that are collinear, exactly: three points of space are
/// collinear exactly when their projections on the three coordinate planes all are. A
/// projection whose float orientation clears Shewchuk's first error bound (`ccwerrboundA`)
/// proves the points are not collinear at once; only near-collinear points reach the exact
/// predicate.
fn refuse_collinear<T: Scalar>(a: Point3<T>, b: Point3<T>, c: Point3<T>) -> Result<()> {
    /// `ccwerrboundA`, with `eps = 2^-53`.
    const CCW_A: f64 = (3.0 + 16.0 * (f64::EPSILON / 2.0)) * (f64::EPSILON / 2.0);
    let (Some(a), Some(b), Some(c)) = (value(a), value(b), value(c)) else {
        return Ok(());
    };
    let (u, v) = (b - a, c - a);
    let clear = |p: f64, q: f64| {
        let sum = p.abs() + q.abs();
        sum >= FILTER_FLOOR && sum.is_finite() && (p - q).abs() > CCW_A * sum
    };
    if clear(u.x * v.y, u.y * v.x) || clear(u.y * v.z, u.z * v.y) || clear(u.z * v.x, u.x * v.z) {
        return Ok(());
    }
    let flat = |f: fn(Point3) -> Point2| orient2d(f(a), f(b), f(c)) == Ordering::Equal;
    if flat(|p| Point2::new(p.x, p.y))
        && flat(|p| Point2::new(p.y, p.z))
        && flat(|p| Point2::new(p.z, p.x))
    {
        return Err(Degenerate::CollinearCirclePoints.into());
    }
    Ok(())
}

/// `v` scaled to length 1.
///
/// # Errors
/// [`Degenerate::ZeroVector`] for the zero vector (a point operand);
/// [`ResidualError::Unrepresentable`] when the result is not finite.
pub fn unit<T: Scalar>(v: Vec3<T>) -> Result<Vec3<T>> {
    let n = len(v);
    if is_zero(n) {
        return Err(Degenerate::ZeroVector.into());
    }
    finish((v / n).to_array()).map(Vec3::from)
}

/// The centre of the circle through `a`, `b` and `c`, in their plane:
/// `a + (n × u (v·v) + v × n (u·u)) / (2 n·n)` with `u = b - a`, `v = c - a`, `n = u × v`.
///
/// # Errors
/// [`Degenerate::CollinearCirclePoints`] for collinear (or coincident) points, decided
/// exactly; [`ResidualError::Unrepresentable`] when the result is not finite.
pub fn circumcenter<T: Scalar>(a: Point3<T>, b: Point3<T>, c: Point3<T>) -> Result<Point3<T>> {
    refuse_collinear(a, b, c)?;
    let (u, v) = (b - a, c - a);
    let n = u.cross(v);
    let k = T::lift(0.5) / n.dot(n);
    let o = a + (n.cross(u) * v.dot(v) + v.cross(n) * u.dot(u)) * k;
    finish(o.to_array()).map(Point3::from)
}

/// The radius of the circle through `a`, `b` and `c`: `|ab| |bc| |ca| / (2 |ab × ac|)`.
///
/// # Errors
/// As [`circumcenter`].
pub fn circumradius<T: Scalar>(a: Point3<T>, b: Point3<T>, c: Point3<T>) -> Result<T> {
    refuse_collinear(a, b, c)?;
    let r = len(b - a) * len(c - b) * len(a - c) / (T::lift(2.0) * len((b - a).cross(c - a)));
    finish([r]).map(|[r]| r)
}

/// The offset of `p` from the infinite line through `a` and `b`, as a vector:
/// `(p - a) × (b - a) / |b - a|` (its length the distance), the direction made unit before
/// the product so that no product underflows or overflows.
///
/// # Errors
/// [`Degenerate::CoincidentLinePoints`] when `a` and `b` are equal points;
/// [`ResidualError::Unrepresentable`] when the result is not finite.
pub fn point_on_line<T: Scalar>(p: Point3<T>, a: Point3<T>, b: Point3<T>) -> Result<[T; 3]> {
    if let (Some(va), Some(vb)) = (value(a), value(b))
        && va == vb
    {
        return Err(Degenerate::CoincidentLinePoints.into());
    }
    let d = b - a;
    finish((p - a).cross(d / len(d)).to_array())
}

/// The height of `p` above the plane of the circle through `a`, `b` and `c` (along
/// `(b - a) × (c - a)`) and its radial error in that plane, its distance from the axis less
/// the radius.
///
/// # Errors
/// [`Degenerate::CollinearCirclePoints`] as [`circumcenter`]; in a ring that carries
/// derivatives, [`Degenerate::PointOnCircleAxis`] when `p`'s evaluated offset in the plane is
/// exactly zero (its distance from the axis has no derivative there);
/// [`ResidualError::Unrepresentable`] when the result is not finite.
pub fn point_on_circle<T: Scalar>(
    p: Point3<T>,
    a: Point3<T>,
    b: Point3<T>,
    c: Point3<T>,
) -> Result<[T; 2]> {
    let centre = circumcenter(a, b, c)?;
    let normal = (b - a).cross(c - a);
    let n = normal / len(normal);
    let d = p - centre;
    let h = d.dot(n);
    let w = d - n * h;
    if T::DERIVATIVES && value_vec(w) == Some(Vec3::new(0.0, 0.0, 0.0)) {
        return Err(Degenerate::PointOnCircleAxis.into());
    }
    finish([h, len(w) - len(a - centre)])
}

/// The point-on-curve residual for typed operands: [`point_on_line`] or
/// [`point_on_circle`].
///
/// # Errors
/// As the residual for the curve's kind.
pub fn point_on_curve<T: Scalar>(p: Point3<T>, curve: &CurveOperands<T>) -> Result<OnCurve<T>> {
    match *curve {
        CurveOperands::Line { a, b } => point_on_line(p, a, b).map(OnCurve::Line),
        CurveOperands::Circle { a, b, c } => point_on_circle(p, a, b, c).map(OnCurve::Circle),
    }
}

/// The signed distance of `p` from the plane through `origin` with unit normal `normal`.
///
/// # Errors
/// [`ResidualError::Unrepresentable`] when the result is not finite.
pub fn plane_distance<T: Scalar>(p: Point3<T>, origin: Point3<T>, normal: Vec3<T>) -> Result<T> {
    finish([(p - origin).dot(normal)]).map(|[r]| r)
}

/// The signed angle of the run `end - start` to the plane with unit normal `normal`,
/// `atan2(run·n, |run × n|)`, unrefused (the callers check first).
fn angle_to_plane<T: Scalar>(run: Vec3<T>, normal: Vec3<T>) -> T {
    T::atan2(run.dot(normal), len(run.cross(normal)))
}

/// Refuses a zero run, and in a ring that carries derivatives a run along the normal,
/// exactly.
fn refuse_run<T: Scalar>(start: Point3<T>, end: Point3<T>, normal: Vec3<T>) -> Result<()> {
    let (Some(s), Some(e)) = (value(start), value(end)) else {
        return Ok(());
    };
    if s == e {
        return Err(Degenerate::ZeroVector.into());
    }
    if T::DERIVATIVES
        && let Some(n) = value_vec(normal)
        && cross_is_zero(s, e, n)
    {
        return Err(Degenerate::RunAlongNormal.into());
    }
    Ok(())
}

/// The signed angle of the line from `start` to `end` to the plane with unit normal `normal`
/// (`-pi/2..=pi/2`, positive towards the normal) and the line's length.
///
/// # Errors
/// [`Degenerate::ZeroVector`] when `start` and `end` are equal points; in a ring that carries
/// derivatives, [`Degenerate::RunAlongNormal`] when the run is exactly along `normal` (the
/// angle has no derivative there); [`ResidualError::Unrepresentable`] when the result is not
/// finite.
pub fn plane_angle<T: Scalar>(start: Point3<T>, end: Point3<T>, normal: Vec3<T>) -> Result<(T, T)> {
    refuse_run(start, end, normal)?;
    let run = end - start;
    finish([angle_to_plane(run, normal), len(run)]).map(|[a, l]| (a, l))
}

/// Whether the line from `start` to `end` runs against `normal` (`(end - start)·normal < 0`):
/// the side a line-to-plane angle drives. Exact on points (a run square to the normal is not
/// reversed); on ranges, decided when the range of `run·normal` has one sign, `None` when it
/// holds both.
pub fn plane_reversed<T: Scalar>(
    start: Point3<T>,
    end: Point3<T>,
    normal: Vec3<T>,
) -> Option<bool> {
    if let (Some(s), Some(e), Some(n)) = (value(start), value(end), value_vec(normal)) {
        return Some(dot_sign(s, e, n) == Ordering::Less);
    }
    let (lo, hi) = (end - start).dot(normal).bounds();
    if hi < 0.0 {
        Some(true)
    } else if lo >= 0.0 {
        Some(false)
    } else {
        None
    }
}

/// The residual of a line from `start` to `end` rising at `value` radians (`0..=pi/2`) to
/// the plane with unit normal `normal` (negated when `reversed`), weighted by `length`. One
/// shape for every angle, three components:
///
/// - at exactly `pi/2`, `(unit(run) - n) w`, the direction itself, smooth where the angle's
///   own derivative is not;
/// - below, `[(angle - value) w, 0, 0]`.
///
/// The switch is on the bits of `value`: a right angle must be passed as
/// [`FRAC_PI_2`] (`90f64.to_radians()` is), or it takes the first form one ulp below.
///
/// # Errors
/// [`ResidualError::AngleOutOfRange`] for `value` outside `0..=pi/2`;
/// [`Degenerate::ZeroVector`] for a zero run; below `pi/2`, in a ring that carries
/// derivatives, [`Degenerate::RunAlongNormal`] as [`plane_angle`];
/// [`ResidualError::Unrepresentable`] when the result is not finite.
pub fn plane_angle_residual<T: Scalar>(
    start: Point3<T>,
    end: Point3<T>,
    normal: Vec3<T>,
    reversed: bool,
    value: f64,
    length: Weight,
) -> Result<[T; 3]> {
    if !(0.0..=FRAC_PI_2).contains(&value) {
        return Err(ResidualError::AngleOutOfRange);
    }
    let normal = if reversed { -normal } else { normal };
    let w = T::lift(length.get());
    let run = end - start;
    if value == FRAC_PI_2 {
        let u = unit(run)?;
        return finish(((u - normal) * w).to_array());
    }
    refuse_run(start, end, normal)?;
    let zero = T::lift(0.0);
    finish([
        (angle_to_plane(run, normal) - T::lift(value)) * w,
        zero,
        zero,
    ])
}
