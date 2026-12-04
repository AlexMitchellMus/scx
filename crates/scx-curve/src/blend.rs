// Written for solidcorex. Apache-2.0.
//! Blend curves (row `PT412`): the curve from the end of one curve to the end of another that
//! meets each in position (G0), in tangent direction too (G1), or in curvature too (G2). A
//! port of the pin's `curve::blend`.
//!
//! The blend is one Bezier curve on `[0, 1]`, of the least degree whose control points carry
//! both ends' conditions. An end met at G`k` fixes the `k + 1` control points nearest it, so
//! the degree `n` is the sum of the two orders plus one: 1 from G0 to G0, 3 from G1 to G1, 5
//! from G2 to G2. At a curve's end `p`, with `c'` and `c''` its derivatives there taken leaving
//! the curve (`c'` turned round at its start), and `h` the end's shape factor times the chord
//! between the two ends:
//!
//! ```text
//! P0 = p,   P1 = P0 + h c' / |c'|,   P2 = λ² c'' / (n (n - 1)) + 2 P1 - P0,   λ = n h / |c'|
//! ```
//!
//! The blend's first and second derivatives there are then `λ c'` and `λ² c''`, the curve's own
//! derivatives under the change of parameter `t = t0 ± λ u`, which keeps the tangent, the
//! curvature and the osculating plane (the Bezier end derivatives `n (P1 - P0)` and
//! `n (n - 1) (P2 - 2 P1 + P0)`; Farin, *Curves and Surfaces for CAGD*, on geometric
//! continuity). The second curve's end is met in the same way, its control points counted from
//! the blend's last.
//!
//! | pin | here |
//! |---|---|
//! | `blend_curve(k, from, to) -> BlendCurve { curve, degree, control_points, measured }` | [`Curve::blend_to`] gives the Bezier curve; its degree and control points are the curve's own |
//! | `BlendEnd { curve, end, contact, shape }`, the end of the curve's natural interval | [`BlendEnd`], with the extent `over` whose end it is (a line or a conic has no interval of its own) |
//! | `measured`: each end's continuity measured on the curve built (`evaluate_curve_continuity`), a blend below the contact asked refused | not kept: the formula fixes the contact, so the measure re-reads what the construction set; the tests measure it independently |
//! | a degenerate ask is `InvalidInput` | [`BlendError`], kind `Refused` |

use std::sync::Arc;

use scx_num::consts::ZONE_DEFAULT;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::math::EFF_ZERO;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

use core::fmt;

use crate::{Curve, CurveError};

/// Which end of a curve's extent: its start or its end.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum End {
    /// The start of the extent.
    Start,
    /// The end of the extent.
    End,
}

/// How a blend meets a curve's end.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Contact {
    /// In position.
    G0,
    /// In position and tangent direction.
    G1,
    /// In position, tangent direction and curvature (its value and its plane).
    G2,
}

impl Contact {
    /// The contact's order: 0, 1 or 2.
    #[must_use]
    pub const fn order(self) -> usize {
        match self {
            Self::G0 => 0,
            Self::G1 => 1,
            Self::G2 => 2,
        }
    }
}

/// One end of a blend: the curve over `over`, which end of that extent, the contact asked
/// there and the shape factor, the distance of the blend's first inner control point from the
/// end as a fraction of the chord between the two ends (not read at G0).
#[derive(Debug, Clone, Copy)]
pub struct BlendEnd<'a> {
    /// The curve.
    pub curve: &'a Curve,
    /// The extent whose end the blend meets.
    pub over: Extent1d,
    /// Which end of it.
    pub end: End,
    /// The contact asked there.
    pub contact: Contact,
    /// The shape factor, finite and positive at G1 and G2.
    pub shape: f64,
}

/// Which end of a blend a cause is at.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Side {
    /// The first curve's end, where the blend starts.
    From,
    /// The second curve's end, where the blend ends.
    To,
}

/// Why two curve ends have no blend.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum BlendError {
    /// A shape factor not finite and positive at an end met at G1 or G2.
    Shape {
        /// The end.
        side: Side,
        /// The factor given.
        shape: f64,
    },
    /// A curve's end, or its first two derivatives there, are not finite.
    NotFinite {
        /// The end.
        side: Side,
    },
    /// The ends are no farther apart than the zone tolerance: no curve joins them.
    Coincident {
        /// Their distance.
        chord: f64,
    },
    /// A tangent of no length at an end met at G1 or G2.
    NoTangent {
        /// The end.
        side: Side,
    },
}

impl BlendError {
    /// The error's kind: [`ErrorKind::Refused`].
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Shape { .. } => "blend_shape",
            Self::NotFinite { .. } => "blend_not_finite",
            Self::Coincident { .. } => "blend_coincident",
            Self::NoTangent { .. } => "blend_no_tangent",
        }
    }
}

impl fmt::Display for Side {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::From => "the first end",
            Self::To => "the second end",
        })
    }
}

impl fmt::Display for BlendError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Shape { side, shape } => {
                write!(
                    f,
                    "a shape factor of {shape} at {side} is not finite and positive"
                )
            }
            Self::NotFinite { side } => {
                write!(
                    f,
                    "the curve's end or its derivatives at {side} are not finite"
                )
            }
            Self::Coincident { chord } => {
                write!(f, "the ends are {chord} apart: no curve joins them")
            }
            Self::NoTangent { side } => write!(f, "the tangent at {side} has no length"),
        }
    }
}

impl std::error::Error for BlendError {}

/// A curve's end and its first two derivatives there, taken leaving the curve: at its start
/// the first derivative turned round.
struct Leaving {
    point: Point3,
    first: Vec3,
    second: Vec3,
}

fn leaving(e: &BlendEnd<'_>, side: Side) -> crate::Result<Leaving> {
    let curve = e.curve.restrict(e.over)?;
    let (t, approach) = match e.end {
        End::Start => (e.over.min(), Approach::Above),
        End::End => (e.over.max(), Approach::Below),
    };
    let jet = curve.jet::<2>(t, approach);
    let [first, second] = jet.d;
    if !(t.is_finite() && jet.point.is_finite() && first.is_finite() && second.is_finite()) {
        return Err(BlendError::NotFinite { side }.into());
    }
    let first = match e.end {
        End::Start => -first,
        End::End => first,
    };
    Ok(Leaving {
        point: jet.point,
        first,
        second,
    })
}

/// The control points an end fixes, from the end inward: the end itself, at G1 the point `h`
/// along the unit tangent, at G2 the point that gives the blend the curve's second derivative
/// under the change of parameter (the module's formula), `n` the degree.
fn inner(
    at: &Leaving,
    e: &BlendEnd<'_>,
    side: Side,
    chord: f64,
    n: usize,
) -> Result<Vec<Point3>, BlendError> {
    let mut points = vec![at.point];
    if e.contact == Contact::G0 {
        return Ok(points);
    }
    let speed = at.first.length();
    // the pin's `EFF_ZERO` (`SM_EFF_ZERO`)
    if speed <= EFF_ZERO || speed.is_nan() {
        return Err(BlendError::NoTangent { side });
    }
    let h = e.shape * chord;
    let p1 = at.point + at.first * (h / speed);
    points.push(p1);
    if e.contact == Contact::G2 {
        let nf = n as f64;
        let lambda = nf * h / speed;
        let p2 = p1 + (p1 - at.point) + at.second * (lambda * lambda / (nf * (nf - 1.0)));
        points.push(p2);
    }
    Ok(points)
}

impl Curve {
    /// The blend from `from`'s end to `to`'s end: one Bezier curve on `[0, 1]` of the least
    /// degree that carries both contacts (the module's construction), starting at `from`'s
    /// end. The pin's `curve::blend::blend_curve`.
    ///
    /// # Errors
    ///
    /// [`BlendError`] ([`CurveError::Blend`]) for a shape factor not finite and positive at
    /// G1 or G2, a curve end or its derivatives not finite, ends no farther apart than
    /// [`ZONE_DEFAULT`] (the pin's `ZONE_TOL_3D`), or a tangent of no length at an end met at
    /// G1 or G2; those of [`Curve::restrict`] for an extent past a NURBS curve's domain; a
    /// NURBS cause where the control points overflow.
    pub fn blend_to(from: &BlendEnd<'_>, to: &BlendEnd<'_>) -> crate::Result<Arc<NurbsCurve<3>>> {
        for (e, side) in [(from, Side::From), (to, Side::To)] {
            if e.contact != Contact::G0 && !(e.shape.is_finite() && e.shape > 0.0) {
                return Err(BlendError::Shape {
                    side,
                    shape: e.shape,
                }
                .into());
            }
        }
        let a = leaving(from, Side::From)?;
        let b = leaving(to, Side::To)?;
        let chord = a.point.distance(b.point);
        if chord <= ZONE_DEFAULT || chord.is_nan() {
            return Err(BlendError::Coincident { chord }.into());
        }
        let n = from.contact.order() + to.contact.order() + 1;
        let mut points = inner(&a, from, Side::From, chord, n)?;
        let back = inner(&b, to, Side::To, chord, n)?;
        points.extend(back.into_iter().rev());
        let knots = KnotVector::new(
            n,
            core::iter::repeat_n(0.0, n + 1)
                .chain(core::iter::repeat_n(1.0, n + 1))
                .collect(),
        )?;
        let points = points.into_iter().map(Point3::to_array).collect();
        Ok(Arc::new(NurbsCurve::new(knots, points, None)?))
    }
}

impl From<BlendError> for CurveError {
    fn from(e: BlendError) -> Self {
        Self::Blend(e)
    }
}
