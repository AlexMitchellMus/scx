// Written for solidcorex. Apache-2.0.
//! What a cubic Bézier curve on `[0, 1]` stands as in the model, and the pieces a refused one
//! splits into: the pin's `solidcore::curve::hermite_curve` free functions (`cubic_chord_bound`,
//! `classify_cubic`, `halve_cubic`, `runs_along_chord`, `cubic_pieces`), which SolidCraft's SVG
//! import calls directly, with the curve check they stand on (`BSplineCurve::assert_valid`'s
//! tests on a single cubic span) as a proved check (research 88, dc-scx5 slice 1).
//!
//! **The check** ([`check_cubic`]). The pin builds the cubic as a B-spline curve and asks
//! `AssertValid`. On one cubic span in space its structural tests (0, 1, 2, 16) always pass
//! and the kink tests (5-8) have no interior knot to read, so what decides is:
//! - the degenerate gate: a curve whose control polygon's box is no bigger than the
//!   intersection tolerance (twice the zone) skips tests 3, 4, 12 and 14 (`SmTol::IsDegenerate`);
//! - tests 3 and 4: the first (last) two control points coincide within the pin's scaled zero
//!   ([`CubicTest::StartPoles`], [`CubicTest::EndPoles`]);
//! - test 12: the speed has a local least inside the curve (not at its ends) below the
//!   tolerance, a ten-thousandth of the curve's size over its parameter length
//!   ([`CubicTest::Speed`]);
//! - test 14: the radius of curvature is below that tolerance somewhere ([`CubicTest::Radius`]);
//! - test 15: the control points of a span all coincide within a tenth of the default zone
//!   ([`CubicTest::InnerPoles`]).
//!
//! The pin reads tests 12 and 14 from its sampled `GlobalPropertyAnalysis` (Newton from guesses
//! on each span). Here each is decided on scx's certified property search
//! ([`Curve::property_zeros`]): test 12 on the zeros of [`Property::SpeedRate`] (where the speed
//! stops rising or falling), test 14 on the zeros of [`Property::Radius`] (where the radius
//! crosses the tolerance), each place read with interval enclosures. A test answers passed,
//! failed or [`Undecided`] with the reason; nothing is sampled. Tests 3, 4 and 15 compare an
//! enclosed distance with the pin's threshold the same way.
//!
//! **The standing** ([`cubic_standing`]): the chord where [`cubic_chord_bound`] is within the
//! zone, else the check's verdict; a check that cannot decide is refused as
//! [`CubicError::Undecided`], never guessed. **The pieces** ([`cubic_pieces`]) halve a refused
//! cubic exactly, as the pin does.

use core::fmt;
use std::sync::Arc;

use scx_algo::geom::line::segment_point_distance;
use scx_num::Resolution;
use scx_num::budget::{Budget, Stop};
use scx_num::consts::ZONE_DEFAULT;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::math::EFF_ZERO;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve, bezier};

use crate::{Curve, Property, PropertyError, Zero};

/// What a cubic Bézier curve on `[0, 1]` stands as in the model (the pin's `CubicStanding`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CubicStanding {
    /// The whole curve lies within the model's zone of the segment between its ends: the
    /// model cannot tell it from that segment.
    Chord,
    /// A curve the curve check passes ([`check_cubic`]).
    Curve,
    /// A curve the curve check fails (a speed or a radius of curvature below its tolerance,
    /// for example), which no body could keep.
    Refused,
}

/// One piece of a cubic Bézier curve ([`cubic_pieces`]): the cubic through `points` on
/// `[0, 1]` and what it stands as.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CubicPiece {
    /// Its four control points.
    pub points: [Point3; 4],
    /// What it stands as in the model.
    pub standing: CubicStanding,
}

/// A test of the curve check on a cubic ([`check_cubic`]), with the pin's `AssertValid` number.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum CubicTest {
    /// Test 3: the first two control points coincide.
    StartPoles,
    /// Test 4: the last two control points coincide.
    EndPoles,
    /// Test 12: the speed has a local least below the tolerance inside the curve.
    Speed,
    /// Test 14: the radius of curvature falls below the tolerance.
    Radius,
    /// Test 15: a span's control points all coincide.
    InnerPoles,
}

impl CubicTest {
    /// The pin's `AssertValid` test number.
    #[must_use]
    pub const fn pin_test(self) -> u8 {
        match self {
            Self::StartPoles => 3,
            Self::EndPoles => 4,
            Self::Speed => 12,
            Self::Radius => 14,
            Self::InnerPoles => 15,
        }
    }
}

/// Why a test of the check could not decide.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum Undecided {
    /// The measured value's enclosure holds the test's threshold.
    AtThreshold,
    /// A place where the measure touches its threshold, or the speed stops changing, that the
    /// search could not separate within rounding (a [`Zero::Near`]), and whose value is not
    /// decided by the rest of the curve.
    Touch {
        /// The parameter.
        at: f64,
    },
    /// A stretch over which the measure is constant within the search's tolerance (a
    /// [`Zero::Along`]), and whose value is not decided by the rest of the curve.
    Flat {
        /// The stretch.
        over: Extent1d,
    },
}

/// The curve check's verdict on a cubic ([`check_cubic`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum CubicCheck {
    /// Every test is proved to pass.
    Passes,
    /// The test is proved to fail (the first found: the cheap reads of the radius at the
    /// ends and the middle come before the speed search).
    Fails(CubicTest),
    /// No test is proved to fail, and this one (the first such) could not decide.
    Undecided {
        /// The test.
        test: CubicTest,
        /// Why.
        why: Undecided,
    },
}

/// Why a cubic got no standing or pieces.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum CubicError {
    /// A control point is not finite (or too large to build the curve from).
    NotFinite,
    /// The curve check could not decide the curve or a piece ([`CubicCheck::Undecided`]).
    Undecided {
        /// The test.
        test: CubicTest,
        /// Why.
        why: Undecided,
    },
    /// The property search refused, ran out of its budget or was stopped.
    Search(PropertyError),
}

impl CubicError {
    /// The error's kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::NotFinite | Self::Undecided { .. } => ErrorKind::Refused,
            Self::Search(e) => e.kind(),
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotFinite => "cubic_not_finite",
            Self::Undecided { .. } => "cubic_undecided",
            Self::Search(e) => e.name(),
        }
    }
}

impl fmt::Display for Undecided {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::AtThreshold => write!(f, "the measured value may equal the threshold"),
            Self::Touch { at } => write!(f, "the measure may touch its threshold at t = {at}"),
            Self::Flat { over } => write!(
                f,
                "the measure is level within tolerance over t in [{}, {}]",
                over.min(),
                over.max()
            ),
        }
    }
}

impl fmt::Display for CubicError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotFinite => write!(f, "a control point of the cubic is not finite"),
            Self::Undecided { test, why } => write!(
                f,
                "the curve check's test {} could not decide the cubic: {why}",
                test.pin_test()
            ),
            Self::Search(e) => write!(f, "{e}"),
        }
    }
}

impl std::error::Error for CubicError {}

impl From<PropertyError> for CubicError {
    fn from(e: PropertyError) -> Self {
        Self::Search(e)
    }
}

type Result<T> = core::result::Result<T, CubicError>;

/// A bound on the distance of the whole cubic Bézier curve through `points` from the finite
/// segment between its ends: the larger distance of its two inner control points from that
/// segment (the convex hull property). Unlike the distance to the infinite line, it also
/// bounds overshoot and cubics whose ends coincide (the pin's `cubic_chord_bound`, the same
/// arithmetic).
#[must_use]
pub fn cubic_chord_bound([a, c, d, b]: [Point3; 4]) -> f64 {
    let (c_distance, _) = segment_point_distance(a, b, c);
    let (d_distance, _) = segment_point_distance(a, b, d);
    c_distance.max(d_distance)
}

/// What the cubic Bézier curve through `points` on `[0, 1]` stands as: its chord where
/// [`cubic_chord_bound`] is at most the zone of `res`, else [`CubicStanding::Curve`] or
/// [`CubicStanding::Refused`] as [`check_cubic`] passes or fails it (the pin's
/// `classify_cubic`).
///
/// # Errors
///
/// [`CubicError::NotFinite`] for a control point that is not finite;
/// [`CubicError::Undecided`] where the check cannot decide; [`CubicError::Search`] from its
/// searches (the budget and the stop).
pub fn cubic_standing(
    points: [Point3; 4],
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<CubicStanding> {
    finite(points)?;
    if cubic_chord_bound(points) <= res.zone().mm() {
        return Ok(CubicStanding::Chord);
    }
    match check_cubic(points, res, budget, stop)? {
        CubicCheck::Passes => Ok(CubicStanding::Curve),
        CubicCheck::Fails(_) => Ok(CubicStanding::Refused),
        CubicCheck::Undecided { test, why } => Err(CubicError::Undecided { test, why }),
    }
}

/// The cubic Bézier curve through `points` on `[0, 1]` as pieces the model can keep, in order
/// from its start (the pin's `cubic_pieces`, #16190): the whole curve unless
/// [`cubic_standing`] refuses it. A refused curve is split exactly at parameter 1/2 (de
/// Casteljau, [`bezier::split`]), and each refused half again, until every piece is a curve the
/// check passes or lies within the zone of its chord ([`CubicStanding::Chord`]). The pieces are
/// the same curve, except that a chord piece is its chord, which the model cannot tell apart.
///
/// The whole curve is returned [`CubicStanding::Refused`] when no such split exists: when a
/// chord piece has its ends within the zone of each other (a point, which cannot be an edge: a
/// curve refused at a zero-speed end keeps a refused piece there at every split down to that
/// size), when a chord piece does not run forward along its chord (a curve that stops and turns
/// back would become lines folded over each other), or when a piece would be split more often
/// than a parameter on `[0, 1]` resolves (`f64::MANTISSA_DIGITS` halvings). The halving is the
/// pin's exact construction to a stated end, not a retry: each refused piece is replaced by its
/// two halves, and the depth bound is the pin's.
///
/// # Errors
///
/// Those of [`cubic_standing`] on the curve or a piece.
pub fn cubic_pieces(
    points: [Point3; 4],
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<CubicPiece>> {
    let standing = cubic_standing(points, res, budget, stop)?;
    let whole = vec![CubicPiece { points, standing }];
    if standing != CubicStanding::Refused {
        return Ok(whole);
    }
    let zone = res.zone().mm();
    let mut pieces = Vec::new();
    // The pieces still to classify, with their number of halvings; the next one last.
    let (first, second) = halve(points)?;
    let mut pending = vec![(second, 1_u32), (first, 1_u32)];
    while let Some((piece, depth)) = pending.pop() {
        let standing = cubic_standing(piece, res, budget, stop)?;
        let [start, _, _, end] = piece;
        match standing {
            CubicStanding::Refused => {
                if depth >= f64::MANTISSA_DIGITS {
                    return Ok(whole);
                }
                let (first, second) = halve(piece)?;
                pending.push((second, depth + 1));
                pending.push((first, depth + 1));
            }
            CubicStanding::Chord if (end - start).length() <= zone || !runs_along_chord(piece) => {
                return Ok(whole);
            }
            CubicStanding::Chord | CubicStanding::Curve => pieces.push(CubicPiece {
                points: piece,
                standing,
            }),
        }
    }
    Ok(pieces)
}

/// The curve check's tests on the cubic Bézier curve through `points` on `[0, 1]` (module
/// docs): the pin's `BSplineCurve::assert_valid` on the cubic as a curve in space, each test
/// proved, refuted or undecided. The tests run in the pin's order, but for a cheap read of the
/// radius at the ends and the middle before the speed search; the first proved failure is the
/// answer, otherwise the first undecided test, otherwise [`CubicCheck::Passes`].
///
/// # Errors
///
/// [`CubicError::NotFinite`] for a control point that is not finite; [`CubicError::Search`]
/// from the property searches (the budget, one unit a piece looked at, and the stop).
pub fn check_cubic(
    points: [Point3; 4],
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<CubicCheck> {
    finite(points)?;
    let [p0, p1, p2, p3] = points;
    let mut first_undecided: Option<(CubicTest, Undecided)> = None;
    let mut note = |test: CubicTest, why: Undecided| {
        first_undecided.get_or_insert((test, why));
    };

    // `SmTol::IsDegenerate` of the curve at the intersection tolerance of two system zones:
    // its control polygon's box no wider than that (or the box's scaled zero) on every axis.
    let (lo, hi) = polygon_box(&points);
    let degenerate = point_sized(lo, hi, res.xsect().mm());
    if !degenerate {
        // Tests 3 and 4: the end pairs of control points apart by more than the pin's scaled
        // zero of the end point. (The pin's test 4 reads the start pair's values again, an
        // upstream slip; a cubic whose last two points coincide stops there, and test 14
        // fails it at any tolerance, so the verdict is the same.)
        for (test, end, next) in [
            (CubicTest::StartPoles, p0, p1),
            (CubicTest::EndPoles, p3, p2),
        ] {
            match within(end, next, EFF_ZERO * (1.0 + end.max_dimension())) {
                Some(true) => return Ok(CubicCheck::Fails(test)),
                Some(false) => {}
                None => note(test, Undecided::AtThreshold),
            }
        }

        let curve = bezier_curve(points)?;
        // The pin's `bounded_scale`: a ten-thousandth of the average speed (the box's
        // diagonal over a parameter length of 1). The box is the pin's `CalculateBoundingBox`
        // of one cubic span: the control points of its two halves at 1/2.
        let size = halves_box_diagonal(points)?;
        let tol = size / 10000.0;
        // Cheap answers first, each proved: a radius below `tol` at an end or the middle fails
        // test 14 at once (a piece next to a near stop, the common refusal), and closed-form
        // lower bounds on the speed and the radius over the whole span pass tests 12 and 14
        // without a search (the pin's #11574 `span_bounds` shortcut, which never changes a
        // result). Only what they leave open is searched.
        if [0.0, 0.5, 1.0]
            .into_iter()
            .any(|t| radius_excess(&curve, t, tol).lo > 0.0)
        {
            return Ok(CubicCheck::Fails(CubicTest::Radius));
        }
        let least_speed = speed_bound(points);
        if least_speed.lo < tol
            && let Some(v) = speed_test(&curve, tol, size, budget, stop)?
        {
            match v {
                Verdict::Fails => return Ok(CubicCheck::Fails(CubicTest::Speed)),
                Verdict::Undecided(why) => note(CubicTest::Speed, why),
            }
        }
        if !radius_clears(points, least_speed, tol)
            && let Some(v) = radius_test(&curve, tol, budget, stop)?
        {
            match v {
                Verdict::Fails => return Ok(CubicCheck::Fails(CubicTest::Radius)),
                Verdict::Undecided(why) => note(CubicTest::Radius, why),
            }
        }
    }

    // Test 15 (`HasInternalPole`, one span): every control point within the pin's
    // `ZONE_TOL_3D / 10` of the first, unless the curve is degenerate at that tolerance.
    // Unreachable from [`cubic_standing`] (such a cubic is its chord); kept for the check.
    let pole_tol = ZONE_DEFAULT / 10.0;
    if !point_sized(lo, hi, pole_tol) {
        let mut all = Some(true);
        for q in [p1, p2, p3] {
            all = match (all, within_strict(p0, q, pole_tol)) {
                (Some(false), _) | (_, Some(false)) => Some(false),
                (Some(true), Some(true)) => Some(true),
                _ => None,
            };
        }
        match all {
            Some(true) => return Ok(CubicCheck::Fails(CubicTest::InnerPoles)),
            Some(false) => {}
            None => note(CubicTest::InnerPoles, Undecided::AtThreshold),
        }
    }

    Ok(match first_undecided {
        None => CubicCheck::Passes,
        Some((test, why)) => CubicCheck::Undecided { test, why },
    })
}

/// A test's answer when it does not pass.
enum Verdict {
    Fails,
    Undecided(Undecided),
}

fn finite(points: [Point3; 4]) -> Result<()> {
    if points
        .iter()
        .all(|p| p.x.is_finite() && p.y.is_finite() && p.z.is_finite())
    {
        Ok(())
    } else {
        Err(CubicError::NotFinite)
    }
}

/// The cubic Bézier curve through `points` on `[0, 1]`.
fn bezier_curve(points: [Point3; 4]) -> Result<Curve> {
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0])
        .map_err(|_| CubicError::NotFinite)?;
    let pts = points.iter().map(|p| [p.x, p.y, p.z]).collect();
    let n = NurbsCurve::new(knots, pts, None).map_err(|_| CubicError::NotFinite)?;
    Ok(Curve::Nurbs(Arc::new(n)))
}

/// The two halves of the cubic through `points` at parameter 1/2 ([`bezier::split`]; the
/// pin's `halve_cubic`, the same values).
fn halve(points: [Point3; 4]) -> Result<([Point3; 4], [Point3; 4])> {
    let arrays = points.map(|p| [p.x, p.y, p.z]);
    let (left, right) = bezier::split(&arrays, 0.5).map_err(|_| CubicError::NotFinite)?;
    let four = |v: &[[f64; 3]]| -> Result<[Point3; 4]> {
        match v {
            [a, b, c, d] => Ok([a, b, c, d].map(|&[x, y, z]| Point3::new(x, y, z))),
            _ => Err(CubicError::NotFinite),
        }
    };
    Ok((four(&left)?, four(&right)?))
}

/// Whether the cubic through `points` runs forward along its chord all the way: the
/// projections of its control points on the chord direction strictly increase (the pin's
/// `runs_along_chord`). Its derivative along the chord is then a quadratic with positive
/// Bernstein coefficients, so it never stops or turns back.
fn runs_along_chord([a, b, c, d]: [Point3; 4]) -> bool {
    let along = d - a;
    let (pb, pc, pd) = ((b - a).dot(along), (c - a).dot(along), (d - a).dot(along));
    0.0 < pb && pb < pc && pc < pd
}

/// The box of the control points.
pub(crate) fn polygon_box(points: &[Point3]) -> (Point3, Point3) {
    let mut lo = Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut hi = Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
    for p in points {
        lo = Point3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
        hi = Point3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
    }
    (lo, hi)
}

/// The pin's `is_ncrv_degenerate`: the box no wider than `tol` (or its own scaled zero, if
/// larger) on every axis.
pub(crate) fn point_sized(lo: Point3, hi: Point3, tol: f64) -> bool {
    let scaled_zero = EFF_ZERO * (1.0 + lo.max_dimension().max(hi.max_dimension()));
    let tol = tol.max(scaled_zero);
    !((hi.x - lo.x).abs() > tol || (hi.y - lo.y).abs() > tol || (hi.z - lo.z).abs() > tol)
}

/// The diagonal of the box of the control points of the two halves of the cubic at 1/2.
fn halves_box_diagonal(points: [Point3; 4]) -> Result<f64> {
    let (a, b) = halve(points)?;
    let ([a0, a1, a2, a3], [_, b1, b2, b3]) = (a, b);
    let (lo, hi) = polygon_box(&[a0, a1, a2, a3, b1, b2, b3]);
    Ok((hi - lo).length())
}

/// The hodograph's control points, `3 (P[i+1] - P[i])`, enclosed: `C'(t)` is the quadratic
/// Bézier curve on them.
fn hodograph([p0, p1, p2, p3]: [Point3; 4]) -> [Vec3<Ivl>; 3] {
    let h = |a: Point3, b: Point3| {
        let d = |x: f64, y: f64| Ivl::from(3.0) * (Ivl::from(y) - Ivl::from(x));
        Vec3::new(d(a.x, b.x), d(a.y, b.y), d(a.z, b.z))
    };
    [h(p0, p1), h(p1, p2), h(p2, p3)]
}

/// A lower bound on the speed over the whole span: `C'(t)` is a convex combination of the
/// hodograph's control points `h`, so `|C'(t)| >= min_i h_i · e` for any unit `e`; the best of
/// `e` along each `h_i` and along their sum (an enclosure; its `lo` is the bound, 0 if none
/// is positive).
fn speed_bound(points: [Point3; 4]) -> Ivl {
    let h = hodograph(points);
    let [h0, h1, h2] = h;
    let sum = Vec3::new(h0.x + h1.x + h2.x, h0.y + h1.y + h2.y, h0.z + h1.z + h2.z);
    let mut best = Ivl::from(0.0);
    for e in [h0, h1, h2, sum] {
        let len = dot(e, e).sqrt();
        if len.lo.is_nan() || len.lo <= 0.0 {
            continue;
        }
        let mut least: Option<Ivl> = None;
        for hi in h {
            let along = dot(hi, e) / len;
            least = Some(least.map_or(along, |l| Ivl::new(l.lo.min(along.lo), l.hi.min(along.hi))));
        }
        if let Some(l) = least
            && l.lo > best.lo
        {
            best = l;
        }
    }
    best
}

/// Whether the radius of curvature is proved at least `tol` over the whole span: `C' × C''`
/// is a combination with convex weights of `h_i × 2 (h_(j+1) - h_j)`, so `|C' × C''|` is at
/// most their largest length, and the radius `|C'|³ / |C' × C''|` is at least `least_speed³`
/// over that.
fn radius_clears(points: [Point3; 4], least_speed: Ivl, tol: f64) -> bool {
    if least_speed.lo.is_nan() || least_speed.lo <= 0.0 {
        return false;
    }
    let h = hodograph(points);
    let [h0, h1, h2] = h;
    let two = Ivl::from(2.0);
    let g = |a: Vec3<Ivl>, b: Vec3<Ivl>| {
        Vec3::new(two * (b.x - a.x), two * (b.y - a.y), two * (b.z - a.z))
    };
    let mut most = 0.0_f64;
    for hi in h {
        for gj in [g(h0, h1), g(h1, h2)] {
            let c = Vec3::new(
                hi.y * gj.z - hi.z * gj.y,
                hi.z * gj.x - hi.x * gj.z,
                hi.x * gj.y - hi.y * gj.x,
            );
            most = most.max(dot(c, c).sqrt().hi);
        }
    }
    let s = Ivl::from(least_speed.lo);
    let cube = s * s * s;
    most.is_finite() && (cube - Ivl::from(tol) * Ivl::from(most)).lo >= 0.0
}

/// The enclosed distance from `a` to `b`.
fn distance(a: Point3, b: Point3) -> Ivl {
    let d = |x: f64, y: f64| Ivl::from(y) - Ivl::from(x);
    let (x, y, z) = (d(a.x, b.x), d(a.y, b.y), d(a.z, b.z));
    (x * x + y * y + z * z).sqrt()
}

/// Whether `a` and `b` are at most `tol` apart (the pin's `is_zero_to_tol` of their distance):
/// `None` where the enclosure of the distance holds `tol`.
pub(crate) fn within(a: Point3, b: Point3, tol: f64) -> Option<bool> {
    let d = distance(a, b);
    if d.hi <= tol {
        Some(true)
    } else if d.lo > tol {
        Some(false)
    } else {
        None
    }
}

/// The pin's `closer_than`: every coordinate within `tol` and the distance at most `tol`.
pub(crate) fn within_strict(a: Point3, b: Point3, tol: f64) -> Option<bool> {
    if (a.x - b.x).abs() > tol || (a.y - b.y).abs() > tol || (a.z - b.z).abs() > tol {
        return Some(false);
    }
    within(a, b, tol)
}

/// The enclosed first and second derivatives at `t`.
fn derivs(curve: &Curve, t: f64) -> (Vec3<Ivl>, Vec3<Ivl>) {
    let side = if t >= 1.0 {
        Approach::Below
    } else {
        Approach::Above
    };
    let j = curve.jet_over::<Ivl, 2>(Ivl::from(t), side);
    let [d1, d2] = j.d;
    (d1, d2)
}

pub(crate) fn dot(a: Vec3<Ivl>, b: Vec3<Ivl>) -> Ivl {
    a.x * b.x + a.y * b.y + a.z * b.z
}

/// The enclosed speed at `t`.
fn speed(curve: &Curve, t: f64) -> Ivl {
    let (d1, _) = derivs(curve, t);
    dot(d1, d1).sqrt()
}

/// The enclosed rate the speed changes at `t`, `C' · C'' / |C'|` ([`Property::SpeedRate`]).
fn speed_rate(curve: &Curve, t: f64) -> Ivl {
    let (d1, d2) = derivs(curve, t);
    dot(d1, d2) / dot(d1, d1).sqrt()
}

/// The enclosed `tol κ - 1` at `t` ([`Property::Radius`]): positive where the radius of
/// curvature is below `tol`.
fn radius_excess(curve: &Curve, t: f64, tol: f64) -> Ivl {
    let (d1, d2) = derivs(curve, t);
    let c = Vec3::new(
        d1.y * d2.z - d1.z * d2.y,
        d1.z * d2.x - d1.x * d2.z,
        d1.x * d2.y - d1.y * d2.x,
    );
    let s = dot(d1, d1).sqrt();
    Ivl::from(tol) * (dot(c, c).sqrt() / (s * s * s)) - Ivl::from(1.0)
}

fn unit_range() -> Result<Extent1d> {
    Extent1d::new(0.0, 1.0).ok_or(CubicError::NotFinite)
}

/// Test 12: whether the speed has a local least below `tol` inside the curve, away from its
/// ends by the pin's `EFF_ZERO (1 + length)` (`None`: passes). The speed's stationary places
/// are the zeros of [`Property::SpeedRate`]; between two of them the speed is monotone. A
/// proved zero ([`Zero::At`]) is a least where the rate is negative before it; one below the
/// tolerance fails the test. A zero not separated ([`Zero::Near`]) or a flat stretch
/// ([`Zero::Along`]) whose speed is not decided against the tolerance fails only where its
/// speed is below both ends' (the least over the curve is then inside it), else is undecided.
fn speed_test(
    curve: &Curve,
    tol: f64,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Verdict>> {
    let over = unit_range()?;
    // The search's tolerance on the rate: the pin's scaled zero of the curve's size (a speed
    // over a parameter length of 1). It only decides which flat stretches are joined.
    let rate_tol = EFF_ZERO * (1.0 + size);
    let zeros = curve.property_zeros(over, Property::SpeedRate, rate_tol, budget, stop)?;
    // `is_value_on_boundary(param, EFF_ZERO * (1 + domain.length()))`: an end's own least is
    // not a stop inside the curve.
    let edge = EFF_ZERO * 2.0;
    let ends = speed(curve, 0.0).lo.min(speed(curve, 1.0).lo);
    let below_ends = |s: Ivl| s.hi < tol && s.hi < ends;
    let mut undecided = None;
    let mut prev = 0.0;
    for z in &zeros {
        let (a, b) = (z.start().max(edge), z.end().min(1.0 - edge));
        if a > b {
            prev = z.end();
            continue;
        }
        let s = match *z {
            Zero::At(t) | Zero::Near(t) => speed(curve, t),
            Zero::Along(_) => {
                // monotone within `rate_tol` per unit of parameter over the stretch
                let slack = Ivl::new(-rate_tol * (b - a), rate_tol * (b - a));
                speed(curve, a).hull(speed(curve, b)) + slack
            }
        };
        if s.lo >= tol {
            prev = z.end();
            continue;
        }
        if below_ends(s) {
            return Ok(Some(Verdict::Fails));
        }
        match *z {
            Zero::At(t) => {
                let before = speed_rate(curve, 0.5 * prev + 0.5 * t);
                if before.hi < 0.0 {
                    if s.hi < tol {
                        return Ok(Some(Verdict::Fails));
                    }
                    undecided.get_or_insert(Undecided::AtThreshold);
                } else if before.lo <= 0.0 {
                    undecided.get_or_insert(Undecided::Touch { at: t });
                }
                // a greatest speed below the tolerance: a least beside it is read on its own
            }
            Zero::Near(t) => {
                undecided.get_or_insert(Undecided::Touch { at: t });
            }
            Zero::Along(e) => {
                undecided.get_or_insert(Undecided::Flat { over: e });
            }
        }
        prev = z.end();
    }
    Ok(undecided.map(Verdict::Undecided))
}

/// Test 14: whether the radius of curvature falls below `tol` anywhere on the curve (`None`:
/// passes). `tol κ - 1` ([`Property::Radius`]) keeps one sign between its zeros: a proved
/// crossing ([`Zero::At`]) fails the test, and so does a gap between zeros whose middle has a
/// radius proved below `tol`. A touch ([`Zero::Near`]) or a stretch at the tolerance
/// ([`Zero::Along`]) with no failure elsewhere is undecided.
fn radius_test(
    curve: &Curve,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Verdict>> {
    let over = unit_range()?;
    // `tol κ - 1` is dimensionless: the search's tolerance is the pin's `EFF_ZERO`.
    let zeros = curve.property_zeros(over, Property::Radius(tol), EFF_ZERO, budget, stop)?;
    if zeros.iter().any(|z| matches!(z, Zero::At(_))) {
        return Ok(Some(Verdict::Fails));
    }
    let mut undecided = None;
    let mut from = 0.0;
    let mut gaps = Vec::with_capacity(zeros.len() + 1);
    for z in &zeros {
        gaps.push((from, z.start()));
        from = z.end();
        undecided.get_or_insert(match *z {
            Zero::Along(e) => Undecided::Flat { over: e },
            Zero::At(t) | Zero::Near(t) => Undecided::Touch { at: t },
        });
    }
    gaps.push((from, 1.0));
    for (a, b) in gaps {
        if a >= b {
            continue;
        }
        let f = radius_excess(curve, 0.5 * a + 0.5 * b, tol);
        if f.lo > 0.0 {
            return Ok(Some(Verdict::Fails));
        }
        if f.hi >= 0.0 {
            undecided.get_or_insert(Undecided::AtThreshold);
        }
    }
    Ok(undecided.map(Verdict::Undecided))
}
