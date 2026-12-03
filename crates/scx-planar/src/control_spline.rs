// Written for solidcorex. Apache-2.0.
//! Sketch control splines as clamped [`NurbsCurve`]s (research 88 `R10K3`; the pin's
//! `curve/fit_projection.rs`, not upstream: the sketch's own natural and cyclic fit and its
//! projection between sketch planes).
//!
//! | scx                       | pin                                     |
//! |---------------------------|-----------------------------------------|
//! | [`check_control`]         | `check_control`                         |
//! | [`uniform_spline`]        | `uniform_knots` (and the spline on them) |
//! | [`fit_splines`]           | `fit_splines`, `compact_fit`            |
//! | [`linear_image`]          | `linear_image`, `homogeneous_controls`, `bezier_scalar_range` |
//! | [`split_to_limit`]        | `spline_projection::split_clamped`, `split_planar` |
//! | [`NurbsCurve::reversed`]  | `reversed_metadata`                     |
//!
//! **Compact fit.** A fit's cubic Bézier spans ([`fit_beziers`]) are one C2 cubic B-spline
//! on its chord-length knots: `spans + 3` controls where the Bézier-joined form takes
//! `3 spans + 1`. Each inner control is the blossom extrapolated from the longer of the two
//! spans at its join (a coefficient of at most one). The compact controls are kept only when
//! every Bézier coefficient they give back is within `128 eps` of the coordinates' scale of
//! the span it came from (the convex hull then bounds the whole curve), and otherwise the
//! spans are stored Bézier-joined, as the pin's: certified, not sampled.
//!
//! **Linear image.** A spline whose controls lie on one line within the roundoff given is
//! that line's complete extent. Where the smallest and largest scalar controls are end
//! controls, those are the extent (the curve lies in its controls' hull and passes through
//! its ends); otherwise the scalar curve along the line (its weights normalised by
//! their largest, so a shared weight scale such as `1e-320` or `1e300` does not matter) is
//! bounded by [`Curve2::extent_over`], whose sides are points of the curve proven within
//! the accuracy of the extreme; the pin's own directed-rounding subdivision of each Bézier
//! span did the same job. The pin refuses when its subdivision budget runs out; the extent
//! search takes its largest enclosure left then (a certified overshoot), so the line can
//! only be longer, never short.
//!
//! **Errors.** [`ControlError`], typed.

use core::fmt;

use scx_curve::Curve2;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_nurbs::{KnotVector, NurbsCurve, NurbsError};

use crate::profile::MAX_BEZIER_DEGREE;
use crate::spline::{
    Closure, MAX_SPLINE_POINTS, SplineError, clamped_knots, effective_degree, fit_beziers,
};

/// The largest ratio of a control spline's largest weight to its smallest.
pub const MAX_WEIGHT_RATIO: f64 = 1e12;

/// Why a control spline is refused.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum ControlError {
    /// A degree outside `1` to [`MAX_BEZIER_DEGREE`].
    Degree {
        /// The degree given.
        degree: usize,
    },
    /// The knots do not clamp both ends.
    Unclamped,
    /// More controls than the limit.
    Controls {
        /// How many there are.
        count: usize,
        /// The most allowed.
        limit: usize,
    },
    /// A control limit outside what the call takes (at most [`MAX_SPLINE_POINTS`]; a fit
    /// needs at least 4, a split more than the degree).
    Limit {
        /// The limit given.
        limit: usize,
    },
    /// The weights differ by more than [`MAX_WEIGHT_RATIO`].
    WeightRatio,
    /// A roundoff budget negative or not finite.
    Roundoff,
    /// The extent of the linear image could not be bounded (an enclosure stayed infinite).
    Extent,
    /// The fit points make no spline.
    Spline(SplineError),
    /// The knots, points or weights make no curve.
    Nurbs(NurbsError),
}

impl ControlError {
    /// Always [`ErrorKind::Refused`]: the spline given is refused.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Degree { .. } => "control_degree",
            Self::Unclamped => "control_unclamped",
            Self::Controls { .. } => "control_count",
            Self::Limit { .. } => "control_limit",
            Self::WeightRatio => "control_weight_ratio",
            Self::Roundoff => "control_roundoff",
            Self::Extent => "control_extent",
            Self::Spline(e) => e.name(),
            Self::Nurbs(_) => "control_nurbs",
        }
    }
}

impl fmt::Display for ControlError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Degree { degree } => write!(
                f,
                "a control spline's degree is 1 to {MAX_BEZIER_DEGREE}, {degree} given"
            ),
            Self::Unclamped => f.write_str("a control spline's knots must clamp both ends"),
            Self::Controls { count, limit } => {
                write!(f, "{count} controls where at most {limit} are allowed")
            }
            Self::Limit { limit } => write!(f, "a control limit of {limit} is not allowed"),
            Self::WeightRatio => write!(
                f,
                "a control spline's weights differ by more than {MAX_WEIGHT_RATIO:e}"
            ),
            Self::Roundoff => f.write_str("a roundoff budget must be finite and not negative"),
            Self::Extent => f.write_str("the linear image's extent could not be bounded"),
            Self::Spline(e) => e.fmt(f),
            Self::Nurbs(e) => e.fmt(f),
        }
    }
}

impl core::error::Error for ControlError {}

impl From<NurbsError> for ControlError {
    fn from(e: NurbsError) -> Self {
        Self::Nurbs(e)
    }
}

impl From<SplineError> for ControlError {
    fn from(e: SplineError) -> Self {
        Self::Spline(e)
    }
}

fn distance(a: Point2, b: Point2) -> f64 {
    let d = b - a;
    fmath::hypot(d.x, d.y)
}

fn lerp(a: Point2, b: Point2, t: f64) -> Point2 {
    a + (b - a) * t
}

fn finite(p: Point2) -> bool {
    p.x.is_finite() && p.y.is_finite()
}

fn point(p: [f64; 2]) -> Point2 {
    Point2::new(p[0], p[1])
}

fn raw(p: &[Point2]) -> Vec<[f64; 2]> {
    p.iter().map(|p| [p.x, p.y]).collect()
}

/// Checks a control spline against the sketch's rules: degree 1 to [`MAX_BEZIER_DEGREE`],
/// clamped, at most `limit` controls (`limit` itself at most [`MAX_SPLINE_POINTS`]), weights
/// within [`MAX_WEIGHT_RATIO`] of each other. The rest of the pin's checks (finite
/// non-decreasing knots, a domain, no interior knot past the degree, positive finite
/// weights) are the curve's own.
///
/// # Errors
///
/// [`ControlError::Degree`], [`ControlError::Limit`], [`ControlError::Controls`],
/// [`ControlError::Unclamped`] and [`ControlError::WeightRatio`].
pub fn check_control(curve: &NurbsCurve<2>, limit: usize) -> Result<(), ControlError> {
    let degree = curve.degree();
    if !(1..=MAX_BEZIER_DEGREE).contains(&degree) {
        return Err(ControlError::Degree { degree });
    }
    if limit > MAX_SPLINE_POINTS {
        return Err(ControlError::Limit { limit });
    }
    let count = curve.points().len();
    if count > limit {
        return Err(ControlError::Controls { count, limit });
    }
    if !curve.knot_vector().is_clamped() {
        return Err(ControlError::Unclamped);
    }
    if let Some(w) = curve.weights() {
        let (min, max) = w
            .iter()
            .fold((f64::INFINITY, 0.0_f64), |(a, b), &w| (a.min(w), b.max(w)));
        // A NaN ratio (no weights, or 0/0) refuses too.
        let ratio = max / min;
        if ratio.is_nan() || ratio > MAX_WEIGHT_RATIO {
            return Err(ControlError::WeightRatio);
        }
    }
    Ok(())
}

/// The clamped uniform spline of `degree` over `points` (two to [`MAX_SPLINE_POINTS`]),
/// the degree lowered to one less than the points where there are few: a sketch's control
/// spline stored without knots.
///
/// # Errors
///
/// [`ControlError::Spline`] for the count, a degree outside `1` to [`MAX_BEZIER_DEGREE`] or
/// a point not finite.
pub fn uniform_spline(points: &[Point2], degree: usize) -> Result<NurbsCurve<2>, ControlError> {
    let n = points.len();
    if n < 2 {
        return Err(SplineError::TooFewPoints { need: 2, got: n }.into());
    }
    if n > MAX_SPLINE_POINTS {
        return Err(SplineError::TooManyPoints { got: n }.into());
    }
    let d = effective_degree(n, degree, Closure::Open)?;
    if !points.iter().all(|&p| finite(p)) {
        return Err(SplineError::NotFinite.into());
    }
    Ok(NurbsCurve::new(
        KnotVector::new(d, clamped_knots(n, d))?,
        raw(points),
        None,
    )?)
}

/// The fit spline through `points` ([`fit_beziers`]) as cubic control splines of at most
/// `limit` controls each (4 to [`MAX_SPLINE_POINTS`]): compact (module notes) where the
/// certificate holds, `limit - 3` spans per spline; Bézier-joined otherwise,
/// `(limit - 1) / 3` spans per spline. The locus is the fit's, span for span.
///
/// # Errors
///
/// [`ControlError::Limit`]; [`ControlError::Spline`] as [`fit_beziers`], and
/// [`SplineError::NotFinite`] for a span that is not finite.
pub fn fit_splines(
    points: &[Point2],
    closure: Closure,
    limit: usize,
) -> Result<Vec<NurbsCurve<2>>, ControlError> {
    if !(4..=MAX_SPLINE_POINTS).contains(&limit) {
        return Err(ControlError::Limit { limit });
    }
    let spans = fit_beziers(points, closure)?;
    let h: Vec<f64> = points
        .windows(2)
        .map(|w| match *w {
            [a, b] => distance(a, b).max(1e-9),
            _ => 0.0,
        })
        .collect();
    if spans.len() != h.len()
        || !h.iter().all(|h| h.is_finite())
        || !spans.iter().flatten().all(|&p| finite(p))
    {
        return Err(SplineError::NotFinite.into());
    }
    let mut out = Vec::new();
    for (spans, h) in spans.chunks(limit - 3).zip(h.chunks(limit - 3)) {
        if let Some(compact) = compact_fit(spans, h) {
            out.push(compact);
            continue;
        }
        for spans in spans.chunks((limit - 1) / 3) {
            let mut controls = Vec::with_capacity(3 * spans.len() + 1);
            let mut knots = vec![0.0; 4];
            for (i, [a, b, c, d]) in spans.iter().enumerate() {
                if i == 0 {
                    controls.push([a.x, a.y]);
                }
                controls.extend([[b.x, b.y], [c.x, c.y], [d.x, d.y]]);
                let copies = if i + 1 == spans.len() { 4 } else { 3 };
                knots.extend(core::iter::repeat_n((i + 1) as f64, copies));
            }
            let curve = NurbsCurve::new(KnotVector::new(3, knots)?, controls, None)?;
            check_control(&curve, limit)?;
            out.push(curve);
        }
    }
    Ok(out)
}

/// The spans as one C2 cubic on chord knots, when the coefficients it gives back certify
/// (module notes); `None` otherwise.
fn compact_fit(spans: &[[Point2; 4]], h: &[f64]) -> Option<NurbsCurve<2>> {
    let [first_a, first_b, _, _] = *spans.first()?;
    let [_, _, last_c, last_d] = *spans.last()?;
    let mut knots = vec![0.0; 4];
    let mut widths = Vec::with_capacity(h.len());
    let mut t = 0.0_f64;
    for (i, length) in h.iter().enumerate() {
        let next = t + length;
        if !(next > t && next.is_finite()) {
            return None;
        }
        widths.push(next - t);
        t = next;
        knots.extend(core::iter::repeat_n(
            t,
            if i + 1 == h.len() { 4 } else { 1 },
        ));
    }
    let mut controls = Vec::with_capacity(spans.len() + 3);
    controls.extend([first_a, first_b]);
    for (pair, w) in spans.windows(2).zip(widths.windows(2)) {
        let ([[_, lb, lc, _], [_, rb, rc, _]], [h0, h1]) = (pair, w) else {
            return None;
        };
        // The blossom extrapolated from the longer span: its coefficient is at most one.
        let (b, c, ratio) = if h1 >= h0 {
            (*rb, *rc, h0 / h1)
        } else {
            (*lc, *lb, h1 / h0)
        };
        controls.push(b + (b - c) * ratio);
    }
    controls.extend([last_c, last_d]);
    let width = |i: usize| widths.get(i).copied().unwrap_or(0.0);
    let control = |i: usize| controls.get(i).copied();
    // Each span's inner Bézier coefficients from the compact controls.
    let inner: Vec<[Point2; 2]> = (0..widths.len())
        .map(|i| {
            let a = i.checked_sub(1).map_or(0.0, width);
            let (b, c) = (width(i), width(i + 1));
            let sum = a + b + c;
            let (p, q) = (control(i + 1)?, control(i + 2)?);
            Some([lerp(p, q, a / sum), lerp(q, p, c / sum)])
        })
        .collect::<Option<_>>()?;
    let scale = spans
        .iter()
        .flatten()
        .fold(1.0_f64, |s, p| s.max(p.x.abs()).max(p.y.abs()));
    let tolerance = scale * f64::EPSILON * 128.0;
    for (i, expected) in spans.iter().enumerate() {
        let [b, c] = *inner.get(i)?;
        let a = match i.checked_sub(1) {
            None => first_a,
            Some(j) => {
                let [_, previous_c] = *inner.get(j)?;
                lerp(previous_c, b, width(j) / (width(j) + width(i)))
            }
        };
        let d = if i + 1 == spans.len() {
            last_d
        } else {
            let [next_b, _] = *inner.get(i + 1)?;
            lerp(c, next_b, width(i) / (width(i) + width(i + 1)))
        };
        if ![a, b, c, d]
            .iter()
            .zip(expected)
            .all(|(&got, &want)| finite(got) && distance(got, want) <= tolerance)
        {
            return None;
        }
    }
    let curve = NurbsCurve::new(KnotVector::new(3, knots).ok()?, raw(&controls), None).ok()?;
    check_control(&curve, MAX_SPLINE_POINTS).ok()?;
    Some(curve)
}

/// The point, or the complete extent of the line, that `curve` is when all its controls lie
/// on one line within `roundoff` (module notes): `[a, a]` when they lie within `roundoff`
/// of the first; `None` for a curve that is not linear.
///
/// # Errors
///
/// Those of [`check_control`] (at [`MAX_SPLINE_POINTS`]); [`ControlError::Roundoff`];
/// [`ControlError::Extent`] when the extent stays unbounded.
pub fn linear_image(
    curve: &NurbsCurve<2>,
    roundoff: f64,
) -> Result<Option<[Point2; 2]>, ControlError> {
    check_control(curve, MAX_SPLINE_POINTS)?;
    if !(roundoff.is_finite() && roundoff >= 0.0) {
        return Err(ControlError::Roundoff);
    }
    let p = curve.points();
    let Some(&origin) = p.first() else {
        return Err(ControlError::Controls { count: 0, limit: 0 });
    };
    let origin = point(origin);
    // The farthest control by squared distance (one root after), by distance where the
    // squares overflow.
    let square = |q: Point2| {
        let d = q - origin;
        d.x * d.x + d.y * d.y
    };
    let (far, length) = match p
        .iter()
        .map(|&q| point(q))
        .reduce(|a, b| if square(b) > square(a) { b } else { a })
    {
        Some(far) if square(far).is_finite() => (far, distance(origin, far)),
        _ => {
            let length = p
                .iter()
                .map(|&q| distance(origin, point(q)))
                .fold(0.0_f64, f64::max);
            let far = p
                .iter()
                .map(|&q| point(q))
                .find(|&q| distance(origin, q) == length);
            (far.ok_or(ControlError::Extent)?, length)
        }
    };
    if length <= roundoff {
        return Ok(Some([origin; 2]));
    }
    let delta = far - origin;
    let axis = scx_num::vector2d::Vec2::new(delta.x / length, delta.y / length);
    let along: Vec<[f64; 2]> = p
        .iter()
        .map(|&q| {
            let d = point(q) - origin;
            [d.dot(axis), axis.x * d.y - axis.y * d.x]
        })
        .collect();
    if along.iter().any(|&[_, off]| off.abs() > roundoff) {
        return Ok(None);
    }
    let scale = along.iter().fold(1.0_f64, |s, &[x, _]| s.max(x.abs()));
    let accuracy = (scale * f64::EPSILON * 8192.0).max(1e-10);
    // One accuracy for the search (each side within it of the extreme), one for the
    // scalar mapping and the weight normalisation.
    let pad = 2.0 * accuracy;
    let ends = |lo: f64, hi: f64| Some([origin + axis * (lo - pad), origin + axis * (hi + pad)]);
    // With positive weights the curve lies in the hull of its controls, and a clamped
    // curve passes through its end controls: when both hull ends are end controls, they
    // are the extent itself.
    let (lo, hi) = along
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &[x, _]| {
            (lo.min(x), hi.max(x))
        });
    if let (Some(&[first, _]), Some(&[last, _])) = (along.first(), along.last()) {
        let at_end = |v: f64| v == first || v == last;
        if at_end(lo) && at_end(hi) {
            return Ok(ends(lo, hi));
        }
    }
    let scalar: Vec<[f64; 2]> = along.iter().map(|&[s, _]| [s, 0.0]).collect();
    // A shared weight scale is no part of the curve: normalised by the largest.
    let weights = curve.weights().map(|w| {
        let max = w.iter().copied().fold(0.0_f64, f64::max);
        w.iter().map(|&w| w / max).collect()
    });
    let line = NurbsCurve::new(curve.knot_vector().clone(), scalar, weights)?;
    let domain = curve.domain();
    let extent = Curve2::from(line)
        .extent_over(domain.min(), domain.max(), accuracy)
        .ok_or(ControlError::Extent)?;
    Ok(ends(extent.min().x, extent.max().x))
}

/// `curve` cut at its own knots into pieces of at most `limit` controls each, in order: a
/// piece takes the knots after its start while they fit, and the next starts at the knot
/// that does not. Each cut is [`NurbsCurve::split`], so neighbours share their end point.
///
/// # Errors
///
/// [`ControlError::Limit`] for a `limit` not above the degree; [`ControlError::Unclamped`];
/// those of the split.
pub fn split_to_limit(
    curve: &NurbsCurve<2>,
    limit: usize,
) -> Result<Vec<NurbsCurve<2>>, ControlError> {
    let degree = curve.degree();
    if limit <= degree {
        return Err(ControlError::Limit { limit });
    }
    let knots = curve.knot_vector();
    if !knots.is_clamped() {
        return Err(ControlError::Unclamped);
    }
    let (lo, hi) = knots.ends();
    let mut cuts = Vec::new();
    let mut count = degree + 1;
    for (u, copies) in knots.breakpoints().filter(|&(u, _)| lo < u && u < hi) {
        if count + copies > limit {
            cuts.push(u);
            count = degree + 1;
        } else {
            count += copies;
        }
    }
    if cuts.is_empty() {
        return Ok(vec![curve.clone()]);
    }
    let mut out = Vec::with_capacity(cuts.len() + 1);
    let mut rest = curve.clone();
    for u in cuts {
        let (piece, after) = rest.split(u)?;
        out.push(piece);
        rest = after;
    }
    out.push(rest);
    if let Some(piece) = out.iter().find(|c| c.points().len() > limit) {
        return Err(ControlError::Controls {
            count: piece.points().len(),
            limit,
        });
    }
    Ok(out)
}
