// Written for solidcorex. Apache-2.0.
//! Sketch splines as exact Bézier pieces (research 88 `PT26`): a spline through fit points
//! and a spline over control points, open or closed.
//!
//! The pin's method (`curve/fit_projection.rs` and the sketch's `curves.rs` and `nurbs.rs`):
//!
//! - **Fit (open).** Natural cubic interpolation with chord-length parameters: the second
//!   derivatives at the inner points solve a tridiagonal system (zero at both ends), and
//!   each span is the cubic Hermite of its ends and end derivatives, written as a cubic
//!   Bézier. The operation order is the pin's.
//! - **Fit (closed).** The same with cyclic end conditions: the cyclic tridiagonal system is
//!   solved by the Sherman-Morrison correction of an ordinary one. The points close
//!   exactly (the last is the first).
//! - **Control (open).** The clamped uniform B-spline of the degree asked (lowered to one
//!   less than the points where there are few): its knots `0` (`d + 1` times), `i / spans`,
//!   `1` (`d + 1` times).
//! - **Control (closed).** The uniform periodic B-spline: the points wrapped `d` times,
//!   integer knots, the domain `[d, n + d]`; the last piece's end is set to the first
//!   piece's start, one point reached by two roundings.
//!
//! Every B-spline span is cut out as one Bézier by blossoming (de Boor with the span's two
//! knots as arguments): the pin inserts knots (Boehm), which is the same blossom values in
//! another rounding order. Nothing here is a tolerance; the pin's refusals (too few or too
//! many points, a value not finite or not within `1e9` mm, a repeated closing point, an
//! ill-conditioned cyclic pivot) are [`SplineError`]s.

use core::fmt;

use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::vector2d::{Point2, Vec2};

use crate::profile::{Bezier, MAX_BEZIER_DEGREE, Seg2};

/// Most points a spline takes (the pin's `MAX_CONTROLS`).
pub const MAX_SPLINE_POINTS: usize = 16_384;

/// The largest coordinate a closed fit's points may have, mm (the pin's `bounded`).
const BOUND: f64 = 1e9;

/// Whether a spline closes on itself.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Closure {
    /// Two free ends.
    Open,
    /// A loop: a fit spline's last point is its first; a control spline wraps its points.
    Closed,
}

/// Why a spline has no pieces.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SplineError {
    /// Fewer points than the spline needs.
    TooFewPoints {
        /// The fewest it takes.
        need: usize,
        /// How many were given.
        got: usize,
    },
    /// More than [`MAX_SPLINE_POINTS`] points.
    TooManyPoints {
        /// How many were given.
        got: usize,
    },
    /// A coordinate is not finite (or, for a closed fit, not within `1e9` mm).
    NotFinite,
    /// A degree outside `1` to [`MAX_BEZIER_DEGREE`].
    Degree {
        /// The degree asked for.
        degree: usize,
    },
    /// A closed fit whose last point is not its first, with a chord of no length, or with
    /// fewer than three distinct points.
    NotClosed,
    /// The cyclic system has a pivot too small to divide by, or its answer overflows.
    IllConditioned,
}

impl SplineError {
    /// Always [`ErrorKind::Refused`]: the points given make no spline.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::TooFewPoints { .. } => "spline_too_few_points",
            Self::TooManyPoints { .. } => "spline_too_many_points",
            Self::NotFinite => "spline_not_finite",
            Self::Degree { .. } => "spline_degree",
            Self::NotClosed => "spline_not_closed",
            Self::IllConditioned => "spline_ill_conditioned",
        }
    }
}

impl fmt::Display for SplineError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::TooFewPoints { need, got } => {
                write!(f, "a spline needs {need} points, {got} given")
            }
            Self::TooManyPoints { got } => {
                write!(
                    f,
                    "a spline takes at most {MAX_SPLINE_POINTS} points, {got} given"
                )
            }
            Self::NotFinite => f.write_str("a spline point is not finite"),
            Self::Degree { degree } => {
                write!(
                    f,
                    "a spline degree is 1 to {MAX_BEZIER_DEGREE}, {degree} given"
                )
            }
            Self::NotClosed => f.write_str(
                "a closed fit spline needs its last point equal to its first, chords of some \
                 length and three distinct points",
            ),
            Self::IllConditioned => {
                f.write_str("the closed fit spline's system is ill-conditioned")
            }
        }
    }
}

impl core::error::Error for SplineError {}

fn finite(p: Point2) -> bool {
    p.x.is_finite() && p.y.is_finite()
}

fn bounded(p: Point2) -> bool {
    finite(p) && p.x.abs() < BOUND && p.y.abs() < BOUND
}

fn chord(a: Point2, b: Point2) -> f64 {
    let d = b - a;
    fmath::hypot(d.x, d.y)
}

fn get<T: Copy + Default>(v: &[T], i: usize) -> T {
    // Every index below is in range by construction.
    v.get(i).copied().unwrap_or_default()
}

fn set<T>(v: &mut [T], i: usize, value: T) {
    if let Some(slot) = v.get_mut(i) {
        *slot = value;
    }
}

/// Component division: `Vec2`'s `/` suppresses a small divisor, which interpolation must
/// not (the pin's `divided`).
fn divided(v: Vec2, d: f64) -> Vec2 {
    Vec2::new(v.x / d, v.y / d)
}

const ZERO: Vec2 = Vec2::new(0.0, 0.0);

fn count(points: &[Point2], need: usize) -> Result<(), SplineError> {
    if points.len() < need {
        return Err(SplineError::TooFewPoints {
            need,
            got: points.len(),
        });
    }
    if points.len() > MAX_SPLINE_POINTS {
        return Err(SplineError::TooManyPoints { got: points.len() });
    }
    Ok(())
}

/// The cubic Bézier pieces of the spline through `points`, one per pair of neighbours.
///
/// Open: natural cubic interpolation, two points or more. Closed: cyclic interpolation;
/// the last point must equal the first and there are at least three distinct points and
/// four in all.
///
/// # Errors
///
/// [`SplineError::TooFewPoints`], [`SplineError::TooManyPoints`],
/// [`SplineError::NotFinite`], [`SplineError::NotClosed`] and
/// [`SplineError::IllConditioned`] as described there.
pub fn fit_beziers(points: &[Point2], closure: Closure) -> Result<Vec<[Point2; 4]>, SplineError> {
    match closure {
        Closure::Open => Ok(natural_spans(points)?
            .into_iter()
            .map(|(a, b, t0, t1)| [a, a + divided(t0, 3.0), b - divided(t1, 3.0), b])
            .collect()),
        Closure::Closed => cyclic_beziers(points),
    }
}

/// [`fit_beziers`] as profile pieces ([`Seg2::Cubic`]).
///
/// # Errors
///
/// As [`fit_beziers`].
pub fn fit_pieces(points: &[Point2], closure: Closure) -> Result<Vec<Seg2>, SplineError> {
    Ok(fit_beziers(points, closure)?
        .into_iter()
        .map(|[p0, p1, p2, p3]| Seg2::Cubic { p0, p1, p2, p3 })
        .collect())
}

/// Natural cubic interpolation's Hermite spans with chord-length parameters: per span its
/// start, end and the derivatives there in span-parameter units.
fn natural_spans(p: &[Point2]) -> Result<Vec<(Point2, Point2, Vec2, Vec2)>, SplineError> {
    count(p, 2)?;
    if !p.iter().all(|q| finite(*q)) {
        return Err(SplineError::NotFinite);
    }
    let n = p.len();
    let h: Vec<f64> = p
        .windows(2)
        .map(|w| chord(get(w, 0), get(w, 1)).max(1e-9))
        .collect();
    if h.iter().any(|v| !v.is_finite()) {
        return Err(SplineError::NotFinite);
    }
    if n == 2 {
        let (a, b) = (get(p, 0), get(p, 1));
        let d = b - a;
        return Ok(vec![(a, b, d, d)]);
    }
    let m = n - 2;
    let mut diag = vec![0.0; m];
    let mut up = vec![0.0; m];
    let mut low = vec![0.0; m];
    let mut rhs = vec![ZERO; m];
    for i in 0..m {
        let (h0, h1) = (get(&h, i), get(&h, i + 1));
        set(&mut diag, i, 2.0 * (h0 + h1));
        set(&mut low, i, h0);
        set(&mut up, i, h1);
        set(
            &mut rhs,
            i,
            (divided(get(p, i + 2) - get(p, i + 1), h1) - divided(get(p, i + 1) - get(p, i), h0))
                * 6.0,
        );
    }
    for i in 1..m {
        let w = get(&low, i) / get(&diag, i - 1);
        let d = get(&diag, i) - w * get(&up, i - 1);
        set(&mut diag, i, d);
        let r = get(&rhs, i) - get(&rhs, i - 1) * w;
        set(&mut rhs, i, r);
    }
    let mut sol = vec![ZERO; m];
    for i in (0..m).rev() {
        let next = if i + 1 < m {
            get(&sol, i + 1) * get(&up, i)
        } else {
            ZERO
        };
        set(&mut sol, i, divided(get(&rhs, i) - next, get(&diag, i)));
    }
    let mm = |i: usize| {
        if i == 0 || i == n - 1 {
            ZERO
        } else {
            get(&sol, i - 1)
        }
    };
    Ok((0..n - 1)
        .map(|i| {
            let hi = get(&h, i);
            let (a, b) = (get(p, i), get(p, i + 1));
            let slope = divided(b - a, hi);
            let d0 = slope - (mm(i) * 2.0 + mm(i + 1)) * (hi / 6.0);
            let d1 = slope + (mm(i) + mm(i + 1) * 2.0) * (hi / 6.0);
            (a, b, d0 * hi, d1 * hi)
        })
        .collect())
}

fn check_periodic(points: &[Point2]) -> Result<(), SplineError> {
    count(points, 4)?;
    if !points.iter().all(|q| bounded(*q)) {
        return Err(SplineError::NotFinite);
    }
    let closes = points.first() == points.last();
    let chords = points.windows(2).all(|w| {
        let h = chord(get(w, 0), get(w, 1));
        h.is_finite() && h > 1e-9
    });
    let mut distinct: Vec<Point2> = Vec::new();
    for q in points {
        if !distinct.contains(q) {
            distinct.push(*q);
        }
        if distinct.len() == 3 {
            break;
        }
    }
    if closes && chords && distinct.len() == 3 {
        Ok(())
    } else {
        Err(SplineError::NotClosed)
    }
}

/// Cyclic interpolation with chord-length parameters (the pin's `cyclic_beziers`).
fn cyclic_beziers(points: &[Point2]) -> Result<Vec<[Point2; 4]>, SplineError> {
    check_periodic(points)?;
    let n = points.len() - 1;
    let h: Vec<f64> = points
        .windows(2)
        .map(|w| chord(get(w, 0), get(w, 1)))
        .collect();
    let previous = |i: usize| if i == 0 { n - 1 } else { i - 1 };
    let mut diagonal = Vec::with_capacity(n);
    let mut rhs = Vec::with_capacity(n);
    for i in 0..n {
        let j = previous(i);
        let (a, b) = (get(&h, j), get(&h, i));
        diagonal.push(2.0 * (a + b));
        rhs.push(
            (divided(get(points, i + 1) - get(points, i), b)
                - divided(get(points, i) - get(points, j), a))
                * 6.0,
        );
    }
    let corner = get(&h, n - 1);
    let gamma = -get(&diagonal, 0);
    let d0 = get(&diagonal, 0) - gamma;
    set(&mut diagonal, 0, d0);
    let dn = get(&diagonal, n - 1) - corner * corner / gamma;
    set(&mut diagonal, n - 1, dn);
    let solve = |mut rhs: Vec<Vec2>| -> Result<Vec<Vec2>, SplineError> {
        let mut diagonal = diagonal.clone();
        for i in 1..n {
            let j = previous(i - 1);
            let d = get(&diagonal, i - 1);
            if !d.is_finite() || d.abs() < 1e-12 * (get(&h, i - 1) + get(&h, j)) {
                return Err(SplineError::IllConditioned);
            }
            let factor = get(&h, i - 1) / d;
            let d = get(&diagonal, i) - factor * get(&h, i - 1);
            set(&mut diagonal, i, d);
            let r = get(&rhs, i) - get(&rhs, i - 1) * factor;
            set(&mut rhs, i, r);
        }
        for i in (0..n).rev() {
            let d = get(&diagonal, i);
            if !d.is_finite() || d.abs() < 1e-12 * (get(&h, i) + get(&h, previous(i))) {
                return Err(SplineError::IllConditioned);
            }
            let next = rhs.get(i + 1).copied().unwrap_or(ZERO) * get(&h, i);
            let r = divided(get(&rhs, i) - next, d);
            if !(r.x.is_finite() && r.y.is_finite()) {
                return Err(SplineError::IllConditioned);
            }
            set(&mut rhs, i, r);
        }
        Ok(rhs)
    };
    let mut second = solve(rhs)?;
    let mut correction_rhs = vec![ZERO; n];
    set(&mut correction_rhs, 0, Vec2::new(gamma, 0.0));
    set(&mut correction_rhs, n - 1, Vec2::new(corner, 0.0));
    let correction = solve(correction_rhs)?;
    let denominator = 1.0 + get(&correction, 0).x + corner * get(&correction, n - 1).x / gamma;
    if !denominator.is_finite() || denominator.abs() <= 1e-12 {
        return Err(SplineError::IllConditioned);
    }
    let factor = divided(
        get(&second, 0) + get(&second, n - 1) * (corner / gamma),
        denominator,
    );
    for (value, c) in second.iter_mut().zip(&correction) {
        *value -= factor * c.x;
    }
    (0..n)
        .map(|i| {
            let next = if i + 1 == n { 0 } else { i + 1 };
            let (a, b) = (get(points, i), get(points, i + 1));
            let hi = get(&h, i);
            let t0 = (b - a) - (get(&second, i) * 2.0 + get(&second, next)) * (hi * hi / 6.0);
            let t1 = (b - a) + (get(&second, i) + get(&second, next) * 2.0) * (hi * hi / 6.0);
            let cubic = [a, a + divided(t0, 3.0), b - divided(t1, 3.0), b];
            if cubic.iter().all(|q| bounded(*q)) {
                Ok(cubic)
            } else {
                Err(SplineError::IllConditioned)
            }
        })
        .collect()
}

/// The degree a control spline of `n` points takes when `degree` is asked: lowered to
/// `n - 1` where there are few points (the pin's `uniform_knots`).
pub(crate) fn effective_degree(
    n: usize,
    degree: usize,
    closure: Closure,
) -> Result<usize, SplineError> {
    if !(1..=MAX_BEZIER_DEGREE).contains(&degree) {
        return Err(SplineError::Degree { degree });
    }
    match closure {
        Closure::Open => Ok(degree.min(n.saturating_sub(1)).max(1)),
        Closure::Closed => Ok(degree),
    }
}

/// The clamped uniform knots of an open control spline of `n` points and degree `d`.
pub(crate) fn clamped_knots(n: usize, d: usize) -> Vec<f64> {
    let spans = n - d;
    let mut knots = vec![0.0; d + 1];
    knots.extend((1..spans).map(|i| i as f64 / spans as f64));
    knots.extend(core::iter::repeat_n(1.0, d + 1));
    knots
}

/// The blossom of the B-spline of degree `d` over `pts` with `knots`, on span `s`
/// (`knots[s] <= .. < knots[s + 1]`), at the arguments `args` (`d` of them): de Boor with
/// a new argument per level.
fn blossom(pts: &[Point2], knots: &[f64], d: usize, s: usize, args: &[f64]) -> Point2 {
    let mut col: Vec<Point2> = (0..=d).map(|j| get(pts, j + s - d)).collect();
    for (r, &t) in (1..=d).zip(args) {
        for j in (r..=d).rev() {
            let i = j + s - d;
            let (lo, hi) = (get(knots, i), get(knots, i + d + 1 - r));
            let a = if hi - lo > 0.0 {
                (t - lo) / (hi - lo)
            } else {
                0.0
            };
            let (x, y) = (get(&col, j - 1), get(&col, j));
            set(&mut col, j, x + (y - x) * a);
        }
    }
    get(&col, d)
}

/// The Bézier of span `s`: control `k` is the blossom at `knots[s]` `d - k` times and
/// `knots[s + 1]` `k` times.
fn span_bezier(pts: &[Point2], knots: &[f64], d: usize, s: usize) -> Vec<Point2> {
    let (a, b) = (get(knots, s), get(knots, s + 1));
    (0..=d)
        .map(|k| {
            let args: Vec<f64> = (0..d).map(|i| if i < d - k { a } else { b }).collect();
            blossom(pts, knots, d, s, &args)
        })
        .collect()
}

/// The Bézier pieces of the uniform B-spline of `degree` over `controls`.
///
/// Open: clamped, the degree lowered to one less than the points where there are fewer
/// than `degree + 1` (two points or more). Closed: periodic over the points wrapped, which
/// takes `degree + 1` points or more; the last piece ends exactly where the first starts.
///
/// # Errors
///
/// [`SplineError::Degree`], [`SplineError::TooFewPoints`], [`SplineError::TooManyPoints`]
/// and [`SplineError::NotFinite`].
pub fn control_beziers(
    controls: &[Point2],
    degree: usize,
    closure: Closure,
) -> Result<Vec<Bezier>, SplineError> {
    let need = match closure {
        Closure::Open => 2,
        Closure::Closed => degree.saturating_add(1).max(2),
    };
    let d = effective_degree(controls.len(), degree, closure)?;
    count(controls, need)?;
    if !controls.iter().all(|q| finite(*q)) {
        return Err(SplineError::NotFinite);
    }
    let n = controls.len();
    let (pts, knots, spans): (Vec<Point2>, Vec<f64>, core::ops::Range<usize>) = match closure {
        Closure::Open => (controls.to_vec(), clamped_knots(n, d), d..n),
        Closure::Closed => (
            (0..n + d).map(|i| get(controls, i % n)).collect(),
            (0..=n + 2 * d).map(|i| i as f64).collect(),
            d..n + d,
        ),
    };
    let mut pieces: Vec<Vec<Point2>> = spans.map(|s| span_bezier(&pts, &knots, d, s)).collect();
    if closure == Closure::Closed
        && let Some(first) = pieces.first().and_then(|p| p.first()).copied()
        && let Some(last) = pieces.last_mut().and_then(|p| p.last_mut())
    {
        *last = first;
    }
    pieces
        .iter()
        .map(|c| Bezier::new(c).map_err(|_| SplineError::Degree { degree: d }))
        .collect()
}

/// [`control_beziers`] as profile pieces: a cubic as [`Seg2::Cubic`], a line as
/// [`Seg2::Line`], every other degree as [`Seg2::Bezier`].
///
/// # Errors
///
/// As [`control_beziers`].
pub fn control_pieces(
    controls: &[Point2],
    degree: usize,
    closure: Closure,
) -> Result<Vec<Seg2>, SplineError> {
    Ok(control_beziers(controls, degree, closure)?
        .into_iter()
        .map(|b| match *b.controls() {
            [a, b] => Seg2::Line { a, b },
            [p0, p1, p2, p3] => Seg2::Cubic { p0, p1, p2, p3 },
            _ => Seg2::Bezier(b),
        })
        .collect())
}

/// The point at `t` (clamped to `[0, 1]`) of the open clamped uniform B-spline of `degree`
/// over `controls` (de Boor, the pin's `bspline_at`).
///
/// # Errors
///
/// As [`control_beziers`] for an open spline.
pub fn control_point(controls: &[Point2], degree: usize, t: f64) -> Result<Point2, SplineError> {
    let d = effective_degree(controls.len(), degree, Closure::Open)?;
    count(controls, 2)?;
    if !controls.iter().all(|q| finite(*q)) || t.is_nan() {
        return Err(SplineError::NotFinite);
    }
    let n = controls.len();
    let knots = clamped_knots(n, d);
    let t = t.clamp(0.0, 1.0);
    let mut s = d;
    while s + 1 < n && get(&knots, s + 1) <= t {
        s += 1;
    }
    let args = vec![t; d];
    Ok(blossom(controls, &knots, d, s, &args))
}
