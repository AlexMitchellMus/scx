// Written for solidcorex. Apache-2.0.
//! A curve made longer while keeping its control points' proportions: the same knots and
//! count, with the control polygon stretched along itself from the far end (research 88
//! PT45). It is ported from the pin's `nurbs/crv_proportion.rs`, which has no upstream.
//!
//! **The stretch.** To lengthen a curve at one end by `dist`, the control polygon is read
//! from the other end, which stays pinned. Each control point `i` has its cumulative chord
//! `s_i` (`s_0 = 0`, `S` the polygon's length). The polygon is continued past the moving
//! end along that end's last leg, then stretched to `S + d`: point `i` goes to the point
//! at `s_i (S + d) / S` along the continued polygon. Each point keeps its share of the
//! polygon, the pinned end stays, and the moving end goes out along its leg by `d`. The
//! weights stay.
//!
//! **The search.** `d` is found so that the curve's arc length grows by `dist`. The length
//! is continuous in `d`, equals the curve's own length at `d = 0`, and grows without bound.
//! It is not monotone: where the polygon turns back, points slide round the turn. So a
//! root lies inside any bracket that is short at its low end and not short at its high
//! end. The high end is found by doubling from `dist` (at most [`MAX_DOUBLINGS`] times),
//! then the root by regula falsi with the Illinois step (at most [`MAX_STEPS`]).
//!
//! **The lengths** are certified enclosures. Each Bezier piece's length lies between its
//! chord and its control polygon. A polynomial piece also has a third-order bound from its
//! speed, and a rational piece a bound from its derivative. Pieces are halved until the
//! enclosure is narrow, at most [`MAX_PIECES`] pieces and [`MAX_DEPTH`] halvings each. The
//! enclosures are taken to a quarter of the acceptance margin, and the search steers on
//! their middles. The result is accepted only when the enclosures of the curve and the
//! result differ by `dist` to within [`ACCEPT_TOL`]` dist`. Otherwise it is refused
//! ([`ProportionError::LengthNotMet`]), so it never returns a curve short of the length or
//! past it.
//!
//! Deviations from the pin:
//!
//! - **Bezier pieces.** The pin read the pieces from its `decompose_bez`, with the rounding
//!   bound `gamma(16 (p + 1))` of the largest coordinate. Here every interior knot is
//!   inserted to multiplicity `p` by [`NurbsCurve::insert_knot`]. Each insertion round
//!   makes each point a convex combination of two, which adds at most `gamma(8)` of the
//!   largest homogeneous coordinate (the ratio's rounding against the two points' gap, and
//!   the products and sum). So the bound is `gamma(8 N + 8)` of the largest, for `N`
//!   rounds.
//! - **Unclamped curves.** A curve whose end knots are not clamped is refused
//!   ([`ProportionError::Unclamped`]). Its end pieces' control points are not their Bezier
//!   points.

use core::fmt;

use scx_num::certified::{above, gamma};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Vec3;

use crate::{NurbsCurve, NurbsError};

/// The most regula falsi steps.
pub const MAX_STEPS: usize = 60;

/// The most doublings of the bracket's high end.
pub const MAX_DOUBLINGS: usize = 64;

/// The relative acceptance margin on the growth: within `ACCEPT_TOL dist` of `dist`.
pub const ACCEPT_TOL: f64 = 1e-7;

/// The most pieces in one length enclosure.
pub const MAX_PIECES: usize = 1 << 15;

/// The most halvings of one piece.
pub const MAX_DEPTH: u32 = 40;

/// The most refinement rounds of one length enclosure.
const MAX_ROUNDS: usize = 64;

/// The highest degree whose speed bound is taken.
const SPEED_MAX_DEGREE: usize = 7;

/// Which end of a curve moves.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum CurveEnd {
    /// The start: the end at the domain's low end.
    Start,
    /// The end: the end at the domain's high end.
    End,
}

/// Why a curve is not extended keeping its proportions.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum ProportionError {
    /// The length asked for is not finite and above zero.
    Distance {
        /// The length.
        dist: f64,
    },
    /// The curve has fewer than two control points.
    TooFewPoints,
    /// The control polygon has no length, or is past the floating range.
    NoLength,
    /// Every leg of the polygon behind the moving end has no length.
    NoEndLeg,
    /// The curve's end knots are not clamped.
    Unclamped,
    /// The growth is not proved within the margin of the length asked for.
    LengthNotMet,
    /// A NURBS cause from building or decomposing a curve.
    Nurbs(NurbsError),
}

impl ProportionError {
    /// The error's kind: [`ErrorKind::Refused`], or a NURBS cause's own.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Nurbs(e) => e.kind(),
            _ => ErrorKind::Refused,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Distance { .. } => "proportion_distance",
            Self::TooFewPoints => "proportion_too_few_points",
            Self::NoLength => "proportion_no_length",
            Self::NoEndLeg => "proportion_no_end_leg",
            Self::Unclamped => "proportion_unclamped",
            Self::LengthNotMet => "proportion_length_not_met",
            Self::Nurbs(e) => e.name(),
        }
    }
}

impl fmt::Display for ProportionError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Distance { dist } => write!(f, "a length of {dist} is not finite and positive"),
            Self::TooFewPoints => f.write_str("a curve of fewer than two control points"),
            Self::NoLength => f.write_str("a control polygon of no length"),
            Self::NoEndLeg => f.write_str("no leg of some length behind the moving end"),
            Self::Unclamped => f.write_str("a curve whose end knots are not clamped"),
            Self::LengthNotMet => f.write_str("the length asked for is not met"),
            Self::Nurbs(e) => e.fmt(f),
        }
    }
}

impl std::error::Error for ProportionError {}

impl From<NurbsError> for ProportionError {
    fn from(e: NurbsError) -> Self {
        Self::Nurbs(e)
    }
}

/// Each pair of neighbours `(v[i], v[i + 1])`.
fn legs<T: Copy>(v: &[T]) -> impl Iterator<Item = (T, T)> + '_ {
    v.iter().copied().zip(v.iter().copied().skip(1))
}

/// The homogeneous Bezier points of each piece of one curve.
type Beziers = Vec<Vec<[f64; 4]>>;

fn vec3(p: [f64; 3]) -> Vec3 {
    Vec3::new(p[0], p[1], p[2])
}

/// A control polygon read from its pinned end: the points, their cumulative chord, and
/// the unit direction of the last leg of some length.
struct Polygon {
    points: Vec<Vec3>,
    chord: Vec<f64>,
    out: Vec3,
}

impl Polygon {
    fn of(points: Vec<Vec3>) -> Result<Self, ProportionError> {
        let mut chord = Vec::with_capacity(points.len());
        let mut s = 0.0;
        chord.push(0.0);
        for (a, b) in legs(&points) {
            s += (b - a).length();
            chord.push(s);
        }
        if !(s > 0.0 && s.is_finite()) {
            return Err(ProportionError::NoLength);
        }
        // the last leg of some length, from the moving end back
        let out = points
            .iter()
            .zip(points.iter().skip(1))
            .rev()
            .find_map(|(&a, &b)| (b - a).normalized())
            .ok_or(ProportionError::NoEndLeg)?
            .as_vec();
        Ok(Self { points, chord, out })
    }

    fn length(&self) -> f64 {
        self.chord.last().copied().unwrap_or(0.0)
    }

    /// The point `t` along the polygon, continued past its end along the last leg.
    fn at(&self, t: f64) -> Vec3 {
        let (Some(&last), Some(&end)) = (self.points.last(), self.chord.last()) else {
            return Vec3::ZERO;
        };
        if t >= end {
            return last + self.out * (t - end);
        }
        for ((s0, s1), (a, b)) in legs(&self.chord).zip(legs(&self.points)) {
            if t <= s1 {
                let span = s1 - s0;
                return if span > 0.0 {
                    a + (b - a) * ((t - s0) / span)
                } else {
                    a
                };
            }
        }
        last
    }

    /// The points stretched to the length `S + d`.
    fn stretched(&self, d: f64) -> Vec<Vec3> {
        let scale = (self.length() + d) / self.length();
        self.chord.iter().map(|s| self.at(s * scale)).collect()
    }
}

impl NurbsCurve<3> {
    /// This curve lengthened at `end` by the arc length `dist`, keeping its knots, weights
    /// and each control point's share of the polygon (module docs). Returns the curve and
    /// the middle of its length enclosure.
    ///
    /// # Errors
    ///
    /// [`ProportionError::Distance`] for a length not finite and above zero;
    /// [`ProportionError::TooFewPoints`], [`ProportionError::NoLength`] and
    /// [`ProportionError::NoEndLeg`] for a polygon that cannot stretch;
    /// [`ProportionError::Unclamped`] for unclamped end knots; and
    /// [`ProportionError::LengthNotMet`] when the growth is not proved within the margin.
    pub fn extend_keeping_proportion(
        &self,
        dist: f64,
        end: CurveEnd,
    ) -> Result<(Self, f64), ProportionError> {
        if !(dist.is_finite() && dist > 0.0) {
            return Err(ProportionError::Distance { dist });
        }
        if self.points().len() < 2 {
            return Err(ProportionError::TooFewPoints);
        }
        let weights = self.weights().map(<[f64]>::to_vec);
        let mut points: Vec<Vec3> = self.points().iter().map(|&p| vec3(p)).collect();
        if end == CurveEnd::Start {
            points.reverse();
        }
        let polygon = Polygon::of(points)?;
        // Accepted on the certified growth only, within `ACCEPT_TOL dist` of `dist`. The
        // lengths are enclosed to a quarter of that margin, and the search stops within a
        // tenth of it, so the certified growth is within `0.1 + 0.25` of the margin.
        let margin = ACCEPT_TOL * dist;
        let width = 0.25 * margin;
        let enclose = |c: &Self| -> Result<(f64, f64), ProportionError> {
            c.length_enclosure(width)?
                .ok_or(ProportionError::LengthNotMet)
        };
        let make = |d: f64| -> Result<Self, ProportionError> {
            let mut moved = polygon.stretched(d);
            if end == CurveEnd::Start {
                moved.reverse();
            }
            let pts = moved.into_iter().map(|v| [v.x, v.y, v.z]).collect();
            Ok(Self::new(self.knot_vector().clone(), pts, weights.clone())?)
        };
        let old = enclose(self)?;
        let target = 0.5 * (old.0 + old.1) + dist;
        if !target.is_finite() {
            return Err(ProportionError::LengthNotMet);
        }
        // the shortfall from the length asked, at the enclosure's middle, with the
        // enclosure it was measured on
        let shortfall = |d: f64| -> Result<(f64, (f64, f64)), ProportionError> {
            let e = enclose(&make(d)?)?;
            Ok((0.5 * (e.0 + e.1) - target, e))
        };
        // the bracket: short at d_lo (the curve itself), not short at d_hi
        let (mut d_lo, mut g_lo) = (0.0_f64, -dist);
        let mut d_hi = dist;
        let (mut g_hi, mut e_hi) = shortfall(d_hi)?;
        let mut doublings = 0;
        loop {
            if !g_hi.is_finite() {
                return Err(ProportionError::LengthNotMet);
            }
            if g_hi >= 0.0 {
                break;
            }
            if doublings >= MAX_DOUBLINGS {
                return Err(ProportionError::LengthNotMet);
            }
            (d_lo, g_lo) = (d_hi, g_hi);
            d_hi *= 2.0;
            if !d_hi.is_finite() {
                return Err(ProportionError::LengthNotMet);
            }
            (g_hi, e_hi) = shortfall(d_hi)?;
            doublings += 1;
        }
        // regula falsi with the Illinois step, keeping the bracket, to a tenth of the margin
        let stop = 0.1 * margin;
        let (mut best_d, mut best_g, mut best_e) = if g_hi.abs() < g_lo.abs() {
            (d_hi, g_hi, Some(e_hi))
        } else {
            (d_lo, g_lo, None)
        };
        let mut side = 0_i8;
        for _ in 0..MAX_STEPS {
            if best_g.abs() <= stop {
                break;
            }
            let d = (d_lo * g_hi - d_hi * g_lo) / (g_hi - g_lo);
            let d = if d.is_finite() && d > d_lo && d < d_hi {
                d
            } else {
                0.5 * (d_lo + d_hi)
            };
            if !(d > d_lo && d < d_hi) {
                break;
            }
            let (g, e) = shortfall(d)?;
            if !g.is_finite() {
                return Err(ProportionError::LengthNotMet);
            }
            if g.abs() < best_g.abs() {
                (best_d, best_g, best_e) = (d, g, Some(e));
            }
            if g < 0.0 {
                (d_lo, g_lo) = (d, g);
                if side == -1 {
                    g_hi *= 0.5;
                }
                side = -1;
            } else {
                (d_hi, g_hi) = (d, g);
                if side == 1 {
                    g_lo *= 0.5;
                }
                side = 1;
            }
        }
        // the curve itself (no growth) is never accepted
        let Some(new) = best_e else {
            return Err(ProportionError::LengthNotMet);
        };
        let grew = (new.0 - old.1, new.1 - old.0);
        // the differences' rounding, outward
        let pad = gamma(2) * (new.1 + old.1);
        if grew.0 - pad >= dist - margin && grew.1 + pad <= dist + margin {
            Ok((make(best_d)?, target + best_g))
        } else {
            Err(ProportionError::LengthNotMet)
        }
    }

    /// An enclosure `(lo, hi)` of the curve's arc length over its domain, no wider than
    /// `width` (module docs). Returns `None` when it cannot be made that narrow within
    /// [`MAX_PIECES`] pieces and [`MAX_DEPTH`] halvings, or when a bound is not finite or a
    /// weight not positive.
    ///
    /// # Errors
    ///
    /// [`ProportionError::Unclamped`] for unclamped end knots, and a NURBS cause from the
    /// knot insertions.
    pub fn length_enclosure(&self, width: f64) -> Result<Option<(f64, f64)>, ProportionError> {
        self.length_enclosure_over(self.domain(), width)
    }

    /// [`NurbsCurve::length_enclosure`] of the curve over `range`, a part of its domain:
    /// each end of `range` strictly inside the domain is inserted to multiplicity `p` with
    /// the interior knots, its rounding counted as theirs, and only the pieces inside
    /// `range` summed (the pin's `Curve::length_reached` over an interval). `None` also for
    /// a `range` that is empty or leaves the domain, or a curve whose pieces are not one per
    /// knot span (a knot of multiplicity above `p`).
    ///
    /// # Errors
    ///
    /// As [`NurbsCurve::length_enclosure`].
    pub fn length_enclosure_over(
        &self,
        range: Extent1d,
        width: f64,
    ) -> Result<Option<(f64, f64)>, ProportionError> {
        if !(width.is_finite() && width > 0.0) {
            return Ok(None);
        }
        let Some((beziers, rounds)) = self.bezier_pieces(range)? else {
            return Ok(None);
        };
        let polynomial = !self.is_rational();
        let all: Vec<[f64; 4]> = beziers.iter().flatten().copied().collect();
        let err0 = if rounds > 0 {
            gamma(8 * rounds + 8) * largest(&all)
        } else {
            0.0
        };
        let mut pieces = Vec::with_capacity(beziers.len());
        // the polynomial pieces' rounding, as length (`Piece::moved`), over every piece made
        let (mut carried, mut made) = (0.0_f64, 0_usize);
        for h in beziers {
            let Some(piece) = Piece::new(h, err0, 0, polynomial) else {
                return Ok(None);
            };
            carried += piece.moved;
            made += 1;
            pieces.push(piece);
        }
        for _ in 0..MAX_ROUNDS {
            #[allow(clippy::cast_precision_loss)] // the count is at most MAX_PIECES
            let count = pieces.len() as f64;
            let rounding = gamma(pieces.len());
            let moved = carried * (1.0 + gamma(made));
            // each difference and sum rounded once more, outward
            let lo = pieces.iter().map(|p| p.lo).sum::<f64>() * (1.0 - rounding) - moved;
            let lo = lo - lo.abs() * gamma(1);
            let hi = pieces.iter().map(|p| p.hi).sum::<f64>() * (1.0 + rounding) + moved;
            let hi = hi + hi.abs() * gamma(1);
            if !(lo.is_finite() && hi.is_finite()) {
                return Ok(None);
            }
            if hi - lo <= width {
                return Ok(Some((lo, hi)));
            }
            let average = (hi - lo) / count;
            let mut next = Vec::with_capacity(pieces.len());
            for piece in pieces {
                if piece.hi - piece.lo >= 0.5 * average {
                    if piece.depth >= MAX_DEPTH {
                        return Ok(None);
                    }
                    let Some((a, b)) = piece.halves() else {
                        return Ok(None);
                    };
                    carried += a.moved + b.moved;
                    made += 2;
                    next.push(a);
                    next.push(b);
                } else {
                    next.push(piece);
                }
                if next.len() > MAX_PIECES {
                    return Ok(None);
                }
            }
            pieces = next;
        }
        Ok(None)
    }

    /// The homogeneous Bezier points `[w x, w y, w z, w]` of each non-empty span, and how
    /// many insertion rounds made them. Returns `None` for more spans than [`MAX_PIECES`].
    fn bezier_pieces(&self, range: Extent1d) -> Result<Option<(Beziers, usize)>, ProportionError> {
        if !self.knot_vector().is_clamped() {
            return Err(ProportionError::Unclamped);
        }
        let p = self.degree();
        let domain = self.domain();
        let whole = range == domain;
        let inside =
            domain.min() <= range.min() && range.max() <= domain.max() && range.min() < range.max();
        if !(whole || inside) {
            return Ok(None);
        }
        let mut curve = self.clone();
        let mut rounds = 0_usize;
        let mut interior: Vec<f64> = self
            .knots()
            .iter()
            .copied()
            .chain([range.min(), range.max()])
            .filter(|&u| domain.min() < u && u < domain.max())
            .collect();
        interior.sort_by(f64::total_cmp);
        interior.dedup();
        if interior.len() >= MAX_PIECES {
            return Ok(None);
        }
        // The knot span each piece covers, for a part of the domain.
        let breaks: Vec<f64> = core::iter::once(domain.min())
            .chain(interior.iter().copied())
            .chain(core::iter::once(domain.max()))
            .collect();
        for u in interior {
            let missing = p.saturating_sub(curve.knot_vector().multiplicity(u));
            if missing > 0 {
                curve = curve.insert_knot(u, missing)?;
                rounds += missing;
            }
        }
        let homogeneous: Vec<[f64; 4]> = match (curve.weighted_points(), curve.weights()) {
            (Some(wp), Some(w)) => wp
                .iter()
                .zip(w)
                .map(|(q, &w)| [q[0], q[1], q[2], w])
                .collect(),
            _ => curve
                .points()
                .iter()
                .map(|q| [q[0], q[1], q[2], 1.0])
                .collect(),
        };
        if p == 0 || homogeneous.len() < p + 1 {
            return Ok(None);
        }
        let pieces = (homogeneous.len() - 1) / p;
        if !whole && pieces + 1 != breaks.len() {
            return Ok(None);
        }
        let out = (0..pieces)
            .filter(|&k| {
                whole
                    || matches!(breaks.get(k..=k + 1), Some(&[a, b]) if range.min() <= a && b <= range.max())
            })
            .filter_map(|k| homogeneous.get(k * p..=k * p + p).map(<[_]>::to_vec))
            .collect();
        Ok(Some((out, rounds)))
    }
}

/// One Bezier piece of a length enclosure: its homogeneous points, their rounding, its
/// depth, and its length bounds. A polynomial piece is recentred on its first point, its
/// rounding carried as length in `moved`.
#[derive(Debug, Clone)]
struct Piece {
    h: Vec<[f64; 4]>,
    err: f64,
    depth: u32,
    polynomial: bool,
    lo: f64,
    hi: f64,
    moved: f64,
}

fn largest(h: &[[f64; 4]]) -> f64 {
    h.iter().flatten().fold(0.0_f64, |m, v| m.max(v.abs()))
}

fn largest_xyz(h: &[[f64; 4]]) -> f64 {
    h.iter()
        .flat_map(|c| [c[0], c[1], c[2]])
        .fold(0.0_f64, |m, v| m.max(v.abs()))
}

/// How far `legs + 1` points moved by `e` each per coordinate move the polygon's length.
fn moved_length(legs: usize, e: f64) -> f64 {
    #[allow(clippy::cast_precision_loss)] // a piece has a few points
    let legs_f = legs as f64;
    4.0 * legs_f * e * (1.0 + gamma(2))
}

/// The points less the first, exactly as their differences round, the rounding added.
fn recentred(mut h: Vec<[f64; 4]>, err: f64) -> (Vec<[f64; 4]>, f64) {
    let Some(&q) = h.first() else {
        return (h, err);
    };
    for c in &mut h {
        *c = [c[0] - q[0], c[1] - q[1], c[2] - q[2], 1.0];
    }
    let err = err + gamma(1) * largest_xyz(&h);
    (h, err)
}

impl Piece {
    fn new(h: Vec<[f64; 4]>, err: f64, depth: u32, polynomial: bool) -> Option<Self> {
        if polynomial {
            let (h, err) = recentred(h, err);
            let moved = moved_length(h.len().saturating_sub(1), err);
            let (lo, hi) = bounds(&h, 0.0, true)?;
            moved.is_finite().then_some(Self {
                h,
                err: 0.0,
                depth,
                polynomial,
                lo,
                hi,
                moved,
            })
        } else {
            let (lo, hi) = bounds(&h, err, false)?;
            Some(Self {
                h,
                err,
                depth,
                polynomial,
                lo,
                hi,
                moved: 0.0,
            })
        }
    }

    /// The two halves by de Casteljau at the middle.
    fn halves(&self) -> Option<(Self, Self)> {
        let n = self.h.len();
        let mut work = self.h.clone();
        let mut left = Vec::with_capacity(n);
        let mut right = vec![[0.0; 4]; n];
        for level in 0..n {
            left.push(*work.first()?);
            *right.get_mut(n - 1 - level)? = *work.last()?;
            // one level shorter each time
            work = legs(&work)
                .map(|(a, b)| {
                    [
                        0.5 * (a[0] + b[0]),
                        0.5 * (a[1] + b[1]),
                        0.5 * (a[2] + b[2]),
                        0.5 * (a[3] + b[3]),
                    ]
                })
                .collect();
        }
        let size = if self.polynomial {
            largest_xyz(&self.h)
        } else {
            largest(&self.h)
        };
        // a polynomial piece's own coefficients are exact for its halves (`err` 0)
        let err = self.err + gamma(2 * n + 2) * size;
        Some((
            Self::new(left, err, self.depth + 1, self.polynomial)?,
            Self::new(right, err, self.depth + 1, self.polynomial)?,
        ))
    }
}

/// The length bounds of one Bezier piece with homogeneous points `h`, each coordinate known
/// to `err`: the chord below, and the polygon (or the derivative bound, for a rational
/// piece) above. A polynomial piece's exact points also take the speed's bounds.
fn bounds(h: &[[f64; 4]], err: f64, polynomial: bool) -> Option<(f64, f64)> {
    if !err.is_finite() || !h.iter().flatten().all(|v| v.is_finite()) {
        return None;
    }
    let w_min = h.iter().map(|c| c[3]).fold(f64::INFINITY, f64::min);
    let w_max = h.iter().map(|c| c[3]).fold(f64::NEG_INFINITY, f64::max);
    if !polynomial && !above(w_min - err, 0.0) {
        return None;
    }
    let (points, widen): (Vec<Vec3>, f64) = if polynomial {
        // every weight exactly 1: the coefficients are the points, within `err`
        (h.iter().map(|c| Vec3::new(c[0], c[1], c[2])).collect(), err)
    } else {
        let points: Vec<Vec3> = h
            .iter()
            .map(|c| Vec3::new(c[0] / c[3], c[1] / c[3], c[2] / c[3]))
            .collect();
        let size = points
            .iter()
            .flat_map(|p| [p.x.abs(), p.y.abs(), p.z.abs()])
            .fold(0.0_f64, f64::max);
        let widen = err * (1.0 + size) / (w_min - err) + gamma(2) * size;
        (points, widen)
    };
    let slack = 4.0 * widen;
    let (&first, &last) = (points.first()?, points.last()?);
    // one distance: a difference, a square, a sum of three and a root, `gamma(5)`
    let chord = (last - first).length();
    let lo = (chord * (1.0 - gamma(5)) - slack).max(0.0);
    let n_legs = points.len().saturating_sub(1);
    #[allow(clippy::cast_precision_loss)] // a piece has a few points
    let legs_f = n_legs as f64;
    // `legs` distances, each `gamma(5)`, summed in order, `gamma(legs - 1)` more
    let polygon: f64 = legs(&points).map(|(a, b)| (b - a).length()).sum();
    let polygon_hi = (polygon * (1.0 + gamma(n_legs + 4)) + legs_f * slack) * (1.0 + gamma(2));
    let hi = if polynomial {
        polygon_hi
    } else {
        let mut bmin = Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
        let mut bmax = Vec3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
        for p in &points {
            bmin = Vec3::new(bmin.x.min(p.x), bmin.y.min(p.y), bmin.z.min(p.z));
            bmax = Vec3::new(bmax.x.max(p.x), bmax.y.max(p.y), bmax.z.max(p.z));
        }
        let diagonal = ((bmax - bmin).length() * (1.0 + gamma(5)) + slack) * (1.0 + gamma(1));
        let dw: f64 = legs(h).map(|(a, b)| (b[3] - a[3]).abs() + 2.0 * err).sum();
        // `dw`: each term two roundings, summed in order, `gamma(legs + 1)`; then the
        // bound's eight operations
        let low_w = w_min - err;
        let derivative = ((w_max + err) / low_w * polygon_hi + diagonal * dw / low_w)
            * (1.0 + gamma(n_legs + 9));
        // the polygon bound holds for positive weights too (rational de Casteljau cuts
        // corners of the Euclidean polygon); the derivative bound can be the smaller on a
        // long piece
        polygon_hi.min(derivative)
    };
    // a polynomial piece's coefficients are its exact points (`err` 0 for those): the
    // speed's bound is third order, and the tighter of the two is taken at each end
    let (lo, hi) = match speed_bounds(&points) {
        Some((s_lo, s_hi)) if polynomial && err == 0.0 => (lo.max(s_lo), hi.min(s_hi)),
        _ => (lo, hi),
    };
    (lo.is_finite() && hi.is_finite()).then_some((lo, hi))
}

/// The binomial coefficient `n` choose `k`, as a float.
fn binomial(n: usize, k: usize) -> f64 {
    if k > n {
        return 0.0;
    }
    let mut c = 1.0_f64;
    for i in 0..k.min(n - k) {
        #[allow(clippy::cast_precision_loss)] // small counts
        let (top, step) = ((n - i) as f64, (i + 1) as f64);
        c = c * top / step;
    }
    c
}

/// Third-order bounds of a polynomial Bezier piece's length from its speed: the speed
/// squared `q` is a Bernstein polynomial of degree `2 (n - 1)`; the length is enclosed by
/// the root of `q`'s mean less and plus its variance over eight times the extreme speed
/// cubed. Returns `None` above degree 7, or where `q` is not proved positive.
fn speed_bounds(points: &[Vec3]) -> Option<(f64, f64)> {
    let n = points.len().checked_sub(1)?;
    if n == 0 || n > SPEED_MAX_DEGREE {
        return None;
    }
    let a = n - 1;
    let m = 2 * a;
    #[allow(clippy::cast_precision_loss)] // a degree
    let (nf, mf) = (n as f64, m as f64);
    let d: Vec<Vec3> = legs(points).map(|(a, b)| (b - a) * nf).collect();
    let mut q = vec![0.0_f64; m + 1];
    let mut q_abs = vec![0.0_f64; m + 1];
    for (i, di) in d.iter().enumerate() {
        for (j, dj) in d.iter().enumerate() {
            let c = binomial(a, i) * binomial(a, j) / binomial(m, i + j);
            let abs = di.x.abs() * dj.x.abs() + di.y.abs() * dj.y.abs() + di.z.abs() * dj.z.abs();
            *q.get_mut(i + j)? += c * di.dot(*dj);
            *q_abs.get_mut(i + j)? += c * abs;
        }
    }
    let delta_q = 2.0 * gamma(n + 13) * q_abs.iter().fold(0.0_f64, |s, v| s.max(*v));
    let q_bar = q.iter().sum::<f64>() / (mf + 1.0);
    let q_big = q.iter().fold(0.0_f64, |s, v| s.max(v.abs()));
    let delta_bar = delta_q + gamma(m + 2) * q_big;
    let r: Vec<f64> = q.iter().map(|v| v - q_bar).collect();
    let r_big = r.iter().fold(0.0_f64, |s, v| s.max(v.abs()));
    let delta_r = delta_q + delta_bar + gamma(1) * r_big;
    let mut v = 0.0_f64;
    let denominator = 2.0 * mf + 1.0;
    for (k, rk) in r.iter().enumerate() {
        for (l, rl) in r.iter().enumerate() {
            let w = binomial(m, k) * binomial(m, l) / (binomial(2 * m, k + l) * denominator);
            v += w * rk * rl;
        }
    }
    let dv =
        (gamma((m + 1) * (m + 1) + 3) * r_big * r_big + 2.0 * r_big * delta_r + delta_r * delta_r)
            * (1.0 + gamma(4));
    let (v_lo, v_hi) = ((v - dv).max(0.0), v + dv);
    let shift = delta_q.max(delta_bar);
    let q_min = q.iter().fold(f64::INFINITY, |s, v| s.min(*v));
    let q_max = q.iter().fold(f64::NEG_INFINITY, |s, v| s.max(*v));
    let q_lo = q_min.min(q_bar) - shift;
    let q_hi = q_max.max(q_bar) + shift;
    let (bar_lo, bar_hi) = (q_bar - delta_bar, q_bar + delta_bar);
    if !(above(q_lo, 0.0) && bar_lo > 0.0) {
        return None;
    }
    let t_lo = q_lo * q_lo.sqrt() * (1.0 - gamma(3));
    let t_hi = q_hi * q_hi.sqrt() * (1.0 + gamma(3));
    let lo = bar_lo.sqrt() * (1.0 - gamma(1)) - v_hi / (8.0 * t_lo) * (1.0 + gamma(3));
    let lo = lo - lo.abs() * gamma(1);
    let hi = bar_hi.sqrt() * (1.0 + gamma(1)) - v_lo / (8.0 * t_hi) * (1.0 - gamma(3));
    let hi = hi + hi.abs() * gamma(1);
    (lo.is_finite() && hi.is_finite()).then_some((lo.max(0.0), hi))
}
