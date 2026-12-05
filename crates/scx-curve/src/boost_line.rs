// Written for solidcorex. Apache-2.0.
//! [`Boosts`] and [`BoostLine2`]: a hyperbola's exact spline in rational quadratic pieces, and
//! a line drawn through the spline's parameter map in a surface's uv.
//!
//! A hyperbola `centre + a cosh t x + b sinh t y` is no NURBS curve in its own parameter `t`
//! (the hyperbolic angle), but each piece `[a, b]` of it is one rational quadratic Bezier in a
//! parameter `s` over the same `[a, b]` ([`FormMap::Boost`](crate::nurbs_form::FormMap)): `s =
//! m + (h / tanh(h/2)) tanh((t - m)/2)`, `m` the piece's middle and `h` its half width, the
//! hyperbolic twin of a circle's quarter arc (`tan` to `tanh`). [`Boosts`] is a run of such
//! pieces over `[t0, t1]`, `n` of equal width, the last ending at `t1` exactly: the pin's
//! `topology::swept::hyperbola_spline` (pieces of at most one unit of `t`), its knots at the
//! pieces' ends. Its map takes `t` to the spline's parameter, piece by piece; at every break
//! the two are equal, and the map is `C^1` there with a jump in its second derivative, as the
//! quarter arcs' map is ([`Arcs`](crate::arcs::Arcs)).
//!
//! A surface of revolution of that spline has `v` the spline's parameter, so its seam (a
//! copy of the hyperbola, `t` its own angle) is not a straight line in uv. [`BoostLine2`] is
//! that curve, exactly: one coordinate is the map of `start + s t` (`s = ±1`), the other
//! `other + rate t`. The pcurve and the edge share a parameter, as STEP expects of a pcurve,
//! and as [`AngleLine2`](crate::AngleLine2) does for a circle on the quarter arcs.
//!
//! The pin has no such kind: its hyperbola seam on the revolved spline is fitted (an SMLib
//! pcurve approximation). The end pieces' formulas run on past `[t0, t1]` (the spline's end
//! pieces do too), so the line is defined for every `t`.

use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::jet::CurveJet2;
use scx_num::trig::Trig;
use scx_num::vector2d::{Point2, Vec2};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

use crate::angle_line::AngleAxis;
use crate::error::{CurveError, Degenerate, Part, Unsupported};
use crate::invert::{Closest, Foot};
use crate::{Curve, Hyperbola};

/// Past this many pieces an interval's enclosure is the whole line (as the arcs' map caps
/// its arcs).
const MAX_JOINED: usize = 64;

/// A hyperbola's parameter range `[t0, t1]` cut into `pieces` rational quadratic pieces of
/// equal width, the last ending at `t1`; see the [module](self) docs.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Boosts {
    t0: f64,
    t1: f64,
    pieces: u32,
}

impl Boosts {
    /// `pieces` pieces over `[t0, t1]`.
    ///
    /// # Errors
    ///
    /// [`CurveError::NotFinite`] ([`Part::Origin`]) for an end that is not finite;
    /// [`Degenerate::Extent`] for `t0 >= t1` or no pieces.
    pub fn new(t0: f64, t1: f64, pieces: u32) -> crate::Result<Self> {
        if !(t0.is_finite() && t1.is_finite()) {
            return Err(CurveError::NotFinite(Part::Origin));
        }
        if t0 >= t1 || pieces == 0 {
            return Err(CurveError::Degenerate(Degenerate::Extent { at: t0 }));
        }
        Ok(Self { t0, t1, pieces })
    }

    /// The fewest pieces of width at most `step` over `range` (the pin's `hyperbola_spline`
    /// count, `ceil(width / step)`, at least one); `None` past `most` pieces or for a `step`
    /// that is not finite and positive.
    #[must_use]
    pub fn covering(range: Extent1d, step: f64, most: u32) -> Option<Self> {
        if !(step.is_finite() && step > 0.0) {
            return None;
        }
        let n = ((range.max() - range.min()) / step).ceil();
        if !(n.is_finite() && n <= f64::from(most)) {
            return None;
        }
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // 0 <= n <= most
        let n = (n as u32).max(1);
        Self::new(range.min(), range.max(), n).ok()
    }

    /// The pieces whose spline `n` is ([`Boosts::spline`]): a degree-2 curve whose knots are
    /// these pieces' breaks, each doubled inside; `None` for any other knot vector. The
    /// control data is not read: a caller checks the curve's points.
    #[must_use]
    pub fn of_spline(n: &NurbsCurve<3>) -> Option<Self> {
        if n.degree() != 2 {
            return None;
        }
        let breaks: Vec<f64> = n.knot_vector().breakpoints().map(|(k, _)| k).collect();
        let (&t0, &t1) = (breaks.first()?, breaks.last()?);
        let pieces = u32::try_from(breaks.len().checked_sub(1)?).ok()?;
        let b = Self::new(t0, t1, pieces).ok()?;
        let doubled = n
            .knot_vector()
            .breakpoints()
            .enumerate()
            .all(|(k, (_, m))| {
                m == if k == 0 || k == breaks.len() - 1 {
                    3
                } else {
                    2
                }
            });
        let same = breaks.iter().enumerate().all(|(k, &x)| x == b.at(k));
        (doubled && same).then_some(b)
    }

    /// The range's start.
    #[must_use]
    pub const fn start(&self) -> f64 {
        self.t0
    }

    /// The range's end.
    #[must_use]
    pub const fn end(&self) -> f64 {
        self.t1
    }

    /// How many pieces.
    #[must_use]
    pub const fn pieces(&self) -> u32 {
        self.pieces
    }

    /// The `k`th break, `0 <= k <= pieces`: `t0 + k w` (`w` the width), and `t1` at the
    /// last.
    #[must_use]
    pub fn at(&self, k: usize) -> f64 {
        let n = self.pieces as usize;
        if k >= n {
            self.t1
        } else {
            self.t0 + self.width() * k as f64
        }
    }

    fn width(&self) -> f64 {
        (self.t1 - self.t0) / f64::from(self.pieces)
    }

    /// The piece holding `t`, from `side` at a break; the end pieces hold everything past
    /// the range.
    #[must_use]
    pub fn piece(&self, t: f64, side: Approach) -> usize {
        let last = self.pieces as usize - 1;
        let guess = ((t - self.t0) / self.width()).floor();
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // clamped first
        let mut k = if guess.is_nan() || guess < 0.0 {
            0
        } else {
            (guess as usize).min(last)
        };
        // The guess's rounding, settled against the breaks themselves.
        while k > 0 && (t < self.at(k) || (t == self.at(k) && side == Approach::Below)) {
            k -= 1;
        }
        while k < last && (t > self.at(k + 1) || (t == self.at(k + 1) && side == Approach::Above)) {
            k += 1;
        }
        k
    }

    /// The middle of piece `k` and the rate `tanh(h/2) / h` its map divides by (`h` its half
    /// width).
    fn middle_rate(&self, k: usize) -> (f64, f64) {
        let (a, b) = (self.at(k), self.at(k + 1));
        let h = 0.5 * (b - a);
        (0.5 * (a + b), fmath::tanh(0.5 * h) / h)
    }

    /// The spline's parameter at the hyperbola's `t`, on the piece above `t` at a break.
    #[must_use]
    pub fn parameter(&self, t: f64) -> f64 {
        self.parameter_jet::<f64, 0>(t, Approach::Above).0
    }

    /// The hyperbola's `t` at the spline's parameter `s` (the map's inverse, piece by
    /// piece); `None` past the end pieces' reach (the map is bounded there).
    #[must_use]
    pub fn angle(&self, s: f64) -> Option<f64> {
        // The map is the identity at the breaks, so `s`'s piece is `t`'s.
        let k = self.piece(s, Approach::Above);
        let (m, rate) = self.middle_rate(k);
        let tau = (s - m) * rate;
        if tau.abs().partial_cmp(&1.0) != Some(core::cmp::Ordering::Less) {
            return None;
        }
        Some(m + fmath::ln((1.0 + tau) / (1.0 - tau)))
    }

    /// The spline's parameter at `t` and its first `D` derivatives in `t`, in the scalar
    /// `T`, from `side` at a break; an interval meeting several pieces joins each piece's
    /// formula over its part (the whole line past [`MAX_JOINED`] pieces).
    #[must_use]
    pub fn parameter_jet<T: Trig, const D: usize>(&self, t: T, side: Approach) -> (T, [T; D]) {
        let (lo, hi) = t.ends();
        let (first, last) = if lo == hi {
            let k = self.piece(lo, side);
            (k, k)
        } else {
            let first = self.piece(lo, Approach::Above);
            (first, self.piece(hi, Approach::Below).max(first))
        };
        if last - first > MAX_JOINED {
            return (T::undefined(), [T::undefined(); D]);
        }
        let end = self.pieces as usize - 1;
        let mut out: Option<(T, [T; D])> = None;
        for k in first..=last {
            let x = if first == last {
                t
            } else {
                let lo = if k == 0 {
                    f64::NEG_INFINITY
                } else {
                    self.at(k)
                };
                let hi = if k == end {
                    f64::INFINITY
                } else {
                    self.at(k + 1)
                };
                t.clip(lo, hi)
            };
            let one = self.on_piece::<T, D>(x, k);
            out = Some(match out {
                None => one,
                Some((v, d)) => {
                    let mut joined = d;
                    for (j, x) in joined.iter_mut().zip(one.1) {
                        *j = j.join(x);
                    }
                    (v.join(one.0), joined)
                }
            });
        }
        out.unwrap_or_else(|| (T::undefined(), [T::undefined(); D]))
    }

    /// Piece `k`'s formula at `t`: `m + tau / rate`, `tau = tanh(x / 2) = sinh x / (1 +
    /// cosh x)` for `x = t - m` (the denominator at least 2), with `tau' = (1 - tau^2) / 2`
    /// and, for `n >= 1`, `tau^(n+1) = -(1/2) sum_j C(n, j) tau^(j) tau^(n-j)`.
    fn on_piece<T: Trig, const D: usize>(&self, t: T, k: usize) -> (T, [T; D]) {
        let l = T::lift;
        let (m, rate) = self.middle_rate(k);
        let (sh, ch) = (t - l(m)).sinh_cosh();
        let one = l(1.0);
        let tau = sh / (one + ch);
        let r = l(rate);
        let value = l(m) + tau / r;
        let mut d = [l(0.0); D];
        for n in 0..D {
            let next = if n == 0 {
                (one - tau * tau) * l(0.5)
            } else {
                let nth = |j: usize| match j.checked_sub(1) {
                    None => tau,
                    Some(i) => d.get(i).copied().unwrap_or_else(|| l(0.0)),
                };
                let mut sum = l(0.0);
                let mut binom = 1.0;
                for j in 0..=n {
                    sum = sum + l(binom) * nth(j) * nth(n - j);
                    binom = binom * (n - j) as f64 / (j + 1) as f64;
                }
                sum * l(-0.5)
            };
            if let Some(slot) = d.get_mut(n) {
                *slot = next;
            }
        }
        for x in &mut d {
            *x = *x / r;
        }
        (value, d)
    }

    /// The hyperbola's exact spline over these pieces: each piece its own form
    /// ([`Curve::nurbs_form`], one rational quadratic Bezier), joined at the breaks with the
    /// knots doubled there (the pin's `hyperbola_spline`).
    ///
    /// # Errors
    ///
    /// As [`Curve::nurbs_form`] for a piece, and a NURBS cause from building the spline.
    pub fn spline(&self, h: &Hyperbola) -> crate::Result<NurbsCurve<3>> {
        let n = self.pieces as usize;
        let mut knots = vec![self.t0; 3];
        let (mut points, mut weights) =
            (Vec::with_capacity(2 * n + 1), Vec::with_capacity(2 * n + 1));
        let curve = Curve::Hyperbola(*h);
        for k in 0..n {
            let (a, b) = (self.at(k), self.at(k + 1));
            let piece =
                Extent1d::new(a, b).ok_or(CurveError::Degenerate(Degenerate::Extent { at: a }))?;
            let form = curve.nurbs_form(piece)?.curve;
            let (&[p0, p1, p2], Some(&[w0, w1, w2])) = (form.points(), form.weights()) else {
                return Err(CurveError::Degenerate(Degenerate::Extent { at: a }));
            };
            if k == 0 {
                points.push(p0);
                weights.push(w0);
            }
            points.extend([p1, p2]);
            weights.extend([w1, w2]);
            knots.extend(if k + 1 == n { vec![b; 3] } else { vec![b; 2] });
        }
        Ok(NurbsCurve::new(
            KnotVector::new(2, knots)?,
            points,
            Some(weights),
        )?)
    }
}

/// A line through a hyperbola spline's parameter map: one coordinate the [`Boosts`] map of
/// `start + s t`, the other `other + rate t`; see the [module](self) docs.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BoostLine2 {
    boosts: Boosts,
    axis: AngleAxis,
    sense: Sense,
    start: f64,
    other: f64,
    rate: f64,
}

impl BoostLine2 {
    /// The line whose `axis` coordinate is `boosts.parameter(start + s t)`, `s` `+1` for
    /// [`Sense::Forward`] and `-1` reversed, and whose other coordinate is `other + rate t`.
    ///
    /// # Errors
    ///
    /// [`CurveError::NotFinite`] when `start` or `other` ([`Part::Origin`]) or `rate`
    /// ([`Part::Direction`]) is not finite.
    pub fn new(
        boosts: Boosts,
        axis: AngleAxis,
        start: f64,
        sense: Sense,
        other: f64,
        rate: f64,
    ) -> crate::Result<Self> {
        if !start.is_finite() || !other.is_finite() {
            return Err(CurveError::NotFinite(Part::Origin));
        }
        if !rate.is_finite() {
            return Err(CurveError::NotFinite(Part::Direction));
        }
        Ok(Self {
            boosts,
            axis,
            sense,
            start,
            other,
            rate,
        })
    }

    /// The pieces.
    #[must_use]
    pub const fn boosts(&self) -> Boosts {
        self.boosts
    }

    /// Which coordinate is the map's.
    #[must_use]
    pub const fn axis(&self) -> AngleAxis {
        self.axis
    }

    /// The hyperbola's parameter at `t = 0`.
    #[must_use]
    pub const fn start(&self) -> f64 {
        self.start
    }

    /// Whether the hyperbola's parameter grows with `t` ([`Sense::Forward`]) or falls.
    #[must_use]
    pub const fn sense(&self) -> Sense {
        self.sense
    }

    /// The other coordinate at `t = 0`.
    #[must_use]
    pub const fn other(&self) -> f64 {
        self.other
    }

    /// The other coordinate's rate in `t`.
    #[must_use]
    pub const fn rate(&self) -> f64 {
        self.rate
    }

    /// The hyperbola's parameter at `t`.
    #[must_use]
    pub fn angle(&self, t: f64) -> f64 {
        self.start + self.sense.sign() * t
    }

    /// Every `t`: the end pieces run on.
    #[must_use]
    pub const fn domain(&self) -> ParamDomain {
        ParamDomain::Unbounded
    }

    /// The point at `t`, on the piece above at a break.
    #[must_use]
    pub fn point(&self, t: f64) -> Point2 {
        self.jet_over::<f64, 0>(t, Approach::Above).point
    }

    /// The point and the first `D` derivatives at `t`, from `side` at a break.
    #[must_use]
    pub fn jet<const D: usize>(&self, t: f64, side: Approach) -> CurveJet2<D> {
        self.jet_over(t, side)
    }

    /// The point at `t` in the scalar `T`.
    #[must_use]
    pub fn point_over<T: Trig>(&self, t: T) -> Point2<T> {
        self.jet_over::<T, 0>(t, Approach::Above).point
    }

    /// [`Self::point`] at each of `ts`, into `out`, zipped.
    pub(crate) fn fill(&self, ts: &[f64], out: &mut [Point2]) {
        for (p, &t) in out.iter_mut().zip(ts) {
            *p = self.point(t);
        }
    }

    /// The point and the first `D` derivatives at `t` in the scalar `T`, from `side` at a
    /// break: the map's derivatives times `s^n` (the chain rule through `start + s t`), the
    /// other coordinate's `rate` and then zero.
    #[must_use]
    pub fn jet_over<T: Trig, const D: usize>(&self, t: T, side: Approach) -> CurveJet2<D, T> {
        let l = T::lift;
        let s = self.sense.sign();
        let tau = l(self.start) + l(s) * t;
        // The parameter falls as `t` grows when reversed, so `t`'s side is its other one.
        let tau_side = match (self.sense, side) {
            (Sense::Forward, side) => side,
            (_, Approach::Above) => Approach::Below,
            (_, Approach::Below) => Approach::Above,
        };
        let (a, mut da) = self.boosts.parameter_jet::<T, D>(tau, tau_side);
        let mut sign = 1.0;
        for x in &mut da {
            sign *= s;
            *x = *x * l(sign);
        }
        let b = l(self.other) + l(self.rate) * t;
        let mut d = [Vec2::new(l(0.0), l(0.0)); D];
        for (n, (out, &da)) in d.iter_mut().zip(da.iter()).enumerate() {
            let db = l(if n == 0 { self.rate } else { 0.0 });
            *out = match self.axis {
                AngleAxis::U => Vec2::new(da, db),
                AngleAxis::V => Vec2::new(db, da),
            };
        }
        let point = match self.axis {
            AngleAxis::U => Point2::new(a, b),
            AngleAxis::V => Point2::new(b, a),
        };
        CurveJet2 { point, d }
    }

    /// The same line run the other way, `C'(t) = C(-t)`: the sense and the rate reversed,
    /// exactly.
    #[must_use]
    pub fn reversed(&self) -> Self {
        Self {
            sense: self.sense.reversed(),
            rate: -self.rate,
            ..*self
        }
    }

    /// The same line on `t' = t + by`: the start and the other coordinate moved, exactly
    /// up to their rounding.
    #[must_use]
    pub fn shifted(&self, by: f64) -> Self {
        Self {
            start: self.start - self.sense.sign() * by,
            other: self.other - self.rate * by,
            ..*self
        }
    }

    /// The nearest point to `p`, for a line of no rate (a seam at a fixed other
    /// coordinate): the map's coordinate is monotone in `t`, so the foot is where it equals
    /// `p`'s, in closed form through the map's inverse ([`Boosts::angle`]).
    ///
    /// # Errors
    ///
    /// [`Unsupported::BoostLineInversion`] for a line with a rate, or a `p` past the end
    /// pieces' reach (no nearest point: the distance falls towards a limit there).
    pub fn closest(&self, p: Point2) -> crate::Result<Closest<f64, Point2>> {
        let unsupported = CurveError::Unsupported(Unsupported::BoostLineInversion);
        if self.rate != 0.0 {
            return Err(unsupported);
        }
        let w = match self.axis {
            AngleAxis::U => p.x,
            AngleAxis::V => p.y,
        };
        let tau = self.boosts.angle(w).ok_or(unsupported)?;
        let at = (tau - self.start) * self.sense.sign();
        let point = self.point(at);
        Ok(Closest::One(Foot {
            at,
            point,
            distance: (p - point).length(),
        }))
    }
}

#[cfg(test)]
#[path = "boost_line_tests.rs"]
mod tests;
