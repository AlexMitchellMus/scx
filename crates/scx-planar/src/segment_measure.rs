// Written for solidcorex. Apache-2.0.
//! A segment's box, its parts and its length (research 95 B15, B17, B22): what SolidCraft's
//! `Seg2Geom::bounds`, sheet metal's `Seg::split_at` and `Seg::length` give, read on the checked
//! [`Segment`].
//!
//! | pin | scx | difference |
//! |---|---|---|
//! | `Seg2Geom::bounds` (a curve's 1e-3 polyline) | [`Segment::bounds`] | a box proved to hold the curve: a conic's own extremes, a curve's control points |
//! | `Seg::split_at(t)` (sheet metal) | [`Segment::split_at`], [`Segment::part`] | same kind; a circle's part is an arc |
//! | `Seg2Geom::length` (16 x 5 Gauss-Legendre), `Seg::length(tol) -> Measure` | [`Segment::length`] | an enclosure, not a bare number |

use core::f64::consts::{FRAC_PI_2, TAU};

use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::{Extent2d, Hull2d};
use scx_num::vector2d::{Point2, UnitVec2, Vec2};

use crate::Segment;
use crate::ellipse_arc::EllipseArc2;

/// The most pieces [`Segment::length`] halves a curve into (sheet metal's `MAX_LENGTH_PIECES`).
const MAX_LENGTH_PIECES: usize = 1 << 12;

impl Segment {
    /// A box that holds it, ends included: a line's ends; an arc's, a circle's or an
    /// ellipse arc's ends and the extremes its turn passes ([`EllipseArc2::bounding_box`],
    /// widened outward); a cubic's, a hyperbola's and a Bezier's control points (each lies in
    /// its control polygon's convex hull; a hyperbola's weights are positive). `None` where a
    /// number is not finite. The pin's `Seg2Geom::bounds` boxes a 1e-3 polyline of a curve,
    /// which can cut a bulge short; this one is never smaller than the curve.
    #[must_use]
    pub fn bounds(&self) -> Option<Extent2d> {
        let mut hull = Hull2d::EMPTY;
        let mut add = |p: Point2| {
            hull.add(p);
            p.is_finite()
        };
        let finite = add(self.start()) & add(self.end());
        let rest = match *self {
            Self::Line { .. } => true,
            Self::Arc { .. } | Self::Circle { .. } | Self::Ellipse { .. } => {
                let (centre, major, ratio, phi0, sweep) = self.conic_turn()?;
                let (from, turn) = if sweep < 0.0 {
                    (phi0 + sweep, -sweep)
                } else {
                    (phi0, sweep)
                };
                let arc =
                    EllipseArc2::from_sweep(centre, major, ratio, from, turn.min(TAU)).ok()?;
                hull.add_extent(arc.bounding_box()?);
                true
            }
            Self::Cubic { c1, c2, .. } => add(c1) & add(c2),
            Self::Hyperbola { apex, .. } => add(apex),
            Self::Bezier(b) => b.controls().iter().fold(true, |ok, &p| ok & add(p)),
        };
        if finite && rest { hull.finish() } else { None }
    }

    /// It cut at `s`, strictly inside `(0, 1)`, into the piece before and the piece after,
    /// meeting at the one point [`Segment::point_at`] gives for `s`; each piece is of its
    /// kind (a circle's are arcs). `None` for an `s` outside, or where a piece cannot be made
    /// (a number not finite). Sheet metal's `Seg::split_at`.
    #[must_use]
    pub fn split_at(&self, s: f64) -> Option<(Self, Self)> {
        if !(s > 0.0 && s < 1.0) {
            return None;
        }
        Some((self.part(0.0, s)?, self.part(s, 1.0)?))
    }

    /// The piece over `[s0, s1]` of [`Segment::point_at`]'s parameter, `0 <= s0 < s1 <= 1`,
    /// of the same kind (a circle's proper part is an arc), its ends the points `point_at`
    /// gives (the given ends at 0 and 1): a line's sub-line; an arc's or an ellipse arc's
    /// sub-arc on the same carrier; a cubic's and a Bezier's de Casteljau sub-curve; a
    /// hyperbola's from its homogeneous controls, put back in standard form (end weights 1,
    /// middle weight `w1 / sqrt(w0 w2)`). The whole range is the segment itself. `None` for a
    /// range outside or empty, or a conic piece so short its ends round to one point.
    /// SolidCraft's `Seg2Geom::part` and `split_at` (which clamp a cut to 1e-9 from an end).
    #[must_use]
    pub fn part(&self, s0: f64, s1: f64) -> Option<Self> {
        if !(0.0 <= s0 && s0 < s1 && s1 <= 1.0) {
            return None;
        }
        if s0 == 0.0 && s1 == 1.0 {
            return Some(*self);
        }
        let at = |s: f64| {
            if s == 0.0 {
                self.start()
            } else if s == 1.0 {
                self.end()
            } else {
                self.point_at(s)
            }
        };
        let (a, b) = (at(s0), at(s1));
        if !(a.is_finite() && b.is_finite()) {
            return None;
        }
        let piece = match *self {
            Self::Line { .. } => Self::line(a, b),
            Self::Arc { centre, sense, .. } | Self::Circle { centre, sense, .. } => {
                Self::arc(centre, a, b, sense)
            }
            Self::Ellipse {
                centre,
                major,
                ratio,
                sense,
                ..
            } => Self::ellipse(centre, major, ratio, [a, b], sense),
            Self::Cubic { start, c1, c2, end } => {
                match scx_profile::sub_bezier(&[start, c1, c2, end], s0, s1)[..] {
                    [_, q1, q2, _] => Self::cubic(a, q1, q2, b),
                    _ => return None,
                }
            }
            Self::Hyperbola {
                start,
                apex,
                end,
                weight,
            } => {
                let hom = |p: Point2, w: f64| [p.x * w, p.y * w, w];
                let rows = [hom(start, 1.0), hom(apex, weight), hom(end, 1.0)];
                let sub = scx_profile::casteljau_part(&rows, s0, s1, |p, q, t| {
                    [
                        p[0] + t * (q[0] - p[0]),
                        p[1] + t * (q[1] - p[1]),
                        p[2] + t * (q[2] - p[2]),
                    ]
                });
                let [h0, h1, h2] = <[[f64; 3]; 3]>::try_from(sub).ok()?;
                let apex = Point2::new(h1[0] / h1[2], h1[1] / h1[2]);
                Self::hyperbola(a, apex, b, h1[2] / (h0[2] * h2[2]).sqrt())?
            }
            Self::Bezier(bz) => {
                let mut q = scx_profile::sub_bezier(bz.controls(), s0, s1);
                if let Some(f) = q.first_mut() {
                    *f = a;
                }
                if let Some(l) = q.last_mut() {
                    *l = b;
                }
                Self::bezier(&q)?
            }
        };
        // A conic piece is read back from its ends: one so short that they round together
        // (or past each other) would read as a whole turn. Its turn must be the share of the
        // segment's it stands for (the pin clamps a cut to `MIN_SPLIT` from an end instead,
        // whose ends can still round together).
        if let (Some(whole), Some(got)) = (self.conic_turn(), piece.conic_turn()) {
            let want = whole.4 * (s1 - s0);
            let close = (got.4 - want).abs() < core::f64::consts::PI;
            if !close {
                return None;
            }
        }
        Some(piece)
    }

    /// An enclosure of its length, as narrow as `tol` where the work allows: a line's, an
    /// arc's and a circle's in closed form (rounding and the arc's two radii included); a
    /// cubic's, a hyperbola's and a Bezier's between the sums of its pieces' chords and of
    /// their control polygons (a convex hull holds each piece, so its length lies between),
    /// an ellipse arc's the same over its quarter-turn pieces read as rational quadratics;
    /// the pieces halved evenly until the sums meet within `tol` or there are
    /// `MAX_LENGTH_PIECES` of them. `None` where a number is not finite. Sheet metal's
    /// `Seg::length` (the same bounds); the pin's `Seg2Geom::length` gives a Gauss-Legendre
    /// number with no bound.
    #[must_use]
    pub fn length(&self, tol: f64) -> Option<Extent1d> {
        let around = |l: f64, within: f64| Extent1d::new(l - within, l + within);
        match *self {
            Self::Line { start, end } => {
                let l = start.distance(end);
                around(l, gamma(4) * l)
            }
            Self::Arc {
                centre, start, end, ..
            } => {
                let (_, _, _, _, sweep) = self.conic_turn()?;
                let (ru, rv) = (start.distance(centre), end.distance(centre));
                let l = 0.5 * (ru + rv) * sweep.abs();
                around(l, gamma(16) * l + 0.5 * (ru - rv).abs() * sweep.abs())
            }
            Self::Circle { radius, .. } => {
                let l = TAU * radius;
                around(l, gamma(8) * l)
            }
            Self::Ellipse { .. } => {
                let (_, _, _, _, sweep) = self.conic_turn()?;
                // quarter turns or less, so each piece's control triangle is proper
                let n = (sweep.abs() / FRAC_PI_2).ceil().max(1.0);
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                let k = n as usize;
                let mut pieces = Vec::with_capacity(k);
                for i in 0..k {
                    #[allow(clippy::cast_precision_loss, reason = "k is at most 5")]
                    let (s0, s1) = (i as f64 / n, (i + 1) as f64 / n);
                    pieces.push(self.part(s0, s1.min(1.0))?);
                }
                length_by_halving(pieces, tol, 2)
            }
            Self::Cubic { .. } => length_by_halving(vec![*self], tol, 3),
            Self::Hyperbola { .. } => length_by_halving(vec![*self], tol, 2),
            Self::Bezier(b) => length_by_halving(vec![*self], tol, b.degree()),
        }
    }

    /// An arc's, a circle's or an ellipse arc's carrier and turn: centre, major semi-axis,
    /// minor over major (at most 1), the angle at its start and its signed sweep, by the
    /// parameter `c + M cos phi + ratio M_perp sin phi`. `None` for any other kind, or an
    /// ellipse whose axes do not make one.
    fn conic_turn(&self) -> Option<(Point2, Vec2, f64, f64, f64)> {
        match *self {
            Self::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let r = start.distance(centre).max(end.distance(centre));
                let p0 = scx_num::fmath::atan2(start.y - centre.y, start.x - centre.x);
                let p1 = scx_num::fmath::atan2(end.y - centre.y, end.x - centre.x);
                Some((
                    centre,
                    Vec2::new(r, 0.0),
                    1.0,
                    p0,
                    crate::general::sweep(p0, p1, sense),
                ))
            }
            Self::Circle {
                centre,
                radius,
                seam,
                sense,
            } => {
                let r = radius.max(self.start().distance(centre));
                let from = if seam == UnitVec2::X {
                    0.0
                } else {
                    scx_num::fmath::atan2(seam.y, seam.x)
                };
                Some((centre, Vec2::new(r, 0.0), 1.0, from, sense.sign() * TAU))
            }
            Self::Ellipse {
                centre,
                major,
                ratio,
                ..
            } => {
                let (p0, sweep) = self.ellipse_angles()?;
                if ratio <= 1.0 {
                    Some((centre, major, ratio, p0, sweep))
                } else {
                    // the longer axis is the minor one: M' = ratio M_perp at phi - pi / 2
                    Some((
                        centre,
                        major.perp() * ratio,
                        1.0 / ratio,
                        p0 - FRAC_PI_2,
                        sweep,
                    ))
                }
            }
            _ => None,
        }
    }

    /// Its chord and its control polygon's length, for [`Segment::length`]'s halving: an
    /// ellipse piece of a quarter turn or less by its rational quadratic's control triangle.
    fn chord_and_polygon(&self) -> Option<(f64, f64)> {
        let chord = self.start().distance(self.end());
        let polygon = |q: &[Point2]| -> f64 {
            q.iter()
                .zip(q.iter().skip(1))
                .map(|(a, b)| a.distance(*b))
                .sum()
        };
        let poly = match *self {
            Self::Cubic { start, c1, c2, end } => polygon(&[start, c1, c2, end]),
            Self::Hyperbola {
                start, apex, end, ..
            } => polygon(&[start, apex, end]),
            Self::Bezier(b) => polygon(b.controls()),
            Self::Ellipse { .. } => {
                let (c, major, ratio, p0, sweep) = self.conic_turn()?;
                let h = 0.5 * sweep;
                let (sm, cm) = scx_num::fmath::sin_cos(p0 + h);
                let k = 1.0 / scx_num::fmath::sin_cos(h).1;
                let apex = c + major * (cm * k) + major.perp() * (ratio * sm * k);
                polygon(&[self.start(), apex, self.end()])
            }
            _ => chord,
        };
        Some((chord, poly))
    }
}

/// The length enclosure of `pieces` (each a curve of degree `degree`), halving each until
/// the sums of chords and control polygons meet within `tol`.
fn length_by_halving(mut pieces: Vec<Segment>, tol: f64, degree: usize) -> Option<Extent1d> {
    let far = pieces
        .iter()
        .filter_map(Segment::bounds)
        .map(|b| {
            b.min()
                .to_vec()
                .max_dimension()
                .max(b.max().to_vec().max_dimension())
        })
        .fold(0.0_f64, f64::max);
    let mut depth = 0usize;
    loop {
        let (mut lo, mut hi) = (0.0, 0.0);
        for p in &pieces {
            let (a, b) = p.chord_and_polygon()?;
            lo += a;
            hi += b;
        }
        // Every level of halving rounds each control point within a few units of the
        // furthest coordinate; every edge of every piece's polygon moves by twice that
        // (sheet metal's bound).
        let level = gamma(4 * (depth + 1) * (degree + 2));
        #[allow(clippy::cast_precision_loss, reason = "counts below 2^13")]
        let rounding =
            gamma(2 * degree + 8) * hi + pieces.len() as f64 * 2.0 * degree as f64 * level * far;
        if !(hi - lo).is_finite() {
            return None;
        }
        if hi - lo <= tol || pieces.len() >= MAX_LENGTH_PIECES {
            return Extent1d::new((lo - rounding).max(0.0), hi + rounding);
        }
        let mut next = Vec::with_capacity(2 * pieces.len());
        for p in &pieces {
            match p.split_at(0.5) {
                Some((a, b)) => {
                    next.push(a);
                    next.push(b);
                }
                None => next.push(*p),
            }
        }
        pieces = next;
        depth += 1;
    }
}
