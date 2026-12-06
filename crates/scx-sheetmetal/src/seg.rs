// Written for solidcorex. Apache-2.0.
//! The 2-D segments a panel's outline, a rip's edge and a flat pattern are drawn with, and their
//! measures (research 78 Q10).
//!
//! A [`Seg`] runs from its `start` to its `end` as its parameter `t` runs from 0 to 1. Its ends
//! are data, never computed: [`Seg::point_at`] gives them back exactly at 0 and 1, so loops whose
//! joints are exact stay exact through every map that maps points (research 72 §14.6).
//!
//! | pin (`prism/profile.rs` `Seg2`, `develop/seg.rs`) | here |
//! |---|---|
//! | `Arc { center, radius, start, sweep }`, angles as data | [`Seg::Arc`] with its ends as data and a [`Sense`], as `scx-planar`'s arc |
//! | `Bezier { n, p: [Vec2; 10] }`, a degree and a fixed array | [`Seg::Bezier`] with a `Vec` of its points, degree 1 to [`MAX_BEZIER_DEGREE`] |
//! | `area_term() -> Option<(f64, f64)>` | [`Seg::area_term`] returns a [`Measure`] |
//! | `length()` by five-point Gauss-Legendre, no bound | [`Seg::length`] encloses the length within a stated distance |
//! | `start_tangent` falling back to the X axis | not ported: a caller asks [`Seg::derivative`] |
//! | `split_at` with a margin past the ends | [`Seg::split_at`] inside the segment only |
//! | `closest_param` by sampling and Newton | not ported (SH4) |

use core::f64::consts::{PI, TAU};

use scx_num::certified::gamma;
use scx_num::extent2d::{Extent2d, Hull2d};
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::motion2::Rigid2;
use scx_num::vector2d::{Point2, Vec2};

/// The highest degree of a [`Seg::Bezier`]: the pin's.
pub const MAX_BEZIER_DEGREE: usize = 9;

/// How far an arc's end may lie from the circle its start is on, as a fraction of the radius.
pub const ARC_RADIUS_TOL: f64 = 1e-9;

/// Most pieces [`Seg::length`] cuts a curve into to enclose its length.
const MAX_LENGTH_PIECES: usize = 1 << 12;

/// A 2-D segment, from `start` to `end` as its parameter runs from 0 to 1. Checked by
/// [`Seg::check`]; [`Outline::new`](crate::Outline::new) and [`Sheet::new`](crate::Sheet::new)
/// check every one they are given.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum Seg {
    /// The straight segment.
    Line {
        /// First end.
        start: Point2,
        /// Second end.
        end: Point2,
    },
    /// The circular arc about `centre` from `start` to `end`: counter-clockwise for
    /// [`Sense::Forward`], clockwise for [`Sense::Reversed`], less than a whole turn. Its angle
    /// runs evenly with its parameter. The ends lie on one circle within [`ARC_RADIUS_TOL`].
    Arc {
        /// The circle's centre.
        centre: Point2,
        /// First end.
        start: Point2,
        /// Second end.
        end: Point2,
        /// The sense of travel about the centre.
        sense: Sense,
    },
    /// The rational quadratic from `start` to `end` with `apex` between them of `weight` (the
    /// ends of weight 1): an ellipse's arc below weight 1, a parabola's at 1, a hyperbola's
    /// above.
    Conic {
        /// First end.
        start: Point2,
        /// The middle control point.
        apex: Point2,
        /// Second end.
        end: Point2,
        /// The middle point's weight: above 0.
        weight: f64,
    },
    /// The cubic Bézier of these control points, the first and last its ends.
    Cubic {
        /// The control points.
        points: [Point2; 4],
    },
    /// The Bézier of these control points, of degree one less than their number: 1 to
    /// [`MAX_BEZIER_DEGREE`].
    Bezier {
        /// The control points.
        points: Vec<Point2>,
    },
}

/// Why a [`Seg`] is refused by [`Seg::check`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SegFault {
    /// A coordinate or the weight is not finite.
    NotFinite,
    /// No length to it: a line, an arc or a Bézier whose ends are one point, or an arc of
    /// radius 0.
    Degenerate,
    /// An arc whose end is not on its start's circle ([`ARC_RADIUS_TOL`]).
    ArcRadius,
    /// A conic's weight is not above 0.
    Weight,
    /// A Bézier of fewer than two or more than `MAX_BEZIER_DEGREE + 1` points.
    Degree,
}

impl core::fmt::Display for SegFault {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(match self {
            Self::NotFinite => "a coordinate or the weight is not finite",
            Self::Degenerate => "the segment has no length",
            Self::ArcRadius => "an arc's end is not on its start's circle",
            Self::Weight => "a conic's weight is not above 0",
            Self::Degree => "a Bezier has too few or too many points",
        })
    }
}

/// A measured quantity and a proved bound on how far it lies from the true one.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Measure {
    /// The value.
    pub value: f64,
    /// The true value lies within this of [`Measure::value`]: 0 or more.
    pub within: f64,
}

impl Measure {
    /// The sum of two measures.
    #[must_use]
    pub fn plus(self, o: Self) -> Self {
        let value = self.value + o.value;
        Self {
            value,
            within: self.within + o.within + gamma(1) * value.abs(),
        }
    }

    /// Whether the true value is surely above 0, surely below it, or neither.
    #[must_use]
    pub fn sign(self) -> Option<bool> {
        if self.value > self.within {
            Some(true)
        } else if -self.value > self.within {
            Some(false)
        } else {
            None
        }
    }
}

/// The arc's radius (the mean of its ends'), its start angle and its signed sweep.
pub(crate) fn arc_angles(centre: Point2, start: Point2, end: Point2, sense: Sense) -> [f64; 3] {
    let (u, v) = (start - centre, end - centre);
    let turn = fmath::atan2(u.cross(v), u.dot(v));
    let sweep = match sense {
        Sense::Forward if turn <= 0.0 => turn + TAU,
        Sense::Reversed if turn >= 0.0 => turn - TAU,
        _ => turn,
    };
    let radius = 0.5 * (u.length() + v.length());
    [radius, fmath::atan2(u.y, u.x), sweep]
}

/// `C(n, i)` for every `i` from 0 to `n`.
fn binomials(n: usize) -> Vec<f64> {
    let mut out = Vec::with_capacity(n + 1);
    let mut c = 1.0;
    for i in 0..=n {
        out.push(c);
        c = c * (n - i) as f64 / (i + 1) as f64;
    }
    out
}

/// One de Casteljau level at `t`.
fn level(points: &[Point2], t: f64) -> Vec<Point2> {
    points
        .iter()
        .zip(points.iter().skip(1))
        .map(|(a, b)| a.lerp(*b, t))
        .collect()
}

/// The Bézier of `points` at `t` by de Casteljau.
fn casteljau(points: &[Point2], t: f64) -> Point2 {
    let mut q = points.to_vec();
    while q.len() > 1 {
        q = level(&q, t);
    }
    q.first()
        .copied()
        .unwrap_or(Point2::new(f64::NAN, f64::NAN))
}

/// The Bézier of `points` split at `t`: its two halves' control points.
fn bezier_split(points: &[Point2], t: f64) -> (Vec<Point2>, Vec<Point2>) {
    let mut q = points.to_vec();
    let mut left: Vec<Point2> = q.first().copied().into_iter().collect();
    let mut right: Vec<Point2> = q.last().copied().into_iter().collect();
    while q.len() > 1 {
        q = level(&q, t);
        left.extend(q.first().copied());
        right.extend(q.last().copied());
    }
    right.reverse();
    (left, right)
}

/// A homogeneous 2-D point: its weighted coordinates and its weight.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Hom {
    pub(crate) xy: Vec2,
    pub(crate) w: f64,
}

impl Hom {
    fn of(p: Point2, w: f64) -> Self {
        Self {
            xy: p.to_vec() * w,
            w,
        }
    }

    fn lerp(self, o: Self, t: f64) -> Self {
        Self {
            xy: self.xy + (o.xy - self.xy) * t,
            w: self.w + (o.w - self.w) * t,
        }
    }

    fn point(self) -> Point2 {
        (self.xy / self.w).to_point()
    }
}

/// A conic's three homogeneous control points.
fn conic_hom(start: Point2, apex: Point2, end: Point2, weight: f64) -> [Hom; 3] {
    [
        Hom::of(start, 1.0),
        Hom::of(apex, weight),
        Hom::of(end, 1.0),
    ]
}

impl Seg {
    /// The segment moved by `m`: its points move, an arc's centre with them, and an arc keeps
    /// its sense. Exact for every kind, since a rigid motion maps each one to one of its own
    /// kind.
    #[must_use]
    pub fn moved(&self, m: &Rigid2) -> Self {
        let m = |p: Point2| m.point(p);
        match *self {
            Self::Line { start, end } => Self::Line {
                start: m(start),
                end: m(end),
            },
            Self::Arc {
                centre,
                start,
                end,
                sense,
            } => Self::Arc {
                centre: m(centre),
                start: m(start),
                end: m(end),
                sense,
            },
            Self::Conic {
                start,
                apex,
                end,
                weight,
            } => Self::Conic {
                start: m(start),
                apex: m(apex),
                end: m(end),
                weight,
            },
            Self::Cubic { points } => Self::Cubic {
                points: points.map(m),
            },
            Self::Bezier { ref points } => Self::Bezier {
                points: points.iter().copied().map(m).collect(),
            },
        }
    }

    /// Whether it is a segment: [`SegFault`] says why not.
    ///
    /// # Errors
    /// The first fault found, finiteness first.
    pub fn check(&self) -> Result<(), SegFault> {
        let points = self.control_points();
        let weight_finite = match *self {
            Self::Conic { weight, .. } => weight.is_finite(),
            _ => true,
        };
        if !(points.iter().copied().all(Point2::is_finite) && weight_finite) {
            return Err(SegFault::NotFinite);
        }
        match self {
            Self::Line { start, end } => {
                if start == end {
                    return Err(SegFault::Degenerate);
                }
            }
            &Self::Arc {
                centre, start, end, ..
            } => {
                let (u, v) = (start - centre, end - centre);
                let (ru, rv) = (u.length(), v.length());
                if start == end || ru.is_nan() || ru <= 0.0 || rv.is_nan() || rv <= 0.0 {
                    return Err(SegFault::Degenerate);
                }
                if (ru - rv).abs() > ARC_RADIUS_TOL * ru.max(rv) {
                    return Err(SegFault::ArcRadius);
                }
            }
            &Self::Conic { weight, .. } => {
                if weight.is_nan() || weight <= 0.0 {
                    return Err(SegFault::Weight);
                }
                if self.start() == self.end() {
                    return Err(SegFault::Degenerate);
                }
            }
            Self::Cubic { .. } => {
                if points.iter().all(|p| *p == self.start()) {
                    return Err(SegFault::Degenerate);
                }
            }
            Self::Bezier { points } => {
                if !(2..=MAX_BEZIER_DEGREE + 1).contains(&points.len()) {
                    return Err(SegFault::Degree);
                }
                if points.iter().all(|p| *p == self.start()) {
                    return Err(SegFault::Degenerate);
                }
            }
        }
        Ok(())
    }

    /// Every point it holds: its ends, and a curve's control points or an arc's centre.
    #[must_use]
    pub fn control_points(&self) -> Vec<Point2> {
        match self {
            Self::Line { start, end } => vec![*start, *end],
            Self::Arc {
                centre, start, end, ..
            } => vec![*start, *centre, *end],
            Self::Conic {
                start, apex, end, ..
            } => vec![*start, *apex, *end],
            Self::Cubic { points } => points.to_vec(),
            Self::Bezier { points } => points.clone(),
        }
    }

    /// Its first end.
    #[must_use]
    pub fn start(&self) -> Point2 {
        match self {
            Self::Line { start, .. } | Self::Arc { start, .. } | Self::Conic { start, .. } => {
                *start
            }
            Self::Cubic { points: [p, ..] } => *p,
            Self::Bezier { points } => points
                .first()
                .copied()
                .unwrap_or(Point2::new(f64::NAN, f64::NAN)),
        }
    }

    /// Its second end.
    #[must_use]
    pub fn end(&self) -> Point2 {
        match self {
            Self::Line { end, .. } | Self::Arc { end, .. } | Self::Conic { end, .. } => *end,
            Self::Cubic { points: [.., p] } => *p,
            Self::Bezier { points } => points
                .last()
                .copied()
                .unwrap_or(Point2::new(f64::NAN, f64::NAN)),
        }
    }

    /// The same points run the other way.
    #[must_use]
    pub fn reversed(&self) -> Self {
        match self {
            &Self::Line { start, end } => Self::Line {
                start: end,
                end: start,
            },
            &Self::Arc {
                centre,
                start,
                end,
                sense,
            } => Self::Arc {
                centre,
                start: end,
                end: start,
                sense: sense.reversed(),
            },
            &Self::Conic {
                start,
                apex,
                end,
                weight,
            } => Self::Conic {
                start: end,
                apex,
                end: start,
                weight,
            },
            &Self::Cubic {
                points: [a, b, c, d],
            } => Self::Cubic {
                points: [d, c, b, a],
            },
            Self::Bezier { points } => Self::Bezier {
                points: points.iter().rev().copied().collect(),
            },
        }
    }

    /// Its point at `t` (0 to 1): exactly its `start` at 0 and its `end` at 1.
    #[must_use]
    pub fn point_at(&self, t: f64) -> Point2 {
        if t == 0.0 {
            return self.start();
        }
        if t == 1.0 {
            return self.end();
        }
        match self {
            &Self::Line { start, end } => start.lerp(end, t),
            &Self::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let [r, a0, sweep] = arc_angles(centre, start, end, sense);
                let (s, c) = fmath::sin_cos(a0 + t * sweep);
                centre + Vec2::new(c, s) * r
            }
            &Self::Conic {
                start,
                apex,
                end,
                weight,
            } => {
                let [h0, h1, h2] = conic_hom(start, apex, end, weight);
                h0.lerp(h1, t).lerp(h1.lerp(h2, t), t).point()
            }
            Self::Cubic { points } => casteljau(points, t),
            Self::Bezier { points } => casteljau(points, t),
        }
    }

    /// Its first derivative at `t` (0 to 1).
    #[must_use]
    pub fn derivative(&self, t: f64) -> Vec2 {
        match self {
            &Self::Line { start, end } => end - start,
            &Self::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let [r, a0, sweep] = arc_angles(centre, start, end, sense);
                let (s, c) = fmath::sin_cos(a0 + t * sweep);
                Vec2::new(-s, c) * (r * sweep)
            }
            &Self::Conic {
                start,
                apex,
                end,
                weight,
            } => {
                let [h0, h1, h2] = conic_hom(start, apex, end, weight);
                let (a, b) = (h0.lerp(h1, t), h1.lerp(h2, t));
                let h = a.lerp(b, t);
                // The point is xy / w, its rate (xy' w - xy w') / w², xy' = 2 (b - a).
                let (dxy, dw) = ((b.xy - a.xy) * 2.0, (b.w - a.w) * 2.0);
                (dxy * h.w - h.xy * dw) / (h.w * h.w)
            }
            Self::Cubic { points } => bezier_derivative(points, t),
            Self::Bezier { points } => bezier_derivative(points, t),
        }
    }

    /// It cut at `t`, strictly between 0 and 1, into the piece before and the piece after,
    /// which meet at one point. `None` for a `t` outside.
    #[must_use]
    pub fn split_at(&self, t: f64) -> Option<(Self, Self)> {
        if !(t > 0.0 && t < 1.0) {
            return None;
        }
        let m = self.point_at(t);
        Some(match self {
            &Self::Line { start, end } => {
                (Self::Line { start, end: m }, Self::Line { start: m, end })
            }
            &Self::Arc {
                centre,
                start,
                end,
                sense,
            } => (
                Self::Arc {
                    centre,
                    start,
                    end: m,
                    sense,
                },
                Self::Arc {
                    centre,
                    start: m,
                    end,
                    sense,
                },
            ),
            &Self::Conic {
                start,
                apex,
                end,
                weight,
            } => {
                let [h0, h1, h2] = conic_hom(start, apex, end, weight);
                let (a, b) = (h0.lerp(h1, t), h1.lerp(h2, t));
                let mid = a.lerp(b, t);
                // Each half in standard form: its ends of weight 1, its middle weight
                // w₁ / √(w₀ w₂).
                (
                    Self::Conic {
                        start,
                        apex: a.point(),
                        end: m,
                        weight: a.w / (h0.w * mid.w).sqrt(),
                    },
                    Self::Conic {
                        start: m,
                        apex: b.point(),
                        end,
                        weight: b.w / (mid.w * h2.w).sqrt(),
                    },
                )
            }
            Self::Cubic { points } => {
                let (l, r) = bezier_split(points, t);
                match (<[Point2; 4]>::try_from(l), <[Point2; 4]>::try_from(r)) {
                    (Ok(mut l), Ok(mut r)) => {
                        // The cut point once, so the halves meet exactly.
                        l[3] = m;
                        r[0] = m;
                        (Self::Cubic { points: l }, Self::Cubic { points: r })
                    }
                    _ => return None,
                }
            }
            Self::Bezier { points } => {
                let (mut l, mut r) = bezier_split(points, t);
                if let Some(p) = l.last_mut() {
                    *p = m;
                }
                if let Some(p) = r.first_mut() {
                    *p = m;
                }
                (Self::Bezier { points: l }, Self::Bezier { points: r })
            }
        })
    }

    /// A box that holds it: an arc's own (its ends and the circle's extremes it passes), a
    /// line's ends, a curve's control points'. `None` where a point is not finite.
    #[must_use]
    pub fn hull(&self) -> Option<Extent2d> {
        let mut hull = Hull2d::EMPTY;
        match self {
            &Self::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                hull.add(start);
                hull.add(end);
                let [r, a0, sweep] = arc_angles(centre, start, end, sense);
                // The circle's extremes at the quarter turns the sweep passes.
                let (lo, hi) = if sweep >= 0.0 {
                    (a0, a0 + sweep)
                } else {
                    (a0 + sweep, a0)
                };
                let mut k = (lo / (PI / 2.0)).ceil() as i64;
                while (k as f64) * (PI / 2.0) <= hi {
                    let dir = match k.rem_euclid(4) {
                        0 => Vec2::new(1.0, 0.0),
                        1 => Vec2::new(0.0, 1.0),
                        2 => Vec2::new(-1.0, 0.0),
                        _ => Vec2::new(0.0, -1.0),
                    };
                    // Rounded outward by the radius's own rounding.
                    hull.add(centre + dir * (r * (1.0 + gamma(4))));
                    k += 1;
                }
            }
            _ => {
                for p in self.control_points() {
                    if !p.is_finite() {
                        return None;
                    }
                    hull.add(p);
                }
            }
        }
        hull.finish()
    }

    /// Its term of Green's integral `½ ∮ x dy − y dx`, with a proved bound on its rounding: a
    /// loop's signed area is the sum of its segments' terms. A line's is `½ a × b`; an arc's
    /// `½ (c × (end − start) + r² sweep)`, its ends as given; a conic's its chord's plus its
    /// control triangle's area times the factor of its weight (Farin §12.4); a Bézier's the
    /// integral of the Bernstein product `x y′ − y x′` (Farin §5.2).
    #[must_use]
    pub fn area_term(&self) -> Measure {
        match self {
            &Self::Line { start: a, end: b } => {
                let (p, q) = (a.x * b.y, a.y * b.x);
                Measure {
                    value: (p - q) * 0.5,
                    within: gamma(3) * (p.abs() + q.abs()) * 0.5,
                }
            }
            &Self::Arc {
                centre: c,
                start,
                end,
                sense,
            } => {
                let [r, _, sweep] = arc_angles(c, start, end, sense);
                let chord = end - start;
                let (p, q) = (c.x * chord.y, c.y * chord.x);
                let disc = r * r * sweep;
                // The ends' radii differ by up to ARC_RADIUS_TOL: the circle's area moves by
                // that much of its own; atan2 within a few ulps of the sweep.
                let size = p.abs() + q.abs() + disc.abs();
                let (ru, rv) = ((start - c).length(), (end - c).length());
                Measure {
                    value: (p - q + disc) * 0.5,
                    within: (gamma(16) * size + (ru - rv).abs() * 2.0 * r * sweep.abs()) * 0.5,
                }
            }
            &Self::Conic {
                start: a,
                apex,
                end: b,
                weight,
            } => {
                let (u, v) = (apex - a, b - a);
                let (p, q) = (a.x * b.y, a.y * b.x);
                let tri = u.cross(v) * 0.5;
                let Some((f, fb)) = conic_factor(weight) else {
                    return Measure {
                        value: f64::NAN,
                        within: f64::INFINITY,
                    };
                };
                let size = (p.abs() + q.abs()) * 0.5 + tri.abs() * f;
                let tri_err = gamma(6) * (u.x * v.y).abs().max((u.y * v.x).abs());
                Measure {
                    value: (p - q) * 0.5 + tri * f,
                    within: gamma(8) * size + tri.abs() * fb + tri_err * f,
                }
            }
            Self::Cubic { points } => bezier_area(points),
            Self::Bezier { points } => bezier_area(points),
        }
    }

    /// Its length, enclosed within `tol` where the work allows: a line's and an arc's in closed
    /// form; a Bézier's between its chord and its control polygon, a conic's between its chord
    /// and its two legs (a conic of weight above 0 is a convex arc inside its control triangle),
    /// each halved evenly until the two meet within `tol` or it is in `MAX_LENGTH_PIECES`
    /// pieces. The measure's `within` says how close it came, rounding included.
    #[must_use]
    pub fn length(&self, tol: f64) -> Measure {
        match *self {
            Self::Line { start, end } => {
                let l = (end - start).length();
                Measure {
                    value: l,
                    within: gamma(4) * l,
                }
            }
            Self::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let [r, _, sweep] = arc_angles(centre, start, end, sense);
                let (ru, rv) = ((start - centre).length(), (end - centre).length());
                let l = r * sweep.abs();
                Measure {
                    value: l,
                    within: gamma(16) * l + (ru - rv).abs() * sweep.abs(),
                }
            }
            _ => self.length_by_halving(tol),
        }
    }

    /// [`Seg::length`] for a conic or a Bézier.
    fn length_by_halving(&self, tol: f64) -> Measure {
        let points = self.control_points();
        let degree = points.len().saturating_sub(1).max(1);
        let far = points
            .iter()
            .map(|p| p.to_vec().length())
            .fold(0.0, f64::max);
        let mut pieces = vec![self.clone()];
        let mut depth = 0usize;
        loop {
            let (lo, hi) = pieces.iter().fold((0.0, 0.0), |(lo, hi), s| {
                let (a, b) = s.chord_and_polygon();
                (lo + a, hi + b)
            });
            // Every level of halving rounds each control point within a few units of the
            // furthest coordinate; every edge of every piece's polygon moves by twice that.
            let level = gamma(4 * (depth + 1) * (degree + 2));
            let rounding = gamma(2 * degree + 8) * hi
                + pieces.len() as f64 * 2.0 * degree as f64 * level * far;
            if hi - lo <= tol || pieces.len() >= MAX_LENGTH_PIECES || !(hi - lo).is_finite() {
                return Measure {
                    value: 0.5 * (lo + hi),
                    within: 0.5 * (hi - lo) + rounding,
                };
            }
            pieces = pieces
                .iter()
                .flat_map(|s| match s.split_at(0.5) {
                    Some((a, b)) => vec![a, b],
                    None => vec![s.clone()],
                })
                .collect();
            depth += 1;
        }
    }

    /// A conic's or a Bézier's chord, and its control polygon's length (a conic's two legs).
    fn chord_and_polygon(&self) -> (f64, f64) {
        let points = self.control_points();
        let chord = (self.end() - self.start()).length();
        let polygon = points
            .iter()
            .zip(points.iter().skip(1))
            .map(|(a, b)| (*b - *a).length())
            .sum();
        (chord, polygon)
    }
}

/// A Bézier's derivative at `t`: its degree times the Bézier of its differences.
fn bezier_derivative(points: &[Point2], t: f64) -> Vec2 {
    let n = points.len().saturating_sub(1) as f64;
    let diffs: Vec<Point2> = points
        .iter()
        .zip(points.iter().skip(1))
        .map(|(a, b)| ((*b - *a) * n).to_point())
        .collect();
    casteljau(&diffs, t).to_vec()
}

/// The Bernstein coefficients of the product of two Bernstein polynomials (Farin §5.2), and a
/// bound on their rounding.
fn product(a: &[f64], b: &[f64]) -> Option<(Vec<f64>, f64)> {
    let m = a.len().checked_sub(1)?;
    let n = b.len().checked_sub(1)?;
    let (cm, cn, ct) = (binomials(m), binomials(n), binomials(m + n));
    let mut out = vec![0.0; m + n + 1];
    let mut size = 0.0_f64;
    for (i, ai) in a.iter().enumerate() {
        for (j, bj) in b.iter().enumerate() {
            let f = cm.get(i)? * cn.get(j)? / ct.get(i + j)?;
            let t = ai * bj * f;
            *out.get_mut(i + j)? += t;
            size = size.max(t.abs());
        }
    }
    let count = m + n + 2;
    Some((out, gamma(4 * count + 8) * size * count as f64))
}

/// A Bézier's Green term: `½ ∫ x y′ − y x′`, the integral of a Bernstein polynomial its
/// coefficients' mean.
fn bezier_area(points: &[Point2]) -> Measure {
    let x: Vec<f64> = points.iter().map(|p| p.x).collect();
    let y: Vec<f64> = points.iter().map(|p| p.y).collect();
    let deriv = |c: &[f64]| -> Vec<f64> {
        let n = c.len().saturating_sub(1) as f64;
        c.iter()
            .zip(c.iter().skip(1))
            .map(|(a, b)| (b - a) * n)
            .collect()
    };
    let (Some((xy, xb)), Some((yx, yb))) = (product(&x, &deriv(&y)), product(&y, &deriv(&x)))
    else {
        return Measure {
            value: f64::NAN,
            within: f64::INFINITY,
        };
    };
    let m = xy.len() as f64;
    let value = (xy.iter().sum::<f64>() - yx.iter().sum::<f64>()) / m * 0.5;
    let size = xy.iter().chain(&yx).map(|c| c.abs()).sum::<f64>() / m * 0.5;
    let k = 4 * x.len() + 16;
    Measure {
        value,
        within: gamma(k) * size + (xb + yb) / m * 0.5,
    }
}

/// `f(w) = 2 w ∫₀¹ t² / W(t)² dt`, `W = 1 − 2 (1 − w) t (1 − t)`: the area between a rational
/// quadratic arc of middle weight `w` and its chord, over its control triangle's (Farin §12.4),
/// with a bound on its error. Near the parabola (`|1 − w| ≤ ½`) by its series
/// `1/W² = Σ (k + 1) (2 e τ)ᵏ` (`e = 1 − w`, `τ = t (1 − t) ≤ ¼`), whose terms integrate to
/// `B(k + 3, k + 1)`, the tail bounded by a geometric series. Elsewhere in closed form: with
/// `w = cos φ` (an ellipse) `w (φ − w s) / s³`, `s = sin φ`; with `w = cosh ψ` (a hyperbola)
/// `w (w s − ψ) / s³`, `s = sinh ψ`, `ψ = ln(w + √(w² − 1))`. Ported from the pin's
/// `prism/profile.rs`.
fn conic_factor(w: f64) -> Option<(f64, f64)> {
    if !(w.is_finite() && w > 1e-9 && w < 1e9) {
        return None;
    }
    let e = 1.0 - w;
    if e.abs() <= 0.5 {
        // B(k + 3, k + 1) = (k + 2)! k! / (2k + 3)!, by its ratio from k to k + 1.
        let (mut beta, mut power, mut sum, mut size, mut term) = (1.0 / 3.0, 1.0, 0.0, 0.0, 0.0);
        for k in 0..60u32 {
            let kf = f64::from(k);
            term = (kf + 1.0) * power * beta;
            sum += term;
            size += f64::abs(term);
            power *= 2.0 * e;
            beta *= (kf + 3.0) * (kf + 1.0) / ((2.0 * kf + 4.0) * (2.0 * kf + 5.0));
        }
        // The ratio of successive terms is below |2 e| / 4 (k + 2)/(k + 1) ≤ ½ past k = 0.
        let tail = f64::abs(term) * 2.0;
        return Some((2.0 * w * sum, 2.0 * w * (tail + gamma(512) * size)));
    }
    let (f, terms) = if w < 1.0 {
        let phi = fmath::acos(w);
        let s = fmath::sin(phi);
        (
            w * (phi - w * s) / (s * s * s),
            w * (phi + w * s) / (s * s * s),
        )
    } else {
        // acosh by its logarithm: w ≥ 3/2 here, so no cancellation in w + √(w² − 1).
        let psi = fmath::ln(w + (w * w - 1.0).sqrt());
        let s = fmath::sinh(psi);
        (
            w * (w * s - psi) / (s * s * s),
            w * (w * s + psi) / (s * s * s),
        )
    };
    // |1 − w| > ½: the difference cancels at most a factor ~10; the functions within 4 ulps.
    f.is_finite().then_some((f, gamma(64) * terms))
}

/// A conic's homogeneous control points, for the bounds of [`crate::hermite`].
pub(crate) fn homogeneous(seg: &Seg) -> Option<Vec<Hom>> {
    match seg {
        &Seg::Conic {
            start,
            apex,
            end,
            weight,
        } => Some(conic_hom(start, apex, end, weight).to_vec()),
        Seg::Cubic { points } => Some(points.iter().map(|p| Hom::of(*p, 1.0)).collect()),
        Seg::Bezier { points } => Some(points.iter().map(|p| Hom::of(*p, 1.0)).collect()),
        _ => None,
    }
}
