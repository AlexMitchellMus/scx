// Written for solidcorex. Apache-2.0.
//! The closed forms the arrangement reads an ellipse arc's and a hyperbola arc's atoms by
//! (PF1378): where a point is along them, how far it is off them, their tangent and bend.
//!
//! - An ellipse is held as [`Segment::Ellipse`] holds it, `c + u cos θ + v sin θ` with
//!   `u = major` and `v = ratio perp(major)`: a right-handed frame, so `θ` rising is
//!   counter-clockwise. A point's place is `θ = atan2` of its frame coordinates
//!   `A⁻¹ (p - c)`, `A = [u v]` ([`crate::general::ellipse_phi`]).
//! - A hyperbola arc is held as its rational quadratic ([`Segment::Hyperbola`]): a point's
//!   place is its Bernstein parameter `t`, read in closed form from its barycentric
//!   coordinates `(τ0, τ1, τ2)` over the control triangle (on the curve `τ0 = (1-t)²/W`,
//!   `τ2 = t²/W`, so `t / (1 - t) = sqrt(τ2 / τ0)`), and its implicit equation is
//!   `τ1² = 4 w² τ0 τ2`, which [`crate::cross`] composes too.
//! - The distance off either curve is the first-order (Sampson) distance `F / |∇F|` of its
//!   implicit equation `F`: exact to second order in the distance for points as near the
//!   curve as the resolution, which is all the arrangement asks it of.

use scx_num::fmath;
use scx_num::vector2d::{Point2, Vec2};

use crate::Segment;

/// `(x, y)` with `perp(x, y) = (-y, x)`, scaled by `ratio`: the frame's second axis.
fn second_axis(major: Vec2, ratio: f64) -> Vec2 {
    Vec2::new(-ratio * major.y, ratio * major.x)
}

/// `p`'s coordinates in the ellipse's frame, `A⁻¹ (p - c)`: on the ellipse their length is 1.
fn frame_of(c: Point2, major: Vec2, ratio: f64, p: Point2) -> (f64, f64) {
    let (dx, dy) = (p.x - c.x, p.y - c.y);
    let a2 = major.x * major.x + major.y * major.y;
    (
        (dx * major.x + dy * major.y) / a2,
        (dy * major.x - dx * major.y) / (a2 * ratio),
    )
}

/// The ellipse's point at `θ`.
pub(super) fn ellipse_at(c: Point2, major: Vec2, ratio: f64, theta: f64) -> Point2 {
    let v = second_axis(major, ratio);
    let (cs, sn) = (fmath::cos(theta), fmath::sin(theta));
    Point2::new(c.x + major.x * cs + v.x * sn, c.y + major.y * cs + v.y * sn)
}

/// The ellipse's `θ` at `p` (the angle of its frame coordinates).
pub(super) fn ellipse_angle(c: Point2, major: Vec2, ratio: f64, p: Point2) -> f64 {
    crate::general::ellipse_phi(c, major, ratio, p)
}

/// `p`'s signed distance off the ellipse, positive outside: `F / |∇F|` for
/// `F = |A⁻¹ (p - c)|² - 1`.
pub(super) fn ellipse_gap(c: Point2, major: Vec2, ratio: f64, p: Point2) -> f64 {
    ellipse_gap_normal(c, major, ratio, p).0
}

/// [`ellipse_gap`] and the unit gradient `∇F / |∇F|`.
pub(super) fn ellipse_gap_normal(
    c: Point2,
    major: Vec2,
    ratio: f64,
    p: Point2,
) -> (f64, (f64, f64)) {
    let (x, y) = frame_of(c, major, ratio, p);
    let a2 = major.x * major.x + major.y * major.y;
    // ∇x = major / a², ∇y = perp(major) / (a² ratio)
    let gx = 2.0 * (x * major.x / a2 - y * major.y / (a2 * ratio));
    let gy = 2.0 * (x * major.y / a2 + y * major.x / (a2 * ratio));
    let g = fmath::hypot(gx, gy);
    let f = x * x + y * y - 1.0;
    if g > 0.0 {
        (f / g, (gx / g, gy / g))
    } else {
        (f64::INFINITY, (0.0, 0.0))
    }
}

/// The meet of two curves near `at` by Newton's method on their first-order distances
/// `g1`, `g2` (each with its unit normal): the step solves `n1 · d = -g1`, `n2 · d = -g2`.
/// It polishes a meet the certified isolation already holds within the resolution, so it
/// starts in the quadratic basin of a crossing; it runs while the larger distance falls
/// (rounding ends it) and gives the best point, or `None` where the normals are parallel to
/// rounding at `at` (a touch, which keeps the certified point).
pub(super) fn newton_meet(
    g1: impl Fn(Point2) -> (f64, (f64, f64)),
    g2: impl Fn(Point2) -> (f64, (f64, f64)),
    at: Point2,
) -> Option<Point2> {
    let size = |x: Point2| g1(x).0.abs().max(g2(x).0.abs());
    let mut x = at;
    let mut best = size(x);
    loop {
        let ((d1, n1), (d2, n2)) = (g1(x), g2(x));
        let det = n1.0 * n2.1 - n1.1 * n2.0;
        if det == 0.0 || !det.is_finite() {
            return (x != at).then_some(x);
        }
        let step = (
            (-d1 * n2.1 + d2 * n1.1) / det,
            (-d2 * n1.0 + d1 * n2.0) / det,
        );
        let next = Point2::new(x.x + step.0, x.y + step.1);
        let s = size(next);
        if s >= best || s.is_nan() {
            return (x != at || best == 0.0).then_some(x);
        }
        best = s;
        x = next;
    }
}

/// The middle of the ellipse's piece from `p` to `q`, under a half turn: the frame's
/// bisector of the two.
pub(super) fn ellipse_mid(c: Point2, major: Vec2, ratio: f64, p: Point2, q: Point2) -> Point2 {
    let (px, py) = frame_of(c, major, ratio, p);
    let (qx, qy) = frame_of(c, major, ratio, q);
    let (np, nq) = (fmath::hypot(px, py), fmath::hypot(qx, qy));
    let (ux, uy) = (px / np + qx / nq, py / np + qy / nq);
    ellipse_at(c, major, ratio, fmath::atan2(uy, ux))
}

/// The ellipse's tangent angle and signed curvature at `p`, run counter-clockwise where
/// `ccw`: `p' = ±(-u sin θ + v cos θ)`, and `p' × p'' = ±(u × v)`.
pub(super) fn ellipse_heading(
    c: Point2,
    major: Vec2,
    ratio: f64,
    ccw: bool,
    p: Point2,
) -> (f64, f64) {
    let theta = ellipse_angle(c, major, ratio, p);
    let v = second_axis(major, ratio);
    let (cs, sn) = (fmath::cos(theta), fmath::sin(theta));
    let s = if ccw { 1.0 } else { -1.0 };
    let (tx, ty) = (s * (v.x * cs - major.x * sn), s * (v.y * cs - major.y * sn));
    let speed = fmath::hypot(tx, ty);
    let uv = major.x * v.y - major.y * v.x;
    (fmath::atan2(ty, tx), s * uv / (speed * speed * speed))
}

/// Whether two ellipses are one curve run the same way, to `zone`: centres within it, and
/// three points of `b`'s at distinct `θ` (which with the centre fix a central conic) within
/// it of `a`'s.
pub(super) fn same_ellipse(
    a: (Point2, Vec2, f64, bool),
    b: (Point2, Vec2, f64, bool),
    zone: f64,
) -> bool {
    let ((c1, m1, r1, w1), (c2, m2, r2, w2)) = (a, b);
    w1 == w2
        && c1.distance(c2) <= zone
        && [
            0.0,
            core::f64::consts::FRAC_PI_4,
            core::f64::consts::FRAC_PI_2,
        ]
        .into_iter()
        .all(|t| ellipse_gap(c1, m1, r1, ellipse_at(c2, m2, r2, t)).abs() <= zone)
}

/// `(b - a) × (c - a)`.
fn orient(a: Point2, b: Point2, c: Point2) -> f64 {
    (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x)
}

/// A hyperbola arc's control points and middle weight.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Rq {
    pub(super) start: Point2,
    pub(super) apex: Point2,
    pub(super) end: Point2,
    pub(super) w: f64,
}

impl Rq {
    /// `p`'s barycentric coordinates over the control triangle.
    fn bary(&self, p: Point2) -> (f64, f64, f64) {
        let area = orient(self.start, self.apex, self.end);
        (
            orient(p, self.apex, self.end) / area,
            orient(self.start, p, self.end) / area,
            orient(self.start, self.apex, p) / area,
        )
    }

    /// The parameter of `p`, a point on the arc, in `[0, 1]`: `sqrt(τ2) / (sqrt(τ0) +
    /// sqrt(τ2))`.
    pub(super) fn t_of(&self, p: Point2) -> f64 {
        let (l0, _, l2) = self.bary(p);
        let (a, b) = (l0.max(0.0).sqrt(), l2.max(0.0).sqrt());
        if a + b > 0.0 { b / (a + b) } else { 0.5 }
    }

    /// Whether `p` is on the apex's side of the chord (or on it): between the arc's ends,
    /// for a point on its curve (past either end `τ1` is below 0).
    pub(super) fn within_ends(&self, p: Point2) -> bool {
        self.bary(p).1 >= 0.0
    }

    /// `p`'s signed distance off the arc's conic, positive on the apex's side: `F / |∇F|`
    /// for `F = τ1² - 4 w² τ0 τ2`.
    pub(super) fn gap(&self, p: Point2) -> f64 {
        self.gap_normal(p).0
    }

    /// [`Rq::gap`] and the unit gradient `∇F / |∇F|`.
    pub(super) fn gap_normal(&self, p: Point2) -> (f64, (f64, f64)) {
        let (s, a, e) = (self.start, self.apex, self.end);
        let area = orient(s, a, e);
        let (l0, l1, l2) = self.bary(p);
        // ∇ orient(p, b, c) = (b.y - c.y, c.x - b.x)
        let grad = |b: Point2, c: Point2| ((b.y - c.y) / area, (c.x - b.x) / area);
        let (g0, g1, g2) = (grad(a, e), grad(e, s), grad(s, a));
        let k = 4.0 * self.w * self.w;
        let gx = 2.0 * l1 * g1.0 - k * (l2 * g0.0 + l0 * g2.0);
        let gy = 2.0 * l1 * g1.1 - k * (l2 * g0.1 + l0 * g2.1);
        let g = fmath::hypot(gx, gy);
        let f = l1 * l1 - k * l0 * l2;
        if g > 0.0 {
            (f / g, (gx / g, gy / g))
        } else {
            (f64::INFINITY, (0.0, 0.0))
        }
    }

    /// The homogeneous numerator, weight and their first two derivatives at `t`.
    fn jets(&self, t: f64) -> [(f64, f64, f64); 3] {
        let (s, a, e, w) = (self.start, self.apex, self.end, self.w);
        let b = [(1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t), t * t];
        let d1 = [-2.0 * (1.0 - t), 2.0 - 4.0 * t, 2.0 * t];
        let d2 = [2.0, -4.0, 2.0];
        let mix = |c: [f64; 3]| {
            (
                c[0] * s.x + c[1] * w * a.x + c[2] * e.x,
                c[0] * s.y + c[1] * w * a.y + c[2] * e.y,
                c[0] + c[1] * w + c[2],
            )
        };
        [mix(b), mix(d1), mix(d2)]
    }

    /// The point at `t`.
    pub(super) fn at(&self, t: f64) -> Point2 {
        let [(x, y, w), ..] = self.jets(t);
        Point2::new(x / w, y / w)
    }

    /// The tangent angle and signed curvature at `p`, run from `start` to `end`.
    pub(super) fn heading(&self, p: Point2) -> (f64, f64) {
        let [(nx, ny, w), (n1x, n1y, w1), (n2x, n2y, w2)] = self.jets(self.t_of(p));
        let (px, py) = (nx / w, ny / w);
        let (dx, dy) = ((n1x - px * w1) / w, (n1y - py * w1) / w);
        let (ddx, ddy) = (
            (n2x - 2.0 * dx * w1 - px * w2) / w,
            (n2y - 2.0 * dy * w1 - py * w2) / w,
        );
        let speed = fmath::hypot(dx, dy);
        (
            fmath::atan2(dy, dx),
            (dx * ddy - dy * ddx) / (speed * speed * speed),
        )
    }

    /// The arc run the other way.
    pub(super) const fn reversed(self) -> Self {
        Self {
            start: self.end,
            apex: self.apex,
            end: self.start,
            w: self.w,
        }
    }

    /// Its piece from `p` to `q` (points on it, `p` before `q`), ending exactly at them:
    /// the part between their parameters ([`crate::profiles::part`]), its ends put at `p`
    /// and `q`, which lie on it within the resolution.
    pub(super) fn piece(&self, p: Point2, q: Point2) -> Segment {
        let whole = Segment::Hyperbola {
            start: self.start,
            apex: self.apex,
            end: self.end,
            weight: self.w,
        };
        match crate::profiles::part(&whole, self.t_of(p), self.t_of(q)) {
            Segment::Hyperbola { apex, weight, .. } => Segment::Hyperbola {
                start: p,
                apex,
                end: q,
                weight,
            },
            Segment::Cubic { c1, c2, .. } => Segment::cubic(p, c1, c2, q),
            other => other,
        }
    }
}
