// Derived from solidcore `solidcore/crates/solidcore/src/sweep/loft_sections.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (verbatim from that file): Upstream: none (not in SMLib). SolidCraft's loft
// section matching (`crates/kernel/src/ build.rs` `loft_numbered_loops`, `loft_pairing.rs`, and
// the circle re-splitting of `numbered.rs`), moved into the kernel so no application builds it.
// Changes: the curved segments of #16943 (`length`, `length_to`, `param_at`, `split_span`,
// `tangent`, `nearest`) for scx's two free-form kinds, an ellipse arc and a cubic Bézier, as one
// type both the pairing and the matching read. An ellipse arc is split by its angle, not by de
// Casteljau on a conic span. Areas and moments are in closed form (the pin summed sixteen Gauss
// pieces): an ellipse arc's by its antiderivatives, a cubic's by one eight-point Gauss rule,
// exact for its polynomial integrands. The nearest point is polished by Newton's method from
// the pin's chords (the pin took the chords' nearest point).

//! The free-form segments of a loft section (task PF19-a3): ellipse arcs and cubic Béziers,
//! each over its own parameter `s` in `[0, 1]`.
//!
//! - **An ellipse arc** is `c + u cos φ + v sin φ`, `φ = from + s sweep`: an affine image of a
//!   circular arc, so it maps, moves and splits by its angle as an arc does.
//! - **A cubic** is its Bernstein form, split by de Casteljau.
//!
//! Neither's length is proportional to its parameter: the length is summed by eight-point
//! Gauss-Legendre on [`PIECES`] equal pieces of the parameter (the pin's), and the parameter
//! at a share of the length found by Newton's method inside a bisection bracket, to
//! [`LENGTH_TOL`] of the length (the pin's `param_at`). Areas and first moments (Green's
//! terms) are exact: an ellipse arc's from its antiderivatives, a cubic's integrands are
//! polynomials of degree at most 8, which the eight-point rule on `[0, 1]` sums exactly.

use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector2d::{Point2, Vec2};
use scx_planar::Segment;

/// The eight-point Gauss-Legendre rule on `[-1, 1]`: exact for polynomials of degree 15.
pub(super) const GAUSS_8: [(f64, f64); 8] = [
    (-0.960_289_856_497_536_3, 0.101_228_536_290_376_26),
    (-0.796_666_477_413_626_7, 0.222_381_034_453_374_47),
    (-0.525_532_409_916_329, 0.313_706_645_877_887_3),
    (-0.183_434_642_495_649_8, 0.362_683_783_378_362),
    (0.183_434_642_495_649_8, 0.362_683_783_378_362),
    (0.525_532_409_916_329, 0.313_706_645_877_887_3),
    (0.796_666_477_413_626_7, 0.222_381_034_453_374_47),
    (0.960_289_856_497_536_3, 0.101_228_536_290_376_26),
];

/// The pieces a free-form segment's length is summed over (the pin's).
const PIECES: usize = 16;
/// How close the parameter at a length is found, as a share of the segment's length (the
/// pin's).
const LENGTH_TOL: f64 = 1e-12;
/// The chords a nearest point is first looked for on (the pin's `CHORDS`).
const CHORDS: usize = 8;
/// Newton steps polishing a nearest point.
const POLISH: usize = 8;

fn cross(a: Vec2, b: Vec2) -> f64 {
    a.x * b.y - a.y * b.x
}

/// A free-form segment over `s` in `[0, 1]`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Free {
    /// `c + u cos φ + v sin φ`, `φ` from `from` through `sweep` (signed).
    Ellipse {
        c: Point2,
        u: Vec2,
        v: Vec2,
        from: f64,
        sweep: f64,
    },
    /// The cubic Bézier of `p`.
    Cubic { p: [Point2; 4] },
}

impl Free {
    /// An ellipse arc or a cubic as a free-form segment; `None` for any other kind.
    pub(super) fn of(seg: &Segment) -> Option<Self> {
        match *seg {
            Segment::Ellipse {
                centre,
                major,
                ratio,
                ..
            } => {
                let (from, sweep) = seg.ellipse_angles()?;
                Some(Self::Ellipse {
                    c: centre,
                    u: major,
                    v: Vec2::new(-major.y, major.x) * ratio,
                    from,
                    sweep,
                })
            }
            Segment::Cubic { start, c1, c2, end } => Some(Self::Cubic {
                p: [start, c1, c2, end],
            }),
            _ => None,
        }
    }

    /// The segment as a [`Segment`] from `a` to `b` (its given ends).
    pub(super) fn segment(&self, a: Point2, b: Point2) -> Segment {
        match *self {
            Self::Ellipse {
                c,
                u,
                v,
                from: _,
                sweep,
            } => {
                // `v` is `u` turned a quarter turn either way; turned clockwise, the same
                // ellipse runs the other way round in `φ`.
                let ratio = v.length() / u.length();
                let ccw = cross(u, v) > 0.0;
                let sense = if (sweep > 0.0) == ccw {
                    Sense::Forward
                } else {
                    Sense::Reversed
                };
                Segment::ellipse(c, u, ratio, [a, b], sense)
            }
            Self::Cubic { p: [_, p1, p2, _] } => Segment::cubic(a, p1, p2, b),
        }
    }

    /// The segment under the affine map taking a point by `point` and a vector by `vector`.
    pub(super) fn mapped(
        &self,
        point: impl Fn(Point2) -> Point2,
        vector: impl Fn(Vec2) -> Vec2,
    ) -> Self {
        match *self {
            Self::Ellipse {
                c,
                u,
                v,
                from,
                sweep,
            } => Self::Ellipse {
                c: point(c),
                u: vector(u),
                v: vector(v),
                from,
                sweep,
            },
            Self::Cubic { p } => Self::Cubic { p: p.map(point) },
        }
    }

    /// The point at the angle `φ` of the ellipse `c + u cos φ + v sin φ`.
    pub(super) fn ellipse_at(c: Point2, u: Vec2, v: Vec2, phi: f64) -> Point2 {
        let (s, co) = fmath::sin_cos(phi);
        c + u * co + v * s
    }

    /// The point at `s`.
    pub(super) fn point(&self, s: f64) -> Point2 {
        match *self {
            Self::Ellipse {
                c,
                u,
                v,
                from,
                sweep,
            } => Self::ellipse_at(c, u, v, from + sweep * s),
            Self::Cubic {
                p: [p0, p1, p2, p3],
            } => {
                let r = 1.0 - s;
                let (b0, b1, b2, b3) = (r * r * r, 3.0 * r * r * s, 3.0 * r * s * s, s * s * s);
                Point2::new(
                    b0 * p0.x + b1 * p1.x + b2 * p2.x + b3 * p3.x,
                    b0 * p0.y + b1 * p1.y + b2 * p2.y + b3 * p3.y,
                )
            }
        }
    }

    /// The derivative by `s`.
    pub(super) fn derivative(&self, s: f64) -> Vec2 {
        match *self {
            Self::Ellipse {
                u, v, from, sweep, ..
            } => {
                let (sn, co) = fmath::sin_cos(from + sweep * s);
                (v * co - u * sn) * sweep
            }
            Self::Cubic {
                p: [p0, p1, p2, p3],
            } => {
                let r = 1.0 - s;
                let (d0, d1, d2) = (p1 - p0, p2 - p1, p3 - p2);
                (d0 * (r * r) + d1 * (2.0 * r * s) + d2 * (s * s)) * 3.0
            }
        }
    }

    /// The second derivative by `s`.
    fn second(&self, s: f64) -> Vec2 {
        match *self {
            Self::Ellipse {
                u, v, from, sweep, ..
            } => {
                let (sn, co) = fmath::sin_cos(from + sweep * s);
                -(u * co + v * sn) * (sweep * sweep)
            }
            Self::Cubic {
                p: [p0, p1, p2, p3],
            } => {
                let (a, b) = ((p2 - p1) - (p1 - p0), (p3 - p2) - (p2 - p1));
                (a * (1.0 - s) + b * s) * 6.0
            }
        }
    }

    /// The unit tangent at `s`. Where the derivative is zero (a cubic's control point repeated
    /// at an end), the limit of the tangent: toward the first control point apart from the
    /// start in the first half, from the last apart from the end in the second; else along
    /// the chord (the pin's `tangent`).
    pub(super) fn tangent(&self, s: f64) -> Vec2 {
        if let Some(t) = self.derivative(s).normalized() {
            return *t;
        }
        let along = match *self {
            Self::Cubic {
                p: [p0, p1, p2, p3],
            } => {
                if s < 0.5 {
                    [p1 - p0, p2 - p0, p3 - p0]
                } else {
                    [p3 - p2, p3 - p1, p3 - p0]
                }
            }
            Self::Ellipse { .. } => {
                let d = self.point(1.0) - self.point(0.0);
                [d, d, d]
            }
        };
        along
            .iter()
            .find_map(|d| d.normalized())
            .map_or(Vec2::new(1.0, 0.0), |t| *t)
    }

    /// The length from `s = 0` to `s`.
    pub(super) fn length_to(&self, s: f64) -> f64 {
        let mut sum = 0.0;
        let step = s / PIECES as f64;
        for k in 0..PIECES {
            let mid = step * (k as f64 + 0.5);
            for (x, w) in GAUSS_8 {
                sum += w * self.derivative(mid + 0.5 * step * x).length();
            }
        }
        sum * 0.5 * step
    }

    /// The whole length.
    pub(super) fn length(&self) -> f64 {
        self.length_to(1.0)
    }

    /// The parameter at the share `t` of the length `l` (the segment's), to [`LENGTH_TOL`].
    pub(super) fn param_at(&self, t: f64, l: f64) -> f64 {
        if !(t > 0.0 && t < 1.0 && l > 0.0) {
            return t.clamp(0.0, 1.0);
        }
        let d = t * l;
        let (mut lo, mut hi, mut s) = (0.0_f64, 1.0_f64, t);
        for _ in 0..100 {
            let f = self.length_to(s) - d;
            if !f.is_finite() {
                return t;
            }
            if f.abs() <= LENGTH_TOL * l {
                break;
            }
            if f > 0.0 {
                hi = s;
            } else {
                lo = s;
            }
            let next = s - f / self.derivative(s).length();
            s = if next > lo && next < hi {
                next
            } else {
                0.5 * (lo + hi)
            };
        }
        s
    }

    /// The segment cut at `s`: the part before and the part after, meeting at one point.
    pub(super) fn split(&self, s: f64) -> (Self, Self) {
        match *self {
            Self::Ellipse {
                c,
                u,
                v,
                from,
                sweep,
            } => (
                Self::Ellipse {
                    c,
                    u,
                    v,
                    from,
                    sweep: sweep * s,
                },
                Self::Ellipse {
                    c,
                    u,
                    v,
                    from: from + sweep * s,
                    sweep: sweep * (1.0 - s),
                },
            ),
            Self::Cubic {
                p: [p0, p1, p2, p3],
            } => {
                let lerp = |a: Point2, b: Point2| a + (b - a) * s;
                let (a, b, c) = (lerp(p0, p1), lerp(p1, p2), lerp(p2, p3));
                let (d, e) = (lerp(a, b), lerp(b, c));
                let m = lerp(d, e);
                (
                    Self::Cubic { p: [p0, a, d, m] },
                    Self::Cubic { p: [m, e, c, p3] },
                )
            }
        }
    }

    /// A bound on how far the segment reaches from the origin of its coordinates.
    pub(super) fn reach(&self) -> f64 {
        match *self {
            Self::Ellipse { c, u, v, .. } => c.to_vec().length() + u.length() + v.length(),
            Self::Cubic { p } => p.iter().map(|q| q.to_vec().length()).fold(0.0, f64::max),
        }
    }

    /// The segment run the other way.
    pub(super) fn reversed(&self) -> Self {
        match *self {
            Self::Ellipse {
                c,
                u,
                v,
                from,
                sweep,
            } => Self::Ellipse {
                c,
                u,
                v,
                from: from + sweep,
                sweep: -sweep,
            },
            Self::Cubic {
                p: [p0, p1, p2, p3],
            } => Self::Cubic {
                p: [p3, p2, p1, p0],
            },
        }
    }

    /// Green's terms, as [`Piece`](super::section::Piece)'s: `∮ x dy - y dx` (twice the signed
    /// area swept from the origin), `∮ x² dy` and `-∮ y² dx` (twice the first moments).
    pub(super) fn green(&self) -> (f64, f64, f64) {
        match *self {
            Self::Ellipse {
                c,
                u,
                v,
                from,
                sweep,
            } => {
                let (t0, t1) = (from, from + sweep);
                let (s0, c0) = fmath::sin_cos(t0);
                let (s1, c1) = fmath::sin_cos(t1);
                let (dc, ds) = (c1 - c0, s1 - s0);
                let (dx, dy) = (u.x * dc + v.x * ds, u.y * dc + v.y * ds);
                let area = c.x * dy - c.y * dx + cross(u, v) * sweep;
                // The antiderivatives' differences of the products of cos and sin.
                let p = Powers {
                    cc: 0.5 * sweep + 0.5 * (s1 * c1 - s0 * c0),
                    ss: 0.5 * sweep - 0.5 * (s1 * c1 - s0 * c0),
                    cs: 0.5 * (s1 * s1 - s0 * s0),
                    ccc: ds - (s1 * s1 * s1 - s0 * s0 * s0) / 3.0,
                    sss: -dc + (c1 * c1 * c1 - c0 * c0 * c0) / 3.0,
                    ccs: -(c1 * c1 * c1 - c0 * c0 * c0) / 3.0,
                    css: (s1 * s1 * s1 - s0 * s0 * s0) / 3.0,
                    dc,
                    ds,
                };
                let mx = p.square_times_slope([c.x, u.x, v.x], [u.y, v.y]);
                let my = -p.square_times_slope([c.y, u.y, v.y], [u.x, v.x]);
                (area, mx, my)
            }
            Self::Cubic { .. } => {
                let (mut area, mut mx, mut my) = (0.0, 0.0, 0.0);
                for (x, w) in GAUSS_8 {
                    let s = 0.5 + 0.5 * x;
                    let (q, d) = (self.point(s), self.derivative(s));
                    area += w * (q.x * d.y - q.y * d.x);
                    mx += w * q.x * q.x * d.y;
                    my -= w * q.y * q.y * d.x;
                }
                (0.5 * area, 0.5 * mx, 0.5 * my)
            }
        }
    }

    /// The point nearest `q` and the unit tangent there.
    pub(super) fn closest(&self, q: Point2) -> (Point2, Vec2) {
        let s = self.nearest(q);
        (self.point(s), self.tangent(s))
    }

    /// The parameter of the point nearest `q`: the nearest point of the chords through the
    /// points at `k / CHORDS` (the pin's), polished by Newton's method on the distance's
    /// derivative and kept when it is nearer.
    pub(super) fn nearest(&self, q: Point2) -> f64 {
        let mut best = (f64::INFINITY, 0.0);
        let mut a = self.point(0.0);
        for k in 0..CHORDS {
            let (t0, t1) = (k as f64 / CHORDS as f64, (k + 1) as f64 / CHORDS as f64);
            let b = self.point(t1);
            let d = b - a;
            let f = ((q - a).dot(d) / d.length_squared()).clamp(0.0, 1.0);
            let f = if f.is_finite() { f } else { 0.0 };
            let gap = (q - (a + d * f)).length();
            if gap < best.0 {
                best = (gap, t0 + (t1 - t0) * f);
            }
            a = b;
        }
        let mut s = best.1;
        let mut gap = (q - self.point(s)).length();
        for _ in 0..POLISH {
            let (p, d) = (self.point(s), self.derivative(s));
            let dd = self.second(s);
            let g = (p - q).dot(d);
            let gp = d.dot(d) + (p - q).dot(dd);
            if gp.is_nan() || gp <= 0.0 {
                break;
            }
            let next = (s - g / gp).clamp(0.0, 1.0);
            let next_gap = (q - self.point(next)).length();
            if next_gap.is_nan() || next_gap >= gap {
                break;
            }
            (s, gap) = (next, next_gap);
        }
        s
    }
}

/// The differences of the antiderivatives of the products of `C = cos φ` and `S = sin φ` over
/// an ellipse arc, and of `C` and `S` themselves.
struct Powers {
    cc: f64,
    ss: f64,
    cs: f64,
    ccc: f64,
    sss: f64,
    ccs: f64,
    css: f64,
    dc: f64,
    ds: f64,
}

impl Powers {
    /// `∫ x² y' dφ` for `x = cx + ux C + vx S` and `y' = vy C - uy S`.
    fn square_times_slope(&self, [cx, ux, vx]: [f64; 3], [uy, vy]: [f64; 2]) -> f64 {
        // x² y' = cx² y' + 2 cx X y' + X² y', X = ux C + vx S.
        let y = uy * self.dc + vy * self.ds;
        let xy = ux * vy * self.cc + (vx * vy - ux * uy) * self.cs - vx * uy * self.ss;
        let xxy = ux * ux * vy * self.ccc
            + (2.0 * ux * vx * vy - ux * ux * uy) * self.ccs
            + (vx * vx * vy - 2.0 * ux * vx * uy) * self.css
            - vx * vx * uy * self.sss;
        cx * cx * y + 2.0 * cx * xy + xxy
    }
}

#[cfg(test)]
mod tests {
    use core::f64::consts::{FRAC_PI_2, PI};

    use scx_num::fmath;
    use scx_num::vector2d::{Point2, Vec2};

    use super::Free;

    fn p(x: f64, y: f64) -> Point2 {
        Point2::new(x, y)
    }

    /// The parabola `y = 1 - x² / 4` from `(2, 0)` to `(-2, 0)`: the quadratic Bézier
    /// `(2, 0), (0, 2), (-2, 0)` raised to a cubic.
    fn parabola() -> Free {
        Free::Cubic {
            p: [
                p(2.0, 0.0),
                p(2.0 / 3.0, 4.0 / 3.0),
                p(-2.0 / 3.0, 4.0 / 3.0),
                p(-2.0, 0.0),
            ],
        }
    }

    /// A line's Green's terms, as [`Free::green`]'s.
    fn line_green(a: Point2, b: Point2) -> (f64, f64, f64) {
        (
            a.x * b.y - a.y * b.x,
            (b.y - a.y) / 3.0 * (a.x * a.x + a.x * b.x + b.x * b.x),
            -(b.x - a.x) / 3.0 * (a.y * a.y + a.y * b.y + b.y * b.y),
        )
    }

    /// The parabola's length is `2 (√2 + asinh 1)`, `asinh 1 = ln(1 + √2)`; with the chord back along the x axis it
    /// bounds `8 / 3` (two thirds of its box), its centroid at `(0, 2 / 5)`.
    #[test]
    fn a_parabola_has_its_closed_form_length_area_and_centroid() {
        let f = parabola();
        let root2 = 2.0_f64.sqrt();
        let len = 2.0 * (root2 + fmath::ln(1.0 + root2));
        assert!((f.length() - len).abs() < 1e-13, "{}", f.length() - len);
        let (a2, mx2, my2) = f.green();
        assert!((a2 / 2.0 - 8.0 / 3.0).abs() < 1e-14, "{a2}");
        assert!(
            (mx2 / a2).abs() < 1e-14 && (my2 / a2 - 0.4).abs() < 1e-14,
            "{mx2} {my2}"
        );
    }

    /// A quarter of the ellipse of half axes 3 and 2, about `(1, -2)` and turned by 0.4, with
    /// the two radii back to its centre: area `3π / 2`, its centroid `4 a / 3π` along each
    /// axis from the centre.
    #[test]
    fn a_quarter_ellipse_has_its_closed_form_area_and_centroid() {
        let (s, c) = fmath::sin_cos(0.4);
        let (ex, ey) = (Vec2::new(c, s), Vec2::new(-s, c));
        let centre = p(1.0, -2.0);
        let f = Free::Ellipse {
            c: centre,
            u: ex * 3.0,
            v: ey * 2.0,
            from: 0.0,
            sweep: FRAC_PI_2,
        };
        let (a, b) = (f.point(0.0), f.point(1.0));
        let (g0, g1, g2) = f.green();
        let (l0, l1, l2) = line_green(b, centre);
        let (k0, k1, k2) = line_green(centre, a);
        let area = (g0 + l0 + k0) / 2.0;
        assert!((area - 1.5 * PI).abs() < 1e-13, "{area}");
        let m = Vec2::new((g1 + l1 + k1) / 2.0, (g2 + l2 + k2) / 2.0) / area;
        let want = centre + ex * (4.0 * 3.0 / (3.0 * PI)) + ey * (4.0 * 2.0 / (3.0 * PI));
        assert!((p(m.x, m.y) - want).length() < 1e-13, "{m:?}");
        // A quarter of a circle is a quarter of its circumference long.
        let circle = Free::Ellipse {
            c: centre,
            u: ex * 3.0,
            v: ey * 3.0,
            from: 0.3,
            sweep: -FRAC_PI_2,
        };
        assert!((circle.length() - 1.5 * PI).abs() < 1e-13);
        assert!((circle.param_at(0.3, circle.length()) - 0.3).abs() < 1e-12);
    }

    /// The share of the length is found, a cut's halves add up to the whole and meet at the
    /// cut, and the point nearest a point on the curve is that point.
    #[test]
    fn a_free_segment_is_cut_and_found_by_its_length() {
        let f = parabola();
        let l = f.length();
        for t in [0.1, 0.25, 0.5, 0.9] {
            let s = f.param_at(t, l);
            assert!((f.length_to(s) - t * l).abs() < 1e-11 * l, "{t}");
            let (a, b) = f.split(s);
            assert!((a.length() + b.length() - l).abs() < 1e-12, "{t}");
            assert_eq!(a.point(1.0), b.point(0.0));
            assert!((a.point(1.0) - f.point(s)).length() < 1e-14);
            assert!((f.nearest(f.point(s)) - s).abs() < 1e-9, "{t}");
            // Off the curve along its normal, the foot is the same point.
            let n = f.tangent(s);
            let off = f.point(s) + Vec2::new(-n.y, n.x) * 0.1;
            assert!((f.nearest(off) - s).abs() < 1e-9, "{t}");
        }
        let r = f.reversed();
        assert!((r.length() - l).abs() < 1e-14);
        assert_eq!(r.point(0.0), f.point(1.0));
    }
}
