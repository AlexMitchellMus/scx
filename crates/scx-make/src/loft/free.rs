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

//! The free-form segments of a loft section (task PF19-a3; hyperbola arcs and Béziers of
//! degree 4 to 9, swap seg2): conic arcs and polynomial Béziers, each over its own parameter
//! `s` in `[0, 1]`.
//!
//! - **An ellipse arc** is `c + u cos φ + v sin φ`, `φ = from + s sweep`: an affine image of a
//!   circular arc, so it maps, moves and splits by its angle as an arc does.
//! - **A hyperbola arc** is `c + u cosh φ + v sinh φ` likewise: the affine image of an arc of
//!   the unit hyperbola, split by its hyperbolic angle (the pin's `Seg2::Conic` past weight 1).
//! - **A Bézier** (a cubic, or degree 4 to 9) is its Bernstein form, split by de Casteljau.
//!
//! None's length is proportional to its parameter: the length is summed by eight-point
//! Gauss-Legendre on [`PIECES`] equal pieces of the parameter (the pin's), and the parameter
//! at a share of the length found by Newton's method inside a bisection bracket, to
//! [`LENGTH_TOL`] of the length (the pin's `param_at`). Areas and first moments (Green's
//! terms) are exact: a conic arc's from its antiderivatives, a Bézier's integrands are
//! polynomials of degree at most `3 n - 1`, which the eight-point rule on `[0, 1]` sums exactly
//! up to degree 5 and the sixteen-point rule above.

use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector2d::{Point2, Vec2};
use scx_planar::{MAX_BEZIER_CTRL, Segment};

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

/// The sixteen-point Gauss-Legendre rule on `[-1, 1]`: exact for polynomials of degree 31,
/// so for a Bézier's Green's terms up to degree [`MAX_BEZIER_DEGREE`](scx_planar::MAX_BEZIER_DEGREE) (degree `3 n - 1`).
const GAUSS_16: [(f64, f64); 16] = [
    (-0.989_400_934_991_649_9, 0.027_152_459_411_754_096),
    (-0.944_575_023_073_232_6, 0.062_253_523_938_647_894),
    (-0.865_631_202_387_831_8, 0.095_158_511_682_492_79),
    (-0.755_404_408_355_003, 0.124_628_971_255_533_88),
    (-0.617_876_244_402_643_8, 0.149_595_988_816_576_74),
    (-0.458_016_777_657_227_37, 0.169_156_519_395_002_54),
    (-0.281_603_550_779_258_9, 0.182_603_415_044_923_58),
    (-0.095_012_509_837_637_44, 0.189_450_610_455_068_5),
    (0.095_012_509_837_637_44, 0.189_450_610_455_068_5),
    (0.281_603_550_779_258_9, 0.182_603_415_044_923_58),
    (0.458_016_777_657_227_37, 0.169_156_519_395_002_54),
    (0.617_876_244_402_643_8, 0.149_595_988_816_576_74),
    (0.755_404_408_355_003, 0.124_628_971_255_533_88),
    (0.865_631_202_387_831_8, 0.095_158_511_682_492_79),
    (0.944_575_023_073_232_6, 0.062_253_523_938_647_894),
    (0.989_400_934_991_649_9, 0.027_152_459_411_754_096),
];

/// How far above 1 a hyperbola's middle weight must be for its centre to be worked out:
/// `conic_ellipse`'s margin below 1 (scx-planar `recognition.rs`), mirrored. Nearer 1 the
/// centre runs off to infinity as the arc nears a parabola.
const NEAR_PARABOLA: f64 = 1e-6;

/// The control points of a polynomial Bézier of degree 3 to [`MAX_BEZIER_DEGREE`](scx_planar::MAX_BEZIER_DEGREE), held
/// inline.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Controls {
    count: usize,
    p: [Point2; MAX_BEZIER_CTRL],
}

impl Controls {
    /// The Bézier of `points`; `None` unless there are 4 to [`MAX_BEZIER_CTRL`].
    pub(super) fn new(points: &[Point2]) -> Option<Self> {
        if !(4..=MAX_BEZIER_CTRL).contains(&points.len()) {
            return None;
        }
        let mut p = [Point2::new(0.0, 0.0); MAX_BEZIER_CTRL];
        for (slot, &q) in p.iter_mut().zip(points) {
            *slot = q;
        }
        Some(Self {
            count: points.len(),
            p,
        })
    }

    /// The control points, one more than the degree.
    pub(super) fn points(&self) -> &[Point2] {
        self.p.get(..self.count).unwrap_or(&[])
    }

    /// The degree.
    pub(super) const fn degree(&self) -> usize {
        self.count.saturating_sub(1)
    }

    fn map(&self, f: impl Fn(Point2) -> Point2) -> Self {
        let mut p = self.p;
        for q in p.iter_mut().take(self.count) {
            *q = f(*q);
        }
        Self {
            count: self.count,
            p,
        }
    }

    /// The control points' differences `p[i + 1] - p[i]`, `order` times over.
    fn differences(&self, order: usize) -> ([Vec2; MAX_BEZIER_CTRL], usize) {
        let mut d = [Vec2::ZERO; MAX_BEZIER_CTRL];
        for (slot, q) in d.iter_mut().zip(self.points()) {
            *slot = q.to_vec();
        }
        let mut n = self.count;
        for _ in 0..order {
            n = n.saturating_sub(1);
            for i in 0..n {
                if let (Some(&a), Some(&b)) = (d.get(i), d.get(i + 1))
                    && let Some(slot) = d.get_mut(i)
                {
                    // `(b - a)` of points, as `p[i + 1] - p[i]` reads them
                    *slot = b.to_point() - a.to_point();
                }
            }
        }
        (d, n)
    }
}

// perf: the general Bézier (any count, its controls copied per evaluation) costs a cubic more
// than the old four-point closed form: measured +2.0% on the cubic loft test, +0.35% on
// loft_runs, +66% (1.7M -> 2.8M instructions) on loft_handles::a_profile_is_read; swap seg2
/// `Σ b[i] B_i(s)`, `B_i` the Bernstein polynomials of degree `b.len() - 1`, each weight
/// `C(n, i) (1 - s)^(n - i) s^i` formed left to right (for a cubic, the terms
/// `r r r, 3 r r s, 3 r s s, s s s` of `r = 1 - s`).
fn bernstein(b: &[Vec2], s: f64) -> Vec2 {
    let n = b.len().saturating_sub(1);
    let r = 1.0 - s;
    let mut c = 1.0;
    let mut sum = Vec2::ZERO;
    for (i, &q) in b.iter().enumerate() {
        let mut w = c;
        for _ in i..n {
            w *= r;
        }
        for _ in 0..i {
            w *= s;
        }
        sum += q * w;
        c = c * (n - i) as f64 / (i + 1) as f64;
    }
    sum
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
    /// `c + u cosh φ + v sinh φ`, `φ` from `from` through `sweep` (signed): an arc of one
    /// branch of a hyperbola, `c` its centre.
    Hyperbola {
        c: Point2,
        u: Vec2,
        v: Vec2,
        from: f64,
        sweep: f64,
    },
    /// The polynomial Bézier of its controls, of degree 3 to [`MAX_BEZIER_DEGREE`](scx_planar::MAX_BEZIER_DEGREE).
    Bezier(Controls),
}

impl Free {
    /// An ellipse arc, a hyperbola arc, a cubic or a Bézier as a free-form segment; `None`
    /// for any other kind, for a hyperbola within [`NEAR_PARABOLA`] of a parabola, and for a
    /// held conic below weight 1 (an ellipse arc whose axes [`Segment::conic`] could not
    /// certify: working them out here would claim what that certificate refused, PF1614).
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
            Segment::Conic {
                start,
                apex,
                end,
                weight,
            } => Self::hyperbola(start, apex, end, weight),
            Segment::Cubic { start, c1, c2, end } => {
                Controls::new(&[start, c1, c2, end]).map(Self::Bezier)
            }
            Segment::Bezier(ref b) => Controls::new(b.controls()).map(Self::Bezier),
            _ => None,
        }
    }

    /// The cubic Bézier of `p`.
    #[cfg(test)]
    pub(super) fn cubic(p: [Point2; 4]) -> Self {
        let mut all = [Point2::new(0.0, 0.0); MAX_BEZIER_CTRL];
        for (slot, q) in all.iter_mut().zip(p) {
            *slot = q;
        }
        Self::Bezier(Controls { count: 4, p: all })
    }

    /// The hyperbola arc of the rational quadratic `start, apex, end` of middle weight `w`
    /// (above 1), in closed form: with `w = cosh h` and `m` the chord's middle, the centre is
    /// `c = m + (apex - m) w² / (w² - 1)` and the arc is `c + u cosh φ + v sinh φ` over
    /// `[-h, h]`, `u = (m - c) / w` and `v = (end - start) / (2 sinh h)`: the hyperbolic twin
    /// of an ellipse arc's rational form (The NURBS Book §7.5, `w = cos h` there). `None`
    /// for a weight not above `1 + NEAR_PARABOLA` or an arc not finite.
    fn hyperbola(start: Point2, apex: Point2, end: Point2, w: f64) -> Option<Self> {
        if !(w.is_finite() && w > 1.0 + NEAR_PARABOLA) {
            return None;
        }
        let m = start + (end - start) * 0.5;
        let sh2 = (w - 1.0) * (w + 1.0);
        let sh = sh2.sqrt();
        let c = m + (apex - m) * (w * w / sh2);
        let u = (m - c) / w;
        let v = (end - start) / (2.0 * sh);
        let h = fmath::ln(w + sh);
        let finite = [c.x, c.y, u.x, u.y, v.x, v.y, h]
            .iter()
            .all(|x| x.is_finite());
        finite.then_some(Self::Hyperbola {
            c,
            u,
            v,
            from: -h,
            sweep: 2.0 * h,
        })
    }

    /// The degree of the segment's exact rational form: 2 for a conic arc, a Bézier's own.
    pub(super) const fn degree(&self) -> usize {
        match *self {
            Self::Ellipse { .. } | Self::Hyperbola { .. } => 2,
            Self::Bezier(k) => k.degree(),
        }
    }

    /// The segment as a [`Segment`] from `a` to `b` (its given ends); `None` only where
    /// [`Segment::conic`] or [`Segment::bezier`] refuses (a point not finite).
    pub(super) fn segment(&self, a: Point2, b: Point2) -> Option<Segment> {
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
                Some(Segment::ellipse(c, u, ratio, [a, b], sense))
            }
            Self::Hyperbola {
                c,
                u,
                v,
                from,
                sweep,
            } => {
                let (apex, w) = Self::hyperbola_span(c, u, v, from, sweep);
                Segment::conic(a, apex, b, w)
            }
            Self::Bezier(k) => match *k.points() {
                [_, p1, p2, _] => Some(Segment::cubic(a, p1, p2, b)),
                ref all => {
                    let mut ends = Controls::new(all)?;
                    let last = ends.count.saturating_sub(1);
                    if let (Some(s), true) = (ends.p.first_mut(), last > 0) {
                        *s = a;
                    }
                    if let Some(e) = ends.p.get_mut(last) {
                        *e = b;
                    }
                    Segment::bezier(ends.points())
                }
            },
        }
    }

    /// The rational quadratic span of the hyperbola arc `c + u cosh φ + v sinh φ`, `φ` from
    /// `from` through `sweep`: its apex, where the end tangents meet, at
    /// `c + (u cosh m + v sinh m) / cosh h` (`m` the middle angle, `h` half the sweep), and its
    /// middle weight `cosh h`.
    pub(super) fn hyperbola_span(
        c: Point2,
        u: Vec2,
        v: Vec2,
        from: f64,
        sweep: f64,
    ) -> (Point2, f64) {
        let w = fmath::cosh(sweep.abs() * 0.5);
        let (sh, ch) = fmath::sinh_cosh(from + sweep * 0.5);
        (c + (u * ch + v * sh) / w, w)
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
            Self::Hyperbola {
                c,
                u,
                v,
                from,
                sweep,
            } => Self::Hyperbola {
                c: point(c),
                u: vector(u),
                v: vector(v),
                from,
                sweep,
            },
            Self::Bezier(k) => Self::Bezier(k.map(point)),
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
            Self::Hyperbola {
                c,
                u,
                v,
                from,
                sweep,
            } => {
                let (sh, ch) = fmath::sinh_cosh(from + sweep * s);
                c + u * ch + v * sh
            }
            Self::Bezier(k) => {
                let (d, n) = k.differences(0);
                bernstein(d.get(..n).unwrap_or(&[]), s).to_point()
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
            Self::Hyperbola {
                u, v, from, sweep, ..
            } => {
                let (sh, ch) = fmath::sinh_cosh(from + sweep * s);
                (u * sh + v * ch) * sweep
            }
            Self::Bezier(k) => {
                let (d, n) = k.differences(1);
                bernstein(d.get(..n).unwrap_or(&[]), s) * k.degree() as f64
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
            Self::Hyperbola {
                u, v, from, sweep, ..
            } => {
                let (sh, ch) = fmath::sinh_cosh(from + sweep * s);
                (u * ch + v * sh) * (sweep * sweep)
            }
            Self::Bezier(k) => {
                let (d, n) = k.differences(2);
                let m = k.degree();
                bernstein(d.get(..n).unwrap_or(&[]), s) * (m * m.saturating_sub(1)) as f64
            }
        }
    }

    /// The unit tangent at `s`. Where the derivative is zero (a Bézier's control point
    /// repeated at an end), the limit of the tangent: toward the first control point apart
    /// from the start in the first half, from the last apart from the end in the second; else
    /// along the chord (the pin's `tangent`).
    pub(super) fn tangent(&self, s: f64) -> Vec2 {
        if let Some(t) = self.derivative(s).normalized() {
            return *t;
        }
        let chord = || (self.point(1.0) - self.point(0.0)).normalized();
        let found = match *self {
            Self::Bezier(k) => {
                let p = k.points();
                match (p.first(), p.last()) {
                    (Some(&p0), Some(_)) if s < 0.5 => {
                        p.iter().skip(1).find_map(|&q| (q - p0).normalized())
                    }
                    (Some(_), Some(&pn)) => {
                        p.iter().rev().skip(1).find_map(|&q| (pn - q).normalized())
                    }
                    _ => None,
                }
            }
            Self::Ellipse { .. } | Self::Hyperbola { .. } => chord(),
        };
        found.map_or(Vec2::new(1.0, 0.0), |t| *t)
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

    /// The segment cut at `s`: the part before and the part after, meeting at one point (a
    /// Bézier by de Casteljau).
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
            Self::Hyperbola {
                c,
                u,
                v,
                from,
                sweep,
            } => (
                Self::Hyperbola {
                    c,
                    u,
                    v,
                    from,
                    sweep: sweep * s,
                },
                Self::Hyperbola {
                    c,
                    u,
                    v,
                    from: from + sweep * s,
                    sweep: sweep * (1.0 - s),
                },
            ),
            Self::Bezier(k) => {
                let lerp = |a: Point2, b: Point2| a + (b - a) * s;
                let n = k.count;
                let (mut row, mut left, mut right) = (k.p, k.p, k.p);
                for level in 1..n {
                    for i in 0..n - level {
                        if let (Some(&a), Some(&b)) = (row.get(i), row.get(i + 1))
                            && let Some(slot) = row.get_mut(i)
                        {
                            *slot = lerp(a, b);
                        }
                    }
                    if let (Some(l), Some(&first)) = (left.get_mut(level), row.first()) {
                        *l = first;
                    }
                    let last = n - 1 - level;
                    if let (Some(r), Some(&q)) = (right.get_mut(last), row.get(last)) {
                        *r = q;
                    }
                }
                (
                    Self::Bezier(Controls { count: n, p: left }),
                    Self::Bezier(Controls { count: n, p: right }),
                )
            }
        }
    }

    /// A bound on how far the segment reaches from the origin of its coordinates.
    pub(super) fn reach(&self) -> f64 {
        match *self {
            Self::Ellipse { c, u, v, .. } => c.to_vec().length() + u.length() + v.length(),
            Self::Hyperbola {
                c,
                u,
                v,
                from,
                sweep,
            } => {
                let far = from.abs().max((from + sweep).abs());
                let (sh, ch) = fmath::sinh_cosh(far);
                c.to_vec().length() + u.length() * ch + v.length() * sh
            }
            Self::Bezier(k) => k
                .points()
                .iter()
                .map(|q| q.to_vec().length())
                .fold(0.0, f64::max),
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
            Self::Hyperbola {
                c,
                u,
                v,
                from,
                sweep,
            } => Self::Hyperbola {
                c,
                u,
                v,
                from: from + sweep,
                sweep: -sweep,
            },
            Self::Bezier(k) => {
                let mut p = k.p;
                if let Some(head) = p.get_mut(..k.count) {
                    head.reverse();
                }
                Self::Bezier(Controls { count: k.count, p })
            }
        }
    }

    /// Green's terms, as [`Piece`](super::section::Piece)'s: `∮ x dy - y dx` (twice the signed
    /// area swept from the origin), `∮ x² dy` and `-∮ y² dx` (twice the first moments).
    /// A conic arc's are in closed form; a Bézier's integrands are polynomials of degree at
    /// most `3 n - 1` (`n` its degree), which [`GAUSS_8`] sums exactly up to degree 5 and
    /// [`GAUSS_16`] above.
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
            Self::Hyperbola {
                c,
                u,
                v,
                from,
                sweep,
            } => {
                let (t0, t1) = (from, from + sweep);
                let (s0, c0) = fmath::sinh_cosh(t0);
                let (s1, c1) = fmath::sinh_cosh(t1);
                let (dc, ds) = (c1 - c0, s1 - s0);
                let (dx, dy) = (u.x * dc + v.x * ds, u.y * dc + v.y * ds);
                // (u C + v S) x (u S + v C) = (u x v)(C² - S²) = u x v
                let area = c.x * dy - c.y * dx + cross(u, v) * sweep;
                // The antiderivatives' differences of the products of cosh and sinh. The
                // slope `u S + v C` is the ellipse's `v C - u S` with `u` negated, so the
                // ellipse's sums take `-u` in the slope and `-dc` for `∫ S`.
                let p = Powers {
                    cc: 0.5 * sweep + 0.5 * (s1 * c1 - s0 * c0),
                    ss: 0.5 * (s1 * c1 - s0 * c0) - 0.5 * sweep,
                    cs: 0.5 * (s1 * s1 - s0 * s0),
                    ccc: ds + (s1 * s1 * s1 - s0 * s0 * s0) / 3.0,
                    sss: (c1 * c1 * c1 - c0 * c0 * c0) / 3.0 - dc,
                    ccs: (c1 * c1 * c1 - c0 * c0 * c0) / 3.0,
                    css: (s1 * s1 * s1 - s0 * s0 * s0) / 3.0,
                    dc: -dc,
                    ds,
                };
                let mx = p.square_times_slope([c.x, u.x, v.x], [-u.y, v.y]);
                let my = -p.square_times_slope([c.y, u.y, v.y], [-u.x, v.x]);
                (area, mx, my)
            }
            Self::Bezier(k) => {
                let rule: &[(f64, f64)] = if 3 * k.degree() <= 16 {
                    &GAUSS_8
                } else {
                    &GAUSS_16
                };
                let (mut area, mut mx, mut my) = (0.0, 0.0, 0.0);
                for &(x, w) in rule {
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

    use scx_planar::Segment;

    use super::Free;

    fn p(x: f64, y: f64) -> Point2 {
        Point2::new(x, y)
    }

    /// The parabola `y = 1 - x² / 4` from `(2, 0)` to `(-2, 0)`: the quadratic Bézier
    /// `(2, 0), (0, 2), (-2, 0)` raised to a cubic.
    fn parabola() -> Free {
        Free::cubic([
            p(2.0, 0.0),
            p(2.0 / 3.0, 4.0 / 3.0),
            p(-2.0 / 3.0, 4.0 / 3.0),
            p(-2.0, 0.0),
        ])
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

    /// Green's terms by a fine composite Gauss sum, independent of the closed forms.
    fn summed(f: &Free) -> (f64, f64, f64) {
        let (mut a, mut mx, mut my) = (0.0, 0.0, 0.0);
        let pieces = 400.0;
        for k in 0..400_u32 {
            let (lo, hi) = (f64::from(k) / pieces, f64::from(k + 1) / pieces);
            for (x, w) in super::GAUSS_16 {
                let s = 0.5 * (lo + hi) + 0.5 * (hi - lo) * x;
                let (q, d) = (f.point(s), f.derivative(s));
                let w = w * 0.5 * (hi - lo);
                a += w * (q.x * d.y - q.y * d.x);
                mx += w * q.x * q.x * d.y;
                my -= w * q.y * q.y * d.x;
            }
        }
        (a, mx, my)
    }

    fn close(a: (f64, f64, f64), b: (f64, f64, f64), tol: f64) -> bool {
        (a.0 - b.0).abs() < tol && (a.1 - b.1).abs() < tol && (a.2 - b.2).abs() < tol
    }

    /// The hyperbola arc of the rational quadratic `(1, 0), (3, 2), (6, 1)` of weight 1.7 runs
    /// from end to end through its rational form's points, its span comes back as the same
    /// apex and weight, and its Green's terms in closed form match a fine sum.
    #[test]
    fn a_hyperbola_arc_is_its_rational_form() {
        let (a, apex, b, w) = (p(1.0, 0.0), p(3.0, 2.0), p(6.0, 1.0), 1.7);
        let seg = Segment::rational(a, apex, b, w).unwrap();
        let f = Free::of(&seg).unwrap();
        assert!((f.point(0.0) - a).length() < 1e-14 && (f.point(1.0) - b).length() < 1e-13);
        // Every point of the rational form is on the arc.
        for i in 0..=10 {
            let t = f64::from(i) / 10.0;
            let (b0, b1, b2) = ((1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t) * w, t * t);
            let q = p(
                (b0 * a.x + b1 * apex.x + b2 * b.x) / (b0 + b1 + b2),
                (b0 * a.y + b1 * apex.y + b2 * b.y) / (b0 + b1 + b2),
            );
            let s = f.nearest(q);
            assert!((f.point(s) - q).length() < 1e-12, "{i}");
        }
        let Some(Segment::Conic {
            apex: back, weight, ..
        }) = f.segment(a, b)
        else {
            panic!("not a hyperbola");
        };
        assert!((back - apex).length() < 1e-13 && (weight - w).abs() < 1e-14);
        assert!(
            close(f.green(), summed(&f), 1e-11),
            "{:?} {:?}",
            f.green(),
            summed(&f)
        );
        // Its parts and its reverse keep the terms.
        let (l, r) = f.split(0.3);
        let (gl, gr) = (l.green(), r.green());
        let g = f.green();
        assert!(close((gl.0 + gr.0, gl.1 + gr.1, gl.2 + gr.2), g, 1e-12));
        let back = f.reversed().green();
        assert!(close((-back.0, -back.1, -back.2), g, 1e-12));
        // Near a parabola the centre is not worked out.
        assert!(Free::of(&Segment::rational(a, apex, b, 1.0 + 1e-7).unwrap()).is_none());
    }

    /// Béziers of degree 5 and 9: the de Casteljau halves meet and sum to the whole, the
    /// derivatives are the differences', and the Green's terms are exact (16 points past
    /// degree 5) against a fine sum.
    #[test]
    fn high_degree_beziers_are_cut_and_summed_exactly() {
        for n in [5_usize, 9] {
            let pts: Vec<Point2> = (0..=n)
                .map(|i| {
                    let t = i as f64 / n as f64;
                    p(4.0 * t, fmath::sin(5.0 * t) + 0.3 * (i % 2) as f64)
                })
                .collect();
            let f = Free::Bezier(super::Controls::new(&pts).unwrap());
            assert_eq!(f.degree(), n);
            assert!(close(f.green(), summed(&f), 1e-12), "{n}");
            let (l, r) = f.split(0.4);
            assert_eq!(l.point(1.0), r.point(0.0));
            assert!((l.point(1.0) - f.point(0.4)).length() < 1e-14);
            assert!((l.point(0.5) - f.point(0.2)).length() < 1e-14);
            let h = 1e-6;
            let d = (f.point(0.6 + h) - f.point(0.6 - h)) / (2.0 * h);
            assert!((d - f.derivative(0.6)).length() < 1e-7, "{n}");
            let dd = (f.derivative(0.6 + h) - f.derivative(0.6 - h)) / (2.0 * h);
            assert!((dd - f.second(0.6)).length() < 1e-5, "{n}");
            assert!((f.reversed().point(0.25) - f.point(0.75)).length() < 1e-14);
            let Some(Segment::Bezier(b)) = f.segment(pts[0], pts[n]) else {
                panic!("not a Bezier");
            };
            assert_eq!(b.controls(), &pts[..]);
        }
    }

    /// A cubic is evaluated by the same operations as before the general Bézier (the
    /// closed Bernstein terms `r r r, 3 r r s, 3 r s s, s s s`), bit for bit, so cubic lofts
    /// do not move.
    #[test]
    fn a_cubic_is_evaluated_bit_for_bit_as_before() {
        let f = parabola();
        let Free::Bezier(k) = f else { panic!() };
        let [p0, p1, p2, p3] = *k.points() else {
            panic!()
        };
        for i in 0..=16 {
            let s = f64::from(i) / 16.0 + 1e-3 * f64::from(i % 3);
            let r = 1.0 - s;
            let (b0, b1, b2, b3) = (r * r * r, 3.0 * r * r * s, 3.0 * r * s * s, s * s * s);
            let q = p(
                b0 * p0.x + b1 * p1.x + b2 * p2.x + b3 * p3.x,
                b0 * p0.y + b1 * p1.y + b2 * p2.y + b3 * p3.y,
            );
            assert_eq!(f.point(s), q);
            let (d0, d1, d2) = (p1 - p0, p2 - p1, p3 - p2);
            let d = (d0 * (r * r) + d1 * (2.0 * r * s) + d2 * (s * s)) * 3.0;
            assert_eq!(f.derivative(s), d);
            let (a, b) = ((p2 - p1) - (p1 - p0), (p3 - p2) - (p2 - p1));
            assert_eq!(f.second(s), (a * (1.0 - s) + b * s) * 6.0);
        }
    }
}
