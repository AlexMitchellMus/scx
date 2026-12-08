// Written for solidcorex. Apache-2.0.
//! A curve's part of a plane region's area vector: `∫ (C(t) - O) × C'(t) dt` over an
//! extent (the pin's `offset_executive::step_gaps::curved_area_vector`, ported for every
//! kind).
//!
//! A closed boundary's parts sum to twice its area vector (Green's theorem); a straight side
//! `p q` gives `(p - O) × (q - O)`, Newell's term. A cap whose corners alone are collinear
//! can still bound an area where a side is curved (an arc and its chord), so the cap's area
//! test sums the curved sides' parts (the pin's `cap_gap_polygon`).
//!
//! - **Line, circle, ellipse, parabola, hyperbola:** in closed form. Each kind is
//!   `C(t) = o + P(t)`, `P` in the frame's `x`, `y`, so
//!   `∫ (C - O) × C' dt = (o - O) × (C(t1) - C(t0)) + ∫ P × P' dt`, and `P × P'` is
//!   `a b (x × y)` for `P = a cos t x + b sin t y` (a circle, an ellipse) and
//!   `P = a cosh t x + b sinh t y` (a hyperbola: `cosh² - sinh² = 1`), `-a b t² (x × y)` for
//!   `P = a t² x + b t y` (a parabola), and zero for a line. Every term is evaluated in
//!   outward-rounded intervals ([`Ivl`]), so the rounding is enclosed, not counted. The pin
//!   took none of these kinds (its sections are B-splines; a rational one gave no part).
//! - **NURBS, non-rational:** the pin's sum over the Bezier pieces of the curve moved by
//!   `-O` and cut to the extent: a piece of degree `n` with control points `Q_i` gives
//!   `Σ_i Σ_k ½ C(n, i) C(n - 1, k) / C(2n - 1, i + k) · Q_i × (Q_(k+1) - Q_k)`, from
//!   `Q' = n Σ_k (Q_(k+1) - Q_k) b_k^(n-1)` and
//!   `∫ b_i^n b_k^(n-1) dt = C(n, i) C(n - 1, k) / (2n C(2n - 1, i + k))`. The move rounds
//!   each coordinate once (`γ_1` of the largest moved coordinate `M`) and the cut's `I` knot
//!   insertions carry `γ_(12 (I + 1))` of `2 M` (the pin's count, after its
//!   `nurbs::crv_deviation`): with `e` their sum each control point is within `2 e` of its
//!   exact place. The points enter the sum as intervals that wide, the sum in intervals.
//! - **NURBS, rational:** no part (the pin's `None`): the integrand is no polynomial.

use std::sync::Arc;

use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_nurbs::bezier::{bezier_spans, binomial};

use crate::Curve;

/// A curve's part of a closed boundary's area vector ([`Curve::area_part`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AreaPart {
    /// `∫ (C(t) - O) × C'(t) dt` over the extent: its part of twice the area vector.
    pub twice_area: Vec3,
    /// A bound on how far `twice_area` stands from the exact integral, every rounding
    /// counted.
    pub rounding: f64,
    /// No less than the curve's length over the extent (the pin's perimeter term: a
    /// B-spline's control polygon, an analytic kind's certified length bracket's top).
    pub length: f64,
}

/// The vector of intervals' middles, and the length of their half widths (rounded up): an
/// enclosure read as a value and a bound on its distance from every point of the box.
fn settled(v: Vec3<Ivl>) -> (Vec3, f64) {
    let half = |i: Ivl| scx_num::interval::round_up(0.5 * (i.hi - i.lo));
    let r = Vec3::new(half(v.x), half(v.y), half(v.z)).length();
    (
        Vec3::new(v.x.mid(), v.y.mid(), v.z.mid()),
        r * (1.0 + gamma(2)),
    )
}

fn lift(v: Vec3) -> Vec3<Ivl> {
    v.map(Ivl::from)
}

impl Curve {
    /// The curve's part of a closed boundary's area vector about `about` over `over`: the
    /// integral `∫ (C(t) - O) × C'(t) dt` (module docs). `None` for a rational NURBS curve, an
    /// extent past a NURBS curve's domain or one the cut refuses, a degree past the binomial
    /// table, and numbers not finite: the part is then not bounded.
    #[must_use]
    pub fn area_part(&self, about: Point3, over: Extent1d) -> Option<AreaPart> {
        let (t0, t1) = (over.min(), over.max());
        let part = match self {
            Self::Line(l) => {
                let d = l.direction();
                let o = lift(l.origin() - about);
                let swept = lift(d) * (Ivl::from(t1) - Ivl::from(t0));
                let (twice_area, rounding) = settled(o.cross(swept));
                let length = scx_num::interval::round_up(d.length() * (t1 - t0)) * (1.0 + gamma(2));
                AreaPart {
                    twice_area,
                    rounding,
                    length,
                }
            }
            Self::Circle(c) => {
                let r = c.radius().mm();
                let b = r * c.sense().sign();
                let ends = |t: Ivl| c.point_over(t);
                conic(
                    c.frame(),
                    about,
                    (t0, t1),
                    &ends,
                    Ivl::from(r) * Ivl::from(b) * span(t0, t1),
                )?
                .with_length(self, over)?
            }
            Self::Ellipse(e) => {
                let (a, b) = (e.semi_x().mm(), e.semi_y().mm() * e.sense().sign());
                let ends = |t: Ivl| e.point_over(t);
                conic(
                    e.frame(),
                    about,
                    (t0, t1),
                    &ends,
                    Ivl::from(a) * Ivl::from(b) * span(t0, t1),
                )?
                .with_length(self, over)?
            }
            Self::Hyperbola(h) => {
                let (a, b) = (h.semi_x().mm(), h.semi_y().mm() * h.sense().sign());
                let ends = |t: Ivl| h.point_over(t);
                conic(
                    h.frame(),
                    about,
                    (t0, t1),
                    &ends,
                    Ivl::from(a) * Ivl::from(b) * span(t0, t1),
                )?
                .with_length(self, over)?
            }
            Self::Parabola(p) => {
                let f = p.focal().mm();
                let (a, b) = (f, 2.0 * f * p.sense().sign());
                let cube = |t: f64| Ivl::from(t) * Ivl::from(t) * Ivl::from(t);
                let k = Ivl::from(0.0)
                    - Ivl::from(a) * Ivl::from(b) * (cube(t1) - cube(t0)) / Ivl::from(3.0);
                let ends = |t: Ivl| p.point_over(t);
                conic(p.frame(), about, (t0, t1), &ends, k)?.with_length(self, over)?
            }
            Self::Nurbs(n) => polynomial(n, about, over)?,
        };
        let finite = part.twice_area.length().is_finite()
            && part.rounding.is_finite()
            && part.length.is_finite();
        finite.then_some(part)
    }
}

/// `t1 - t0` as an interval.
fn span(t0: f64, t1: f64) -> Ivl {
    Ivl::from(t1) - Ivl::from(t0)
}

/// The part of `o + P(t)` over `[t0, t1]` (module docs): `(o - O) × (C(t1) - C(t0))` plus
/// `k (x × y)`, `k = ∫ P × P'` along `x × y`; the length is filled in after.
fn conic(
    frame: &Frame,
    about: Point3,
    (t0, t1): (f64, f64),
    point_over: &dyn Fn(Ivl) -> Point3<Ivl>,
    k: Ivl,
) -> Option<AreaPart> {
    let o = lift(frame.origin() - about);
    let chord = point_over(Ivl::from(t1)) - point_over(Ivl::from(t0));
    let turn = lift(frame.x().as_vec()).cross(lift(frame.y().as_vec())) * k;
    let (twice_area, rounding) = settled(o.cross(chord) + turn);
    Some(AreaPart {
        twice_area,
        rounding,
        length: 0.0,
    })
}

impl AreaPart {
    /// The part with its length: the top of the curve's certified length bracket over `over`.
    fn with_length(self, curve: &Curve, over: Extent1d) -> Option<Self> {
        let bracket = curve.length_bracket(over, 0.0).ok()?;
        Some(Self {
            length: bracket.upper,
            ..self
        })
    }
}

/// The pin's sum for a non-rational NURBS curve (module docs).
fn polynomial(n: &Arc<NurbsCurve<3>>, about: Point3, over: Extent1d) -> Option<AreaPart> {
    if n.is_rational() {
        return None;
    }
    let degree = n.degree();
    if degree == 0 {
        return None;
    }
    let moved: Vec<[f64; 3]> = n
        .points()
        .iter()
        .map(|p| [p[0] - about.x, p[1] - about.y, p[2] - about.z])
        .collect();
    let largest = moved.iter().flatten().fold(0.0_f64, |m, &c| m.max(c.abs()));
    let moved = Arc::new(NurbsCurve::new(n.knot_vector().clone(), moved, None).ok()?);
    let Curve::Nurbs(cut) = Curve::Nurbs(Arc::clone(&moved)).restrict(over).ok()? else {
        return None;
    };
    let pieces = bezier_spans(&cut)?;
    // Knots inserted: the cut's, at most `degree + 1` at each end where it cuts, and the
    // pieces' joined knot vector's past the cut curve's, `2 (n + 1) + (s - 1) n` (the pin's
    // count).
    let at_ends = if Arc::ptr_eq(&cut, &moved) {
        0
    } else {
        2 * (degree + 1)
    };
    let joined = pieces
        .len()
        .saturating_sub(1)
        .saturating_mul(degree)
        .saturating_add(2 * (degree + 1));
    let inserted = joined
        .saturating_sub(cut.knots().len())
        .saturating_add(at_ends);
    let e =
        gamma(1) * largest + gamma(inserted.saturating_add(1).saturating_mul(12)) * 2.0 * largest;
    let wide = |p: [f64; 3]| {
        let w = |x: f64| Ivl::checked(x - 2.0 * e, x + 2.0 * e);
        Vec3::new(w(p[0]), w(p[1]), w(p[2]))
    };
    let mut sum = Vec3::splat(Ivl::from(0.0));
    let mut length = 0.0_f64;
    for piece in &pieces {
        if piece.len() != degree + 1 {
            return None;
        }
        let q: Vec<Vec3<Ivl>> = piece.iter().map(|(p, _)| wide(*p)).collect();
        for (a, b) in piece.iter().zip(piece.iter().skip(1)) {
            let d = Vec3::from(b.0) - Vec3::from(a.0);
            length += d.length() + 4.0 * e * 3.0_f64.sqrt();
        }
        for (i, qi) in q.iter().enumerate() {
            for (k, (qk, qk1)) in q.iter().zip(q.iter().skip(1)).enumerate() {
                let c = Ivl::from(0.5)
                    * Ivl::from(binomial(degree, i)?)
                    * Ivl::from(binomial(degree - 1, k)?)
                    / Ivl::from(binomial(2 * degree - 1, i + k)?);
                sum = sum + qi.cross(*qk1 - *qk) * c;
            }
        }
    }
    let (twice_area, rounding) = settled(sum);
    Some(AreaPart {
        twice_area,
        rounding,
        length: length * (1.0 + gamma(pieces.len().saturating_mul(degree).saturating_add(4))),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::frame::Sense;
    use scx_num::units::Length;
    use scx_nurbs::KnotVector;

    use crate::{Circle, Line};

    fn spline(points: &[[f64; 3]], degree: usize, knots: &[f64]) -> Curve {
        let k = KnotVector::new(degree, knots.to_vec()).unwrap();
        Curve::Nurbs(Arc::new(NurbsCurve::new(k, points.to_vec(), None).unwrap()))
    }

    /// The pin's `a_curved_side_bounds_area_its_corners_do_not` (`step_gaps`, review
    /// r4674266724): an arc from `(0, 0)` to `(2, 0)` through height 1 (a parabola, control
    /// point `(1, 2)`), closed back along its chord, bounds `4/3` (two thirds of base times
    /// height), though its corners are collinear. A polyline's part is Newell's sum.
    #[test]
    fn a_curved_side_bounds_area_its_corners_do_not() {
        let origin = Point3::new(0.0, 0.0, 0.0);
        let arc = spline(
            &[[0.0, 0.0, 0.0], [1.0, 2.0, 0.0], [2.0, 0.0, 0.0]],
            2,
            &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        );
        let whole = Extent1d::new(0.0, 1.0).unwrap();
        let part = arc.area_part(origin, whole).unwrap();
        // the arc runs clockwise about +z, and the chord back through the origin adds nothing
        assert!((part.twice_area - Vec3::new(0.0, 0.0, -8.0 / 3.0)).length() <= 1.0e-14);
        assert!(part.rounding > 0.0 && part.rounding < 1.0e-12, "{part:?}");
        assert!(part.length >= 2.0 * 5.0_f64.sqrt() - 1.0e-12);
        // a polyline (degree 1) gives Newell's sum: (0,0) (1,1) (2,0) twice -2 about z
        let polyline = spline(
            &[[0.0, 0.0, 0.0], [1.0, 1.0, 0.0], [2.0, 0.0, 0.0]],
            1,
            &[0.0, 0.0, 0.5, 1.0, 1.0],
        );
        let part = polyline.area_part(origin, whole).unwrap();
        assert!((part.twice_area - Vec3::new(0.0, 0.0, -2.0)).length() <= 1.0e-14);
    }

    /// A circle's half turn about its centre sweeps `π r²` twice-area along its axis; about
    /// a point of its own, `π r² / 2 · 2` plus the chord's moment. The cut of a spline to an
    /// extent is the part of the cut.
    #[test]
    fn closed_forms_and_cuts_give_green_s_parts() {
        let frame = Frame::new(
            Point3::new(1.0, 2.0, 3.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let r = 2.0;
        let circle = Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap());
        let half = Extent1d::new(0.0, core::f64::consts::PI).unwrap();
        let part = circle.area_part(Point3::new(1.0, 2.0, 3.0), half).unwrap();
        let want = core::f64::consts::PI * r * r;
        assert!(
            (part.twice_area - Vec3::new(0.0, 0.0, want)).length() <= 1.0e-13,
            "{part:?}"
        );
        assert!(
            part.length >= core::f64::consts::PI * r
                && part.length <= core::f64::consts::PI * r + 1.0e-9
        );
        // about the arc's start (3, 2, 3): the half disc twice plus nothing for the chord
        // back (it passes through the start), = pi r^2 again
        let part = circle.area_part(Point3::new(3.0, 2.0, 3.0), half).unwrap();
        assert!(
            (part.twice_area - Vec3::new(0.0, 0.0, want)).length() <= 1.0e-13,
            "{part:?}"
        );
        // reversed, the part changes sign
        let back = circle.reversed();
        let neg = Extent1d::new(-core::f64::consts::PI, 0.0).unwrap();
        let part = back.area_part(Point3::new(3.0, 2.0, 3.0), neg).unwrap();
        assert!(
            (part.twice_area + Vec3::new(0.0, 0.0, want)).length() <= 1.0e-13,
            "{part:?}"
        );
        // a line's part is Newell's term
        let line =
            Curve::Line(Line::new(Point3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)).unwrap());
        let part = line
            .area_part(Point3::new(0.0, 0.0, 0.0), Extent1d::new(0.0, 2.0).unwrap())
            .unwrap();
        assert!(
            (part.twice_area - Vec3::new(0.0, 0.0, 2.0)).length() <= 1.0e-15,
            "{part:?}"
        );
        // a polyline cut to its second leg: (1,1) to (2,0) about the origin, -2 along z
        let polyline = spline(
            &[[0.0, 0.0, 0.0], [1.0, 1.0, 0.0], [2.0, 0.0, 0.0]],
            1,
            &[0.0, 0.0, 0.5, 1.0, 1.0],
        );
        let part = polyline
            .area_part(Point3::new(0.0, 0.0, 0.0), Extent1d::new(0.5, 1.0).unwrap())
            .unwrap();
        assert!(
            (part.twice_area - Vec3::new(0.0, 0.0, -2.0)).length() <= 1.0e-14,
            "{part:?}"
        );
        // a rational curve has no part
        let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let rational = Curve::Nurbs(Arc::new(
            NurbsCurve::new(
                k,
                vec![[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]],
                Some(vec![1.0, 0.5_f64.sqrt(), 1.0]),
            )
            .unwrap(),
        ));
        assert!(
            rational
                .area_part(Point3::new(0.0, 0.0, 0.0), Extent1d::new(0.0, 1.0).unwrap())
                .is_none()
        );
    }
}
