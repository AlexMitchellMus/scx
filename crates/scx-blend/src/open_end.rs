// Written for solidcorex. Apache-2.0.
//! The end of a round at an open vertex whose free edges lie on no one plane (row `BCE5-1`,
//! the pin's `calc_fillet_end_with_lookup`, `fillet_geom/p6.rs`).
//!
//! The pin ends the round on a curve in its uv: from one rail's end to the other's, each on
//! its free edge, leaving each along that edge's tangent dropped into uv (toward the open
//! vertex at the first end, away from it at the second). The curve is its
//! `interpolate_endpts_and_tangents` (`fillet_geom/p1.rs`, [`uv_curve`]): a line where both
//! tangents run along the chord, a conic through the tangent lines' crossing where it lies
//! between the ends and not near either, else a cubic Hermite. That uv curve is the rib's
//! pcurve on the round; its 3D curve is its image ([`lift`]): exact on a plane (a chamfer),
//! whose uv is affine, and on every round with an exact NURBS form (a cylinder, a torus, an
//! exact net) by Bernstein composition (row `SD17`); only on a net with no exact form the
//! cubic fit of the image, certified against the net and recorded owing
//! [`Owed::OpenEndLift`]. The pin lifts it with `LiftCurve` to a tenth of its approximation
//! tolerance everywhere.
//!
//! The curve depends on the round's uv: it is the pin's where the round's uv is an affine
//! image of the pin's fillet surface's (a cylinder round whose quarter arc runs from rail to
//! rail, as `sheet_tube`'s arc-top tube), and the same construction in scx's uv otherwise.

use std::sync::Arc;

use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::trig::Trig;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Vec3;
use scx_nurbs::bezier::bezier_spans;
use scx_nurbs::fit::{CurveFn, Ended, FitAim, FitError, fit_within};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::NurbsSurface;
use scx_surface::Surface;

use crate::mixed::algebra::{self, Crv};

/// The pin's `EFF_ZERO` (`solidcore-kernel/src/math.rs`): the least chord, and the margin of
/// the conic test's sign.
const EFF_ZERO: f64 = 1.0e-12;

/// The pin's `EFF_ZERO_SQRT`: how near `t1 + t2` comes to zero for the conic to be a circular
/// arc.
const EFF_ZERO_SQRT: f64 = 1.0e-6;

/// The pin's share of the chord the tangent lines' crossing must lie past each end for a
/// conic, and the least ratio of the Hermite's two tangent lengths
/// (`interpolate_endpts_and_tangents`).
const NEAR: f64 = 0.1;

/// The pin's `interpolate_endpts_and_tangents` in uv, over `[0, 1]`: from `start` leaving
/// along `ds` to `end` arriving along `de`. The tangents are unitised (a zero one stays
/// zero); then
///
/// - a line where the ends are apart and both tangents run along the chord;
/// - where the tangent lines cross at parameters `t1` (from `start`) and `t2` (from `end`) of
///   opposite signs, each past [`NEAR`] of the chord: the conic with that crossing as its
///   middle control point, a circular arc (middle weight the cosine of the start tangent's
///   angle to the chord) where `t1 + t2` is within [`EFF_ZERO_SQRT`] of zero, else the
///   parabola;
/// - else the cubic Hermite with tangent lengths `|t1|` and `|t2|` (each at least [`NEAR`] of
///   the other) scaled to sum to the chord.
///
/// `None` where the tangent lines are parallel or a tangent is zero (the pin's
/// `line_line_closest_point` refusal), or the curve is not finite.
pub(crate) fn uv_curve(start: Point2, end: Point2, ds: Vec2, de: Vec2) -> Option<Curve2> {
    match interpolant(start, end, ds, de)? {
        Interpolant::Line => Line2::through(start, end).ok().map(Curve2::Line),
        Interpolant::Bezier { points, weights } => {
            let p = points.len().checked_sub(1)?;
            let knots: Vec<f64> = std::iter::repeat_n(0.0, p + 1)
                .chain(std::iter::repeat_n(1.0, p + 1))
                .collect();
            let knots = KnotVector::new(p, knots).ok()?;
            let points = points.iter().map(|q| [q.x, q.y]).collect();
            let curve = NurbsCurve::new(knots, points, weights).ok()?;
            Some(Curve2::Nurbs(Arc::new(curve)))
        }
    }
}

/// The pin's `interpolate_endpts_and_tangents` as one Bezier segment over `[0, 1]`
/// ([`uv_curve`] for the cases).
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum Interpolant {
    /// The straight line from start to end.
    Line,
    /// The conic (three points; weights only for the circular arc, end weights 1) or the
    /// cubic Hermite (four points).
    Bezier {
        /// The control points.
        points: Vec<Point2>,
        /// The weights, `None` where all are 1.
        weights: Option<Vec<f64>>,
    },
}

/// [`uv_curve`]'s curve as Bezier control points (shared with the concave N x N corner's side
/// on its plane face, `crate::mixed::concave_nxn`).
pub(crate) fn interpolant(start: Point2, end: Point2, ds: Vec2, de: Vec2) -> Option<Interpolant> {
    let unit = |v: Vec2| {
        let l = v.length();
        if l > 0.0 { v / l } else { v }
    };
    let (ds, de) = (unit(ds), unit(de));
    let chord = end - start;
    let dist = chord.length();
    // the pin's `is_colinear_with`: both tangents along the chord, either way
    if dist > EFF_ZERO {
        let c = chord / dist;
        if 1.0 - c.dot(ds).abs() < EFF_ZERO && 1.0 - c.dot(de).abs() < EFF_ZERO {
            return Some(Interpolant::Line);
        }
    }
    // the tangent lines' crossing, `start + t1 ds = end + t2 de`
    let cross = ds.x * de.y - ds.y * de.x;
    if cross * cross < EFF_ZERO * EFF_ZERO || cross.is_nan() {
        return None;
    }
    let t1 = (chord.x * de.y - chord.y * de.x) / cross;
    let t2 = (chord.x * ds.y - chord.y * ds.x) / cross;
    let conic = t1 * t2 < -EFF_ZERO && t1.abs() > NEAR * dist && t2.abs() > NEAR * dist;
    let (points, weights) = if conic {
        let mid = start + ds * t1;
        let weights = ((t1 + t2).abs() < EFF_ZERO_SQRT).then(|| {
            // the arc's middle weight, the cosine of the start tangent's angle to the chord
            let w = (chord / dist).dot(ds).clamp(-1.0, 1.0);
            vec![1.0, w, 1.0]
        });
        (vec![start, mid, end], weights)
    } else {
        let (mut a1, mut a2) = (t1.abs(), t2.abs());
        if a1 < a2 * NEAR {
            a1 = a2 * NEAR;
        }
        if a2 < a1 * NEAR {
            a2 = a1 * NEAR;
        }
        let sum = a1 + a2;
        let (v0, v1) = (ds * (dist * a1 / sum), de * (dist * a2 / sum));
        (vec![start, start + v0 / 3.0, end - v1 / 3.0, end], None)
    };
    let finite = points.iter().all(|q| q.x.is_finite() && q.y.is_finite())
        && weights.iter().flatten().all(|w| w.is_finite());
    finite.then_some(Interpolant::Bezier { points, weights })
}

/// `t` dropped into the uv of `surface` at `uv`: the `(a, b)` with `a S_u + b S_v` nearest
/// `t` (least squares on the partials), as the pin's `drop_vectors_at`. `None` where the
/// partials are not read or are parallel.
pub(crate) fn dropped(surface: &Surface, uv: Point2, t: Vec3) -> Option<Vec2> {
    let j = surface.jet::<1>(uv, [Approach::Above; 2]);
    let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
    let (a, b, c) = (su.dot(su), su.dot(sv), sv.dot(sv));
    let (p, q) = (su.dot(t), sv.dot(t));
    let det = a * c - b * b;
    if det.abs() <= EFF_ZERO * a * c || det.is_nan() {
        return None;
    }
    let v = Vec2::new((c * p - b * q) / det, (a * q - b * p) / det);
    (v.x.is_finite() && v.y.is_finite()).then_some(v)
}

/// Why [`lift`] gives no curve.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum LiftMiss {
    /// The image is not built: a curve that is not a line or a NURBS, a round with no NURBS
    /// form over the curve's box, or a fit not certified within its aim.
    Unbuilt,
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The build was stopped.
    Stopped,
}

/// The 3D curve of `uv` over `over` on `surface` (a rib's pcurve on its round), and its
/// record where it is a fit:
///
/// - on a plane its exact image (a line's line, a NURBS's control points carried over, the
///   plane's uv being affine), no record;
/// - on a round whose NURBS form over the curve's box is exact (an analytic round, a net that
///   is exact) its exact image by Bernstein composition (row `SD17`, [`image`]), no record;
/// - else (a procedural round with no exact net) the cubic fit of `t -> N(uv(t))`
///   ([`fit_within`], through its end points) with a certified same-parameter bound within
///   half `tol` of the net `N`, recorded at that bound plus the net's own and owing
///   [`Owed::OpenEndLift`].
///
/// # Errors
///
/// [`LiftMiss::Unbuilt`], [`LiftMiss::Exhausted`] and [`LiftMiss::Stopped`].
pub(crate) fn lift(
    surface: &Surface,
    uv: &Curve2,
    over: Extent1d,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Curve, Option<Arc<Recorded>>), LiftMiss> {
    budget.charge(1).map_err(LiftMiss::Exhausted)?;
    if let Surface::Plane(_) = surface {
        let at = |p: Point2| surface.point(p);
        return match uv {
            Curve2::Line(l) => {
                let (a, b) = (l.point(over.min()), l.point(over.max()));
                let line = Line::through(at(a), at(b)).map_err(|_| LiftMiss::Unbuilt)?;
                Ok((Curve::Line(line), None))
            }
            Curve2::Nurbs(n) => {
                let points = n
                    .points()
                    .iter()
                    .map(|&[u, v]| at(Point2::new(u, v)).to_array())
                    .collect();
                let image = NurbsCurve::new(
                    n.knot_vector().clone(),
                    points,
                    n.weights().map(<[f64]>::to_vec),
                )
                .map_err(|_| LiftMiss::Unbuilt)?;
                Ok((Curve::Nurbs(Arc::new(image)), None))
            }
            _ => Err(LiftMiss::Unbuilt),
        };
    }
    // the curve's box: a positively weighted NURBS lies in its control points' hull
    let corners: Vec<Point2> = match uv {
        Curve2::Line(l) => vec![l.point(over.min()), l.point(over.max())],
        Curve2::Nurbs(n) => n.points().iter().map(|&[u, v]| Point2::new(u, v)).collect(),
        _ => return Err(LiftMiss::Unbuilt),
    };
    let hull = Extent2d::hull(corners).ok_or(LiftMiss::Unbuilt)?;
    let boxed = crate::geom::padded(&hull).ok_or(LiftMiss::Unbuilt)?;
    let net = surface.to_nurbs(&boxed).map_err(|_| LiftMiss::Unbuilt)?;
    // a procedural round with no exact net has a NURBS form only within the net's bound;
    // every other round's form is exact (`Surface::to_nurbs`)
    let approximate = matches!(surface, Surface::Procedural(p) if p.exact_net().is_none());
    if !approximate {
        let exact = image(&net, uv, over).ok_or(LiftMiss::Unbuilt)?;
        return Ok((Curve::Nurbs(Arc::new(exact)), None));
    }
    let pad = match surface {
        Surface::Procedural(p) => p.bound(),
        _ => 0.0,
    };
    let source = OnRound {
        net: &net,
        uv,
        over,
    };
    let aim = FitAim {
        within: 0.5 * tol,
        degree: 3,
        start: None,
        end: None,
    };
    let fitted = fit_within(&source, &aim, budget, stop).map_err(|e| match e {
        FitError::Exhausted(x) => LiftMiss::Exhausted(x),
        FitError::Stopped(_) => LiftMiss::Stopped,
        _ => LiftMiss::Unbuilt,
    })?;
    if fitted.ended != Ended::Within || fitted.bound > aim.within || fitted.bound.is_nan() {
        return Err(LiftMiss::Unbuilt);
    }
    let bound = Length::from_mm(fitted.bound + pad);
    let acc = Accuracy::new(bound).ok_or(LiftMiss::Unbuilt)?;
    // sampled: the fit is certified against the net's NURBS form only; owed, the rib's gap
    // from the round itself proved (Owed::OpenEndLift; the pin's `LiftCurve`)
    let basis = Basis::Sampled {
        owed: Owed::OpenEndLift,
    };
    let record = Recorded { acc, basis };
    Ok((Curve::Nurbs(Arc::new(fitted.curve)), Some(Arc::new(record))))
}

/// `N(uv(t))` over `over` exactly (row `SD17`): `uv` (a line, or a NURBS curve over its whole
/// domain `over`) and the NURBS form `net` as their Bezier pieces in homogeneous coordinates,
/// `uv` cut where it crosses the net's breaks, and on each piece `W^(p+q) N^h(U/W, V/W)` by
/// Bernstein products ([`algebra::compose`]): a rational curve of degree `d (p + q)` for `uv`
/// of degree `d` on a net of degrees `p, q`, exact to rounding. `None` where `over` is not a
/// NURBS curve's domain or the algebra refuses (a net not clamped, a weight not positive).
fn image(net: &NurbsSurface<3>, uv: &Curve2, over: Extent1d) -> Option<NurbsCurve<3>> {
    let pc = match uv {
        Curve2::Line(l) => {
            let (a, b) = (l.point(over.min()), l.point(over.max()));
            Crv {
                brk: vec![over.min(), over.max()],
                seg: vec![vec![[a.x, a.y, 0.0, 1.0], [b.x, b.y, 0.0, 1.0]]],
            }
        }
        Curve2::Nurbs(n) => {
            if n.domain() != over {
                return None;
            }
            let seg = bezier_spans(n)?
                .into_iter()
                .map(|span| span.into_iter().map(|([u, v], w)| [u, v, 0.0, w]).collect())
                .collect();
            let brk = n.knot_vector().breakpoints().map(|(k, _)| k).collect();
            Crv { brk, seg }
        }
        _ => return None,
    };
    if pc.brk.len() != pc.seg.len() + 1 {
        return None;
    }
    let srf = algebra::srf_from_nurbs(net).ok()?;
    let composed = algebra::compose(&srf, &pc).ok()?;
    algebra::crv_to_nurbs(&composed).ok()
}

/// `t -> N(uv(t))`, the round's NURBS form at the rib's pcurve, the fit's source.
struct OnRound<'a> {
    net: &'a NurbsSurface<3>,
    uv: &'a Curve2,
    over: Extent1d,
}

impl CurveFn<3> for OnRound<'_> {
    fn domain(&self) -> Extent1d {
        self.over
    }

    fn breaks(&self) -> &[f64] {
        &[]
    }

    fn eval<T: Trig>(&self, t: T) -> [T; 3] {
        let p = self.uv.point_over(t);
        self.net.point_over([p.x, p.y], [Approach::Above; 2])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn nurbs(c: &Curve2) -> &NurbsCurve<2> {
        match c {
            Curve2::Nurbs(n) => n,
            other => panic!("{other:?}"),
        }
    }

    fn near(a: [f64; 2], b: [f64; 2]) -> bool {
        (a[0] - b[0]).abs() < 1e-12 && (a[1] - b[1]).abs() < 1e-12
    }

    /// The pin's golden `interpolate_0`: tangents along the chord give the line.
    #[test]
    fn tangents_along_the_chord_give_the_line() {
        let c = uv_curve(
            Point2::new(0.0, 0.0),
            Point2::new(2.0, 0.0),
            Vec2::new(1.0, 0.0),
            Vec2::new(3.0, 0.0),
        )
        .unwrap();
        assert!(matches!(c, Curve2::Line(_)), "{c:?}");
        let p = c.point(1.0);
        assert!(near([p.x, p.y], [2.0, 0.0]));
    }

    /// The pin's goldens `interpolate_1` and `interpolate_8`: tangent lines meeting where
    /// `t1 = -t2` give the circular arc, its middle weight the cosine of the start tangent's
    /// angle to the chord.
    #[test]
    fn a_symmetric_crossing_gives_the_circular_arc() {
        let c = uv_curve(
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 1.0),
            Vec2::new(1.0, 0.0),
            Vec2::new(0.0, 1.0),
        )
        .unwrap();
        let n = nurbs(&c);
        assert_eq!(n.degree(), 2);
        assert!(near(n.points()[1], [1.0, 0.0]));
        let w = n.weights().unwrap();
        assert!(
            (w[1] - core::f64::consts::FRAC_1_SQRT_2).abs() < 1e-15,
            "{w:?}"
        );
        // every point on the unit circle about (0, 1)
        for i in 0..=8 {
            let p = c.point(f64::from(i) / 8.0);
            assert!(
                (scx_num::fmath::hypot(p.x, p.y - 1.0) - 1.0).abs() < 1e-14,
                "{p:?}"
            );
        }
        // interpolate_8: (0, 0) to (2, 0), tangents tilted 0.05 off the chord either way
        let (a, b) = (1.0, 0.05);
        let c = uv_curve(
            Point2::new(0.0, 0.0),
            Point2::new(2.0, 0.0),
            Vec2::new(a, b),
            Vec2::new(a, -b),
        )
        .unwrap();
        let w = nurbs(&c).weights().unwrap()[1];
        assert!((w - 0.998_752_338_877_844_6).abs() < 1e-15, "{w}");
    }

    /// The pin's golden `interpolate_7`: an asymmetric crossing between the ends gives the
    /// parabola, the crossing its middle control point and no weights.
    #[test]
    fn an_asymmetric_crossing_gives_the_parabola() {
        let c = uv_curve(
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 2.0),
            Vec2::new(1.0, 0.0),
            Vec2::new(0.0, 1.0),
        )
        .unwrap();
        let n = nurbs(&c);
        assert_eq!((n.degree(), n.weights()), (2, None));
        assert!(near(n.points()[1], [1.0, 0.0]));
    }

    /// The pin's goldens `interpolate_11`, `interpolate_2` and `interpolate_9`: a crossing
    /// not between the ends (or next to one) gives the cubic Hermite, its tangent lengths
    /// `|t1|` and `|t2|` (each at least a tenth of the other) scaled to sum to the chord.
    #[test]
    fn a_crossing_off_the_chord_gives_the_hermite() {
        /// start, end, start tangent, end tangent, the two inner control points
        type Case = ([f64; 2], [f64; 2], [f64; 2], [f64; 2], [[f64; 2]; 2]);
        let cases: [Case; 3] = [
            // interpolate_11: both tangents toward the apex (1, 1), t1 = t2
            (
                [0.0, 0.0],
                [2.0, 0.0],
                [1.0, 1.0],
                [-1.0, 1.0],
                [
                    [0.235_702_260_395_515_8, 0.235_702_260_395_515_8],
                    [2.235_702_260_395_515_7, -0.235_702_260_395_515_8],
                ],
            ),
            // interpolate_2: the lines cross behind both ends at (0, -2)
            (
                [0.0, 0.0],
                [2.0, 0.0],
                [0.0, 1.0],
                [1.0, 1.0],
                [
                    [0.0, 0.276_142_374_915_396_7],
                    [1.723_857_625_084_603_4, -0.276_142_374_915_396_7],
                ],
            ),
            // interpolate_9: the crossing at the start, t1 raised to a tenth of t2
            (
                [1.0e6, 0.0],
                [1.0e6, 1.0e6],
                [1.0, 0.0],
                [0.0, 1.0],
                [[1_030_303.030_303_030_3, 0.0], [1.0e6, 696_969.696_969_697]],
            ),
        ];
        for (a, b, da, db, inner) in cases {
            let c = uv_curve(
                Point2::new(a[0], a[1]),
                Point2::new(b[0], b[1]),
                Vec2::new(da[0], da[1]),
                Vec2::new(db[0], db[1]),
            )
            .unwrap();
            let n = nurbs(&c);
            assert_eq!(n.degree(), 3);
            for (got, want) in n.points()[1..3].iter().zip(inner) {
                let scale = f64::max(want[0].abs(), want[1].abs()).max(1.0);
                assert!(
                    (got[0] - want[0]).abs() < 1e-12 * scale
                        && (got[1] - want[1]).abs() < 1e-12 * scale,
                    "{got:?} want {want:?}"
                );
            }
        }
    }

    /// The pin's goldens `interpolate_3` and `interpolate_5`: parallel tangent lines off the
    /// chord have no crossing, refused (the pin's status 1001); so is a zero tangent.
    #[test]
    fn parallel_tangents_off_the_chord_are_refused() {
        let (a, b) = (Point2::new(0.0, 0.0), Point2::new(1.0, 0.0));
        assert!(uv_curve(a, b, Vec2::new(0.0, 1.0), Vec2::new(0.0, 1.0)).is_none());
        assert!(uv_curve(a, b, Vec2::new(0.0, 0.0), Vec2::new(0.0, 1.0)).is_none());
    }

    /// Row `SD17`: on a cylinder and a torus (exact NURBS forms) the rib's 3D curve is the
    /// uv curve's exact image, across the forms' breaks (past a quarter turn), with no
    /// record: every point is the surface's at the uv point to rounding, and the degree is
    /// the uv curve's times the form's degree sum.
    #[test]
    fn a_rib_on_a_cylinder_or_a_torus_is_its_uv_curves_exact_image() {
        use scx_num::frame::{Frame, Sense};
        use scx_num::units::Length;
        use scx_surface::{Cylinder, Torus};
        let mm = Length::from_mm;
        let cylinder =
            Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(2.0), Sense::Forward).unwrap());
        let torus =
            Surface::Torus(Torus::new(Frame::WORLD, mm(20.0), mm(2.0), Sense::Forward).unwrap());
        let over = Extent1d::new(0.0, 1.0).unwrap();
        // the torus's parameters are in turns, its form within one turn: the box stays inside
        for (surface, start, end, deg_sum) in [
            (&cylinder, Point2::new(0.0, 0.0), Point2::new(5.0, 3.0), 3),
            (&torus, Point2::new(0.1, 0.1), Point2::new(0.4, 0.3), 4),
        ] {
            for (ds, de, d) in [
                // the conic through the tangent lines' crossing, and the cubic Hermite
                (Vec2::new(1.0, 0.0), Vec2::new(0.0, 1.0), 2),
                (Vec2::new(1.0, 1.0), Vec2::new(-1.0, 1.0), 3),
            ] {
                let uv = uv_curve(start, end, ds, de).unwrap();
                assert_eq!(nurbs(&uv).degree(), d);
                let (curve, record) = lift(
                    surface,
                    &uv,
                    over,
                    1e-6,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap();
                assert!(record.is_none());
                let Curve::Nurbs(c) = &curve else {
                    panic!("{curve:?}")
                };
                assert_eq!(c.degree(), d * deg_sum);
                for i in 0..=64 {
                    let t = f64::from(i) / 64.0;
                    let want = surface.point(uv.point(t));
                    let got = curve.point(t);
                    assert!(got.distance(want) < 1e-12, "{t}: {got:?} {want:?}");
                }
            }
        }
    }

    /// A line in uv on a cylinder lifts to its exact image too: a helix piece, degree 3.
    #[test]
    fn a_uv_line_on_a_cylinder_lifts_exactly() {
        use scx_num::frame::{Frame, Sense};
        use scx_num::units::Length;
        use scx_surface::Cylinder;
        let cylinder = Surface::Cylinder(
            Cylinder::new(Frame::WORLD, Length::from_mm(2.0), Sense::Forward).unwrap(),
        );
        let uv =
            Curve2::Line(Line2::through(Point2::new(0.0, 0.0), Point2::new(4.0, 1.0)).unwrap());
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let (curve, record) = lift(
            &cylinder,
            &uv,
            over,
            1e-6,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert!(record.is_none());
        for i in 0..=32 {
            let t = f64::from(i) / 32.0;
            let want = cylinder.point(uv.point(t));
            assert!(curve.point(t).distance(want) < 1e-12, "{t}");
        }
    }
}
