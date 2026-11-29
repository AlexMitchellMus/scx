// Written for solidcorex. Apache-2.0.
//! The B-spline work the dome needs, on `scx_nurbs::NurbsCurve<3>`: homogeneous points, the
//! exact NURBS form of an edge curve, an affine change of parameter, Bezier spans, and the
//! join of pieces into one curve.

use std::sync::Arc;

use scx_curve::Curve;
use scx_nurbs::{Approach, KnotVector, NurbsCurve, NurbsError};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::vector3d::Point3;

/// A homogeneous control point: its weighted coordinates and its weight.
pub(super) type Hom = ([f64; 3], f64);

/// Why a curve has no form here.
#[derive(Debug, Clone, PartialEq)]
pub(super) enum FormFault {
    /// The knots or points were refused.
    Nurbs(NurbsError),
    /// A parabola, a hyperbola or another kind with no form here.
    Kind,
    /// An unclamped B-spline, which has no Bezier spans to read.
    Unclamped,
    /// The interval does not lie in the curve's domain.
    Interval,
}

impl From<NurbsError> for FormFault {
    fn from(e: NurbsError) -> Self {
        Self::Nurbs(e)
    }
}

/// The weighted control points of a curve, weight 1 for a non-rational one.
pub(super) fn homogeneous(c: &NurbsCurve<3>) -> Vec<Hom> {
    match (c.weighted_points(), c.weights()) {
        (Some(weighted), Some(weights)) => weighted
            .iter()
            .zip(weights)
            .map(|(&p, &w)| (p, w))
            .collect(),
        _ => c.points().iter().map(|&p| (p, 1.0)).collect(),
    }
}

/// The Cartesian control points of a curve with their weights.
pub(super) fn cartesian(c: &NurbsCurve<3>) -> Vec<([f64; 3], f64)> {
    let weights = c.weights();
    c.points()
        .iter()
        .enumerate()
        .map(|(i, &p)| (p, weights.and_then(|w| w.get(i)).copied().unwrap_or(1.0)))
        .collect()
}

/// The curve of `degree`, `knots` and homogeneous `points`.
pub(super) fn from_homogeneous(
    degree: usize,
    knots: Vec<f64>,
    points: &[Hom],
) -> Result<NurbsCurve<3>, NurbsError> {
    let kv = KnotVector::new(degree, knots)?;
    let weighted = points.iter().map(|&(p, _)| p).collect();
    let weights = points.iter().map(|&(_, w)| w).collect();
    NurbsCurve::from_homogeneous(kv, weighted, weights)
}

/// The exact NURBS form of `curve` over `interval`, on the curve's own parameter at its
/// ends and at the break of each arc: a line's degree-1 form; a circle's or ellipse's
/// rational quadratic arcs, each at most a quarter turn of the angle, end weights 1; a
/// B-spline restricted to the interval.
pub(super) fn exact_form(curve: &Curve, interval: Extent1d) -> Result<NurbsCurve<3>, FormFault> {
    let (t0, t1) = (interval.min(), interval.max());
    let (centre, conic) = match curve {
        Curve::Line(_) => {
            let k = KnotVector::new(1, vec![t0, t0, t1, t1])?;
            let points = vec![curve.point(t0).to_array(), curve.point(t1).to_array()];
            return Ok(NurbsCurve::new(k, points, None)?);
        }
        Curve::Nurbs(_) => {
            return match curve.restrict(interval) {
                Ok(Curve::Nurbs(n)) => {
                    let n: NurbsCurve<3> = Arc::unwrap_or_clone(n);
                    if n.knot_vector().is_clamped() {
                        Ok(n)
                    } else {
                        Err(FormFault::Unclamped)
                    }
                }
                _ => Err(FormFault::Interval),
            };
        }
        Curve::Circle(c) => (c.frame().origin(), true),
        Curve::Ellipse(e) => (e.frame().origin(), true),
        _ => (Point3::ORIGIN, false),
    };
    if !conic {
        return Err(FormFault::Kind);
    }
    let quarter = core::f64::consts::FRAC_PI_2;
    let span = t1 - t0;
    let pieces = ((span / quarter).ceil() as usize).max(1);
    let at = |k: usize| t0 + span * (k as f64 / pieces as f64);
    let half = 0.5 * span / pieces as f64;
    let w = fmath::cos(half);
    let mut knots = vec![t0, t0, t0];
    let mut points: Vec<Hom> = Vec::with_capacity(2 * pieces + 1);
    let pa = curve.point(t0).to_array();
    points.push((pa, 1.0));
    for k in 0..pieces {
        let (a, b) = (at(k), at(k + 1));
        let mid = curve.point(0.5 * (a + b));
        // the corner of the tangents at the arc's ends: on the ray from the centre through
        // the arc's middle, `1 / cos(half)` times as far
        let corner = centre + (mid - centre) * (1.0 / w);
        let pb = curve.point(b);
        points.push((weigh(corner.to_array(), w), w));
        points.push((pb.to_array(), 1.0));
        if k + 1 < pieces {
            knots.extend([b, b]);
        }
    }
    knots.extend([t1, t1, t1]);
    Ok(from_homogeneous(2, knots, &points)?)
}

fn weigh(p: [f64; 3], w: f64) -> [f64; 3] {
    p.map(|x| x * w)
}

/// `c` with its parameter replaced by `scale * t + shift`; a negative `scale` runs the
/// curve the other way.
pub(super) fn affine(c: &NurbsCurve<3>, scale: f64, shift: f64) -> Result<NurbsCurve<3>, NurbsError> {
    let mut knots: Vec<f64> = c.knots().iter().map(|&k| scale * k + shift).collect();
    let mut points = homogeneous(c);
    if scale < 0.0 {
        knots.reverse();
        points.reverse();
    }
    from_homogeneous(c.degree(), knots, &points)
}

/// The Bezier spans of a clamped curve, as each span's homogeneous points: every interior
/// knot raised to the degree, the spans every `degree` points. `None` if the curve is not
/// clamped or its knot insertion is refused.
pub(super) fn bezier_spans(c: &NurbsCurve<3>) -> Option<Vec<Vec<Hom>>> {
    let degree = c.degree();
    if degree == 0 || !c.knot_vector().is_clamped() {
        return None;
    }
    let (lo, hi) = (c.domain().min(), c.domain().max());
    let mut cut = c.clone();
    for (k, mult) in c.knot_vector().breakpoints() {
        if k > lo && k < hi && mult < degree {
            cut = cut.insert_knot(k, degree - mult).ok()?;
        }
    }
    let points = homogeneous(&cut);
    let mut spans = Vec::new();
    let mut start = 0;
    while let Some(span) = points.get(start..=start + degree) {
        spans.push(span.to_vec());
        start += degree;
    }
    Some(spans)
}

/// The unit tangent of `c` at its start (`end` false) or end, `None` where it vanishes.
pub(super) fn end_tangent(c: &NurbsCurve<3>, end: bool) -> Option<[f64; 3]> {
    let (u, side) = if end {
        (c.domain().max(), Approach::Below)
    } else {
        (c.domain().min(), Approach::Above)
    };
    let [_, d] = c.derivs::<2>(u, side).ok()?;
    let len = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
    (len > 0.0 && len.is_finite()).then(|| d.map(|x| x / len))
}

/// The pieces joined into one curve, in order, each moved onto `[i, i + 1]` ... no: each
/// kept on its own parameter range, which must already abut: piece `i` ends where piece
/// `i + 1` begins. Degrees are raised to the largest. The joints are knots of multiplicity
/// `degree`, so the curve is C0 there.
pub(super) fn join(pieces: &[NurbsCurve<3>]) -> Result<NurbsCurve<3>, NurbsError> {
    let degree = pieces.iter().map(NurbsCurve::degree).max().unwrap_or(1);
    let mut raised = Vec::with_capacity(pieces.len());
    for p in pieces {
        raised.push(if p.degree() < degree {
            p.elevate(degree - p.degree())?
        } else {
            p.clone()
        });
    }
    let count = raised.len();
    let mut knots: Vec<f64> = Vec::new();
    let mut points: Vec<Hom> = Vec::new();
    for (i, piece) in raised.iter().enumerate() {
        let full = piece.knots();
        let first = if i == 0 { 0 } else { degree + 1 };
        let end = if i + 1 == count {
            full.len()
        } else {
            full.len().saturating_sub(1)
        };
        knots.extend_from_slice(full.get(first..end).unwrap_or(&[]));
        let skip = usize::from(i != 0);
        points.extend(homogeneous(piece).into_iter().skip(skip));
    }
    from_homogeneous(degree, knots, &points)
}
