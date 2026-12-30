// Written for solidcorex. Apache-2.0.
//! A correspondence between a fitted wall and the exact normal circles.
//! Each Taylor model covers an entire Bézier span in the loft direction.
//! Around the circle we bound all three controls of each rational quarter.

use scx_num::interval::Ivl;
use scx_num::ring::Ring;
use scx_num::taylor_model::Tm;
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::bezier::{Hb, Patch, patches};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::Cubic;

/// Bernstein basis in v, with the Taylor variable running from -1 to 1.
fn basis() -> [Tm; 4] {
    let v = Tm::from_points(&[0.5, 0.5]);
    let u = Tm::from_points(&[0.5, -0.5]);
    [
        u * u * u,
        (u * u * v).scale(Ivl::from(3.)),
        (u * v * v).scale(Ivl::from(3.)),
        v * v * v,
    ]
}

/// Guess a Hermite change of parameter from opposite poles of the wall.
/// Neither the projection nor its derivatives have to be accurate. Ordered
/// controls keep t in the cut and matching ends cover it in both directions.
/// All discrepancies with the actual surface are charged below.
fn parameters(path: &Cubic, poles: [&Patch; 2], start: f64, last: bool) -> Option<[f64; 4]> {
    let centre = |j: usize| {
        let [a, b] = poles.map(|p| p.net.get(j));
        let point = |[x, y, z, w]: [f64; 4]| Vec3::new(x, y, z) / w;
        Some((point(a?.0) + point(b?.0)) * 0.5)
    };
    let [p, q, r, s] = [centre(0)?, centre(1)?, centre(2)?, centre(3)?];
    let [_, v, _] = path.jet(start);
    let mut end = 1.;
    if !last {
        end = start;
        for _ in 0..6 {
            let [c, d, _] = path.jet(end);
            end = (end + (s - c).dot(d) / d.dot(d)).clamp(start, 1.);
        }
    }
    let [_, w, _] = path.jet(end);
    let left = start + (q - p).dot(v) / v.dot(v);
    let right = end - (s - r).dot(w) / w.dot(w);
    (start < left && left < right && right < end).then_some([start, left, right, end])
}

fn unit(v: &Vec3<Tm>) -> Option<Vec3<Tm>> {
    let square = v.dot(*v);
    if !square.range().is_positive() {
        return None;
    }
    Some(*v * square.sqrt_tm().recip())
}

/// Actual weighted coordinates including Bézier extraction errors.
fn column(net: &[Hb; 4], basis: &[Tm; 4]) -> [Tm; 4] {
    let mut sum = [Tm::lift(0.); 4];
    for (&(p, error), &b) in net.iter().zip(basis) {
        for ((s, x), d) in sum.iter_mut().zip(p).zip(error) {
            *s = *s + b.scale(Ivl::from(x) + Ivl::new(-d, d));
        }
    }
    sum
}

pub(super) fn bound(
    wall: &NurbsSurface<3>,
    path: &Cubic,
    up: Vec3,
    radius: f64,
    tolerance: f64,
) -> Option<f64> {
    let spans = |axis| {
        wall.knots(axis)
            .windows(2)
            .filter(|pair| matches!(pair, [a, b] if a < b))
            .count()
    };
    let count = spans(ParamAxis::V);
    if count == 0 || spans(ParamAxis::U) != 4 {
        return None;
    }
    let all = patches(wall);
    if all.len() != 4 * count || all.iter().any(|p| p.degrees != (2, 3) || p.net.len() != 12) {
        return None;
    }
    let basis = basis();
    let r = Ivl::from(radius);
    let mut start = 0.;
    let mut worst = 0.0_f64;
    for i in 0..count {
        let poles = [all.get(i)?, all.get(2 * count + i)?];
        let knots = parameters(path, poles, start, i + 1 == count)?;
        start = knots[3];
        let t = basis
            .iter()
            .zip(knots)
            .fold(Tm::lift(0.), |s, (&b, k)| s + b.scale(Ivl::from(k)));
        let [c, v, _] = path.jet(t);
        let tangent = unit(&v)?;
        let y = unit(&tangent.cross(up.map(Tm::lift)))?;
        let x = y.cross(tangent);
        let radial = [x, y, x * Tm::lift(-1.), y * Tm::lift(-1.), x];
        let weight = Ivl::from(poles[0].net.first()?.0[3]);
        if weight.lo <= 0. {
            return None;
        }
        let mid = weight * Ivl::from(0.5).sqrt();
        for (quarter, pair) in radial.windows(2).enumerate() {
            let &[a, b] = pair else { return None };
            let patch = all.get(quarter * count + i)?;
            for (net, (direction, ideal)) in
                patch
                    .net
                    .as_chunks::<4>()
                    .0
                    .iter()
                    .zip([(a, weight), (a + b, mid), (b, weight)])
            {
                let [px, py, pz, w] = column(net, &basis);
                let actual = w.range();
                if !actual.is_positive() {
                    return None;
                }
                // Compare H/W with C + D/B, where D/B is an exact
                // circle of radius r. The numerator after multiplying
                // by W is (H-WC-D) + (B-W) D/B. In u the basis is
                // nonnegative, so a bound per control divided by the
                // corresponding positive weight holds for every u.
                let delta = Vec3::new(px, py, pz) - c * w - direction * Tm::constant(ideal * r);
                let shift = delta.map(|d| d.range()).norm();
                let change = (w - Tm::constant(ideal)).range().mag();
                let by = (shift + r * Ivl::from(change)) / actual;
                if !by.is_finite() || by.hi > tolerance {
                    return None;
                }
                worst = worst.max(by.hi);
            }
        }
    }
    Some(worst)
}

/// Only the interior v controls move. The end circles and every
/// quarter boundary agree exactly, even on the damaged walls.
#[test]
fn between_the_end_circles() -> Result<(), Box<dyn std::error::Error>> {
    use crate::curves::CurvePiece;
    use scx_curve::Curve;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::Net;

    let u = KnotVector::new(
        2,
        vec![0., 0., 0., 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1., 1., 1.],
    )?;
    let v = KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.])?;
    let axis = (0..4).map(|k| [0., 0., f64::from(k)]).collect();
    let line = NurbsCurve::new(v.clone(), axis, None)?;
    let path = Cubic::of(&CurvePiece {
        range: line.domain(),
        curve: Curve::Nurbs(line.into()),
    })
    .ok_or("cubic")?;
    let circle = [
        [1., 0.],
        [1., 1.],
        [0., 1.],
        [-1., 1.],
        [-1., 0.],
        [-1., -1.],
        [0., -1.],
        [1., -1.],
        [1., 0.],
    ];
    for damage in [None, Some(1), Some(3), Some(5), Some(7)] {
        let mut points = Vec::new();
        let mut weights = Vec::new();
        for (i, [x, y]) in circle.into_iter().enumerate() {
            for j in 0..4 {
                let scale = if Some(i) == damage && j == 1 {
                    1.01
                } else {
                    1.
                };
                points.push([scale * x, scale * y, f64::from(j)]);
                weights.push(if i % 2 == 0 {
                    1.
                } else {
                    std::f64::consts::FRAC_1_SQRT_2
                });
            }
        }
        let surface = NurbsSurface::new(
            u.clone(),
            v.clone(),
            Net::new(9, 4, points)?,
            Some(Net::new(9, 4, weights)?),
        )?;
        let by = bound(&surface, &path, Vec3::X, 1., 1e-6);
        assert_eq!(by.is_some(), damage.is_none(), "{damage:?}: {by:?}");
    }
    Ok(())
}
