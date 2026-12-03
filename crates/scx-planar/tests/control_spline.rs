// Written for solidcorex. Apache-2.0.
//! Truth tests for control splines (research 88 R10K3; the pin's `curve::fit_projection`
//! tests): the compact fit rebuilds the fit's own Bézier spans; a linear spline's image is
//! its complete extent whatever the shared weight scale, and a planar one has none; hostile
//! controls, weights and limits are refused; cuts to a limit keep the curve.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic,
    clippy::disallowed_methods
)]

use scx_num::vector2d::Point2;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_planar::control_spline::{
    ControlError, check_control, fit_splines, linear_image, split_to_limit, uniform_spline,
};
use scx_planar::spline::{Closure, MAX_SPLINE_POINTS, fit_beziers};

/// The Bézier spans of a clamped curve, cut at each interior breakpoint.
fn spans(curve: &NurbsCurve<2>) -> Vec<Vec<Point2>> {
    let (lo, hi) = curve.knot_vector().ends();
    let cuts: Vec<f64> = curve
        .knot_vector()
        .breakpoints()
        .map(|(u, _)| u)
        .filter(|&u| lo < u && u < hi)
        .collect();
    let mut out = Vec::new();
    let mut rest = curve.clone();
    for u in cuts {
        let (a, b) = rest.split(u).unwrap();
        out.push(a);
        rest = b;
    }
    out.push(rest);
    out.iter()
        .map(|c| {
            assert_eq!(c.points().len(), c.degree() + 1);
            match c.weights() {
                None => c.points().iter().map(|p| Point2::new(p[0], p[1])).collect(),
                Some(w) => c
                    .points()
                    .iter()
                    .zip(w)
                    .map(|(p, w)| Point2::new(p[0] / w, p[1] / w))
                    .collect(),
            }
        })
        .collect()
}

#[test]
fn compact_fit_reconstructs_whole_bezier_coefficients() {
    for closure in [Closure::Open, Closure::Closed] {
        for count in [4usize, 8, 168, 498, 499, 500] {
            let mut points: Vec<Point2> = (0..count)
                .map(|i| match closure {
                    Closure::Closed => {
                        let a = core::f64::consts::TAU * i as f64 / (count - 1) as f64;
                        Point2::new(10. * a.cos(), 7. * a.sin())
                    }
                    Closure::Open => Point2::new(
                        0.01 * (i * i) as f64 + i as f64 * 0.1,
                        (i as f64 * 0.37).sin() * 3.,
                    ),
                })
                .collect();
            if closure == Closure::Closed {
                points[count - 1] = points[0];
            }
            let expected = fit_beziers(&points, closure).unwrap();
            let curves = fit_splines(&points, closure, 500).unwrap();
            if count <= 498 {
                assert_eq!(curves.len(), 1);
                assert_eq!(curves[0].points().len(), count + 2);
            }
            let mut actual = Vec::new();
            for curve in &curves {
                assert!(curve.points().len() <= 500);
                assert_eq!(curve.degree(), 3);
                actual.extend(spans(curve));
            }
            assert_eq!(actual.len(), expected.len());
            for (a, e) in actual.iter().zip(&expected) {
                for (a, e) in a.iter().zip(e) {
                    assert!(a.distance(*e) < 1e-8, "count={count}, {closure:?}");
                }
            }
        }
    }
}

fn line_curve(points: &[Point2], weights: Option<Vec<f64>>) -> NurbsCurve<2> {
    let kv = KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap();
    NurbsCurve::new(kv, points.iter().map(|p| [p.x, p.y]).collect(), weights).unwrap()
}

#[test]
fn line_extent_ignores_shared_weight_scale_and_refuses_planar_controls() {
    let exact = 44.05262897859362;
    let controls = [
        Point2::new(0., 0.),
        Point2::new(90., 0.),
        Point2::new(17., 0.),
        Point2::new(0., 0.),
    ];
    for scale in [1e-320, 1., 1e300] {
        let weights = (scale != 1.).then(|| vec![scale; 4]);
        let Ok(curve) = NurbsCurve::new(
            KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap(),
            controls.iter().map(|p| [p.x, p.y]).collect(),
            weights,
        ) else {
            // A weight scale whose weighted points are not finite is no curve at all.
            continue;
        };
        let [a, b] = linear_image(&curve, 1e-12).unwrap().unwrap();
        assert!(a.x <= 0. && a.x > -1e-8, "{scale}: {a:?}");
        assert!(b.x >= exact && b.x - exact < 1e-8, "{scale}: {b:?}");
        assert!(a.y == 0. && b.y == 0.);
    }
    // Rational extrema: the middle weight pulls the peak to ratio / (ratio + 1).
    for ratio in [1., 1e6, 1e12] {
        let kv = KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
        let c = NurbsCurve::new(
            kv,
            vec![[0., 0.], [1., 0.], [0., 0.]],
            Some(vec![1., ratio, 1.]),
        )
        .unwrap();
        let exact = ratio / (ratio + 1.);
        let [a, b] = linear_image(&c, 1e-12).unwrap().unwrap();
        assert!(a.x <= 0. && a.x > -1e-8, "{ratio}: {a:?}");
        assert!(b.x >= exact && b.x - exact < 1e-8, "{ratio}: {b:?}");
    }
    let planar = [
        Point2::new(0., 0.),
        Point2::new(90., 1.),
        Point2::new(17., 0.),
        Point2::new(0., 0.),
    ];
    assert!(
        linear_image(&line_curve(&planar, None), 1e-12)
            .unwrap()
            .is_none()
    );
    let p = [Point2::new(5., 0.); 4];
    assert_eq!(
        linear_image(&line_curve(&p, None), 1e-12).unwrap(),
        Some([p[0]; 2])
    );
    assert!(matches!(
        linear_image(&line_curve(&p, None), f64::NAN),
        Err(ControlError::Roundoff)
    ));
}

#[test]
fn control_metadata_rejects_hostile_values_and_limits_effective_degree() {
    let two = [Point2::new(0., 0.), Point2::new(1., 0.)];
    let u = uniform_spline(&two, 9).unwrap();
    assert_eq!(u.degree(), 1);
    assert_eq!(u.knot_vector().knots(), &[0., 0., 1., 1.]);
    let kv = KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let pts = vec![[0., 0.], [1., 1.], [2., 0.]];
    let w = |m: f64| NurbsCurve::new(kv.clone(), pts.clone(), Some(vec![1., m, 1.]));
    assert!(check_control(&w(1e12).unwrap(), 500).is_ok());
    assert!(matches!(
        check_control(&w(1e13).unwrap(), 500),
        Err(ControlError::WeightRatio)
    ));
    // A zero weight or a NaN knot is no curve to begin with.
    assert!(w(0.).is_err());
    assert!(KnotVector::new(2, vec![0., 0., f64::NAN, 1., 1., 1.]).is_err());
    assert!(fit_splines(&[Point2::new(0., 0.); 4], Closure::Closed, 500).is_err());
    assert!(matches!(
        fit_splines(&two, Closure::Open, 3),
        Err(ControlError::Limit { .. })
    ));
    assert!(fit_splines(&two, Closure::Open, MAX_SPLINE_POINTS + 1).is_err());
    let many = vec![Point2::new(0., 0.); MAX_SPLINE_POINTS + 1];
    assert!(uniform_spline(&many, 3).is_err());
    assert!(check_control(&w(1.).unwrap(), MAX_SPLINE_POINTS + 1).is_err());
    assert!(matches!(
        check_control(&w(1.).unwrap(), 2),
        Err(ControlError::Controls { .. })
    ));
}

#[test]
fn a_cut_to_a_limit_keeps_the_curve() {
    let points: Vec<Point2> = (0..40)
        .map(|i| Point2::new(i as f64, (i as f64 * 0.7).sin()))
        .collect();
    let whole = uniform_spline(&points, 3).unwrap();
    for limit in [4usize, 5, 9, 17, 40] {
        let pieces = split_to_limit(&whole, limit).unwrap();
        assert!(pieces.iter().all(|p| p.points().len() <= limit));
        assert_eq!(pieces.first().unwrap().points()[0], whole.points()[0]);
        assert_eq!(
            pieces.last().unwrap().points().last(),
            whole.points().last()
        );
        for p in &pieces {
            let d = p.domain();
            for k in 0..=8 {
                let t = d.min() + (d.max() - d.min()) * k as f64 / 8.;
                let a = p.point(t, Approach::Above).unwrap();
                let b = whole.point(t, Approach::Above).unwrap();
                assert!((a[0] - b[0]).hypot(a[1] - b[1]) < 1e-12, "{limit} {t}");
            }
        }
    }
    assert!(matches!(
        split_to_limit(&whole, 3),
        Err(ControlError::Limit { .. })
    ));
}
