// Written for solidcorex. Apache-2.0.
//! Products of a function and a curve, and derivative curves (the pin's `funcs_adv`): each
//! evaluates as the product or the derivative it stands for, with the pin's degree, knots
//! and refusals.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp
)]

use scx_nurbs::{Approach, KnotVector, NurbsCurve, NurbsError};

fn func(values: &[f64], p: usize, knots: &[f64]) -> NurbsCurve<1> {
    let kv = KnotVector::new(p, knots.to_vec()).unwrap();
    NurbsCurve::new(kv, values.iter().map(|&v| [v]).collect(), None).unwrap()
}

fn at1(f: &NurbsCurve<1>, u: f64) -> f64 {
    f.point(u, Approach::Below).unwrap()[0]
}

/// The pin's `deriv_matches_evaluator`.
#[test]
fn derivative_curves_match_the_evaluator() {
    let f = func(
        &[1.0, -2.0, 3.0, 0.5, 4.0],
        3,
        &[0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0],
    );
    let d1 = f.derivative_curve(1).unwrap();
    let d2 = f.derivative_curve(2).unwrap();
    assert_eq!(d1.degree(), 2);
    assert_eq!(d1.knots(), &[0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0]);
    for k in 0..=10 {
        let u = f64::from(k) / 10.0;
        let ds = f.derivs::<3>(u, Approach::Below).unwrap();
        assert!((ds[1][0] - at1(&d1, u)).abs() < 1e-9);
        assert!((ds[2][0] - at1(&d2, u)).abs() < 1e-9);
    }
    // Degree 0 has no curve here (the pin returns the constant function).
    assert_eq!(
        f.derivative_curve(3),
        Err(NurbsError::DerivativeOrder { order: 3, max: 2 })
    );
    assert_eq!(f.derivative_curve(0).unwrap(), f);
}

/// A derivative that would jump at a C0 knot is refused, as is a rational curve's.
#[test]
fn derivative_curves_refuse_jumps_and_weights() {
    let c0 = func(
        &[0.0, 1.0, 0.0, 2.0, 1.0],
        2,
        &[0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0],
    );
    assert_eq!(
        c0.derivative_curve(1),
        Err(NurbsError::DerivativeOrder { order: 1, max: 0 })
    );
    let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let arc = NurbsCurve::new(
        kv,
        vec![[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]],
        Some(vec![1.0, 0.5_f64.sqrt(), 1.0]),
    )
    .unwrap();
    assert_eq!(arc.derivative_curve(1), Err(NurbsError::Rational));
}

/// The pin's `product_of_functions_evaluates_to_product`.
#[test]
fn a_product_of_functions_evaluates_to_the_product() {
    let f = func(
        &[1.0, -2.0, 3.0, 0.5],
        2,
        &[0.0, 0.0, 0.0, 0.3, 1.0, 1.0, 1.0],
    );
    let g = func(
        &[2.0, 1.0, -1.0, 0.25, 3.0],
        3,
        &[0.0, 0.0, 0.0, 0.0, 0.6, 1.0, 1.0, 1.0, 1.0],
    );
    let h = g.times(&f).unwrap();
    assert_eq!(h.degree(), 5);
    // Each knot at the multiplicity the product keeps: max(q + m_f, p + m_g).
    assert_eq!(h.knot_vector().multiplicity(0.3), 4);
    assert_eq!(h.knot_vector().multiplicity(0.6), 3);
    for k in 0..=20 {
        let u = f64::from(k) / 20.0;
        assert!(
            (at1(&f, u) * at1(&g, u) - at1(&h, u)).abs() < 1e-10,
            "u={u}"
        );
    }
}

/// Shared knots of several multiplicities, and a knot each factor has once.
#[test]
fn a_product_over_shared_and_repeated_knots_evaluates_to_the_product() {
    let f = func(
        &[1.0, 2.0, -1.0, 0.5, 2.0, 1.0],
        3,
        &[0.0, 0.0, 0.0, 0.0, 0.25, 0.5, 1.0, 1.0, 1.0, 1.0],
    );
    let g = func(
        &[0.5, -1.0, 2.0, 1.0, 3.0, -2.0],
        2,
        &[0.0, 0.0, 0.0, 0.25, 0.25, 0.75, 1.0, 1.0, 1.0],
    );
    let h = g.times(&f).unwrap();
    assert_eq!(h.degree(), 5);
    assert_eq!(h.knot_vector().multiplicity(0.25), 5);
    assert_eq!(h.knot_vector().multiplicity(0.5), 3);
    assert_eq!(h.knot_vector().multiplicity(0.75), 4);
    for k in 0..=40 {
        let u = f64::from(k) / 40.0;
        assert!(
            (at1(&f, u) * at1(&g, u) - at1(&h, u)).abs() < 1e-10,
            "u={u}"
        );
    }
}

/// The pin's `product_rescales_shorter_range`: the product is over the longer domain, and
/// here neither input changes.
#[test]
fn a_product_is_over_the_longer_domain() {
    let f = func(&[1.0, 2.0, 0.0], 2, &[0.0, 0.0, 0.0, 2.0, 2.0, 2.0]);
    let g = func(&[1.0, 3.0], 1, &[0.0, 0.0, 1.0, 1.0]);
    let h = g.times(&f).unwrap();
    assert_eq!(g.knots(), &[0.0, 0.0, 1.0, 1.0]);
    assert_eq!(h.knots().first(), Some(&0.0));
    assert_eq!(h.knots().last(), Some(&2.0));
    for k in 0..=8 {
        let u = f64::from(k) / 4.0;
        assert!((at1(&f, u) * at1(&g, u / 2.0) - at1(&h, u)).abs() < 1e-12);
    }
}

/// The pin's `product_degree_limit`, at scx's cap.
#[test]
fn a_product_past_the_degree_cap_is_refused() {
    let k: Vec<f64> = [vec![0.0; 17], vec![1.0; 17]].concat();
    let f = func(&[1.0; 17], 16, &k);
    assert_eq!(
        f.times(&f),
        Err(NurbsError::Degree {
            degree: 32,
            max: 31
        })
    );
}

/// The pin's `product_with_curve`: `times` keeps the weights' function (raised), so the
/// points are `f C`; `reweighted` multiplies the weights by `f`, so the points stay.
#[test]
fn a_product_with_a_rational_curve() {
    let f = func(&[1.0, 2.0, 0.5], 2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]);
    let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]).unwrap();
    let weights = [1.0, 2.0, 1.0, 1.0];
    let c = NurbsCurve::new(
        kv.clone(),
        vec![
            [0.0, 0.0, 0.0],
            [1.0, 1.0, 1.0],
            [3.0, 0.0, 1.0],
            [4.0, 1.0, 0.0],
        ],
        Some(weights.to_vec()),
    )
    .unwrap();
    let h = c.times(&f).unwrap();
    let h4 = c.reweighted(&f).unwrap();
    assert_eq!(h.degree(), 4);
    assert_eq!(h.knots(), h4.knots());
    let w = NurbsCurve::new(kv, weights.iter().map(|&w| [w]).collect(), None).unwrap();
    let wf = w.times(&f).unwrap();
    for (a, b) in h4.weights().unwrap().iter().zip(wf.points()) {
        assert!((a - b[0]).abs() < 1e-12);
    }
    for k in 0..=20 {
        let u = f64::from(k) / 20.0;
        let (s, p) = (at1(&f, u), c.point(u, Approach::Below).unwrap());
        let (q, q4) = (
            h.point(u, Approach::Below).unwrap(),
            h4.point(u, Approach::Below).unwrap(),
        );
        for i in 0..3 {
            assert!((s * p[i] - q[i]).abs() < 1e-12, "u={u}");
            assert!((p[i] - q4[i]).abs() < 1e-12, "u={u}");
        }
    }
}

/// A rational factor and unclamped knots are refused.
#[test]
fn a_product_refuses_a_rational_factor_and_unclamped_knots() {
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let r = NurbsCurve::new(kv, vec![[1.0], [2.0]], Some(vec![1.0, 2.0])).unwrap();
    let f = func(&[1.0, 2.0], 1, &[0.0, 0.0, 1.0, 1.0]);
    assert_eq!(f.times(&r), Err(NurbsError::Rational));
    let open = func(&[1.0, 2.0, 3.0], 1, &[0.0, 1.0, 2.0, 3.0, 4.0]);
    assert_eq!(f.times(&open), Err(NurbsError::Unclamped));
    assert_eq!(open.times(&f), Err(NurbsError::Unclamped));
}

const GOLDEN: &str = include_str!("data/funcs_adv_products.txt");

/// `-f64::MAX`: the pin's weight of a polynomial curve's point.
const NO_WEIGHT: f64 = -f64::MAX;

fn numbers(s: &str) -> Vec<f64> {
    s.split_whitespace().map(|x| x.parse().unwrap()).collect()
}

/// Whether `a` and `b` agree to `tol` of `scale`.
fn near(a: f64, b: f64, scale: f64, tol: f64) -> bool {
    (a - b).abs() <= tol * scale.max(1.0)
}

/// The pin's golden products (SMLib's answers, recorded at the pin): where the knots come
/// out as the pin's, every coefficient agrees; where they do not (the pin merges knots
/// within `1e-12`, here they stay two), the products agree as functions.
#[test]
fn products_agree_with_the_pins_goldens() {
    let (mut same_knots, mut cases) = (0, 0);
    for line in GOLDEN.lines().filter(|l| !l.starts_with('#')) {
        let parts: Vec<&str> = line.split(" | ").collect();
        let (name, kind) = parts[0].split_once(' ').unwrap();
        let fp: usize = parts[1].parse().unwrap();
        let f = func(&numbers(parts[3]), fp, &numbers(parts[2]));
        let gp: usize = parts[4].parse().unwrap();
        let (gu, gc, hu, hc) = (
            numbers(parts[5]),
            numbers(parts[6]),
            numbers(parts[7]),
            numbers(parts[8]),
        );
        let scale = hc
            .iter()
            .filter(|x| x.abs() < f64::MAX)
            .fold(0.0_f64, |m, x| m.max(x.abs()));
        cases += 1;
        if kind == "func" {
            let g = func(&gc, gp, &gu);
            let h = g.times(&f).unwrap();
            if h.knots() == hu.as_slice() {
                same_knots += 1;
                for (a, b) in h.points().iter().zip(&hc) {
                    assert!(near(a[0], *b, scale, 1e-12), "{name}: {a:?} {b}");
                }
            } else {
                let pin = func(&hc, fp + gp, &hu);
                for k in 0..=16 {
                    let u = hu[0] + (hu[hu.len() - 1] - hu[0]) * f64::from(k) / 16.0;
                    assert!(near(at1(&h, u), at1(&pin, u), scale, 1e-9), "{name} at {u}");
                }
            }
            continue;
        }
        let points: Vec<[f64; 3]> = gc.chunks(4).map(|c| [c[0], c[1], c[2]]).collect();
        let weights: Vec<f64> = gc.chunks(4).map(|c| c[3]).collect();
        let kv = KnotVector::new(gp, gu.clone()).unwrap();
        let rational = weights[0] != NO_WEIGHT;
        // The pin's points are homogeneous: `(w P, w)`.
        let g = if rational {
            NurbsCurve::from_homogeneous(kv, points, weights).unwrap()
        } else {
            NurbsCurve::new(kv, points, None).unwrap()
        };
        // A polynomial curve has no weight for the pin's 4D product to scale: both of its
        // products are `f C` there. The generated cases do not say which product they ran.
        let answers: Vec<NurbsCurve<3>> = match (kind, rational) {
            (_, false) | ("crv", true) => vec![g.times(&f).unwrap()],
            ("crv4d", true) => vec![g.reweighted(&f).unwrap()],
            // A negative `f` makes a weight negative: only `times` answers then.
            _ => [g.times(&f), g.reweighted(&f)]
                .into_iter()
                .filter_map(Result::ok)
                .collect(),
        };
        let agrees = |h: &NurbsCurve<3>| {
            if h.knots() != hu.as_slice() {
                return false;
            }
            let ours: Vec<f64> = match (h.weighted_points(), h.weights()) {
                (Some(p), Some(w)) => p
                    .iter()
                    .zip(w)
                    .flat_map(|(p, &w)| [p[0], p[1], p[2], w])
                    .collect(),
                _ => h
                    .points()
                    .iter()
                    .flat_map(|p| [p[0], p[1], p[2], NO_WEIGHT])
                    .collect(),
            };
            ours.len() == hc.len()
                && ours
                    .iter()
                    .zip(&hc)
                    .all(|(a, b)| a == b || near(*a, *b, scale, 1e-12))
        };
        assert!(answers.iter().any(agrees), "{name}");
        same_knots += 1;
    }
    assert!(cases > 50, "{cases}");
    assert!(same_knots * 10 >= cases * 9, "{same_knots} of {cases}");
}
