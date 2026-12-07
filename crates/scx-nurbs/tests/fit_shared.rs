// Written for solidcorex. Apache-2.0.
//! A family refitted on one knot vector (`scx_nurbs::fit::fit_shared_knots`, the pin's
//! `crv_fit::shared`), the pin's `shared_tests` ported. Every expected value is a closed form
//! (a Bézier written as dense Hermite pieces is that Bézier; the cubic Hermite sine's own
//! error is `h^4 / 384`), an invariant (knots among the source's, end derivatives kept) or the
//! fit's own certified bound read against samples.
//!
//! The pin's family mixed a space curve, its plane copy and a rational quarter circle in one
//! call; here a family has one dimension, so the plane copy is its own call (`D = 2`) and must
//! come back as the space fit's first two coordinates. The pin's refusals of a NaN point and a
//! negative weight have no input here (`NurbsCurve::new` refuses both), nor has its mixed
//! plane/space member, nor its knots held past the degree.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::panic,
    clippy::disallowed_methods
)]

use scx_nurbs::fit::{FitError, HeldKnot, fit_shared_knots};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

/// `knots` inserted `times` times each into `c`.
fn refined<const D: usize>(c: &NurbsCurve<D>, knots: &[f64], times: usize) -> NurbsCurve<D> {
    knots
        .iter()
        .fold(c.clone(), |c, &u| c.insert_knot(u, times).unwrap())
}

fn bezier<const D: usize>(points: &[[f64; D]]) -> NurbsCurve<D> {
    let p = points.len() - 1;
    let mut k = vec![0.0; p + 1];
    k.extend(vec![1.0; p + 1]);
    NurbsCurve::new(KnotVector::new(p, k).unwrap(), points.to_vec(), None).unwrap()
}

/// The quarter of the unit circle from (1, 0) to (0, 1), the rational quadratic raised to a
/// cubic.
fn quarter_circle() -> NurbsCurve<3> {
    let w = 0.5_f64.sqrt();
    NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]],
        Some(vec![1.0, w, 1.0]),
    )
    .unwrap()
    .elevate(1)
    .unwrap()
}

/// The piecewise cubic Hermite interpolant of `(t, sin t, 0)` at `n + 1` even stations on
/// `[0, len]`, its inner knots held three times (one Bézier piece per span).
fn sine_hermite(n: usize, len: f64) -> NurbsCurve<3> {
    let h = len / n as f64;
    let f = |t: f64| [t, t.sin(), 0.0];
    let df = |t: f64| [1.0, t.cos(), 0.0];
    let step = |p: [f64; 3], d: [f64; 3], s: f64| [p[0] + s * d[0], p[1] + s * d[1], p[2]];
    let mut pts = Vec::new();
    let mut knots = vec![0.0; 4];
    for i in 0..n {
        let (a, b) = (i as f64 * h, (i + 1) as f64 * h);
        if i == 0 {
            pts.push(f(a));
        }
        pts.push(step(f(a), df(a), h / 3.0));
        pts.push(step(f(b), df(b), -h / 3.0));
        pts.push(f(b));
        if i + 1 < n {
            knots.extend([b, b, b]);
        }
    }
    knots.extend([len; 4]);
    NurbsCurve::new(KnotVector::new(3, knots).unwrap(), pts, None).unwrap()
}

fn distinct(knots: &[f64]) -> Vec<f64> {
    let mut d = knots.to_vec();
    d.dedup();
    d
}

fn dist<const D: usize>(a: [f64; D], b: [f64; D]) -> f64 {
    a.iter()
        .zip(&b)
        .map(|(x, y)| (x - y) * (x - y))
        .sum::<f64>()
        .sqrt()
}

#[test]
fn one_cubic_written_as_dense_hermite_pieces_comes_back_as_its_one_bezier() {
    // closed form: a cubic Bézier and the rational quarter circle, each cut at 19 knots held
    // three times (piecewise Bézier on 20 spans, 61 control points), and the Bézier's plane
    // copy in its own call. The fit's space on no inner knot holds them exactly, so the search
    // stops at its first fit.
    let p = [
        [0.0, 0.0, 0.0],
        [1.0, 2.0, 0.0],
        [3.0, 2.0, 1.0],
        [4.0, 0.0, 0.0],
    ];
    let cut: Vec<f64> = (1..20).map(|i| f64::from(i) / 20.0).collect();
    let space = refined(&bezier(&p), &cut, 3);
    let circle = refined(&quarter_circle(), &cut, 3);
    assert_eq!(space.points().len(), 61);
    let fit = fit_shared_knots(&[space, circle.clone()], &[1e-9, 1e-9], &[], true).unwrap();
    assert_eq!(fit.knots.knots(), &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]);
    assert_eq!(fit.fits, 1);
    assert!(fit.within(&[1e-9; 2]), "{:?}", fit.bounds);
    for (q, want) in fit.curves[0].points().iter().zip(&p) {
        assert!(dist(*q, *want) < 1e-12, "{q:?}");
    }
    let flat_p = p.map(|[x, y, _]| [x, y]);
    let flat = refined(&bezier(&flat_p), &cut, 3);
    let flat_fit = fit_shared_knots(&[flat], &[1e-9], &[], true).unwrap();
    assert_eq!(flat_fit.knots, fit.knots);
    for (q, want) in flat_fit.curves[0].points().iter().zip(&flat_p) {
        assert!(dist(*q, *want) < 1e-12, "{q:?}");
    }
    // the circle's fit is on the unit circle within its bound, and the bound holds the fit's
    // sampled distance from the source
    let c = &fit.curves[1];
    for i in 0..=400 {
        let t = f64::from(i) / 400.0;
        let at = c.point(t, Approach::Below).unwrap();
        assert!(
            (dist(at, [0.0; 3]) - 1.0).abs() <= fit.bounds[1] + 1e-13,
            "{t}"
        );
        let d = dist(at, circle.point(t, Approach::Below).unwrap());
        assert!(d <= fit.bounds[1], "{t}: {d} > {}", fit.bounds[1]);
    }
}

#[test]
fn a_hermite_sine_is_fitted_on_fewer_knots_within_its_budget_and_its_closed_form() {
    // the cubic Hermite interpolant of the sine on 64 even spans over [0, 2 pi], 193 control
    // points; its own error from the sine is at most h^4/384 max|sin''''| = h^4/384 (h = pi/32)
    let len = 2.0 * std::f64::consts::PI;
    let n = 64;
    let src = sine_hermite(n, len);
    let h = len / n as f64;
    let hermite = h * h * h * h / 384.0;
    let budget = 1e-6;
    let fit = fit_shared_knots(std::slice::from_ref(&src), &[budget], &[], true).unwrap();
    assert!(fit.within(&[budget]), "{:?}", fit.bounds);
    let c = &fit.curves[0];
    // a fit is handed back only with fewer control points than its source: this one is a fit
    assert!(fit.bounds[0] > 0.0);
    assert!(
        c.points().len() < src.points().len(),
        "{} of {}",
        c.points().len(),
        src.points().len()
    );
    let own = distinct(src.knots());
    assert!(distinct(fit.knots.knots()).iter().all(|u| own.contains(u)));
    for i in 0..=4000 {
        let t = len * f64::from(i) / 4000.0;
        let at = c.point(t, Approach::Below).unwrap();
        let d = dist(at, src.point(t, Approach::Below).unwrap());
        assert!(d <= fit.bounds[0], "{t}: {d}");
        let e = dist(at, [t, t.sin(), 0.0]);
        assert!(e <= fit.bounds[0] + hermite + 1e-12, "{t}: {e}");
    }
    // the end derivatives are the source's
    for (t, side) in [(0.0, Approach::Above), (len, Approach::Below)] {
        let [_, d0] = c.derivs::<2>(t, side).unwrap();
        let [_, d1] = src.derivs::<2>(t, side).unwrap();
        assert!(dist(d0, d1) < 1e-12, "{d0:?} {d1:?}");
    }
}

#[test]
fn a_held_knot_stays_as_many_times_as_asked() {
    let len = 2.0 * std::f64::consts::PI;
    let src = sine_hermite(64, len);
    let at = distinct(src.knots())[32];
    let fit = fit_shared_knots(
        std::slice::from_ref(&src),
        &[1e-6],
        &[HeldKnot {
            at,
            multiplicity: 2,
        }],
        false,
    )
    .unwrap();
    assert!(fit.within(&[1e-6]));
    assert!(fit.knots.knots().iter().filter(|u| **u == at).count() >= 2);
}

#[test]
fn a_budget_below_rounding_gives_the_source_back_as_it_is() {
    // no fit is within 1e-300 of a curve of size 1 (its rounding alone is about 1e-16): the
    // search holds every knot as often as the source does, where a fit has the source's
    // control points, and the source itself is returned, bound 0
    let src = sine_hermite(16, 1.0);
    let fit = fit_shared_knots(std::slice::from_ref(&src), &[1e-300], &[], true).unwrap();
    assert!(fit.within(&[1e-300]));
    assert_eq!(fit.bounds, vec![0.0]);
    assert_eq!(fit.curves[0], src);
    assert_eq!(fit.knots.knots(), src.knots());
}

#[test]
fn hostile_input_is_refused_not_a_panic() {
    let src = sine_hermite(8, 1.0);
    let other = sine_hermite(9, 1.0);
    let one = std::slice::from_ref(&src);
    let none: &[NurbsCurve<3>] = &[];
    assert_eq!(
        fit_shared_knots(none, &[], &[], true),
        Err(FitError::NoCurves)
    );
    assert_eq!(
        fit_shared_knots(one, &[], &[], true),
        Err(FitError::Budgets)
    );
    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            fit_shared_knots(one, &[bad], &[], true),
            Err(FitError::Budgets)
        );
    }
    assert_eq!(
        fit_shared_knots(&[src.clone(), other], &[1e-6, 1e-6], &[], true),
        Err(FitError::Members { index: 1 })
    );
    let not_a_knot = HeldKnot {
        at: 0.3,
        multiplicity: 1,
    };
    assert_eq!(
        fit_shared_knots(one, &[1e-6], &[not_a_knot], true),
        Err(FitError::HeldKnot {
            at: 0.3,
            multiplicity: 1
        })
    );
    let too_many = HeldKnot {
        at: 0.5,
        multiplicity: 4,
    };
    assert!(matches!(
        fit_shared_knots(one, &[1e-6], &[too_many], true),
        Err(FitError::HeldKnot { .. })
    ));
    let mut k = src.knots().to_vec();
    k[0] = -1.0;
    let unclamped =
        NurbsCurve::new(KnotVector::new(3, k).unwrap(), src.points().to_vec(), None).unwrap();
    assert_eq!(
        fit_shared_knots(&[unclamped], &[1e-6], &[], true),
        Err(FitError::Unclamped)
    );
    // an inner knot held four times or an end five times (degree 3), the pin's last two
    // refusals, are no curve here: `NurbsCurve` refuses a knot vector that is not continuous
    // a space of four dimensions
    let wide = bezier(&[[0.0; 4], [1.0; 4]]);
    assert_eq!(
        fit_shared_knots(&[wide], &[1e-6], &[], true),
        Err(FitError::Dimension { dimension: 4 })
    );
}
