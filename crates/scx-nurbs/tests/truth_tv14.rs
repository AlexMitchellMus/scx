// Written for solidcorex. Apache-2.0.
//! Truth tests for NURBS basis functions, knots, splitting and interpolation (research 83, TV14;
//! 02 §8.5): partition of unity, closed-form Bernstein and hat functions, a rational arc staying
//! on its circle, and an interpolant meeting its data. Every expected value is a closed form or
//! an invariant; none is read from the pin or from an earlier run of scx.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::disallowed_methods
)]

use scx_nurbs::bezier::binomial;
use scx_nurbs::fit::{End, Param, interpolate, parameters};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

const SIDES: [Approach; 2] = [Approach::Below, Approach::Above];

fn kv(p: usize, knots: &[f64]) -> KnotVector {
    KnotVector::new(p, knots.to_vec()).unwrap()
}

/// The basis functions sum to one and their derivatives to zero, at every parameter and from
/// both sides, on a quadratic with simple, double and end knots; and on the third alive function
/// of the span `[1, 2)` of `U = {0,0,0,1,2,3,3,3}`, `N = (u - 1)^2 / 2`.
#[test]
fn the_basis_is_a_partition_of_unity_and_its_derivatives_sum_to_zero() {
    let cases = [
        (2, vec![0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0]),
        (
            2,
            vec![0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0, 5.0, 5.0, 5.0],
        ),
        (
            3,
            vec![0.0, 0.0, 0.0, 0.0, 0.3, 0.3, 0.7, 1.0, 1.0, 1.0, 1.0],
        ),
    ];
    for (p, knots) in &cases {
        let k = kv(*p, knots);
        let (lo, hi) = k.ends();
        for step in 0..=50 {
            let u = lo + (hi - lo) * f64::from(step) / 50.0;
            for side in SIDES {
                let d = k.basis_derivs::<3>(u, side).unwrap();
                let sum: f64 = d.row(0).unwrap().iter().sum();
                let dsum: f64 = d.row(1).unwrap().iter().sum();
                let ddsum: f64 = d.row(2).unwrap().iter().sum();
                assert!((sum - 1.0).abs() < 1e-14, "p {p} u {u} {side}: {sum}");
                assert!(dsum.abs() < 1e-12, "p {p} u {u} {side}: {dsum}");
                assert!(ddsum.abs() < 1e-11, "p {p} u {u} {side}: {ddsum}");
                assert!(d.row(0).unwrap().iter().all(|&v| v >= -1e-15), "{u}");
                // the values alone are the first row
                assert_eq!(k.basis(u, side).unwrap().values(), d.row(0).unwrap());
            }
        }
    }
    let k = kv(2, &[0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0]);
    let d = k.basis_derivs::<2>(1.5, Approach::Above).unwrap();
    assert_eq!(d.span(), 3);
    assert_eq!(d.first(), 1);
    // N3 on [1, 2) is (u - 1)^2 / 2: 1/8 at 3/2, slope 1/2 (exact in binary).
    assert_eq!(d.row(0).unwrap()[2], 0.125);
    assert_eq!(d.row(1).unwrap()[2], 0.5);
    // N1 on [1, 2) is (2 - u)^2 / 2: 1/8, slope -1/2.
    assert_eq!(d.row(0).unwrap()[0], 0.125);
    assert_eq!(d.row(1).unwrap()[0], -0.5);
}

/// Degree 1 on `U = {0,0,1,2,2}`: the middle function is the hat on `[0, 2]`, 1/2 at 1/2 rising
/// with slope 1 and 1/2 at 3/2 falling with slope -1.
#[test]
fn the_degree_one_basis_is_the_hat_and_its_slope() {
    let k = kv(1, &[0.0, 0.0, 1.0, 2.0, 2.0]);
    let rising = k.basis_derivs::<2>(0.5, Approach::Above).unwrap();
    assert_eq!(rising.first(), 0);
    assert_eq!(rising.row(0).unwrap(), [0.5, 0.5]);
    assert_eq!(rising.row(1).unwrap(), [-1.0, 1.0]);
    let falling = k.basis_derivs::<2>(1.5, Approach::Above).unwrap();
    assert_eq!(falling.first(), 1);
    assert_eq!(falling.row(0).unwrap(), [0.5, 0.5]);
    assert_eq!(falling.row(1).unwrap(), [-1.0, 1.0]);
    // The hat's own value (index 1): 1/2 at 1/2 with slope 1, 1/2 at 3/2 with slope -1, 1 at 1.
    assert_eq!(
        (rising.row(0).unwrap()[1], rising.row(1).unwrap()[1]),
        (0.5, 1.0)
    );
    assert_eq!(
        (falling.row(0).unwrap()[0], falling.row(1).unwrap()[0]),
        (0.5, -1.0)
    );
    assert_eq!(k.basis(1.0, Approach::Above).unwrap().values(), [1.0, 0.0]);
}

/// The Bernstein basis of degree three at one half is `(1, 3, 3, 1) / 8`; its first derivative
/// is `3 (B2_{i-1} - B2_i)` and its second `6 (B1_{i-2} - 2 B1_{i-1} + B1_i)`; past the end
/// span it continues as the same polynomial, `B_i(u) = C(3, i) u^i (1 - u)^(3 - i)`.
#[test]
fn the_cubic_bezier_basis_and_its_derivatives_are_the_bernstein_polynomials() {
    let k = kv(3, &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]);
    let d = k.basis_derivs::<3>(0.5, Approach::Above).unwrap();
    assert_eq!(d.row(0).unwrap(), [0.125, 0.375, 0.375, 0.125]);
    assert_eq!(d.row(1).unwrap(), [-0.75, -0.75, 0.75, 0.75]);
    assert_eq!(d.row(2).unwrap(), [3.0, -3.0, -3.0, 3.0]);
    for u in [-0.5, 1.5, 2.0, -1.0] {
        for side in SIDES {
            let b = k.basis(u, side).unwrap();
            assert_eq!(b.span(), 3, "{u}");
            for (i, got) in b.values().iter().enumerate() {
                let want =
                    binomial(3, i).unwrap() * u.powi(i as i32) * (1.0 - u).powi(3 - i as i32);
                assert!((got - want).abs() < 1e-14, "u {u} i {i}: {got} {want}");
            }
        }
    }
}

/// The first function of the quadratic Bezier basis is `(1 - u)^2`: value 1, slope -2, second
/// derivative 2, third 0 at the start; the last is `u^2`: 1, 2, 2, 0 at the end.
#[test]
fn the_quadratic_basis_at_its_ends_has_the_derivatives_of_the_end_polynomials() {
    let k = kv(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]);
    let start = k.basis_derivs::<4>(0.0, Approach::Above).unwrap();
    let end = k.basis_derivs::<4>(1.0, Approach::Below).unwrap();
    let column = |d: &scx_nurbs::BasisDerivs<4>, i: usize| -> Vec<f64> {
        (0..4).map(|r| d.row(r).unwrap()[i]).collect()
    };
    assert_eq!(column(&start, 0), [1.0, -2.0, 2.0, 0.0]);
    assert_eq!(column(&end, 2), [1.0, 2.0, 2.0, 0.0]);
    // the other functions vanish at the end they do not touch
    assert_eq!(start.row(0).unwrap(), [1.0, 0.0, 0.0]);
    assert_eq!(end.row(0).unwrap(), [0.0, 0.0, 1.0]);
}

/// Inserting knots one at a time into `U = {0,0,0,1/2,1,1,1}` merges them in order, a repeated
/// knot adds to its multiplicity, and a knot at an end of the domain is refused.
#[test]
fn inserted_knots_merge_in_order_and_the_ends_are_refused() {
    let r = kv(2, &[0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]);
    let s = [0.25, 0.5, 0.75]
        .iter()
        .try_fold(r.clone(), |k, &u| k.inserted(u, 1))
        .unwrap();
    assert_eq!(
        s.knots(),
        [0.0, 0.0, 0.0, 0.25, 0.5, 0.5, 0.75, 1.0, 1.0, 1.0]
    );
    for u in [0.0, 1.0, -0.5, 1.5, f64::NAN, f64::INFINITY] {
        assert!(r.inserted(u, 1).is_err(), "{u}");
    }
    // a knot may not pass the degree: 1/2 twice more would make multiplicity three
    assert!(r.inserted(0.5, 2).is_err());
    assert!(r.inserted(0.5, 1).is_ok());
}

fn cubic() -> NurbsCurve<3> {
    let p = vec![
        [0.0, 0.0, 0.0],
        [1.0, 2.0, 0.5],
        [2.5, -1.0, 1.0],
        [4.0, 1.5, -0.5],
        [5.0, 0.0, 2.0],
        [7.0, 2.0, 0.0],
    ];
    let k = kv(
        3,
        &[0.0, 0.0, 0.0, 0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0, 1.0, 1.0, 1.0],
    );
    NurbsCurve::new(k, p, None).unwrap()
}

fn same_over(a: &NurbsCurve<3>, b: &NurbsCurve<3>, tol: f64) {
    let dom = a.domain();
    for i in 0..=40 {
        let u = dom.min() + (dom.max() - dom.min()) * f64::from(i) / 40.0;
        let (p, q) = (
            a.point(u, Approach::Above).unwrap(),
            b.point(u, Approach::Above).unwrap(),
        );
        for k in 0..3 {
            assert!((p[k] - q[k]).abs() <= tol, "u {u}: {p:?} {q:?}");
        }
    }
}

/// A split gives two clamped pieces over `[lo, u]` and `[u, hi]` that are the curve on each side,
/// start and end on its end points and meet at its point at `u`; at an interior knot too.
#[test]
fn the_two_pieces_of_a_split_are_the_curve_on_each_side() {
    let c = cubic();
    for u in [0.4, 1.0 / 3.0, 0.9] {
        let (before, after) = c.split(u).unwrap();
        assert_eq!(before.degree(), 3);
        assert_eq!(after.degree(), 3);
        assert_eq!((before.domain().min(), before.domain().max()), (0.0, u));
        assert_eq!((after.domain().min(), after.domain().max()), (u, 1.0));
        assert!(before.knot_vector().is_clamped() && after.knot_vector().is_clamped());
        same_over(&before, &c, 1e-12);
        same_over(&after, &c, 1e-12);
        assert_eq!(before.points()[0], c.points()[0]);
        assert_eq!(after.points().last(), c.points().last());
        let (m0, m1) = (*before.points().last().unwrap(), after.points()[0]);
        let at = c.point(u, Approach::Above).unwrap();
        for k in 0..3 {
            assert!((m0[k] - m1[k]).abs() < 1e-12 && (m0[k] - at[k]).abs() < 1e-12);
        }
    }
}

/// A rational quarter circle of radius 10 split in two stays rational of degree two, and every
/// point of each piece is at distance 10 from the centre.
#[test]
fn a_split_arc_stays_rational_on_its_circle() {
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let arc = NurbsCurve::new(
        kv(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
        vec![[10.0, 0.0, 0.0], [10.0, 10.0, 0.0], [0.0, 10.0, 0.0]],
        Some(vec![1.0, w, 1.0]),
    )
    .unwrap();
    let (before, after) = arc.split(0.5).unwrap();
    for piece in [&before, &after] {
        assert!(piece.is_rational());
        assert_eq!(piece.degree(), 2);
        same_over(piece, &arc, 1e-12);
        let dom = piece.domain();
        for i in 0..=20 {
            let u = dom.min() + (dom.max() - dom.min()) * f64::from(i) / 20.0;
            let p = piece.point(u, Approach::Above).unwrap();
            let r2 = p[0] * p[0] + p[1] * p[1];
            assert!((r2 - 100.0).abs() < 1e-9, "r^2 = {r2}");
        }
    }
}

/// A knot or a split at an end of the domain, outside it, or at a NaN or infinity is refused.
#[test]
fn a_knot_or_a_split_at_an_end_outside_or_not_finite_is_refused() {
    let c = cubic();
    for u in [0.0, 1.0, -0.5, 1.5, f64::NAN, f64::INFINITY] {
        assert!(c.insert_knot(u, 1).is_err(), "insert {u}");
        assert!(c.split(u).is_err(), "split {u}");
    }
    assert!(c.insert_knot(0.4, 1).is_ok());
}

/// Pascal's rule holds for every binomial the table gives, and each row sums to `2^n`.
#[test]
fn the_binomials_are_pascals_triangle() {
    for n in 1..=30usize {
        let mut total = 0.0;
        for k in 0..=n {
            let b = binomial(n, k).unwrap();
            total += b;
            let above = binomial(n - 1, k).unwrap();
            let left = if k == 0 {
                0.0
            } else {
                binomial(n - 1, k - 1).unwrap()
            };
            assert_eq!(b, above + left, "C({n}, {k})");
        }
        assert_eq!(total, 2f64.powi(n as i32), "row {n}");
    }
    assert_eq!(binomial(17, 8), Some(24310.0));
    assert_eq!(binomial(4, 5), Some(0.0));
}

/// A rational quarter circle is exactly the circle: every point at radius 1, the derivative
/// square to the radius, and at the start `C'(0) = p w1 / w0 (P1 - P0) = 2 (1/sqrt 2) (0, 1)`.
#[test]
fn a_rational_quadratic_arc_is_exact_on_its_circle() {
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let arc = NurbsCurve::new(
        kv(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
        vec![[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]],
        Some(vec![1.0, w, 1.0]),
    )
    .unwrap();
    for u in [0.0, 0.3, 0.5, 1.0] {
        let [p, d] = arc.derivs::<2>(u, Approach::Above).unwrap();
        assert!(
            (p[0] * p[0] + p[1] * p[1] - 1.0).abs() < 1e-14,
            "{u}: off the circle"
        );
        assert!(
            (p[0] * d[0] + p[1] * d[1]).abs() < 1e-13,
            "{u}: not tangent"
        );
    }
    let [_, d] = arc.derivs::<2>(0.0, Approach::Above).unwrap();
    assert!(
        d[0].abs() < 1e-14 && (d[1] - 2.0 * w).abs() < 1e-14 && d[2] == 0.0,
        "{d:?}"
    );
}

fn data() -> Vec<[f64; 3]> {
    vec![
        [0.0, 0.0, 0.0],
        [1.0, 2.0, 0.5],
        [2.0, 2.5, 1.0],
        [3.5, 1.0, 0.0],
        [4.0, -1.0, 1.5],
    ]
}

fn close(a: [f64; 3], b: [f64; 3], tol: f64) -> bool {
    (0..3).all(|k| (a[k] - b[k]).abs() <= tol)
}

/// A cubic through points at their chord-length parameters, with both end tangents given, has
/// `n + 3` control points, passes through every point at its parameter and has the tangents at
/// its ends; the small cases (two to four points) hold too.
#[test]
fn a_cubic_interpolates_its_points_and_end_tangents() {
    let a = data();
    let (ds, de) = ([3.0, 4.0, 0.0], [0.0, -5.0, 0.0]);
    let t = parameters(&a, Param::ChordLength).unwrap();
    let (s, e) = (End::Tangent { d1: ds }, End::Tangent { d1: de });
    let c = interpolate(&a, &t, 3, &s, &e)
        .unwrap()
        .into_curve()
        .unwrap();
    assert_eq!((c.points().len(), c.degree()), (a.len() + 2, 3));
    for (q, u) in a.iter().zip(&t) {
        assert!(
            close(c.point(*u, Approach::Above).unwrap(), *q, 1e-9),
            "{u}"
        );
    }
    let [_, d0] = c.derivs::<2>(0.0, Approach::Above).unwrap();
    let [_, d1] = c.derivs::<2>(1.0, Approach::Below).unwrap();
    assert!(close(d0, ds, 1e-9) && close(d1, de, 1e-9), "{d0:?} {d1:?}");
    for k in 1..4 {
        let t = parameters(&a[..=k], Param::Uniform).unwrap();
        let c = interpolate(&a[..=k], &t, 3, &s, &e)
            .unwrap()
            .into_curve()
            .unwrap();
        assert!(
            close(c.point(1.0, Approach::Below).unwrap(), a[k], 1e-9),
            "{k}"
        );
        for (q, u) in a[..=k].iter().zip(&t) {
            assert!(
                close(c.point(*u, Approach::Above).unwrap(), *q, 1e-9),
                "{k} {u}"
            );
        }
    }
}

/// A quartic with a first and a second derivative at the start and a first at the end passes
/// through its points and holds all three, with `n + 4` control points.
#[test]
fn a_quartic_interpolates_its_points_and_holds_end_derivatives_of_different_orders() {
    let a = data();
    let ds = ([3.0, 4.0, 0.0], [1.0, -2.0, 0.5]);
    let de = [0.0, -5.0, 0.0];
    let t = parameters(&a, Param::ChordLength).unwrap();
    let s = End::Curvature { d1: ds.0, d2: ds.1 };
    let e = End::Tangent { d1: de };
    let c = interpolate(&a, &t, 4, &s, &e)
        .unwrap()
        .into_curve()
        .unwrap();
    assert_eq!(c.points().len(), a.len() + 3);
    for (q, u) in a.iter().zip(&t) {
        assert!(
            close(c.point(*u, Approach::Above).unwrap(), *q, 1e-9),
            "{u}"
        );
    }
    let [p0, d1, d2] = c.derivs::<3>(0.0, Approach::Above).unwrap();
    assert!(close(p0, a[0], 1e-9) && close(d1, ds.0, 1e-9) && close(d2, ds.1, 1e-8));
    let [_, d] = c.derivs::<2>(1.0, Approach::Below).unwrap();
    assert!(close(d, de, 1e-9));
}
