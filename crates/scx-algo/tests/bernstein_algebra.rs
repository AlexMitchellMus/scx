// Written for solidcorex. Apache-2.0.
//! The tensor algebra the convexity certificate of an order-2 setback fill reads (PF911; the
//! pin's `blend_setback/certify.rs`): products, 3 x 3 and 4 x 4 determinants of polynomials,
//! and the nonnegativity test by halving.
//!
//! The pin's `products_from_the_table_are_the_per_coefficient_products_bit_for_bit` is
//! [`products_are_the_per_coefficient_products_bit_for_bit`]: a product whose factors are
//! scaled by their binomials once is the per-coefficient product, bit for bit.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_algo::bernstein::{Bernstein2, Nonneg, binomial};

/// A fixed-seed generator of coefficients in [-1, 1), with exact zeros (both signs)
/// sprinkled in (the pin test's own).
struct Lcg(u64);

impl Lcg {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        let x = ((self.0 >> 11) as f64) / ((1u64 << 53) as f64) * 2.0 - 1.0;
        match self.0 % 11 {
            0 => 0.0,
            1 => -0.0,
            _ => x,
        }
    }

    fn poly(&mut self, p: usize, q: usize) -> Bernstein2 {
        let c = (0..(p + 1) * (q + 1)).map(|_| self.next()).collect();
        Bernstein2::new(p, q, c).unwrap()
    }
}

/// The product with every coefficient scaled by its binomials at each use, in the
/// convolution's order.
fn reference_mul(a: &Bernstein2, b: &Bernstein2) -> Bernstein2 {
    let ((ap, aq), (bp, bq)) = (a.degrees(), b.degrees());
    let (p, q) = (ap + bp, aq + bq);
    let mut out = vec![0.0; (p + 1) * (q + 1)];
    for i in 0..=ap {
        for j in 0..=aq {
            let x = a.coefficients()[i * (aq + 1) + j] * binomial(ap, i) * binomial(aq, j);
            for k in 0..=bp {
                for l in 0..=bq {
                    let y = b.coefficients()[k * (bq + 1) + l] * binomial(bp, k) * binomial(bq, l);
                    out[(i + k) * (q + 1) + j + l] += x * y;
                }
            }
        }
    }
    for i in 0..=p {
        for j in 0..=q {
            out[i * (q + 1) + j] /= binomial(p, i) * binomial(q, j);
        }
    }
    Bernstein2::new(p, q, out).unwrap()
}

fn same_bits(a: &Bernstein2, b: &Bernstein2) {
    assert_eq!(a.degrees(), b.degrees());
    for (x, y) in a.coefficients().iter().zip(b.coefficients()) {
        assert_eq!(x.to_bits(), y.to_bits(), "{x} vs {y}");
    }
}

#[test]
fn products_are_the_per_coefficient_products_bit_for_bit() {
    let mut rng = Lcg(1557);
    for (p, q, r, s) in [
        (0, 0, 0, 0),
        (0, 3, 2, 0),
        (1, 1, 9, 9),
        (3, 9, 12, 27),
        (9, 9, 9, 9),
        (2, 5, 0, 7),
        (33, 35, 35, 33),
    ] {
        let (a, b) = (rng.poly(p, q), rng.poly(r, s));
        same_bits(&a.mul(&b).unwrap(), &reference_mul(&a, &b));
    }
}

/// A 3 x 3 determinant at a point is the determinant of the values there.
#[test]
fn det3_is_the_determinant_of_the_values() {
    let mut rng = Lcg(7);
    let m: Vec<Bernstein2> = (0..9).map(|k| rng.poly(k % 3 + 1, 2)).collect();
    let r = |i: usize| [&m[3 * i], &m[3 * i + 1], &m[3 * i + 2]];
    let d = Bernstein2::det3([r(0), r(1), r(2)]).unwrap();
    assert_eq!(d.degrees(), (6, 6));
    for (u, v) in [(0.0, 0.0), (0.3, 0.7), (1.0, 0.25), (0.5, 1.0)] {
        let x = |i: usize| m[i].eval(u, v);
        let want = x(0) * (x(4) * x(8) - x(5) * x(7)) - x(1) * (x(3) * x(8) - x(5) * x(6))
            + x(2) * (x(3) * x(7) - x(4) * x(6));
        let got = d.eval(u, v);
        assert!(
            (got - want).abs() <= 1e-12 * (1.0 + want.abs()),
            "{got} vs {want}"
        );
    }
}

/// A 4 x 4 determinant along its last row, from the minors of the first three, is the
/// determinant of the values; constants in the last row (the certificate's `(e, 0)`) too.
#[test]
fn det4_along_its_last_row_is_the_determinant_of_the_values() {
    let mut rng = Lcg(31);
    let row = |rng: &mut Lcg, p: usize| -> [Bernstein2; 4] {
        [
            rng.poly(p, 2),
            rng.poly(p, 2),
            rng.poly(p, 2),
            rng.poly(p, 2),
        ]
    };
    let rows = [row(&mut rng, 2), row(&mut rng, 1), row(&mut rng, 2)];
    let minors = Bernstein2::det4_minors([&rows[0], &rows[1], &rows[2]]).unwrap();
    let last = row(&mut rng, 0);
    let constants = [0.6, -0.8, 0.0, 0.0].map(Bernstein2::constant);
    for last in [&last, &constants] {
        let d = Bernstein2::det4_along([&last[0], &last[1], &last[2], &last[3]], &minors).unwrap();
        for (u, v) in [(0.0, 1.0), (0.4, 0.6), (0.9, 0.1)] {
            let mut a = [[0.0; 4]; 4];
            for (r, row) in rows.iter().chain(core::iter::once(last)).enumerate() {
                for (c, x) in row.iter().enumerate() {
                    a[r][c] = x.eval(u, v);
                }
            }
            let want = det4(a);
            let got = d.eval(u, v);
            assert!(
                (got - want).abs() <= 1e-12 * (1.0 + want.abs()),
                "{got} vs {want}"
            );
        }
    }
}

fn det4(a: [[f64; 4]; 4]) -> f64 {
    let det3 = |m: [[f64; 3]; 3]| {
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    };
    (0..4)
        .map(|c| {
            let mut m = [[0.0; 3]; 3];
            for (r, row) in m.iter_mut().enumerate() {
                let kept = (0..4).filter(|&k| k != c);
                for (slot, k) in row.iter_mut().zip(kept) {
                    *slot = a[r][k];
                }
            }
            let sign = if (3 + c) % 2 == 0 { 1.0 } else { -1.0 };
            sign * a[3][c] * det3(m)
        })
        .sum()
}

/// Proved where every coefficient is at least `-eps`; refuted by a negative value at a
/// corner of a piece; undecided where halving to the depth leaves a negative interior
/// coefficient only.
#[test]
fn nonneg_proves_refutes_and_stops_at_its_depth() {
    // (u - 1/2)^2 + (v - 1/2)^2 - eps: negative only near the middle
    let square = |t: f64| Bernstein2::new(2, 0, vec![t * t, t * (t - 1.0), (1.0 - t) * (1.0 - t)]);
    let x = square(0.5).unwrap();
    let y = Bernstein2::new(0, 2, vec![0.25, -0.25, 0.25]).unwrap();
    let f = x.add(&y).unwrap();
    assert_eq!(f.nonneg(0.0, 0), Nonneg::Undecided);
    assert_eq!(
        f.nonneg(0.0, 6),
        Nonneg::Proved,
        "the minimum, 0, is at the middle"
    );
    let lower = f.add(&Bernstein2::constant(-1e-3)).unwrap();
    assert_eq!(
        lower.nonneg(0.0, 6),
        Nonneg::Refuted,
        "below zero at the middle"
    );
    assert_eq!(lower.nonneg(2e-3, 6), Nonneg::Proved, "within eps");
    let tiny = f.add(&Bernstein2::constant(-1e-12)).unwrap();
    assert_eq!(
        tiny.nonneg(0.0, 2),
        Nonneg::Refuted,
        "the middle is a corner after one halving"
    );
    let corner = Bernstein2::new(1, 1, vec![-1.0, 1.0, 1.0, 1.0]).unwrap();
    assert_eq!(corner.nonneg(0.0, 6), Nonneg::Refuted);
    let interior = Bernstein2::new(2, 2, vec![1.0, 1.0, 1.0, 1.0, -0.5, 1.0, 1.0, 1.0, 1.0]);
    let interior = interior.unwrap();
    assert_eq!(interior.nonneg(0.0, 0), Nonneg::Undecided);
    assert_eq!(interior.nonneg(0.0, 3), Nonneg::Proved);
}
