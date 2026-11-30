// Written for solidcorex. Apache-2.0.
//! Truth tests for NURBS curve edits, binomials and the certified distance on hostile numbers
//! (research 81, TP-nurbs-a; 02 §8.5). Every expected value is a closed form or an invariant;
//! none is read from the pin or from an earlier run of scx:
//!
//! - a piece of a curve along an iso-line keeps the shared coordinate to the bit, whichever
//!   split made it, and two splits trim a curve to the curve on the interval;
//! - a binomial coefficient is exact where it is a double and absent where it is not, against
//!   Pascal's triangle in integers;
//! - the span bounds of two curves of any finite size chain over the domain, are finite and
//!   not negative, or are refused: never a panic.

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
use scx_nurbs::deviation::distance_by_span;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

/// `x` is shared by every control point of a curve along the iso-line `x = u`: every control
/// point of a piece, from a split or from two, has that `x` to the bit, and the cut end is the
/// parameter asked for. (`issue_2479`'s seam trim, u = 6 pi, v from 0 to 22, cut at v = 1, got
/// `u` an ulp past `6 pi` from the rounded `alf u + (1 - alf) u`.)
#[test]
fn a_piece_along_an_iso_line_keeps_its_shared_coordinate() {
    let u = 18.849_555_921_538_76;
    let line = NurbsCurve::<3>::new(
        KnotVector::new(1, vec![0.0, 0.0, 22.0, 22.0]).unwrap(),
        vec![[u, 0.0, 0.0], [u, 22.0, 0.0]],
        None,
    )
    .unwrap();
    for cut in [1.0, 0.1, 7.3, 21.0, 21.999_999_999] {
        let (before, after) = line.split(cut).unwrap();
        for p in before.points().iter().chain(after.points()) {
            assert_eq!(p[0], u, "cut {cut}");
        }
        // the cut point is the curve at the cut (a rounding off it), and both halves share it
        let (e, s) = (before.points().last().unwrap(), after.points()[0]);
        assert_eq!(e, &s);
        assert!(
            (e[1] - cut).abs() <= 4.0 * f64::EPSILON * cut,
            "cut {cut}: {}",
            e[1]
        );
    }
    // a trim is two splits: the piece of the second cut's left half over the first's right
    let (_, rest) = line.split(1.0).unwrap();
    let (trim, _) = rest.split(21.0).unwrap();
    for p in trim.points() {
        assert_eq!(p[0], u);
    }
    assert!((trim.points()[0][1] - 1.0).abs() <= 4.0 * f64::EPSILON);
    assert!((trim.points().last().unwrap()[1] - 21.0).abs() <= 8.0 * f64::EPSILON * 21.0);
    // a curve with a rational weight too
    let rational = NurbsCurve::<3>::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 22.0, 22.0, 22.0]).unwrap(),
        vec![[u, 0.0, 0.0], [u, 11.0, 0.0], [u, 22.0, 0.0]],
        Some(vec![1.0, 0.7, 1.0]),
    )
    .unwrap();
    let (before, after) = rational.split(1.0).unwrap();
    for p in before.points().iter().chain(after.points()) {
        assert_eq!(p[0], u);
    }
}

/// A trim by two splits is the curve over the interval, at every parameter inside it, and its
/// domain is the interval; a cut at an end of the domain or outside it is refused.
#[test]
fn two_splits_trim_a_curve_to_its_interval() {
    let c = NurbsCurve::<3>::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            [0.0, 0.0, 0.0],
            [1.0, 2.0, 0.0],
            [3.0, 3.0, 1.0],
            [4.0, 0.0, 2.0],
            [6.0, 1.0, 0.5],
        ],
        None,
    )
    .unwrap();
    let (_, rest) = c.split(0.2).unwrap();
    let (trim, _) = rest.split(0.8).unwrap();
    assert_eq!((trim.domain().min(), trim.domain().max()), (0.2, 0.8));
    for i in 0..=60 {
        let t = 0.2 + 0.6 * f64::from(i) / 60.0;
        let a = trim.point(t, Approach::Above).unwrap();
        let b = c.point(t, Approach::Above).unwrap();
        for k in 0..3 {
            assert!((a[k] - b[k]).abs() < 1e-12, "{t}");
        }
    }
    for cut in [0.0, 1.0, -0.1, 1.1] {
        assert!(c.split(cut).is_err(), "{cut}");
    }
    // a zero-length trim: the second cut equals the first, so no domain is left
    let (_, rest) = c.split(0.5).unwrap();
    assert!(rest.split(0.5).is_err());
}

/// `binomial(n, k)` is Pascal's triangle in integers, exact, for every entry up to `2^53` and
/// absent above it (where not every integer is a double), for every row to 70.
#[test]
fn binomials_are_pascals_triangle_where_they_fit_a_double() {
    let mut row: Vec<u128> = vec![1];
    for n in 0..=70usize {
        if n > 0 {
            let mut next = vec![1u128; n + 1];
            for k in 1..n {
                next[k] = row[k - 1] + row[k];
            }
            row = next;
        }
        for (k, &want) in row.iter().enumerate() {
            let got = binomial(n, k);
            if want <= 1 << 53 {
                assert_eq!(got, Some(want as f64), "C({n}, {k})");
            } else {
                assert_eq!(got, None, "C({n}, {k}) = {want}");
            }
        }
        assert_eq!(binomial(n, n + 1), Some(0.0));
    }
    // the middle of row 66 is 7219428434016265740, which no double holds
    assert_eq!(binomial(66, 33), None);
    assert_eq!(binomial(5, 2), Some(10.0));
}

fn line(a: [f64; 3], b: [f64; 3], knots: [f64; 4]) -> Option<NurbsCurve<3>> {
    let k = KnotVector::new(1, knots.to_vec()).ok()?;
    NurbsCurve::new(k, vec![a, b], None).ok()
}

/// Curves of the largest and the smallest finite size, on domains of every size, give span
/// bounds that chain from the start of the domain to its end without a gap, each finite and not
/// negative, or a refusal. Whatever the numbers, nothing panics.
#[test]
fn span_bounds_of_hostile_numbers_chain_or_are_refused() {
    let big = f64::MAX;
    let tiny = f64::from_bits(1);
    let nets: [([f64; 3], [f64; 3]); 5] = [
        ([big, big, big], [-big, -big, -big]),
        ([big, 0.0, 0.0], [big, 0.0, 0.0]),
        ([tiny, -tiny, 0.0], [0.0, tiny, tiny]),
        ([0.0, 0.0, 0.0], [0.0, 0.0, 0.0]),
        ([1e300, -1e300, 1e300], [-1e-300, 1e-300, 0.0]),
    ];
    let knots: [[f64; 4]; 4] = [
        [0.0, 0.0, 1.0, 1.0],
        [-big, -big, big, big],
        [0.0, 0.0, tiny, tiny],
        [1e300, 1e300, 1.5e300, 1.5e300],
    ];
    let mut answered = 0;
    let mut refused = 0;
    for k in knots {
        let curves: Vec<NurbsCurve<3>> = nets.iter().filter_map(|&(a, b)| line(a, b, k)).collect();
        assert!(!curves.is_empty());
        for a in &curves {
            for b in &curves {
                match distance_by_span(a, b) {
                    Ok(spans) => {
                        answered += 1;
                        assert!(!spans.is_empty());
                        assert_eq!(spans[0].from, a.domain().min());
                        assert_eq!(spans.last().unwrap().to, a.domain().max());
                        for w in spans.windows(2) {
                            assert_eq!(w[0].to, w[1].from);
                        }
                        for s in &spans {
                            assert!(s.from <= s.to);
                            assert!(s.bound.is_finite() && s.bound >= 0.0, "{s:?}");
                        }
                    }
                    Err(_) => refused += 1,
                }
            }
        }
    }
    assert!(
        answered > 0 && refused > 0,
        "{answered} answered, {refused} refused"
    );
}
