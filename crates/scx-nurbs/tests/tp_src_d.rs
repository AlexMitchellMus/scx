// Written for solidcorex. Apache-2.0.
//! Truth tests for solidcore `nurbs/b_spline_curve` rows (research 81 §55, TP-src-d). Every
//! expected value is a closed form or an identity; none is read from the pin:
//!
//! - trims of a circle of radius 1e-6 into `n` equal pieces tile it: each piece's domain is
//!   the range asked, its ends are the circle's points there, and it stays on the circle;
//! - trims of a half circle on either side of a knot, a few nanoparameters from it, meet at
//!   one point of the circle and keep their short spans on it;
//! - `c0_knots` finds the interior knots of multiplicity `p` and no others;
//! - a rational quadratic's end derivative is `p / (u1 - u0) (w1 / w0) (P1 - P0)`, also after
//!   a parallel projection (the control points' third coordinate dropped);
//! - a knot inserted into a curve of weights spanning 1e6 leaves its points where they were;
//! - the pieces of a split keep the curve's knots on their side and share the cut point;
//! - a trim of a projected curve is the projection of the trim.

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

use core::f64::consts::FRAC_1_SQRT_2;

use scx_num::extent1d::Extent1d;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

const ABOVE: Approach = Approach::Above;

fn kv(p: usize, k: &[f64]) -> KnotVector {
    KnotVector::new(p, k.to_vec()).unwrap()
}

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn dist<const D: usize>(a: [f64; D], b: [f64; D]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(x, y)| (x - y) * (x - y))
        .sum::<f64>()
        .sqrt()
}

/// The circle of radius `r` about the origin: nine points, degree 2, knots at the quarters.
fn circle(r: f64) -> NurbsCurve<2> {
    let h = FRAC_1_SQRT_2;
    let p = [
        [1.0, 0.0],
        [1.0, 1.0],
        [0.0, 1.0],
        [-1.0, 1.0],
        [-1.0, 0.0],
        [-1.0, -1.0],
        [0.0, -1.0],
        [1.0, -1.0],
        [1.0, 0.0],
    ];
    NurbsCurve::new(
        kv(
            2,
            &[
                0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
            ],
        ),
        p.iter().map(|q| [q[0] * r, q[1] * r]).collect(),
        Some(vec![1.0, h, 1.0, h, 1.0, h, 1.0, h, 1.0]),
    )
    .unwrap()
}

/// The upper half circle of radius `r` on knots 0, 1/2, 1.
fn half_circle(r: f64) -> NurbsCurve<2> {
    let h = FRAC_1_SQRT_2;
    NurbsCurve::new(
        kv(2, &[0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]),
        vec![[r, 0.0], [r, r], [0.0, r], [-r, r], [-r, 0.0]],
        Some(vec![1.0, h, 1.0, h, 1.0]),
    )
    .unwrap()
}

fn samples(c: &NurbsCurve<2>, n: usize) -> Vec<[f64; 2]> {
    let d = c.domain();
    (0..=n)
        .map(|i| {
            let u = d.min() + (d.max() - d.min()) * i as f64 / n as f64;
            c.point(u, ABOVE).unwrap()
        })
        .collect()
}

#[test]
fn equal_trims_of_a_tiny_circle_tile_it() {
    let r = 1e-6;
    let whole = circle(r);
    for n in 3..=8u32 {
        for j in 0..n {
            let (lo, hi) = (f64::from(j) / f64::from(n), f64::from(j + 1) / f64::from(n));
            let piece = whole.trimmed(ext(lo, hi)).unwrap();
            assert_eq!(
                (piece.domain().min(), piece.domain().max()),
                (lo, hi),
                "n {n} j {j}"
            );
            for t in [lo, hi] {
                let want = whole.point(t, ABOVE).unwrap();
                let got = piece.point(t, ABOVE).unwrap();
                assert!(dist(got, want) <= 1e-12 * r, "n {n} j {j} t {t}");
            }
            for q in samples(&piece, 20) {
                assert!((dist(q, [0.0, 0.0]) - r).abs() <= 1e-13 * r, "n {n} j {j}");
            }
        }
    }
}

#[test]
fn trims_either_side_of_a_knot_meet_on_the_circle_and_keep_short_spans() {
    let r = 16.0;
    let whole = half_circle(r);
    for d in [1e-7, 1e-8, 1e-10, -1e-7, -1e-8, -1e-10] {
        let split = 0.5 + d;
        let before = whole.trimmed(ext(0.1, split)).unwrap();
        let after = whole.trimmed(ext(split, 0.9)).unwrap();
        assert_eq!(
            (before.domain().min(), before.domain().max()),
            (0.1, split),
            "d {d}"
        );
        assert_eq!(
            (after.domain().min(), after.domain().max()),
            (split, 0.9),
            "d {d}"
        );
        let end = before.point(split, Approach::Below).unwrap();
        let start = after.point(split, ABOVE).unwrap();
        assert!(dist(end, start) <= 1e-13 * r, "d {d}");
        assert!(
            dist(end, whole.point(split, ABOVE).unwrap()) <= 1e-13 * r,
            "d {d}"
        );
        for c in [&before, &after] {
            for q in samples(c, 30) {
                assert!((dist(q, [0.0, 0.0]) - r).abs() <= 1e-13 * r, "d {d}");
            }
        }
        // a head or tail that is only the short span beside the knot
        for (lo, hi) in [(split.min(0.5), 0.9), (0.1, split.max(0.5))] {
            let c = whole.trimmed(ext(lo, hi)).unwrap();
            for t in [lo, hi] {
                let want = whole.point(t, ABOVE).unwrap();
                assert!(
                    dist(c.point(t, ABOVE).unwrap(), want) <= 1e-13 * r,
                    "d {d} {lo} {hi}"
                );
            }
        }
    }
}

#[test]
fn c0_knots_are_the_interior_knots_of_multiplicity_p() {
    let line = |n: usize| {
        (0..n)
            .map(|i| [i as f64, (i * i) as f64 * 0.1, 0.0])
            .collect::<Vec<_>>()
    };
    let c0 = NurbsCurve::new(
        kv(3, &[0.0, 0.0, 0.0, 0.0, 0.5, 0.5, 0.5, 1.0, 1.0, 1.0, 1.0]),
        line(7),
        None,
    )
    .unwrap();
    assert_eq!(c0.c0_knots(), vec![0.5]);
    assert_eq!(c0.split_at_c0().unwrap().len(), 2);
    let smooth = NurbsCurve::new(
        kv(3, &[0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0]),
        line(5),
        None,
    )
    .unwrap();
    assert!(smooth.c0_knots().is_empty());
    assert_eq!(smooth.split_at_c0().unwrap().len(), 1);
    // multiplicity 2 of a cubic is C1, and 3 of a quartic is C1 too
    let c1 = NurbsCurve::new(
        kv(3, &[0.0, 0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0, 1.0]),
        line(6),
        None,
    )
    .unwrap();
    assert!(c1.c0_knots().is_empty());
}

#[test]
fn a_rational_quadratics_end_derivatives_follow_its_end_weights_before_and_after_projection() {
    let w = [1.0, 3.0, 0.5];
    let pts = [[0.0, 0.0, 1.0], [2.0, 1.0, -2.0], [4.0, -1.0, 3.0]];
    for (a, b) in [(0.0, 2.0), (1.0, 4.0), (-3.0, -2.5)] {
        let k = kv(2, &[a, a, a, b, b, b]);
        let full = NurbsCurve::new(k.clone(), pts.to_vec(), Some(w.to_vec())).unwrap();
        // the parallel projection along z maps each control point and keeps the weights
        let flat_pts: Vec<[f64; 3]> = pts.iter().map(|p| [p[0], p[1], 0.0]).collect();
        let flat = NurbsCurve::new(k, flat_pts.clone(), Some(w.to_vec())).unwrap();
        for i in 0..=20 {
            let u = a + (b - a) * f64::from(i) / 20.0;
            let p = full.point(u, ABOVE).unwrap();
            let q = flat.point(u, ABOVE).unwrap();
            assert!(dist(q, [p[0], p[1], 0.0]) <= 1e-14, "u {u}");
        }
        let speed = 2.0 / (b - a);
        let d0 = flat.derivs::<2>(a, ABOVE).unwrap()[1];
        let d1 = flat.derivs::<2>(b, Approach::Below).unwrap()[1];
        for k in 0..3 {
            let want0 = speed * (w[1] / w[0]) * (flat_pts[1][k] - flat_pts[0][k]);
            let want1 = speed * (w[1] / w[2]) * (flat_pts[2][k] - flat_pts[1][k]);
            assert!(
                (d0[k] - want0).abs() <= 1e-12 * (1.0 + want0.abs()),
                "start {k}"
            );
            assert!(
                (d1[k] - want1).abs() <= 1e-12 * (1.0 + want1.abs()),
                "end {k}"
            );
        }
        // the end points are the end control points
        assert!(dist(flat.point(a, ABOVE).unwrap(), flat_pts[0]) <= 1e-15);
        assert!(dist(flat.point(b, Approach::Below).unwrap(), flat_pts[2]) <= 1e-15);
    }
}

#[test]
fn inserting_a_knot_into_heavy_weights_leaves_the_points_where_they_were() {
    for heavy in [1.0, 1e3, 1e6] {
        let c = NurbsCurve::new(
            kv(2, &[0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]),
            vec![[0.0, 0.0], [1.0, 2.0], [3.0, 2.0], [4.0, 0.0]],
            Some(vec![1.0, heavy, 1.0, heavy]),
        )
        .unwrap();
        for at in [0.1, 0.5, 0.77] {
            let more = c.insert_knot(at, 1).unwrap();
            assert_eq!(more.points().len(), c.points().len() + 1);
            assert!(
                more.weights()
                    .unwrap()
                    .iter()
                    .all(|w| w.is_finite() && *w > 0.0)
            );
            for i in 0..=60 {
                let u = f64::from(i) / 60.0;
                let (p, q) = (c.point(u, ABOVE).unwrap(), more.point(u, ABOVE).unwrap());
                assert!(
                    dist(p, q) <= 1e-12 * (1.0 + dist(p, [0.0, 0.0])),
                    "heavy {heavy} at {at} u {u}"
                );
            }
        }
    }
}

#[test]
fn the_pieces_of_a_split_keep_the_knots_on_their_side_and_share_the_cut() {
    let c = NurbsCurve::new(
        kv(3, &[0.0, 0.0, 0.0, 0.0, 0.3, 0.7, 1.0, 1.0, 1.0, 1.0]),
        vec![
            [0.0, 0.0],
            [1.0, 2.0],
            [2.0, -1.0],
            [3.0, 1.0],
            [4.0, 0.0],
            [5.0, 2.0],
        ],
        Some(vec![1.0, 2.0, 0.5, 1.0, 3.0, 1.0]),
    )
    .unwrap();
    for at in [0.1, 0.3, 0.5, 0.95] {
        let (l, r) = c.split(at).unwrap();
        let below: Vec<f64> = c.knots().iter().copied().filter(|&k| k < at).collect();
        let above: Vec<f64> = c.knots().iter().copied().filter(|&k| k > at).collect();
        // each piece: the curve's knots on its side, the cut repeated p + 1 times at its end
        let lk = l.knots();
        let rk = r.knots();
        assert_eq!(&lk[..below.len()], &below[..], "at {at}");
        assert_eq!(&rk[rk.len() - above.len()..], &above[..], "at {at}");
        assert_eq!(lk.iter().filter(|&&k| k == at).count(), 4, "at {at}");
        assert_eq!(rk.iter().filter(|&&k| k == at).count(), 4, "at {at}");
        let cut = c.point(at, ABOVE).unwrap();
        assert!(
            dist(l.point(at, Approach::Below).unwrap(), cut) <= 1e-14,
            "at {at}"
        );
        assert!(dist(r.point(at, ABOVE).unwrap(), cut) <= 1e-14, "at {at}");
        for i in 0..=40 {
            let u = f64::from(i) / 40.0;
            let piece = if u <= at { &l } else { &r };
            assert!(
                dist(piece.point(u, ABOVE).unwrap(), c.point(u, ABOVE).unwrap()) <= 1e-13,
                "at {at} u {u}"
            );
        }
    }
}

#[test]
fn a_trim_of_a_projected_curve_is_the_projection_of_the_trim() {
    let pts = [
        [0.0, 0.0, 0.0],
        [1.0, 2.0, 1.0],
        [3.0, 1.0, -2.0],
        [4.0, -1.0, 0.5],
        [6.0, 0.0, 2.0],
    ];
    let w = vec![1.0, 2.0, 0.7, 1.5, 1.0];
    let k = kv(3, &[0.0, 0.0, 0.0, 0.0, 0.6, 1.0, 1.0, 1.0, 1.0]);
    let c = NurbsCurve::new(k.clone(), pts.to_vec(), Some(w.clone())).unwrap();
    let flat =
        NurbsCurve::new(k, pts.iter().map(|p| [p[0], p[1], 0.0]).collect(), Some(w)).unwrap();
    for (lo, hi) in [(0.1, 0.9), (0.6, 0.95), (0.05, 0.6)] {
        let a = c.trimmed(ext(lo, hi)).unwrap();
        let b = flat.trimmed(ext(lo, hi)).unwrap();
        assert_eq!((b.domain().min(), b.domain().max()), (lo, hi));
        for i in 0..=30 {
            let u = lo + (hi - lo) * f64::from(i) / 30.0;
            let p = a.point(u, ABOVE).unwrap();
            assert!(
                dist(b.point(u, ABOVE).unwrap(), [p[0], p[1], 0.0]) <= 1e-13,
                "{lo} {hi} {u}"
            );
        }
    }
}
