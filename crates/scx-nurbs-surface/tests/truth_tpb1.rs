// Written for solidcorex. Apache-2.0.
//! Truth tests for the pin's B-spline surface rows that scx had no test for (TP-surface-b,
//! chunk B1). Each is judged against what must hold, not against a pin number:
//! - a grid fitted at its own parameters has one control point per sample and passes
//!   through every sample, and a grid with too few samples for the degree is refused;
//! - the four sides of a restricted box (the sides of a face made from a sub-domain) meet
//!   at the box's corners to the bit, whatever the scale of the net.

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

use scx_num::extent2d::Extent2d;
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::fit::{SurfaceFitError, interpolate};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

/// A small deterministic generator (xorshift) of numbers in `[0, 1)`.
struct Rnd(u64);

impl Rnd {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1_u64 << 53) as f64
    }
}

/// A grid of `rows x cols` samples of a smooth surface at uniform parameters.
fn grid(rows: usize, cols: usize) -> (Net<[f64; 3]>, Vec<f64>, Vec<f64>) {
    let u: Vec<f64> = (0..rows).map(|i| i as f64 / (rows - 1) as f64).collect();
    let v: Vec<f64> = (0..cols).map(|j| j as f64 / (cols - 1) as f64).collect();
    let mut pts = Vec::new();
    for &a in &u {
        for &b in &v {
            pts.push([a, b, (3.0 * a).sin() * (2.0 * b).cos()]);
        }
    }
    (Net::new(rows, cols, pts).unwrap(), u, v)
}

/// A grid is fitted with one control point per sample, at the degrees asked, and passes
/// through every sample.
#[test]
fn a_grid_is_fitted_with_one_control_point_per_sample() {
    for (rows, cols, p, q) in [(5, 7, 3, 3), (4, 4, 3, 3), (6, 3, 2, 2), (3, 3, 1, 2)] {
        let (g, u, v) = grid(rows, cols);
        let s = interpolate(&g, &u, &v, (p, q)).unwrap();
        assert_eq!(s.points().nrows(), rows);
        assert_eq!(s.points().ncols(), cols);
        assert_eq!(s.degree(ParamAxis::U), p);
        assert_eq!(s.degree(ParamAxis::V), q);
        for (i, &a) in u.iter().enumerate() {
            for (j, &b) in v.iter().enumerate() {
                let got = s.point([a, b], ABOVE).unwrap();
                let want = g.get(i, j).unwrap();
                for k in 0..3 {
                    assert!((got[k] - want[k]).abs() < 1e-12, "({i}, {j}) axis {k}");
                }
            }
        }
    }
}

/// Fewer samples than the degree needs (in either direction), or none, fit nothing.
#[test]
fn short_and_empty_grids_are_refused() {
    // A cubic needs four rows and four columns.
    let (g, u, v) = grid(3, 3);
    assert!(matches!(
        interpolate(&g, &u, &v, (3, 3)),
        Err(SurfaceFitError::Fit { .. })
    ));
    let (g, u, v) = grid(3, 7);
    assert!(matches!(
        interpolate(&g, &u, &v, (3, 3)),
        Err(SurfaceFitError::Fit {
            axis: ParamAxis::U,
            ..
        })
    ));
    let (g, u, v) = grid(7, 3);
    assert!(matches!(
        interpolate(&g, &u, &v, (3, 3)),
        Err(SurfaceFitError::Fit {
            axis: ParamAxis::V,
            ..
        })
    ));
    // No samples is not a net.
    assert!(Net::<[f64; 3]>::new(0, 4, Vec::new()).is_err());
    assert!(Net::<[f64; 3]>::new(4, 0, Vec::new()).is_err());
}

/// Random clamped knots of `degree` with `count` control points on `[0, 1]`.
fn knots(rng: &mut Rnd, degree: usize, count: usize) -> KnotVector {
    let mut inner: Vec<f64> = (0..count - 1 - degree).map(|_| rng.next()).collect();
    inner.sort_by(f64::total_cmp);
    let mut k = vec![0.0; degree + 1];
    k.extend(inner);
    k.extend(vec![1.0; degree + 1]);
    KnotVector::new(degree, k).unwrap()
}

/// The four iso-curves bounding a restricted box (the sides of a face made from a
/// sub-domain of a surface whose net is `x = s i`, `y = s j`) meet at each corner in the
/// very same point: both sides take the corner from the same net values.
#[test]
fn the_sides_of_a_restricted_box_meet_to_the_bit_at_its_corners() {
    let mut rng = Rnd(0x2545_f491_4f6c_dd1d);
    let mut cases = 0;
    for case in 0..243_usize {
        let (p, q) = (1 + case % 3, 1 + (case / 3) % 3);
        let (n, m) = (p + 1 + (case / 9) % 3, q + 1 + (case / 27) % 3);
        let scale = [1e-3, 1.0, 1e3][(case / 81) % 3];
        let (ku, kv) = (knots(&mut rng, p, n), knots(&mut rng, q, m));
        let mut pts = Vec::new();
        for i in 0..n {
            for j in 0..m {
                pts.push([
                    i as f64 * scale,
                    j as f64 * scale,
                    (rng.next() - 0.5) * scale,
                ]);
            }
        }
        let s = NurbsSurface::new(ku, kv, Net::new(n, m, pts).unwrap(), None).unwrap();
        let (u0, u1) = (0.3 * rng.next(), 1.0 - 0.3 * rng.next());
        let (v0, v1) = (0.3 * rng.next(), 1.0 - 0.3 * rng.next());
        let r = s
            .restrict(&Extent2d::from_bounds(u0, v0, u1, v1).unwrap())
            .unwrap();
        let d = r.domain();
        let (a, b) = (d.x_min(), d.x_max());
        let (c, e) = (d.y_min(), d.y_max());
        // Each side's two ends: constant u runs along v, constant v along u.
        let ends = |axis: ParamAxis, t: f64, lo: f64, hi: f64| {
            let side = r.iso(axis, t).unwrap();
            (
                side.point(lo, Approach::Above).unwrap(),
                side.point(hi, Approach::Below).unwrap(),
            )
        };
        let (left, right) = (ends(ParamAxis::U, a, c, e), ends(ParamAxis::U, b, c, e));
        let (bottom, top) = (ends(ParamAxis::V, c, a, b), ends(ParamAxis::V, e, a, b));
        for (name, x, y) in [
            ("(u0, v0)", left.0, bottom.0),
            ("(u0, v1)", left.1, top.0),
            ("(u1, v0)", right.0, bottom.1),
            ("(u1, v1)", right.1, top.1),
        ] {
            assert_eq!(
                x.map(f64::to_bits),
                y.map(f64::to_bits),
                "case {case} {name}"
            );
        }
        cases += 1;
    }
    assert_eq!(cases, 243);
}
