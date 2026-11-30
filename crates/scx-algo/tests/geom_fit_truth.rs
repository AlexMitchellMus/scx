// Written for solidcorex. Apache-2.0.
//! Truth tests for the best-fit helpers (research 81 §43, TP-geom-c): the fitted line is the
//! least-squares line (no direction has a smaller squared residual), collinear sets are lines
//! to rounding wherever they sit, a noisy set is a line exactly when the tolerance reaches
//! its worst offset, and a planar set gives back its plane. Each expected value is worked
//! from the points (a closed form, a symmetry or an oracle recomputed from the points); no
//! pin output is used.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::suboptimal_flops
)]

use scx_algo::geom::fit::{PointSetType, best_fit_line, best_fit_plane};
use scx_num::fmath::{cos, sin};
use scx_num::math::Point3;
use scx_num::vector3d::Vec3;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

fn unit(a: Vec3) -> Vec3 {
    *a.normalized().unwrap()
}

/// The sum of squared orthogonal distances from `pts` to the line through their centroid
/// along unit `dir`, recomputed from the points: `sum |d|^2 - (d . dir)^2`.
fn squared_residual(pts: &[Point3], dir: Vec3) -> f64 {
    let n = pts.len() as f64;
    let c = pts.iter().fold(Vec3::ZERO, |a, q| a + q.to_vec()) / n;
    pts.iter()
        .map(|q| {
            let d = q.to_vec() - c;
            d.dot(d) - d.dot(dir) * d.dot(dir)
        })
        .sum()
}

#[test]
fn no_direction_leaves_a_smaller_squared_residual_than_the_fitted_line() {
    // A 10 x 6 rectangle: the residual about the long axis is the four offsets of 3, 4 * 9.
    let rect = [
        p(0.0, 0.0, 0.0),
        p(10.0, 0.0, 0.0),
        p(10.0, 6.0, 0.0),
        p(0.0, 6.0, 0.0),
    ];
    let fit = best_fit_line(&rect, 1e-6).unwrap();
    assert_eq!(fit.set_type, PointSetType::Scattered);
    let dir = *fit.direction.unwrap();
    assert!((squared_residual(&rect, dir) - 36.0).abs() < 1e-9);
    assert!((fit.max_line_gap - 3.0).abs() < 1e-12);
    let best = squared_residual(&rect, dir);
    for i in 0..360 {
        let a = f64::from(i).to_radians();
        assert!(
            best <= squared_residual(&rect, v(cos(a), sin(a), 0.0)) + 1e-9,
            "{i}"
        );
    }
    // The short axis is strictly worse: 4 * 25 = 100.
    assert!((squared_residual(&rect, Vec3::Y) - 100.0).abs() < 1e-9);

    // A scattered cloud in space, from a fixed generator: the fitted direction beats a sweep
    // of 4000 directions over the sphere (the least-squares property, not a value).
    let mut s = 0x2545_F491_4F6C_DD1Du64;
    let mut next = || {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        (s >> 11) as f64 / (1u64 << 53) as f64 - 0.5
    };
    let cloud: Vec<Point3> = (0..40)
        .map(|_| p(8.0 * next(), 3.0 * next(), 1.0 * next()))
        .collect();
    let fit = best_fit_line(&cloud, 1e-6).unwrap();
    let best = squared_residual(&cloud, *fit.direction.unwrap());
    for _ in 0..4000 {
        let d = v(next(), next(), next());
        if d.length_squared() > 1e-6 {
            assert!(best <= squared_residual(&cloud, unit(d)) * (1.0 + 1e-12) + 1e-12);
        }
    }
}

#[test]
fn a_collinear_set_is_a_line_with_no_gap_wherever_it_sits() {
    let tol = 1e-6;
    // Three points about the origin on each axis, then the same shifted off the origin and
    // unevenly spaced: the points lie on the axis line through the shift.
    for axis in [Vec3::X, Vec3::Y, Vec3::Z] {
        let pts = [
            (-3.0 * axis).to_point(),
            Point3::ORIGIN,
            (3.0 * axis).to_point(),
        ];
        let plane = best_fit_plane(&pts, tol).unwrap();
        assert_eq!(plane.set_type, PointSetType::Linear);
        assert!(plane.max_plane_gap <= 1e-15);
        assert!((plane.max_centroid_gap - 3.0).abs() < 1e-12);

        let shift = v(5.0, -4.0, 2.0);
        let asym = [
            (shift - 2.0 * axis).to_point(),
            shift.to_point(),
            (shift + 3.0 * axis).to_point(),
        ];
        let line = best_fit_line(&asym, tol).unwrap();
        let plane = best_fit_plane(&asym, tol).unwrap();
        assert_eq!(plane.set_type, PointSetType::Linear);
        for (set_type, direction, gap, point) in [
            (line.set_type, line.direction, line.max_line_gap, line.point),
            (
                plane.set_type,
                plane.direction,
                plane.max_plane_gap,
                plane.point,
            ),
        ] {
            assert_eq!(set_type, PointSetType::Linear);
            assert!(direction.unwrap().dot(axis).abs() > 1.0 - 1e-12);
            assert!(gap <= 1e-12);
            // The centroid is the mean: shift + (3 - 2) / 3 along the axis.
            assert!((point.to_vec() - (shift + axis / 3.0)).length() < 1e-12);
        }
    }
}

#[test]
fn an_oblique_collinear_set_is_a_line_in_the_line_fit_and_the_plane_fit() {
    // Every off-diagonal entry of the scatter matrix is nonzero.
    let dir = v(2.0, 1.0, -3.0);
    let origin = v(4.0, -1.5, 2.0);
    let pts = [-2.0, -0.5, 1.0, 3.5].map(|t| (origin + t * dir).to_point());
    let ud = unit(dir);
    let line = best_fit_line(&pts, 1e-6).unwrap();
    assert_eq!(line.set_type, PointSetType::Linear);
    assert!(line.direction.unwrap().dot(ud).abs() > 1.0 - 1e-12);
    assert!(line.max_line_gap < 1e-12);
    let plane = best_fit_plane(&pts, 1e-6).unwrap();
    assert_eq!(plane.set_type, PointSetType::Linear);
    assert!(plane.direction.unwrap().dot(ud).abs() > 1.0 - 1e-12);
    assert!(plane.max_plane_gap < 1e-12);
    // The centroid is the mean parameter: (-2 - 0.5 + 1 + 3.5) / 4 = 0.5.
    assert!((line.point.to_vec() - (origin + 0.5 * dir)).length() < 1e-12);
}

#[test]
fn a_noisy_line_is_a_line_exactly_when_the_tolerance_reaches_its_worst_offset() {
    // Offsets of +e, -e, -e, +e across the line at t = -10, -5, 5, 10. They sum to zero and
    // t * offset sums to -10 + 5 - 5 + 10 = 0, so the fitted line is the line itself and
    // every point is exactly e from it.
    let dir = v(2.0, 1.0, -3.0);
    let ud = unit(dir);
    let origin = v(4.0, -1.5, 2.0);
    let perp = unit(dir.cross(Vec3::Y));
    let e = 1e-4;
    let at = |t: f64, s: f64| (origin + t * ud + (s * e) * perp).to_point();
    let noisy = [at(-10.0, 1.0), at(-5.0, -1.0), at(5.0, -1.0), at(10.0, 1.0)];
    let fit = best_fit_line(&noisy, 1e-5).unwrap();
    assert_eq!(fit.set_type, PointSetType::Scattered);
    assert!(fit.direction.unwrap().dot(ud).abs() > 1.0 - 1e-12);
    assert!((fit.max_line_gap - e).abs() < 1e-13);
    // The gap is inclusive, to the rounding of the gap itself.
    assert_eq!(
        best_fit_line(&noisy, e * (1.0 + 1e-6)).unwrap().set_type,
        PointSetType::Linear
    );
    assert_eq!(
        best_fit_line(&noisy, e * (1.0 - 1e-6)).unwrap().set_type,
        PointSetType::Scattered
    );
    assert_eq!(
        best_fit_line(&noisy, 2e-4).unwrap().set_type,
        PointSetType::Linear
    );
}

#[test]
fn a_planar_rectangle_in_a_tilted_plane_gives_back_its_plane() {
    // Corners at +-4 along u1 and +-1.5 along u2 in the plane x + 2y - z = 4.
    let n = unit(v(1.0, 2.0, -1.0));
    let u1 = unit(v(2.0, -1.0, 0.0));
    let u2 = n.cross(u1);
    let c = v(1.0, 1.0, -1.0);
    assert!(((c.dot(v(1.0, 2.0, -1.0))) - 4.0).abs() < 1e-12);
    let rect = [
        c - 4.0 * u1 - 1.5 * u2,
        c + 4.0 * u1 - 1.5 * u2,
        c + 4.0 * u1 + 1.5 * u2,
        c - 4.0 * u1 + 1.5 * u2,
    ]
    .map(Vec3::to_point);
    let line = best_fit_line(&rect, 1e-6).unwrap();
    assert_eq!(line.set_type, PointSetType::Scattered);
    assert!(line.direction.unwrap().dot(u1).abs() > 1.0 - 1e-12);
    assert!((line.max_line_gap - 1.5).abs() < 1e-12);
    let plane = best_fit_plane(&rect, 1e-6).unwrap();
    assert_eq!(plane.set_type, PointSetType::Planar);
    assert!(plane.direction.unwrap().dot(n).abs() > 1.0 - 1e-12);
    assert!(plane.max_plane_gap < 1e-12);
    assert!((plane.point.to_vec() - c).length() < 1e-12);
}
