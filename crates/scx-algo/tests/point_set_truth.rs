// Written for solidcorex. Apache-2.0.
//! Truth tests for point sets and loops (research 81 §40, TP-geom-a): the centroid is the
//! arithmetic mean at every block count, a symmetric set has its centre for centroid, collinear
//! axis-aligned points are a line whose frame lies along it, a loop's tolerance is its
//! magnitude, and a non-finite coordinate never panics. The expected values are closed forms
//! worked out from the points; no pin output is used.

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

use scx_algo::geom::fit::PointSetType;
use scx_algo::point_set::{PointContainment, PointLoop, PointSet};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

fn pt(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn near(a: Point3, b: Point3, tol: f64) -> bool {
    (a - b).length() <= tol
}

/// `n` points `(i, 2i - 5, 3.5)` on a line: the mean of `i` over `0..n` is `(n - 1) / 2`.
fn ramp(n: u32) -> Vec<Point3> {
    (0..n)
        .map(|i| pt(f64::from(i), 2.0 * f64::from(i) - 5.0, 3.5))
        .collect()
}

fn square() -> Vec<Point3> {
    vec![
        pt(0.0, 0.0, 0.0),
        pt(2.0, 0.0, 0.0),
        pt(2.0, 2.0, 0.0),
        pt(0.0, 2.0, 0.0),
    ]
}

/// A set of `n` points has the mean of its points for centroid, for any `n`: none, a part of a
/// block, a whole number of blocks of 50, and the points one past it.
#[test]
fn the_centroid_is_the_mean_at_every_block_count() {
    for n in [0_u32, 1, 2, 49, 50, 51, 99, 100, 101, 149, 150, 151, 300] {
        let want = if n == 0 {
            pt(0.0, 0.0, 0.0)
        } else {
            let mean = (f64::from(n) - 1.0) / 2.0;
            pt(mean, 2.0 * mean - 5.0, 3.5)
        };
        let set = PointSet::new(ramp(n), 1e-9).unwrap();
        assert!(
            near(set.centroid(), want, 1e-12),
            "{n}: {:?}",
            set.centroid()
        );
        // A given normal takes the mean through its own path, to the same answer.
        let given = PointSet::with_normal(ramp(n), 1e-9, UnitVec3::Z);
        assert!(
            near(given.centroid(), want, 1e-12),
            "{n}: {:?}",
            given.centroid()
        );
    }
    // A set of one repeated point has that point for centroid, whatever its size.
    let p = pt(2.0, 4.0, 6.0);
    for n in [1_usize, 7, 50, 100, 150] {
        let set = PointSet::new(vec![p; n], 1e-9).unwrap();
        assert!(near(set.centroid(), p, 1e-12), "{n}");
        assert_eq!(set.set_type(), PointSetType::PointSized);
    }
}

/// Points paired about a centre have it for centroid, and lie in the plane of their pairs, so
/// the normal is z, with or without one given; asking for a box first or last changes
/// nothing, because a set is a value.
#[test]
fn a_symmetric_planar_set_has_its_centre_and_its_plane() {
    let center = pt(7.0, -2.0, 1.5);
    for half in [25_u32, 50] {
        let mut pts = Vec::new();
        for sign in [1.0, -1.0] {
            for i in 0..half {
                let t = f64::from(i) + 1.0;
                let d = if i % 2 == 0 {
                    Vec3::new(t, 0.0, 0.0)
                } else {
                    Vec3::new(0.0, t, 0.0)
                };
                pts.push(center + d * sign);
            }
        }
        let free = PointSet::new(pts.clone(), 1e-9).unwrap();
        let given = PointSet::with_normal(pts.clone(), 1e-9, UnitVec3::Z);
        for s in [&free, &given] {
            assert!(near(s.centroid(), center, 1e-12), "{half}");
            assert!((s.normal().dot(Vec3::Z).abs() - 1.0).abs() <= 1e-12);
            let bb = s.bbox().unwrap();
            // Pairs about the centre make the box symmetric about it too.
            assert!(near(bb.mid(), center, 1e-12));
            for p in &pts {
                assert!(bb.contains_point(*p, 0.0));
                assert!(s.tight_pbox().unwrap().contains_point(*p, 1e-9));
            }
            // The box is queried again after the centroid: the same values.
            assert!(near(s.centroid(), center, 1e-12));
        }
        assert_eq!(free.set_type(), PointSetType::Planar);
        assert_eq!(given.set_type(), PointSetType::Planar);
    }
}

/// Collinear points on the x axis are a line: x runs along it, the frame is right handed with
/// the line's normal for z, the points are no distance off it, and the boxes are flat.
#[test]
fn collinear_points_on_an_axis_are_a_line_with_its_frame_along_it() {
    let pts = vec![pt(-3.0, 0.0, 0.0), pt(0.0, 0.0, 0.0), pt(3.0, 0.0, 0.0)];
    let set = PointSet::new(pts.clone(), 1e-6).unwrap();
    assert_eq!(set.set_type(), PointSetType::Linear);
    let [x, y, n] = set.frame();
    assert!((x.dot(Vec3::X).abs() - 1.0).abs() <= 1e-12);
    assert!(y.dot(Vec3::X).abs() <= 1e-12);
    assert!(n.dot(Vec3::X).abs() <= 1e-12);
    assert!((x.cross(*y) - *n).length() <= 1e-12);
    assert!(set.deviations().unwrap().max_plane_gap <= 1e-15);
    let bb = set.bbox().unwrap();
    assert_eq!(
        (
            bb.x_min(),
            bb.x_max(),
            bb.y_min(),
            bb.y_max(),
            bb.z_min(),
            bb.z_max()
        ),
        (-3.0, 3.0, 0.0, 0.0, 0.0, 0.0)
    );
    // A box of a line has no base: its area is nothing.
    assert!(set.tight_pbox().unwrap().xy_area() <= 1e-24);
    // A given normal is taken as it is: the set is a plane's, not a line.
    let given = PointSet::with_normal(pts.clone(), 1e-6, UnitVec3::Z);
    assert_eq!(given.normal().dot(Vec3::Z), 1.0);
    assert_eq!(given.set_type(), PointSetType::Planar);
    // As a loop it encloses nothing, and its points are on its boundary.
    let l = PointLoop::new(set);
    assert!(l.area().abs() <= 1e-15);
    assert_eq!(
        l.containment(pt(1.0, 0.0, 0.0)),
        PointContainment::OnBoundary
    );
    assert_eq!(l.containment(pt(1.0, 1.0, 0.0)), PointContainment::Outside);
}

/// A tolerance is a distance: a negative one is its magnitude. A point 0.05 from an edge of
/// the square is on its boundary at 0.1 either way round, and inside it at 0.01.
#[test]
fn a_negative_tolerance_is_its_magnitude() {
    let p = pt(1.0, 0.05, 0.0);
    let by = |tol: f64| PointLoop::new(PointSet::new(square(), tol).unwrap());
    assert_eq!(PointSet::new(square(), -0.1).unwrap().tol_3d(), 0.1);
    assert_eq!(by(-0.1).containment(p), PointContainment::OnBoundary);
    assert_eq!(by(0.1).containment(p), PointContainment::OnBoundary);
    assert_eq!(by(-0.01).containment(p), PointContainment::Inside);
    assert_eq!(by(0.01).containment(p), by(-0.01).containment(p));
    // The same through a given normal.
    let given = PointSet::with_normal(square(), -0.1, UnitVec3::Z);
    assert_eq!(given.tol_3d(), 0.1);
}

/// A coordinate that is not finite does not panic. A fit that needs it is refused, and a set
/// with a given normal keeps the arithmetic of IEEE numbers: an infinite x is the mean's x.
#[test]
fn a_coordinate_that_is_not_finite_is_refused_or_carried_never_a_panic() {
    let p = pt(f64::INFINITY, 2.0, 4.0);
    if let Ok(s) = PointSet::new(vec![p], 1e-9) {
        let c = s.centroid();
        assert_eq!((c.x, c.y, c.z), (f64::INFINITY, 2.0, 4.0));
    }
    let given = PointSet::with_normal(vec![p], 1e-9, UnitVec3::Z);
    let c = given.centroid();
    assert_eq!((c.x, c.y, c.z), (f64::INFINITY, 2.0, 4.0));
    let nan = pt(f64::NAN, 0.0, 0.0);
    let _ = PointSet::new(vec![nan, pt(1.0, 2.0, 3.0), pt(4.0, 5.0, 6.0)], 1e-9);
}
