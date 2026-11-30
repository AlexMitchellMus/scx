// Written for solidcorex. Apache-2.0.
//! A box tree over points answers a "within `tol` of this point" query with every point at
//! distance `tol` or less, in ascending index order (the pin's spatial-index
//! `candidates_preserve_order_and_boundaries`, research 81 §20). The truth is the exact
//! distance on a line of points a whole unit apart: points `x` with `|x - p| <= tol` are
//! the integers in a closed interval, so a point at exactly `tol` is in the answer.

#![allow(clippy::pedantic, clippy::unwrap_used, clippy::indexing_slicing)]

use scx_algo::box_tree::BoxTree;
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::Point3;

fn point_box(p: Point3) -> Extent3d {
    Extent3d::from_point(p).unwrap()
}

#[test]
fn a_point_query_holds_every_point_within_tol_in_index_order() {
    let points: Vec<Point3> = (0..1000)
        .map(|i| Point3::new(f64::from(i), 0.0, 0.0))
        .collect();
    let boxes: Vec<Extent3d> = points.iter().copied().map(point_box).collect();
    let tree = BoxTree::new(&boxes);
    for px in [500.0, 500.5] {
        let p = Point3::new(px, 0.0, 0.0);
        for tol in [0.0, 0.5, 1.0, 2.5] {
            let found = tree.overlapping(&point_box(p), tol);
            assert!(found.windows(2).all(|w| w[0] < w[1]), "{px} {tol}");
            // The integers x with |x - px| <= tol, exactly: every one is found, including
            // those at distance exactly tol.
            let exact: Vec<usize> = points
                .iter()
                .enumerate()
                .filter(|(_, q)| (q.x - px).abs() <= tol)
                .map(|(i, _)| i)
                .collect();
            for i in &exact {
                assert!(
                    found.contains(i),
                    "point {i} at tol {tol} from {px} missing"
                );
            }
            // The box test is by coordinate, so on this line it is the exact answer.
            assert_eq!(found, exact, "{px} {tol}");
        }
    }
    // A point at exactly `tol` is held; a hair past is not.
    let p = Point3::new(500.0, 0.0, 0.0);
    assert!(tree.overlapping(&point_box(p), 1.0).contains(&501));
    assert!(!tree.overlapping(&point_box(p), 1.0 - 1e-9).contains(&501));
}
