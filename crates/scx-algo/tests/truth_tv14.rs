// Written for solidcorex. Apache-2.0.
//! Truth tests for the voxel grid and for contact typing (research 83, TV14; 02 §8.5): the
//! voxel of a point is `floor((x - min) n / length)` clamped to the grid, its box the cell of
//! that index; two merged solutions are typed by a table derived from what each contact
//! asserts. No number is read from the pin or from an earlier run of scx.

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

use scx_algo::hash_table::ObjsInVoxels;
use scx_algo::solution::{Contact, Solution, SolutionObject, SortKey, add_sorted};
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::Point3;

/// A point of the unit cube lies in the voxel `floor(n x)` along each axis, the cube's far face
/// in the last voxel, and a point past the far side of the box in the boundary voxel there; the box of
/// voxel `(i, j, k)` is `[i, i + 1] / n` on each axis.
#[test]
fn a_points_voxel_is_its_cell_and_the_cells_box_is_that_cell() {
    let n = 4usize;
    let bbox = Extent3d::from_bounds(0.0, 0.0, 0.0, 1.0, 1.0, 1.0).unwrap();
    let grid = ObjsInVoxels::<u32>::new(n, n, n, Some(&bbox), 8).unwrap();
    let cell = |x: f64| ((x * n as f64).floor() as usize).min(n - 1);
    for (p, want) in [
        (Point3::new(0.3, 0.6, 0.99), [1, 2, 3]),
        (Point3::new(1.0, 1.0, 1.0), [3, 3, 3]),
        (Point3::new(0.0, 0.0, 0.0), [0, 0, 0]),
        (Point3::new(5.0, 2.0, 0.5), [3, 3, 2]),
        (Point3::new(0.5, 0.25, 0.75), [2, 1, 3]),
    ] {
        let hit = grid.map_point_to_voxel(p).unwrap();
        assert_eq!([hit.ix, hit.iy, hit.iz], want, "{p:?}");
        assert_eq!(hit.index, want[2] * n * n + want[1] * n + want[0]);
        // inside the box the cell is the closed form
        if (0.0..=1.0).contains(&p.x) && (0.0..=1.0).contains(&p.y) && (0.0..=1.0).contains(&p.z) {
            assert_eq!([hit.ix, hit.iy, hit.iz], [cell(p.x), cell(p.y), cell(p.z)]);
        }
    }
    let hit = grid
        .map_point_to_voxel(Point3::new(0.3, 0.6, 0.99))
        .unwrap();
    assert_eq!(hit.extent.min(), Point3::new(0.25, 0.5, 0.75));
    assert_eq!(hit.extent.max(), Point3::new(0.5, 0.75, 1.0));
    let b = grid
        .map_voxel_index_to_bbox(grid.map_indices_to_voxel_index(1, 2, 3))
        .unwrap();
    assert_eq!((b.min(), b.max()), (hit.extent.min(), hit.extent.max()));
}

/// A point before the near side of the box is in the boundary voxel on that side, as the doc of
/// `map_point_to_voxel` says: `(-5, 2, 1/2)` is in voxel `(0, 3, 2)`. It is placed in voxel `3`
/// along x: `ulong_from_f64` reproduces the C++ cast of a negative double to `unsigned long`
/// (undefined; the reference build wraps to a huge index, then clamped to the last voxel).
#[test]
#[ignore = "defect: a point before the box's near side maps to the last voxel on that axis, not the first (hash_table.rs ulong_from_f64 reproduces the C++ negative-to-unsigned cast)"]
fn a_point_before_the_box_is_in_the_first_voxel() {
    let bbox = Extent3d::from_bounds(0.0, 0.0, 0.0, 1.0, 1.0, 1.0).unwrap();
    let grid = ObjsInVoxels::<u32>::new(4, 4, 4, Some(&bbox), 8).unwrap();
    let hit = grid
        .map_point_to_voxel(Point3::new(-5.0, 2.0, 0.5))
        .unwrap();
    assert_eq!([hit.ix, hit.iy, hit.iz], [0, 3, 2]);
    let hit = grid
        .map_point_to_voxel(Point3::new(0.5, -1.0e-9, 0.5))
        .unwrap();
    assert_eq!([hit.ix, hit.iy, hit.iz], [2, 0, 2]);
}

#[derive(Clone, Copy, PartialEq)]
struct Curve;

impl SolutionObject for Curve {
    fn parameter_count(&self) -> Option<usize> {
        Some(1)
    }
    fn parameter_interval(&self, axis: usize) -> Option<Extent1d> {
        (axis == 0).then(|| Extent1d::new(0.0, 10.0).unwrap())
    }
    fn tolerance(&self) -> f64 {
        1e-6
    }
}

const ALL: [Contact; 4] = [
    Contact::Unclassified,
    Contact::Crossing,
    Contact::Touching,
    Contact::Undecided,
];

/// A merge of two solutions is never more certain than its parts: two unclassified stay
/// unclassified, two touching stay touching (a touch has no sign), two crossings are undecided
/// (they may be two contacts), and anything with an undecided or a different type is
/// undecided. A solution absorbed into a range is unclassified only if both are.
#[test]
fn merged_and_absorbed_contacts_follow_what_each_asserts() {
    for x in ALL {
        for y in ALL {
            let merged = match (x, y) {
                (Contact::Unclassified, Contact::Unclassified) => Contact::Unclassified,
                (Contact::Touching, Contact::Touching) => Contact::Touching,
                _ => Contact::Undecided,
            };
            assert_eq!(x.merged(y), merged, "{x:?} {y:?}");
            assert_eq!(x.merged(y), y.merged(x), "{x:?} {y:?}: order");
            let absorbed = if x == Contact::Unclassified && y == Contact::Unclassified {
                Contact::Unclassified
            } else {
                Contact::Undecided
            };
            assert_eq!(x.absorbed(y), absorbed, "{x:?} {y:?}");
            assert_eq!(x.absorbed(y), y.absorbed(x), "{x:?} {y:?}: order");
        }
    }
}

fn with(value: f64, contact: Contact) -> Solution<Curve> {
    let mut s = Solution::point(value, [2.0]).with_objects([Some(Curve)]);
    s.contact = contact;
    s
}

/// A duplicate dropped by the sorted insertion leaves the one kept with both contacts merged,
/// whichever of the two is kept (the one of the smaller absolute value stays).
#[test]
fn a_duplicate_dropped_by_the_sorted_insertion_keeps_both_contacts() {
    for (held, new, kept) in [
        (Contact::Crossing, Contact::Touching, Contact::Undecided),
        (Contact::Touching, Contact::Touching, Contact::Touching),
        (Contact::Unclassified, Contact::Crossing, Contact::Undecided),
        (
            Contact::Unclassified,
            Contact::Unclassified,
            Contact::Unclassified,
        ),
    ] {
        // the new one is larger by a hair and dropped; then the new one is smaller and kept
        for delta in [1e-9, -1e-9] {
            let mut v = vec![];
            assert_eq!(
                add_sorted(&mut v, &with(2.0, held), SortKey::BySolutionValue),
                Some(0)
            );
            assert_eq!(
                add_sorted(&mut v, &with(2.0 + delta, new), SortKey::BySolutionValue),
                None
            );
            assert_eq!(v.len(), 1);
            assert_eq!(v[0].contact, kept, "{held:?} {new:?} {delta}");
        }
    }
}

#[derive(Debug)]
struct Never;

impl core::fmt::Display for Never {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str("never")
    }
}

impl scx_algo::error::EvalError for Never {
    fn ends_solve(&self) -> bool {
        true
    }
    fn passes_through(&self) -> bool {
        true
    }
    fn never_ignored(&self) -> bool {
        true
    }
}

/// The fifth-order Cash-Karp step on the integrand `t^5 + a t^4`, with `a` chosen so that the
/// embedded error weights, applied to the six step samples, sum to zero (the embedded estimate
/// is blind), is wrong by `1/960`: a quadrature accepts the step on the larger of the embedded
/// estimate and the fifth divided difference of its samples, so the integral over `[0, 1]`
/// still meets the accuracy asked against its closed form `1/6 + a/5`.
#[test]
fn a_quadrature_step_is_not_accepted_on_a_blind_embedded_estimate() {
    use scx_algo::ode::{EMBEDDED_ERROR_WEIGHTS, Quadrature};
    let nodes = [0.0_f64, 0.2, 0.3, 0.6, 1.0, 0.875];
    let on = |power: i32| -> f64 {
        EMBEDDED_ERROR_WEIGHTS
            .iter()
            .zip(nodes)
            .map(|(w, c)| w * c.powi(power))
            .sum()
    };
    let a = -on(5) / on(4);
    let exact = 1.0 / 6.0 + a / 5.0;
    let got = Quadrature::new(1e-6)
        .integrate(0.0, 1.0, |t| Ok::<f64, Never>(t.powi(5) + a * t.powi(4)))
        .unwrap();
    assert!((got - exact).abs() <= 1e-6, "{got} against {exact}");
}
