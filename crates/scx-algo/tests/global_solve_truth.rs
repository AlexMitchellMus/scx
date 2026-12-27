// Written for solidcorex. Apache-2.0.
//! The global solver's accumulator, culling tests and traversal (research 81 §41, TP-geom-b).
//! Expectations are closed forms (the perspective image of a point, the projected distance
//! `|N x V x N| = |N|^2 |V_perp|`, the nearest and farthest pair of boxes by the boxes
//! themselves) or invariants (the answer does not depend on the order candidates arrive in, a
//! solve visits every node of a tree it culls nothing from, once). No number is read from the
//! pin.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::disallowed_methods
)]

use scx_algo::error::{SolveError, SolveFailure};
use scx_algo::global_solve::{
    Accumulator, Branch, BranchSolver, Join, Keep, Next, Operation, SolveOptions, may_contain,
    record_nodes, solve,
};
use scx_algo::solution::{
    Contact, Pairing, Prefer, Solution, SolutionKind, SolutionObject, SortKey, identical,
};
use scx_algo::split_tree::{NodeId, SplitTree};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

#[derive(Debug, Clone, Copy, PartialEq)]
struct Obj;

impl SolutionObject for Obj {
    fn parameter_count(&self) -> Option<usize> {
        Some(1)
    }
    fn parameter_interval(&self, axis: usize) -> Option<Extent1d> {
        (axis == 0).then(|| Extent1d::spanning(0.0, 1.0)).flatten()
    }
    fn tolerance(&self) -> f64 {
        1e-6
    }
}

type Sol = Solution<Obj>;

fn boxed(min: [f64; 3], max: [f64; 3]) -> Extent3d {
    Extent3d::spanning(
        Point3::new(min[0], min[1], min[2]),
        Point3::new(max[0], max[1], max[2]),
    )
    .unwrap()
}

const CONTACTS: [Contact; 4] = [
    Contact::Unclassified,
    Contact::Crossing,
    Contact::Touching,
    Contact::Undecided,
];

fn point(value: f64, p0: f64, contact: Contact) -> Sol {
    let mut s: Sol = Solution::point(value, [p0]).with_objects([Some(Obj)]);
    s.contact = contact;
    s
}

fn range(v0: f64, p0: f64, v1: f64, p1: f64, contact: Contact) -> Sol {
    let mut s: Sol = Solution::range((v0, [p0]), (v1, [p1])).with_objects([Some(Obj)]);
    s.contact = contact;
    s
}

fn absorbed(a: Contact, b: Contact) -> Contact {
    if a == Contact::Unclassified && b == Contact::Unclassified {
        Contact::Unclassified
    } else {
        Contact::Undecided
    }
}

/// An intersection point that lies inside a range and is tighter than the range's ends splits the
/// range there into two ranges that touch at the point; each carries the range's and the
/// point's contact combined as for a range that takes in another solution. The pieces cover the
/// original range exactly.
#[test]
fn an_intersection_point_inside_a_range_splits_it_in_two() {
    for rc in CONTACTS {
        for pc in CONTACTS {
            let mut acc = Accumulator::new(SolveOptions::new(Operation::Intersect, 1e-6));
            acc.add_sorted(
                &range(1e-3, 0.0, 1e-3, 2.0, rc),
                SortKey::ByFirstParameter,
                Join::Overlapping,
            );
            acc.add_sorted(
                &point(1e-9, 1.0, pc),
                SortKey::ByFirstParameter,
                Join::Overlapping,
            );
            let s = acc.solutions();
            assert_eq!(s.len(), 2, "{rc:?} {pc:?}");
            assert!(s.iter().all(|x| x.kind() == SolutionKind::Range));
            assert_eq!((s[0].start().param(0), s[0].end().param(0)), (0.0, 1.0));
            assert_eq!((s[1].start().param(0), s[1].end().param(0)), (1.0, 2.0));
            assert_eq!(s[0].contact, absorbed(rc, pc), "{rc:?} {pc:?}");
            assert_eq!(s[1].contact, absorbed(rc, pc), "{rc:?} {pc:?}");
        }
    }
}

/// Any other search takes a point inside a range into the range: one range, the original, its
/// contact combined with the point's.
#[test]
fn a_point_inside_a_range_is_absorbed_unless_the_search_is_an_intersection() {
    for rc in CONTACTS {
        for pc in CONTACTS {
            let mut acc = Accumulator::new(SolveOptions::new(Operation::Find, 1e-6));
            acc.add_sorted(
                &range(1e-3, 0.0, 1e-3, 2.0, rc),
                SortKey::ByFirstParameter,
                Join::Overlapping,
            );
            acc.add_sorted(
                &point(1e-9, 1.0, pc),
                SortKey::ByFirstParameter,
                Join::Overlapping,
            );
            let s = acc.solutions();
            assert_eq!(s.len(), 1);
            assert_eq!((s[0].start().param(0), s[0].end().param(0)), (0.0, 2.0));
            assert_eq!(s[0].contact, absorbed(rc, pc));
        }
    }
}

/// Points arrive in any order and are kept sorted by the first parameter; a range that arrives
/// over both takes them in.
#[test]
fn points_are_sorted_and_a_range_over_them_absorbs_them() {
    let mut acc = Accumulator::new(SolveOptions::new(Operation::Find, 1e-6));
    for p in [3.0, 1.0, 2.0] {
        acc.add_sorted(
            &point(0.0, p, Contact::Unclassified),
            SortKey::ByFirstParameter,
            Join::Overlapping,
        );
    }
    let firsts: Vec<f64> = acc.solutions().iter().map(|s| s.start().param(0)).collect();
    assert_eq!(firsts, [1.0, 2.0, 3.0]);
    // a point repeated is not added twice
    acc.add_sorted(
        &point(0.0, 2.0, Contact::Unclassified),
        SortKey::ByFirstParameter,
        Join::Overlapping,
    );
    assert_eq!(acc.solutions().len(), 3);
    // a range over the first two takes them in and leaves the third
    acc.add_sorted(
        &range(0.0, 0.5, 0.0, 2.5, Contact::Unclassified),
        SortKey::ByFirstParameter,
        Join::Overlapping,
    );
    let s = acc.solutions();
    assert_eq!(s.len(), 2);
    assert_eq!(s[0].kind(), SolutionKind::Range);
    assert_eq!((s[0].start().param(0), s[0].end().param(0)), (0.5, 2.5));
    assert_eq!(s[1].start().param(0), 3.0);
    // a range over the rest
    acc.add_sorted(
        &range(0.0, 0.0, 0.0, 9.0, Contact::Unclassified),
        SortKey::ByFirstParameter,
        Join::Overlapping,
    );
    assert_eq!(acc.solutions().len(), 1);
    assert_eq!(
        (
            acc.solutions()[0].start().param(0),
            acc.solutions()[0].end().param(0)
        ),
        (0.0, 9.0)
    );
}

/// A maximising search that knows no answer starts at 0 and a minimising one at infinity; a
/// given incumbent is kept.
#[test]
fn the_best_so_far_starts_where_the_search_direction_says() {
    let new = |op| Accumulator::<Obj>::new(SolveOptions::new(op, 1e-6)).best_sq();
    assert_eq!(new(Operation::Maximize), 0.0);
    assert_eq!(new(Operation::ProjectedMaximize { normal: Vec3::Z }), 0.0);
    assert_eq!(new(Operation::Minimize), f64::INFINITY);
    assert_eq!(new(Operation::Find), f64::INFINITY);
    let mut o = SolveOptions::new(Operation::Maximize, 1e-6);
    o.incumbent_sq = Some(4.0);
    assert_eq!(Accumulator::<Obj>::new(o).best_sq(), 4.0);
}

/// A tree of two unit-wide leaves from `x0`, split under a root.
fn pair(x0: f64) -> SplitTree<usize> {
    let mut t = SplitTree::new();
    let a = t
        .leaf(boxed([x0, 0.0, 0.0], [x0 + 1.0, 1.0, 1.0]), 0)
        .unwrap();
    let b = t
        .leaf(boxed([x0 + 1.0, 0.0, 0.0], [x0 + 2.0, 1.0, 1.0]), 1)
        .unwrap();
    t.split(
        boxed([x0, 0.0, 0.0], [x0 + 2.0, 1.0, 1.0]),
        usize::MAX,
        [a, b],
    )
    .unwrap();
    t
}

/// Records every branch the solve reaches a local solve for, in order, and adds nothing.
struct Visits {
    order: Vec<[NodeId; 2]>,
}

impl BranchSolver<usize, Obj, 2> for Visits {
    type Error = ();
    fn local_solve(
        &mut self,
        branch: &Branch<'_, usize, 2>,
        found: &mut Accumulator<Obj>,
        _: &mut Budget,
    ) -> Result<Next, SolveError<()>> {
        self.order.push(*branch.ids());
        Ok(record_nodes(branch, found))
    }
}

fn run(op: Operation, a: &SplitTree<usize>, b: &SplitTree<usize>) -> Vec<[NodeId; 2]> {
    let mut hooks = Visits { order: Vec::new() };
    let found = solve(
        [a, b],
        Accumulator::new(SolveOptions::new(op, 1e-9)),
        &mut hooks,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    // nothing is culled, so every leaf pair is reached and recorded once
    assert_eq!(found.solutions().len(), 4);
    assert_eq!(hooks.order.len(), 4);
    hooks.order
}

/// A search for the largest distance reaches the farthest pair of leaves first; a search for the
/// smallest, the nearest pair; both visit each of the four pairs exactly once.
#[test]
fn a_search_visits_the_extreme_pair_of_leaves_first() {
    let (a, b) = (pair(0.0), pair(5.0));
    let boxes = |ids: &[NodeId; 2]| {
        [
            *a.get(ids[0]).unwrap().bbox(),
            *b.get(ids[1]).unwrap().bbox(),
        ]
    };
    let far = run(Operation::Maximize, &a, &b);
    let near = run(Operation::Minimize, &a, &b);
    for order in [&far, &near] {
        let mut seen: Vec<_> = order.iter().map(|i| (i[0].index(), i[1].index())).collect();
        seen.sort_unstable();
        seen.dedup();
        assert_eq!(seen.len(), 4);
    }
    let dist = |ids: &[NodeId; 2], f: fn(&Extent3d, &Extent3d) -> f64| {
        let [x, y] = boxes(ids);
        f(&x, &y)
    };
    let all: Vec<_> = far.clone();
    let max_all = all
        .iter()
        .map(|i| dist(i, Extent3d::max_distance_squared))
        .fold(f64::MIN, f64::max);
    assert_eq!(dist(&far[0], Extent3d::max_distance_squared), max_all);
    let min_all = all
        .iter()
        .map(|i| dist(i, Extent3d::min_distance_squared))
        .fold(f64::MAX, f64::min);
    assert_eq!(dist(&near[0], Extent3d::min_distance_squared), min_all);
    assert_ne!(far[0], near[0]);
}

/// A solve of an empty tree is invalid input, however many trees are given and wherever the empty
/// one is.
#[test]
fn a_tree_with_no_root_is_invalid_input() {
    let empty: SplitTree<usize> = SplitTree::new();
    let full = pair(0.0);
    for (a, b) in [(&empty, &full), (&full, &empty), (&empty, &empty)] {
        let r = solve(
            [a, b],
            Accumulator::new(SolveOptions::new(Operation::Find, 1e-9)),
            &mut Visits { order: Vec::new() },
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        let e = r.unwrap_err();
        assert!(matches!(e.error, SolveError::InvalidInput { .. }));
        assert!(e.found.solutions().is_empty());
    }
}

/// One node of a chain of nested splits, `depth` deep: a solve walks it without a bound on the
/// depth, reaches each leaf once, and charges one unit to the budget for every node.
#[test]
fn a_very_deep_tree_is_solved_without_a_depth_bound() {
    struct Leaves;
    impl BranchSolver<usize, Obj, 1> for Leaves {
        type Error = ();
        fn local_solve(
            &mut self,
            branch: &Branch<'_, usize, 1>,
            found: &mut Accumulator<Obj>,
            _: &mut Budget,
        ) -> Result<Next, SolveError<()>> {
            Ok(record_nodes(branch, found))
        }
    }
    let depth = 50_000_usize;
    let mut t = SplitTree::new();
    let mut below = t.leaf(boxed([0.0; 3], [1.0; 3]), 0).unwrap();
    for i in 1..=depth {
        let side = t.leaf(boxed([0.0; 3], [1.0; 3]), i).unwrap();
        below = t
            .split(boxed([0.0; 3], [1.0; 3]), usize::MAX, [below, side])
            .unwrap();
    }
    assert_eq!(t.root(), Some(below));
    assert_eq!(t.len(), 2 * depth + 1);
    let mut budget = Budget::unlimited();
    let found = solve(
        [&t],
        Accumulator::new(SolveOptions::new(Operation::Find, 1e-9)),
        &mut Leaves,
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(found.solutions().len(), depth + 1);
    assert_eq!(budget.used(), u64::try_from(t.len()).unwrap());
    // every leaf is reached once
    let mut items: Vec<usize> = found
        .solutions()
        .iter()
        .map(|s| *t.get(s.tree_nodes()[0].unwrap()).unwrap().item())
        .collect();
    items.sort_unstable();
    assert!(items.iter().copied().eq(0..=depth));
}

/// A solve that failed leaves nothing behind in the call: the same inputs solved again give the
/// same answer as a first solve.
#[test]
fn a_failed_solve_leaves_no_state_to_restore() {
    let (a, b) = (pair(0.0), pair(5.0));
    let opts = SolveOptions::new(Operation::Find, 1e-9);
    let first = solve(
        [&a, &b],
        Accumulator::new(opts),
        &mut Visits { order: vec![] },
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let cut = solve(
        [&a, &b],
        Accumulator::new(opts),
        &mut Visits { order: vec![] },
        &mut Budget::new(1),
        &Stop::new(),
    )
    .unwrap_err();
    assert!(matches!(
        cut.error,
        SolveError::Failed {
            failure: SolveFailure::BranchesExhausted { .. },
            ..
        }
    ));
    let again = solve(
        [&a, &b],
        Accumulator::new(opts),
        &mut Visits { order: vec![] },
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(first, again);
    assert_eq!(opts.keep, Keep::All);
}

/// The perspective image of a point `(x, 0, z)` on the plane `z = 1` from an eye at the origin
/// is `(x / z, 0, 1)`. Two boxes whose images are apart cannot meet and are culled when they are
/// points (their image spheres have radius zero); boxes whose images overlap are never culled.
#[test]
fn perspective_culling_keeps_what_overlaps_and_drops_distinct_points() {
    let op = Operation::PerspectiveIntersect {
        plane_point: Point3::new(0.0, 0.0, 1.0),
        normal: UnitVec3::Z,
        eye: Point3::new(0.0, 0.0, 0.0),
    };
    let may = |a: [f64; 2], b: [f64; 2]| {
        let ba = boxed([a[0], 0.0, 2.0], [a[1], 0.0, 2.0]);
        let bb = boxed([b[0], 0.0, 2.0], [b[1], 0.0, 2.0]);
        may_contain(&op, &[ba, bb], 0.0, f64::INFINITY)
    };
    // soundness: images (the x extents halved, at z = 2) that overlap are kept
    let grid: Vec<[f64; 2]> = (0..8)
        .flat_map(|i| (i..8).map(move |j| [f64::from(i) * 0.5, f64::from(j) * 0.5]))
        .collect();
    for a in &grid {
        for b in &grid {
            let overlap = a[0] / 2.0 <= b[1] / 2.0 && b[0] / 2.0 <= a[1] / 2.0;
            if overlap {
                assert!(may(*a, *b), "{a:?} {b:?} overlap");
            }
        }
    }
    // two points with distinct images are culled both ways; the same point is kept
    let p = [1.75, 1.75];
    let far = [3.0, 3.0];
    assert!(!may(p, far));
    assert!(!may(far, p));
    assert!(may(p, p));
    // a point on the other box's extent is kept, whichever box is the point
    let whole = [0.0, 2.0];
    assert!(may(p, whole));
    assert!(may(whole, p));
}

/// The projected distance of `(x, 0, 7)` along `N = (0, 0, s)` is `|N x V x N| = s^2 x`; the
/// segment `x in [2, 4]` from the origin so has its least projected distance `2 s^2` and its
/// greatest `4 s^2`. A branch is kept when it may beat the incumbent by less than the tolerance
/// (which is in the units of the distance, not of space), and dropped when its best possible
/// value is worse. A normal that is zero or not finite decides nothing, and keeps the branch.
#[test]
fn projected_extremes_are_bounded_in_the_units_of_the_objective() {
    let origin = boxed([0.0; 3], [0.0; 3]);
    let segment = boxed([2.0, 0.0, 7.0], [4.0, 0.0, 7.0]);
    let may = |op: fn(Vec3) -> Operation, normal: Vec3, incumbent: f64, tol: f64| {
        may_contain(&op(normal), &[origin, segment], tol, incumbent * incumbent)
    };
    let min = |normal| Operation::ProjectedMinimize { normal };
    let max = |normal| Operation::ProjectedMaximize { normal };
    for s in [0.5, 1.0, 2.0, -2.0] {
        let normal = Vec3::Z * s;
        let q = s * s;
        // the least value is 2q: a branch can beat an incumbent above it, not one below
        assert!(may(min, normal, 2.5 * q, 0.0));
        assert!(!may(min, normal, 1.5 * q, 0.0));
        // the greatest value is 4q
        assert!(may(max, normal, 3.5 * q, 0.0));
        assert!(!may(max, normal, 4.5 * q, 0.0));
        // the tolerance is in the same units
        assert!(may(min, normal, 2.0 * q - 0.0625, 0.125));
        assert!(!may(min, normal, 2.0 * q - 0.25, 0.125));
        assert!(may(max, normal, 4.0 * q + 0.0625, 0.125));
        assert!(!may(max, normal, 4.0 * q + 0.25, 0.125));
    }
    for normal in [Vec3::ZERO, Vec3::new(f64::INFINITY, 0.0, 0.0)] {
        assert!(may(min, normal, 1.0, 0.0));
        assert!(may(max, normal, 1.0, 0.0));
    }
}

/// The three directed operations.
fn directed_operations(normal: Vec3, direction: Vec3) -> [Operation; 3] {
    [
        Operation::DirectedMinimize { normal, direction },
        Operation::SignedDirectedMinimize { normal, direction },
        Operation::DirectedMaximize { normal, direction },
    ]
}

/// Two cubes with a common corner have two points at the distance 0, so no directed test may
/// refuse them, at any size and with the tolerance 0. The line of the centres is across the
/// plane that the first test measures from, so the two spheres only touch there: the rounding
/// alone decides.
#[test]
fn directed_tests_keep_cubes_that_share_a_corner() {
    // the cross product of the two is along (1, 1, 1)
    let (normal, direction) = (Vec3::new(1.0, -1.0, 0.0), Vec3::new(1.0, 1.0, -2.0));
    for size in [1e-9, 1e-3, 1.0, 1e5, 1e6, 1e9, 1e12] {
        for (k, op) in directed_operations(normal, direction).iter().enumerate() {
            let mut refused = 0;
            for i in 1..=200 {
                let t = f64::from(i) * 0.37 / 74.0;
                let c = [0.31 * t * size, -0.17 * t * size, 0.23 * size];
                let (h, g) = (t * size, (1.0 - 0.7 * t) * size);
                let a = boxed(c.map(|x| x - h), c);
                let b = boxed(c, c.map(|x| x + g));
                refused += u32::from(!may_contain(op, &[a, b], 0.0, 0.0));
            }
            assert_eq!(refused, 0, "operation {k}, size {size:e}");
        }
    }
}

/// Two points `k d` apart along a whole direction `d`, seen along a whole normal across it: the
/// square of their distance is the whole number `k^2 |d|^2`. At the tolerance 0 no directed
/// test may refuse the pair at that best, and each refuses it at a best 1% better.
#[test]
fn directed_tests_keep_a_pair_at_the_best_distance() {
    let mut refused = [0; 4];
    for i in 1..=500_i32 {
        let whole = |x: i32| Vec3::new(f64::from(x), f64::from(x * 7 % 101 - 50), 3.0);
        let direction = whole(i % 89 - 44);
        let normal = direction.cross(whole(i % 97 + 50));
        let k = f64::from(i % 8 + 1);
        let at = |t: f64| {
            let p = Point3::new(f64::from(i * 1000), -77_777.0, f64::from(i * 31)) + direction * t;
            boxed([p.x, p.y, p.z], [p.x, p.y, p.z])
        };
        let (a, b) = (at(0.0), at(k));
        let square = k * k * direction.length_squared();
        let [min, signed, max] = directed_operations(normal, direction);
        for (r, (op, boxes, best, better)) in refused.iter_mut().zip([
            (min, [a, b], square, 0.99),
            (signed, [a, b], square, 0.99),
            (signed, [b, a], -square, 1.01),
            (max, [a, b], square, 1.01),
        ]) {
            *r += i32::from(!may_contain(&op, &boxes, 0.0, best));
            assert!(!may_contain(&op, &boxes, 0.0, best * better), "{op:?} {i}");
        }
    }
    assert_eq!(refused, [0; 4]);
}

/// The directed tests read the tolerance: a distance within it of the best is kept, and so is a
/// pair that misses the direction by less; farther ones are refused, also for small boxes.
#[test]
fn directed_tests_widen_by_the_tolerance() {
    let at = |x: f64, y: f64| boxed([x, y, 0.0], [x, y, 0.0]);
    let [min, signed, max] = directed_operations(Vec3::Z, Vec3::X);
    let may =
        |op: &Operation, x: f64, y: f64| may_contain(op, &[at(0.0, 0.0), at(x, y)], 1e-3, 1.0);
    for op in [min, signed] {
        assert!(may(&op, 1.0005, 0.0));
        assert!(!may(&op, 1.0015, 0.0));
    }
    assert!(may(&max, 0.9995, 0.0));
    assert!(!may(&max, 0.9985, 0.0));
    for op in [min, signed, max] {
        assert!(may(&op, 1.0, 0.0005));
        assert!(!may(&op, 1.0, 0.0015));
        // a miss of 1e-4, with no tolerance
        let small = [at(0.0, 0.0), at(0.0, 1e-4)];
        assert!(!may_contain(&op, &small, 0.0, 0.0));
    }
}

/// A box of one rounding step whose middle rounds to its high corner: each sphere test keeps
/// it with its low corner, a point of the box.
#[test]
fn sphere_tests_keep_a_box_of_one_rounding_step_with_its_corner() {
    let e = f64::EPSILON;
    let whole = boxed([1.0 + e; 3], [1.0 + 2.0 * e; 3]);
    let corner = boxed([1.0 + e; 3], [1.0 + e; 3]);
    let across = Vec3::new(1.0, -1.0, 0.0).normalized().unwrap();
    for op in [
        Operation::ProjectedMinimize { normal: *across },
        Operation::ProjectedIntersect { normal: across },
        Operation::Signed3dDirectedMinimize { direction: *across },
        Operation::Rayfire { direction: *across },
        Operation::DirectedMinimize {
            normal: Vec3::Z,
            direction: *across,
        },
    ] {
        assert!(may_contain(&op, &[corner, whole], 0.0, 0.0), "{op:?}");
    }
}

/// A maximising search keeps the true maximum whichever of two nearly equal candidates arrives
/// first, and the best squared value is that maximum's square. The candidates differ in value
/// by less than the tolerance and in parameter by less than a ten thousandth of the interval, so
/// they are one solution: the larger one.
#[test]
fn the_interior_maximum_is_kept_whatever_the_arrival_order() {
    let interior = point(0.42578125, 0.50001, Contact::Unclassified);
    let boundary = point(0.425781242, 0.5, Contact::Unclassified);
    let opts = SolveOptions {
        operation: Operation::Maximize,
        keep: Keep::All,
        tolerance: 1e-5,
        incumbent_sq: Some(0.0),
    };
    let mut kept = Vec::new();
    for order in [[interior, boundary], [boundary, interior]] {
        let mut acc = Accumulator::new(opts);
        for c in &order {
            acc.add_sorted(c, SortKey::BySolutionValue, Join::Overlapping);
        }
        let first = acc.solutions()[0];
        assert_eq!(first.value(), 0.42578125);
        assert_eq!(first.start().param(0), 0.50001);
        assert_eq!(acc.best_sq(), 0.42578125 * 0.42578125);
        kept.push(acc.solutions().len());
    }
    // the same set is kept in both orders
    assert_eq!(kept[0], kept[1]);

    // through a solve over two leaves of a curve's tree, in both assignments of the candidates
    struct TwoLeaves([Sol; 2]);
    impl BranchSolver<usize, Obj, 2> for TwoLeaves {
        type Error = ();
        fn local_solve(
            &mut self,
            branch: &Branch<'_, usize, 2>,
            found: &mut Accumulator<Obj>,
            _: &mut Budget,
        ) -> Result<Next, SolveError<()>> {
            let leaf = *branch.nodes()[1].item();
            if let Some(s) = self.0.get(leaf) {
                found.add_sorted(s, SortKey::BySolutionValue, Join::Overlapping);
            }
            Ok(Next::Done)
        }
    }
    let mut points = SplitTree::new();
    points.leaf(boxed([0.0; 3], [0.0; 3]), 0).unwrap();
    let mut curve = SplitTree::new();
    let c1 = curve.leaf(boxed([0.0; 3], [0.5, 1.0, 0.0]), 0).unwrap();
    let c2 = curve
        .leaf(boxed([0.5, 0.0, 0.0], [1.0, 1.0, 0.0]), 1)
        .unwrap();
    curve
        .split(boxed([0.0; 3], [1.0, 1.0, 0.0]), usize::MAX, [c1, c2])
        .unwrap();
    for leaves in [[boundary, interior], [interior, boundary]] {
        let found = solve(
            [&points, &curve],
            Accumulator::new(opts),
            &mut TwoLeaves(leaves),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let first = found.solutions()[0];
        assert_eq!(
            (first.value(), first.start().param(0)),
            (0.42578125, 0.50001)
        );
        assert_eq!(found.solutions().len(), kept[0]);
    }
}

/// Of two solutions that are one, a maximising search keeps the larger value, a minimising one the
/// smaller, in either argument order; an exact tie keeps the one already held (the second); a
/// value apart by more than the tolerance is another solution. The three maximising operations
/// all read it the same.
#[test]
fn identical_solutions_prefer_the_larger_value_when_maximising() {
    let hi = point(0.42578125, 0.50001, Contact::Unclassified);
    let lo = point(0.425781245, 0.5, Contact::Unclassified);
    assert_eq!(identical(&hi, &lo, true), Pairing::Identical(Prefer::First));
    assert_eq!(
        identical(&lo, &hi, true),
        Pairing::Identical(Prefer::Second)
    );
    assert_eq!(
        identical(&hi, &lo, false),
        Pairing::Identical(Prefer::Second)
    );
    assert_eq!(
        identical(&lo, &hi, false),
        Pairing::Identical(Prefer::First)
    );
    let tie = point(0.42578125, 0.50002, Contact::Unclassified);
    assert_eq!(
        identical(&hi, &tie, true),
        Pairing::Identical(Prefer::Second)
    );
    assert_eq!(
        identical(&hi, &tie, false),
        Pairing::Identical(Prefer::Second)
    );
    let far = point(
        0.42578125 - 2.0 * scx_num::math::EFF_ZERO_SQRT,
        0.50001,
        Contact::Unclassified,
    );
    assert_eq!(identical(&hi, &far, true), Pairing::DifferentCounts);

    let v = Vec3::Z;
    for op in [
        Operation::Maximize,
        Operation::DirectedMaximize {
            normal: v,
            direction: Vec3::X,
        },
        Operation::ProjectedMaximize { normal: v },
    ] {
        assert!(op.maximizes());
        for order in [[hi, lo], [lo, hi]] {
            let mut opts = SolveOptions::new(op, 1e-5);
            opts.incumbent_sq = Some(0.0);
            let mut acc = Accumulator::new(opts);
            for c in &order {
                acc.add_sorted(c, SortKey::BySolutionValue, Join::Overlapping);
            }
            assert_eq!(acc.solutions().len(), 1);
            assert_eq!(acc.solutions()[0].value(), 0.42578125);
        }
    }
    assert!(!Operation::Minimize.maximizes());
}

/// The pin's #34117 `every_maximising_operation_resets_a_big_best_answer` (docs/12
/// `global-solver-reads-wrong-objects`): every maximising search with no incumbent starts at 0,
/// so a solve of two split trees finds its pairs, whichever of the three maximising operations
/// it is (the pin kept `ProjectedMaximize` at its "none" sentinel and found nothing).
#[test]
fn every_maximising_operation_starts_at_zero_and_finds_its_pairs() {
    let (a, b) = (pair(0.0), pair(5.0));
    let along = Vec3::Z;
    for op in [
        Operation::Maximize,
        Operation::DirectedMaximize {
            normal: along,
            direction: Vec3::X,
        },
        Operation::ProjectedMaximize { normal: along },
    ] {
        assert_eq!(
            Accumulator::<Obj>::new(SolveOptions::new(op, 1e-9)).best_sq(),
            0.0
        );
        let mut hooks = Visits { order: Vec::new() };
        let found = solve(
            [&a, &b],
            Accumulator::new(SolveOptions::new(op, 1e-9)),
            &mut hooks,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert!(!found.solutions().is_empty(), "{op:?}: no solution");
    }
}

/// The pin's #34117 `a_rayfire_split_reads_the_split_trees_children`: a ray solve whose ray tree
/// (tree 0) has children and whose target is one lone leaf splits tree 0 by its own children
/// (the pin read tree 1's missing children and failed). The ray along x from the pair's boxes
/// reaches the leaf at x = 3..4.
#[test]
fn a_rayfire_split_reads_the_split_trees_children() {
    let ray = pair(0.0);
    let mut target = SplitTree::new();
    target
        .leaf(boxed([3.0, 0.0, 0.0], [4.0, 1.0, 1.0]), 0)
        .unwrap();
    let mut hooks = Visits { order: Vec::new() };
    let found = solve(
        [&ray, &target],
        Accumulator::new(SolveOptions::new(
            Operation::Rayfire { direction: Vec3::X },
            1e-9,
        )),
        &mut hooks,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(!hooks.order.is_empty());
    assert!(
        hooks
            .order
            .iter()
            .all(|ids| ray.get(ids[0]).unwrap().is_leaf())
    );
    assert!(!found.solutions().is_empty());
}
