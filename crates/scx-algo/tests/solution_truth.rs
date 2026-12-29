// Written for solidcorex. Apache-2.0.
//! Solutions: equality, the sorted insertion and the contact a solution carries (research 81 §41,
//! TP-geom-b). Each expectation is the rule the documentation states or an order any correct
//! insertion sort must give, never a number read from the pin: the final order of distinct
//! solutions is the lexicographic order of the sort key whatever order they arrive in, a duplicate
//! within the tolerance is dropped keeping the smaller absolute value, and two solutions merged
//! into one are typed by the merge table.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::disallowed_methods
)]

use scx_algo::solution::{
    Contact, ContactId, End, EndClass, Pairing, Prefer, Solution, SolutionEnd, SolutionObject,
    SortKey, add_sorted, identical,
};
use scx_algo::split_tree::{NodeId, SplitTree};
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::math::EFF_ZERO_SQRT;
use scx_num::vector3d::Point3;

/// A curve of natural interval `[0, len]`, or a surface of `[0, 1] x [0, 100]`.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Obj {
    Curve(f64, u8),
    Surface,
}

impl SolutionObject for Obj {
    fn parameter_count(&self) -> Option<usize> {
        Some(match self {
            Self::Curve(..) => 1,
            Self::Surface => 2,
        })
    }
    fn parameter_interval(&self, axis: usize) -> Option<Extent1d> {
        match (self, axis) {
            (Self::Curve(l, _), 0) => Extent1d::spanning(0.0, *l),
            (Self::Surface, 0) => Extent1d::spanning(0.0, 1.0),
            (Self::Surface, 1) => Extent1d::spanning(0.0, 100.0),
            _ => None,
        }
    }
    fn tolerance(&self) -> f64 {
        1e-6
    }
}

type Sol = Solution<Obj>;

const CONTACTS: [Contact; 4] = [
    Contact::Unclassified,
    Contact::Crossing,
    Contact::Touching,
    Contact::Undecided,
];

/// A deterministic shuffle: the permutation of `0..n` that step `k` of a multiplicative walk
/// picks (the stride is chosen coprime to n).
fn permutation(n: usize, seed: usize) -> Vec<usize> {
    let mut stride = (seed % n) | 1;
    while gcd(stride, n) != 1 {
        stride += 2;
    }
    (0..n).map(|k| (k * stride + seed) % n).collect()
}

fn gcd(a: usize, b: usize) -> usize {
    if b == 0 { a } else { gcd(b, a % b) }
}

/// The order of the distinct solutions is the lexicographic order of the key, whatever order they
/// arrive in. The solutions are far apart in every key (their separations are many times the
/// duplicate tolerance), so none is a duplicate of another.
#[test]
fn the_sorted_insertion_gives_the_key_order_whatever_the_arrival_order() {
    // (value, [p0, p1, p2]); every pair differs in value, in p0 and, among equal p0, in p1
    let items: Vec<(f64, [f64; 3])> = vec![
        (4.0, [0.5, 9.0, 1.0]),
        (-2.0, [1.0, 2.0, 7.0]),
        (3.0, [1.0, 3.0, 5.0]),
        (0.0, [0.0, 4.0, 2.0]),
        (7.0, [1.0, 5.0, 3.0]),
        (1.0, [2.0, 0.0, 8.0]),
        (5.0, [0.5, 1.0, 6.0]),
    ];
    let make = |&(v, p): &(f64, [f64; 3])| -> Sol { Solution::point(v, p) };
    // lexicographic oracles
    let lex = |a: &(f64, [f64; 3]), b: &(f64, [f64; 3]), n: usize| {
        a.1[..n].partial_cmp(&b.1[..n]).unwrap()
    };
    for key in [
        SortKey::BySolutionValue,
        SortKey::ByFirstParameter,
        SortKey::ByFirstTwoParameters,
        SortKey::ByAllParameters,
    ] {
        let mut want = items.clone();
        // ties in a key (several items share a first parameter) compare equal under the key
        // the test reads back, so any order of the tied items passes
        want.sort_by(|a, b| match key {
            SortKey::BySolutionValue => a.0.partial_cmp(&b.0).unwrap(),
            SortKey::ByFirstParameter => lex(a, b, 1),
            SortKey::ByFirstTwoParameters => lex(a, b, 2),
            SortKey::ByAllParameters | SortKey::ByValueWithParameter => lex(a, b, 3),
        });
        let want_key = |i: &(f64, [f64; 3])| match key {
            SortKey::BySolutionValue => vec![i.0],
            SortKey::ByFirstParameter => vec![i.1[0]],
            SortKey::ByFirstTwoParameters => vec![i.1[0], i.1[1]],
            _ => i.1.to_vec(),
        };
        let got_key = |s: &Sol| match key {
            SortKey::BySolutionValue => vec![s.value()],
            SortKey::ByFirstParameter => vec![s.start().param(0)],
            SortKey::ByFirstTwoParameters => vec![s.start().param(0), s.start().param(1)],
            _ => (0..3).map(|i| s.start().param(i)).collect(),
        };
        for seed in 1..6 {
            let mut v: Vec<Sol> = Vec::new();
            for &i in &permutation(items.len(), seed) {
                assert!(add_sorted(&mut v, &make(&items[i]), key).is_some());
            }
            assert_eq!(v.len(), items.len(), "{key:?} seed {seed}");
            let got: Vec<_> = v.iter().map(got_key).collect();
            let expect: Vec<_> = want.iter().map(want_key).collect();
            assert_eq!(got, expect, "{key:?} seed {seed}");
        }
    }
}

/// The index `add_sorted` reports is where the solution went: the solution there is the one just
/// added, and every solution before it is not after it in the key.
#[test]
fn the_index_reported_is_where_the_solution_went() {
    let mut v: Vec<Sol> = Vec::new();
    for (value, want) in [(3.0, 0), (1.0, 0), (2.0, 1), (5.0, 3), (-4.0, 0), (4.0, 4)] {
        let s: Sol = Solution::point(value, [value]);
        let at = add_sorted(&mut v, &s, SortKey::BySolutionValue).unwrap();
        assert_eq!(at, want);
        assert_eq!(v[at], s);
    }
    let values: Vec<f64> = v.iter().map(Solution::value).collect();
    assert_eq!(values, [-4.0, 1.0, 2.0, 3.0, 4.0, 5.0]);
}

/// A solution equal to one held (the same value to the tolerance and the same parameters) is
/// dropped, and the held one is left with the smaller absolute value of the two.
#[test]
fn a_duplicate_is_dropped_and_the_smaller_magnitude_kept() {
    // the values differ by a tenth of the value tolerance and the parameters not at all
    let near = 0.1 * EFF_ZERO_SQRT;
    for (first, second) in [(2.0, 2.0 + near), (2.0 + near, 2.0), (-2.0, -2.0 + near)] {
        let mut v: Vec<Sol> = Vec::new();
        add_sorted(
            &mut v,
            &Solution::point(first, [2.0]),
            SortKey::BySolutionValue,
        )
        .unwrap();
        let again = add_sorted(
            &mut v,
            &Solution::point(second, [2.0]),
            SortKey::BySolutionValue,
        );
        assert_eq!(again, None, "{first} then {second}");
        assert_eq!(v.len(), 1);
        assert_eq!(
            v[0].value(),
            if first.abs() <= second.abs() {
                first
            } else {
                second
            }
        );
    }
    // a value far enough away to differ is a new solution, and so is a new parameter at the
    // same value
    let mut v: Vec<Sol> = Vec::new();
    add_sorted(
        &mut v,
        &Solution::point(2.0, [2.0]),
        SortKey::BySolutionValue,
    )
    .unwrap();
    assert!(
        add_sorted(
            &mut v,
            &Solution::point(2.0 + 10.0 * EFF_ZERO_SQRT, [2.0]),
            SortKey::BySolutionValue
        )
        .is_some()
    );
    assert!(
        add_sorted(
            &mut v,
            &Solution::point(2.0, [3.0]),
            SortKey::BySolutionValue
        )
        .is_some()
    );
    assert_eq!(v.len(), 3);
}

/// Two solutions merged by a tolerance are typed by the merge table of the documentation:
/// unclassified with unclassified stays unclassified, touching with touching stays touching, and
/// any other pair (including two crossings, which may be two contacts) is undecided. The merge is
/// the same whichever of the two was kept and whichever arrived first; the shared contact id is
/// lost.
#[test]
fn a_dropped_duplicate_merges_its_contact_into_the_kept_one() {
    let id = core::num::NonZeroU32::new(7).map(ContactId);
    for held in CONTACTS {
        for added in CONTACTS {
            let want = match (held, added) {
                (Contact::Unclassified, Contact::Unclassified) => Contact::Unclassified,
                (Contact::Touching, Contact::Touching) => Contact::Touching,
                _ => Contact::Undecided,
            };
            assert_eq!(held.merged(added), want);
            // the kept solution is the tighter one, whichever arrives first
            for (v_held, v_added) in [(2e-7, 1e-7), (1e-7, 2e-7)] {
                let mut a: Sol = Solution::point(v_held, [1.0]);
                a.contact = held;
                a.shared_contact = id;
                let mut b: Sol = Solution::point(v_added, [1.0]);
                b.contact = added;
                b.shared_contact = id;
                let mut v = Vec::new();
                add_sorted(&mut v, &a, SortKey::ByFirstParameter).unwrap();
                assert_eq!(add_sorted(&mut v, &b, SortKey::ByFirstParameter), None);
                assert_eq!(v.len(), 1);
                assert_eq!(v[0].value(), 1e-7);
                assert_eq!(v[0].contact, want, "{held:?} {added:?} {v_held}");
                assert_eq!(v[0].shared_contact, None);
            }
        }
    }
}

/// A new solution is unclassified, with no shared contact; sorting and copying move the contact
/// and the shared id with their solution.
#[test]
fn a_contact_travels_with_its_solution_through_the_sort() {
    let blank: Sol = Solution::point(0.0, [0.0]);
    assert_eq!(blank.contact, Contact::Unclassified);
    assert_eq!(Contact::default(), Contact::Unclassified);
    assert_eq!(blank.shared_contact, None);
    assert_eq!(
        Solution::<Obj>::nodes::<0>([]).contact,
        Contact::Unclassified
    );
    let id = core::num::NonZeroU32::new(9).map(ContactId);
    let mut v: Vec<Sol> = Vec::new();
    for (value, contact) in [
        (3.0, Contact::Crossing),
        (1.0, Contact::Touching),
        (2.0, Contact::Undecided),
        (0.5, Contact::Unclassified),
    ] {
        let mut s: Sol = Solution::point(value, [value]);
        s.contact = contact;
        s.shared_contact = if contact == Contact::Crossing {
            id
        } else {
            None
        };
        add_sorted(&mut v, &s, SortKey::BySolutionValue).unwrap();
    }
    let got: Vec<_> = v
        .iter()
        .map(|s| (s.value(), s.contact, s.shared_contact))
        .collect();
    assert_eq!(
        got,
        [
            (0.5, Contact::Unclassified, None),
            (1.0, Contact::Touching, None),
            (2.0, Contact::Undecided, None),
            (3.0, Contact::Crossing, id),
        ]
    );
    let copy = v[3];
    assert_eq!((copy.contact, copy.shared_contact), (Contact::Crossing, id));
}

/// `absorbed` types a range that takes in another solution: unclassified only when both are.
#[test]
fn a_range_that_takes_in_a_typed_solution_is_undecided() {
    for a in CONTACTS {
        for b in CONTACTS {
            let want = if a == Contact::Unclassified && b == Contact::Unclassified {
                Contact::Unclassified
            } else {
                Contact::Undecided
            };
            assert_eq!(a.absorbed(b), want, "{a:?} {b:?}");
        }
    }
}

/// Equality: the same kind, counts, objects, values and parameters at both ends; a parameter
/// tolerance of a ten thousandth of the object's interval; a difference of any other part is
/// not equal.
#[test]
fn equality_follows_kind_objects_values_and_parameters() {
    let o = [Some(Obj::Curve(1.0, 0))];
    let range = |a: f64, b: f64| -> Sol { Solution::range((0.0, [a]), (0.0, [b])).with_objects(o) };
    let a = range(1.0, 2.0);
    assert!(a.is_equal(&range(1.0, 2.0)));
    // the end of a range matters, a tenth of a unit apart on a unit curve
    assert!(!a.is_equal(&range(1.0, 2.1)));
    assert!(!a.is_equal(&range(1.1, 2.0)));
    // a point of the same start is not the range
    let point: Sol = Solution::point(0.0, [1.0]).with_objects(o);
    assert!(!a.is_equal(&point));
    assert!(!point.is_equal(&a));
    // other objects are other solutions, and the same object is equal to itself
    let other: Sol = Solution::point(0.0, [1.0]).with_objects([Some(Obj::Curve(1.0, 1))]);
    assert!(!point.is_equal(&other));
    assert!(point.is_equal(&point));
    // a different count of variables is not equal
    let two: Sol = Solution::point(0.0, [1.0, 0.0]).with_objects([Some(Obj::Curve(1.0, 0)), None]);
    assert!(!point.is_equal(&two));
    // the value tolerance
    let valued = |v: f64| -> Sol { Solution::point(v, [1.0]).with_objects(o) };
    assert!(valued(0.0).is_equal(&valued(0.5 * EFF_ZERO_SQRT)));
    assert!(!valued(0.0).is_equal(&valued(2.0 * EFF_ZERO_SQRT)));
    // the parameter tolerance is a ten thousandth of the object's interval: 5e-5 apart is the
    // same point on a unit curve and a different one on a curve a tenth as long
    let on = |len: f64, t: f64| -> Sol {
        Solution::point(0.0, [t]).with_objects([Some(Obj::Curve(len, 0))])
    };
    assert!(on(1.0, 0.5).is_equal(&on(1.0, 0.5 + 5e-5)));
    assert!(!on(1.0, 0.5).is_equal(&on(1.0, 0.5 + 2e-4)));
    assert!(!on(0.1, 0.05).is_equal(&on(0.1, 0.05 + 5e-5)));
    // a longer curve tolerates more
    assert!(on(100.0, 50.0).is_equal(&on(100.0, 50.0 + 5e-3)));
}

/// Two nodes-only solutions are the same only when they name the same nodes: the nodes are all
/// that such a solution says. Those of a point only say where it was found, and two finds of one
/// point stay one solution (`bug:nodes-only-solutions-all-the-same`).
#[test]
fn solutions_that_name_other_nodes_are_not_the_same() {
    let mut tree = SplitTree::new();
    let mut leaf = || -> NodeId {
        let b = Extent3d::spanning(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 1.0, 1.0)).unwrap();
        tree.leaf(b, ()).unwrap()
    };
    let (a, b) = (leaf(), leaf());
    let of = |nodes: [NodeId; 2]| -> Sol { Solution::nodes(nodes) };
    assert!(of([a, b]).is_equal(&of([a, b])));
    let kept = Pairing::Identical(Prefer::Second);
    assert_eq!(identical(&of([a, b]), &of([a, b]), false), kept);
    for other in [[a, a], [b, b], [b, a]] {
        assert!(!of([a, b]).is_equal(&of(other)));
        let pairing = identical(&of([a, b]), &of(other), false);
        assert_eq!(pairing, Pairing::DifferentObjects);
    }
    // one node is not two
    assert!(!of([a, b]).is_equal(&Solution::nodes([a])));

    let mut held = Vec::new();
    for nodes in [[a, b], [b, a], [a, b]] {
        let _ = add_sorted(&mut held, &of(nodes), SortKey::BySolutionValue);
    }
    let named: Vec<_> = held.iter().map(|s| *s.tree_nodes()).collect();
    let slots = |x, y| [Some(x), Some(y), None, None, None];
    assert_eq!(named, [slots(a, b), slots(b, a)]);

    let found = |nodes: [NodeId; 2]| -> Sol { Solution::point(0.0, [0.5]).with_nodes(nodes) };
    assert!(found([a, b]).is_equal(&found([b, a])));
}

/// Equality is symmetric and reflexive over a family of solutions, and a solution is equal to a
/// copy of itself.
#[test]
fn equality_is_reflexive_and_symmetric() {
    let o = [Some(Obj::Surface)];
    let mut family: Vec<Sol> = Vec::new();
    for u in [0.1, 0.1 + 5e-5, 0.1 + 3e-4, 0.9] {
        for v in [10.0, 10.004, 10.2] {
            family.push(Solution::point(0.0, [u, v]).with_objects(o));
            family.push(Solution::range((0.0, [u, v]), (0.0, [u + 0.05, v + 1.0])).with_objects(o));
        }
    }
    for a in &family {
        assert!(a.is_equal(&a.clone()));
        for b in &family {
            assert_eq!(a.is_equal(b), b.is_equal(a), "{a:?} {b:?}");
        }
    }
}

/// A solution end holds its parameters in order, the rest zero; a parameter past the capacity
/// reads 0; the default is the end with value 0 and no parameters.
#[test]
fn an_end_pads_its_parameters_with_zero() {
    let e = SolutionEnd::new(1.5, [2.0, 3.0]);
    assert_eq!((e.value, e.param(0), e.param(1)), (1.5, 2.0, 3.0));
    for i in 2..scx_algo::solution::MAX_PARAMS {
        assert_eq!(e.param(i), 0.0);
    }
    assert_eq!(e.param(scx_algo::solution::MAX_PARAMS), 0.0);
    assert_eq!(e.param(usize::MAX), 0.0);
    assert_eq!(SolutionEnd::default(), SolutionEnd::new(0.0, []));
}

/// A range classifies the ends of a point against itself on one line: below, at the start,
/// within, at the end, above, in that order along the parameter, whatever the range's width
/// (within the scaled zero).
#[test]
fn a_point_is_classified_by_where_it_lies_on_the_range() {
    let o = [Some(Obj::Curve(100.0, 0))];
    for (lo, hi) in [(0.2, 0.6), (-5.0, 5.0), (10.0, 90.0)] {
        let r: Sol = Solution::range((0.0, [lo]), (0.0, [hi])).with_objects(o);
        let at = |t: f64| -> Sol { Solution::point(0.0, [t]).with_objects(o) };
        let mid = 0.5 * (lo + hi);
        let w = hi - lo;
        for (t, want) in [
            (lo - w, EndClass::BelowStart),
            (lo, EndClass::AtStart),
            (mid, EndClass::Within),
            (hi, EndClass::AtEnd),
            (hi + w, EndClass::AboveEnd),
        ] {
            assert_eq!(r.classify_end(&at(t), End::Start), want, "{lo} {hi} {t}");
        }
        // the end of a range against a point reads the point's start whichever end is asked
        assert_eq!(r.classify_end(&at(mid), End::End), EndClass::Within);
    }
}
