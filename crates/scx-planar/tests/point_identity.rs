// Written for solidcorex. Apache-2.0.
//! [`scx_planar::point_identity::ordered_nearby_points`]: unique small moves are the same
//! points, swaps and coincident points are ambiguous, the budget counts the rivals examined,
//! and overflows are judged by what they mean rather than refused.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_num::budget::{Budget, Exhausted};
use scx_num::vector2d::Point2;
use scx_planar::point_identity::{Identity, PointIdentityError, ordered_nearby_points};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn check(
    old: &[Point2],
    new: &[Point2],
    within: f64,
    limit: u64,
) -> Result<Identity, PointIdentityError> {
    ordered_nearby_points(old, new, within, &mut Budget::new(limit))
}

#[test]
fn small_ordered_moves_are_the_same_points_and_permutations_are_not() {
    let old: Vec<_> = (0..20_000).map(|i| p(f64::from(i), 0.0)).collect();
    let new: Vec<_> = old.iter().map(|q| p(q.x, 1e-8)).collect();
    assert_eq!(check(&old, &new, 1e-6, 100_000), Ok(Identity::Same));
    // Each point examines itself: one unit each.
    let mut b = Budget::new(100_000);
    ordered_nearby_points(&old, &new, 1e-6, &mut b).unwrap();
    assert_eq!(b.used(), 20_000);
    assert_eq!(
        check(&old, &new, 1e-6, 0),
        Err(PointIdentityError::Exhausted(Exhausted { limit: 0 }))
    );
    let old = [p(0.0, 0.0), p(2e-8, 0.0)];
    assert_eq!(
        check(&old, &[old[1], old[0]], 1e-6, 100),
        Ok(Identity::Ambiguous { index: 0, rival: 1 })
    );
    assert_eq!(
        check(&old, &[p(1e-8, 0.0); 2], 1e-6, 100),
        Ok(Identity::Ambiguous { index: 0, rival: 1 })
    );
    assert!(
        matches!(check(&old, &old, f64::NAN, 100), Err(PointIdentityError::Within(w)) if w.is_nan())
    );
}

#[test]
fn moves_at_a_large_offset_examine_only_the_points_inside_twice_the_move() {
    // The allowance at 1e5 (0.1) covers ten neighbours 0.01 apart; the window is twice the
    // move (2e-5), so each point examines only itself: exactly one unit per point.
    for (offset, step, displacement) in [(1_000.0, 1.0, 1e-5), (100_000.0, 0.01, 1e-5)] {
        let old: Vec<_> = (0..20_000)
            .map(|i| p(offset + f64::from(i) * step, offset))
            .collect();
        let new: Vec<_> = old.iter().map(|q| p(q.x + displacement, q.y)).collect();
        assert_eq!(check(&old, &new, 1e-6, 20_000), Ok(Identity::Same));
        assert!(matches!(
            check(&old, &new, 1e-6, 19_999),
            Err(PointIdentityError::Exhausted(_))
        ));
    }
    let old = [p(100_000.0, 100_000.0), p(100_000.001, 100_000.0)];
    assert!(matches!(
        check(&old, &[old[1], old[0]], 1e-6, 100),
        Ok(Identity::Ambiguous { .. })
    ));
}

#[test]
fn a_move_past_the_allowance_names_the_first_point() {
    let old = [p(0.0, 0.0), p(10.0, 0.0), p(20.0, 0.0)];
    // Allowance at |p| = 10 is 1e-3 * 11.
    let new = [p(0.0, 0.0), p(10.0, 0.010_9), p(20.0, 5.0)];
    assert_eq!(
        check(&old, &new, 1e-3, 100),
        Ok(Identity::Moved { index: 2 })
    );
    let new = [p(0.0, 0.0), p(10.0, 0.011_1), p(20.0, 5.0)];
    assert_eq!(
        check(&old, &new, 1e-3, 100),
        Ok(Identity::Moved { index: 1 })
    );
}

#[test]
fn a_rival_exactly_at_four_thirds_of_the_move_is_ambiguous_and_one_beyond_is_not() {
    let old = [p(0.0, 0.0), p(4.0, 0.0)];
    // Point 0 moves 3 toward point 1's new place at 4: 3 >= 0.75 * 4.
    assert_eq!(
        check(&old, &[p(3.0, 0.0), p(4.0, 0.0)], 1.0, 100),
        Ok(Identity::Ambiguous { index: 0, rival: 1 })
    );
    // The rival 4.01 from point 0's old place is past four thirds of its move.
    assert_eq!(
        check(&old, &[p(3.0, 0.0), p(4.01, 0.0)], 1.0, 100),
        Ok(Identity::Same)
    );
}

#[test]
fn the_answer_is_the_same_under_a_translation_that_keeps_the_allowances() {
    let old: Vec<_> = (0..200)
        .map(|i| p(f64::from(i % 20) * 0.5, f64::from(i / 20) * 0.5))
        .collect();
    let new: Vec<_> = old
        .iter()
        .enumerate()
        .map(|(i, q)| {
            p(
                q.x + 1e-4 * f64::from(u8::try_from(i % 7).unwrap()),
                q.y - 1e-4 * f64::from(u8::try_from(i % 5).unwrap()),
            )
        })
        .collect();
    let base = check(&old, &new, 1e-2, 1_000_000);
    assert_eq!(base, Ok(Identity::Same));
    let shift = |v: &[Point2]| {
        v.iter()
            .map(|q| p(q.x + 37.0, q.y - 11.0))
            .collect::<Vec<_>>()
    };
    assert_eq!(check(&shift(&old), &shift(&new), 1e-2, 1_000_000), base);
}

#[test]
fn bad_input_is_refused_by_cause() {
    let a = [p(0.0, 0.0)];
    assert_eq!(
        check(&a, &[], 1.0, 10),
        Err(PointIdentityError::Lengths { old: 1, new: 0 })
    );
    assert_eq!(check(&a, &a, 0.0, 10), Err(PointIdentityError::Within(0.0)));
    assert_eq!(
        check(&a, &a, f64::INFINITY, 10),
        Err(PointIdentityError::Within(f64::INFINITY))
    );
    assert_eq!(
        check(&a, &[p(f64::NAN, 0.0)], 1.0, 10),
        Err(PointIdentityError::NotFinite {
            index: 0,
            new: true
        })
    );
    assert_eq!(
        check(&[p(0.0, f64::INFINITY)], &a, 1.0, 10),
        Err(PointIdentityError::NotFinite {
            index: 0,
            new: false
        })
    );
    assert_eq!(check(&[], &[], 1.0, 0), Ok(Identity::Same));
    for e in [
        PointIdentityError::Within(0.0),
        PointIdentityError::Lengths { old: 1, new: 2 },
    ] {
        assert!(!e.to_string().is_empty() && !e.name().is_empty());
    }
}

#[test]
fn overflows_are_judged_by_what_they_mean() {
    // A move across the whole float range overflows: past any allowance.
    let old = [p(f64::MAX, 0.0)];
    assert_eq!(
        check(&old, &[p(-f64::MAX, 0.0)], 1e-6, 100),
        Ok(Identity::Moved { index: 0 })
    );
    // An unmoved point is itself, even where its allowance overflows (the pin refuses
    // both of these).
    assert_eq!(check(&old, &old, 2.0, 100), Ok(Identity::Same));
    let old = [p(f64::MAX, f64::MAX)];
    assert_eq!(check(&old, &old, 1e-6, 100), Ok(Identity::Same));
    // Both axis windows hold the other point, whose diagonal distance overflows: it is
    // farther than any finite move, so point 0's match is unique (the pin refuses).
    let old = [p(0.0, 0.0), p(-1.3e308, -1.3e308)];
    let new = [p(6.5e307, 0.0), p(-1.3e308, -1.3e308)];
    assert_eq!(check(&old, &new, 1.0, 100), Ok(Identity::Same));
}
