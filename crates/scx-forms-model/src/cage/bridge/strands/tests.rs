// Written for solidcorex. Apache-2.0.

use super::*;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

#[test]
fn segments_are_nearest_inside_or_at_an_end() {
    let along = [p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0)];
    for (other, wanted) in [
        // Square over it, over it beyond its end, beside it, and through it.
        ([p(1.0, -1.0, 2.0), p(1.0, 1.0, 2.0)], 2.0),
        ([p(7.0, -1.0, 4.0), p(7.0, 1.0, 4.0)], 5.0),
        ([p(1.0, 3.0, 0.0), p(2.0, 3.0, 0.0)], 3.0),
        ([p(1.0, -1.0, 0.0), p(1.0, 1.0, 0.0)], 0.0),
        // In one line, apart and over each other.
        ([p(6.0, 0.0, 0.0), p(9.0, 0.0, 0.0)], 2.0),
        ([p(3.0, 0.0, 0.0), p(9.0, 0.0, 0.0)], 0.0),
    ] {
        let [c, d] = other;
        for other in [[c, d], [d, c]] {
            assert!((between(along, other) - wanted).abs() < 1e-15, "{other:?}");
            assert!((between(other, along) - wanted).abs() < 1e-15, "{other:?}");
        }
    }
}

/// Strands side by side: none meet, and the work grows with their number and not its square.
#[test]
fn strands_side_by_side_are_searched_in_step_with_their_number() {
    let row = |n: usize| {
        let strands: Vec<Vec<Corner>> = (0..n)
            .map(|i| {
                (0..4)
                    .map(|k| (4 * i + k, p(i as f64, 0.0, k as f64)))
                    .collect()
            })
            .collect();
        let mut work = 0;
        let found = meet_anywhere(&strands, 0, |size| {
            work += size;
            Ok::<(), CageError>(())
        });
        assert!(!found.unwrap());
        work
    };
    let (short, long) = (row(64), row(256));
    assert!(long < 5 * short, "{short} and {long}");
}
