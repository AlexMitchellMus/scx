// Written for solidcorex. Apache-2.0.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_num::error::ErrorKind;
use scx_nurbs::KnotVector;

use super::*;
use crate::crossing::paid;

const ZONE: f64 = 1e-5;
const NEVER: usize = usize::MAX;
/// Factors common to all weights of a net, `[1.4]` making every product round.
const FACTORS: [f64; 7] = [1.0, 1.4, 1e-81, 1.3e-81, 1e-200, 1e200, 1e-300];
/// How far along x and y a net stands from the origin.
const PLACES: [f64; 3] = [0.0, 1e6, 2e11];

type Points = Vec<[f64; 4]>;
/// Point `(i, j)` of a net of 2 by the first number.
type At = fn(usize, usize, usize) -> [f64; 4];

/// Clamped knots of `degree` over `n` points, evenly spaced.
fn knots(degree: usize, n: usize) -> KnotVector {
    let spans = n - degree;
    let mut k = vec![0.0; degree];
    k.extend((0..=spans).map(|i| i as f64));
    k.extend(vec![spans as f64; degree]);
    KnotVector::new(degree, k).unwrap()
}

/// `m` by `n` points `[x, y, z, w]`.
fn points(m: usize, n: usize, at: impl Fn(usize, usize) -> [f64; 4]) -> Points {
    (0..m)
        .flat_map(|i| (0..n).map(move |j| (i, j)))
        .map(|(i, j)| at(i, j))
        .collect()
}

/// The net with weights, all times `by`, moved to `(o, o)`; without weights where they are all 1.
fn net(
    [m, n]: [usize; 2],
    degrees: [usize; 2],
    points: &Points,
    by: f64,
    o: f64,
) -> NurbsSurface<3> {
    let weights: Vec<f64> = points.iter().map(|q| q[3] * by).collect();
    let rational = weights.iter().any(|w| *w != 1.0);
    let places = points.iter().map(|q| [q[0] + o, q[1] + o, q[2]]).collect();
    NurbsSurface::new(
        knots(degrees[0], m),
        knots(degrees[1], n),
        Net::new(m, n, places).unwrap(),
        rational.then(|| Net::new(m, n, weights).unwrap()),
    )
    .unwrap()
}

/// The turn of the net read as swept along +Z, if it is.
fn turn(net: &NurbsSurface<3>) -> Option<f64> {
    swept(net, Vec3::Z, ZONE, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .map(|s| s.turn)
}

/// The eight ways of running through one net: each direction either way, and the two exchanged.
fn ways(
    [m, n]: [usize; 2],
    [p, q]: [usize; 2],
    of: &Points,
) -> Vec<([usize; 2], [usize; 2], Points)> {
    let mut all = Vec::new();
    for (back, down) in [(false, false), (true, false), (false, true), (true, true)] {
        let at = |i: usize, j: usize| {
            let i = if back { m - 1 - i } else { i };
            let j = if down { n - 1 - j } else { j };
            of[i * n + j]
        };
        all.push(([m, n], [p, q], points(m, n, at)));
        all.push(([n, m], [q, p], points(n, m, |j, i| at(i, j))));
    }
    all
}

/// Holds the net to be read, or not, whatever runs which way, the factor of its weights and its place.
fn read(size: [usize; 2], degrees: [usize; 2], of: &Points, shown: bool, what: &str) {
    for (i, (size, degrees, of)) in ways(size, degrees, of).into_iter().enumerate() {
        for by in FACTORS {
            for o in PLACES {
                let got = turn(&net(size, degrees, &of, by, o));
                assert_eq!(
                    got.is_some(),
                    shown,
                    "{what}, way {i}, weights by {by}, at {o}"
                );
            }
        }
    }
}

/// A V of two flat legs 5 high, its ends `y` to either side of its joint. Going up, an end moves back
/// by `end` and the joint by `joint`.
fn vee(y: f64, end: f64, joint: f64) -> Points {
    points(3, 2, |i, j| {
        let up = j as f64;
        let (x, back) = if i == 1 { (0.0, joint) } else { (10.0, end) };
        [x - back * up, (i as f64 - 1.0) * y, 5.0 * up, 1.0]
    })
}

/// The joint of a V moves off its section, though each leg hardly moves square to itself: a path held
/// at the joint goes with it.
#[test]
fn a_joint_that_moves_up_the_wall_is_no_section() {
    for y in [1.0, 2.0, 3.0, 10.0] {
        let of = vee(y, 6e-5, 3e-5);
        read([3, 2], [1, 1], &of, false, &format!("ends at {y}"));
        // and where the joint stays or hardly moves
        for joint in [0.0, 1e-7] {
            read(
                [3, 2],
                [1, 1],
                &vee(y, 0.0, joint),
                true,
                &format!("{y} {joint}"),
            );
        }
    }
    // the legs' ends moved along them, the joint held: the wall is the same
    let slid = points(3, 2, |i, j| {
        let r = if i == 1 { 0.0 } else { 10.0 + (j * i) as f64 };
        [r, (i as f64 - 1.0) * r / 2.0, 5.0 * j as f64, 1.0]
    });
    read([3, 2], [1, 1], &slid, true, "slid along the legs");
}

/// A bow far past the zone is refused, whatever factor the weights share and wherever the net stands.
#[test]
fn a_bow_is_refused_at_every_scale_of_the_numbers() {
    let half = |i: usize| i as f64 / 2.0;
    let centre = points(3, 3, |i, j| {
        let x = if (i, j) == (1, 1) { 10.04 } else { 10.0 };
        [x, 10.0 * half(i), 5.0 * half(j), 1.0]
    });
    read([3, 3], [2, 2], &centre, false, "the centre moved");
    let whole = points(2, 3, |i, j| {
        let out = if j == 1 { 0.02 } else { 0.0 };
        [10.0 * i as f64, out, 2.5 * j as f64, 1.0]
    });
    read([2, 3], [1, 2], &whole, false, "a whole line moved");
    // a bow across the pull, its middle further out half way up by the one weight
    let weighed = points(3, 2, |i, j| {
        let w = if (i, j) == (1, 1) { 2.0 } else { 1.0 };
        [i as f64, if i == 1 { 1.0 } else { 0.0 }, 5.0 * j as f64, w]
    });
    read([3, 2], [2, 1], &weighed, false, "one weight doubled");
    let little = points(2, 3, |i, j| {
        let out = if j == 1 { 3.051_757_812_5e-5 } else { 0.0 };
        [out, 10.0 * i as f64, 2.5 * j as f64, 1.0]
    });
    read([2, 3], [1, 2], &little, false, "1.5e-5 half way up");
}

/// Walls are read at every scale of the numbers too, by their rows and from their side.
#[test]
fn a_wall_is_read_at_every_scale_of_the_numbers() {
    let half = |i: usize| i as f64 / 2.0;
    let wall = |w: fn(usize, usize) -> f64, lean: f64| {
        points(3, 3, |i, j| {
            [10.0 * half(i) + lean * half(j), 0.0, 5.0 * half(j), w(i, j)]
        })
    };
    read([3, 3], [2, 2], &wall(|_, _| 1.0, 0.0), true, "even");
    let product = |i: usize, j: usize| [1.0, 2.0, 1.0][i] * [1.0, 0.5, 3.0][j];
    read(
        [3, 3],
        [2, 2],
        &wall(product, 0.0),
        true,
        "weights that are a product",
    );
    let one = |i: usize, j: usize| if (i, j) == (1, 1) { 1.5 } else { 1.0 };
    read(
        [3, 3],
        [2, 2],
        &wall(one, 0.0),
        true,
        "one weight of its own",
    );
    read([3, 3], [2, 2], &wall(one, 2.0), true, "and leaning lines");
}

/// Weights too far apart to be told in floating point are not read.
#[test]
fn weights_that_lose_their_digits_are_not_read() {
    let of = |w: f64| {
        points(2, 3, |i, j| {
            [
                10.0 * i as f64,
                0.0,
                2.5 * j as f64,
                if j == 1 { w } else { 1.0 },
            ]
        })
    };
    assert!(turn(&net([2, 3], [1, 2], &of(1e-300), 1.0, 0.0)).is_some());
    assert_eq!(turn(&net([2, 3], [1, 2], &of(1e-310), 1.0, 0.0)), None);
}

/// The turn is that of the normal against the section as it runs.
#[test]
fn the_turn_follows_the_directions() {
    let wall = points(3, 2, |i, j| {
        let up = j as f64;
        [5.0 * i as f64 + 0.5 * up, 0.0, 5.0 * up, 1.0]
    });
    let got: Vec<f64> = ways([3, 2], [1, 1], &wall)
        .into_iter()
        .map(|(size, degrees, of)| turn(&net(size, degrees, &of, 1.0, 0.0)).unwrap())
        .collect();
    // turned over by the other way up and by the exchange; along the section its own way turns too
    assert_eq!(got, [-1.0, 1.0, -1.0, 1.0, 1.0, -1.0, 1.0, -1.0]);
}

/// Every read is paid for before it is made, in blocks: a grant of what it takes is enough and one unit
/// less is not, a stop is heard at whichever payment it comes, and the units grow as the net does.
#[test]
fn reads_are_paid_for_in_blocks() {
    // read by rows; from the side, in spans up the wall and along it; refused at the last point
    let kinds: [At; 3] = [
        |_, i, j| [10.0 * i as f64, 0.0, j as f64, 1.0],
        |_, i, j| [10.0 * i as f64 + 1e-4 * j as f64, 0.0, j as f64, 1.0],
        |n, i, j| {
            let out = if (i, j) == (1, n - 1) { 1.0 } else { 0.0 };
            [10.0 * i as f64, out, j as f64, 1.0]
        },
    ];
    for (kind, at) in kinds.into_iter().enumerate() {
        let mut spent = Vec::new();
        for n in [300, 1200] {
            let of = points(2, n, |i, j| at(n, i, j));
            for (size, degrees, of) in ways([2, n], [1, 1], &of) {
                let net = net(size, degrees, &of, 1.4, 0.0);
                let run = |after: usize, limit: u64| {
                    let stop = Stop::new();
                    paid::with(&stop, after, || {
                        swept(&net, Vec3::Z, ZONE, &mut Budget::new(limit), &stop)
                            .map(|s| s.is_some())
                    })
                };
                let (made, [times, units]) = run(NEVER, u64::MAX);
                assert_eq!(made.unwrap(), kind != 2, "{kind} {n}");
                assert!(run(NEVER, units).0.is_ok());
                let short = run(NEVER, units - 1).0.unwrap_err();
                assert_eq!(short.kind(), ErrorKind::Exhausted, "{short:?}");
                let times = usize::try_from(times).unwrap();
                for after in [0, 1, times / 2, times - 1] {
                    let (made, told) = run(after, u64::MAX);
                    assert!(
                        matches!(made, Err(LocalError::Stopped)),
                        "{kind} {n} {after}"
                    );
                    assert_eq!(told[0], after as u64 + 1);
                }
                // no payment stands for more than the refinement of the whole net
                assert!(times * BLOCK >= 2 * n);
                spent.push(units);
            }
        }
        let (few, many) = spent.split_at(8);
        for (few, many) in few.iter().zip(many) {
            // a reader given up early has paid for one block
            let grown = *many as f64 / *few as f64;
            assert!((3.2..4.5).contains(&grown), "{kind}: {few} {many}");
        }
    }
}
