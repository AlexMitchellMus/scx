// Written for solidcorex. Apache-2.0.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_num::error::ErrorKind;
use scx_nurbs::{Approach, KnotVector};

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

/// At most how far the wall of `net` seen along +Z is from the section `of`, over 17 x 17 of its points, each
/// span of the section taken in 16 straight pieces. Both are first moved so that the net's first point is
/// the origin, a difference of stored numbers, so that a far place costs the measure no digits.
fn miss(net: &NurbsSurface<3>, of: &NurbsCurve<3>) -> f64 {
    let o = *net.points().get(0, 0).unwrap();
    let less = |q: &[f64; 3]| [q[0] - o[0], q[1] - o[1], q[2] - o[2]];
    let (m, n) = (net.points().nrows(), net.points().ncols());
    let near = points(m, n, |i, j| {
        let [x, y, z] = less(net.points().get(i, j).unwrap());
        [
            x,
            y,
            z,
            net.weights().map_or(1.0, |w| *w.get(i, j).unwrap()),
        ]
    });
    let near = NurbsSurface::new(
        net.knot_vector(ParamAxis::U).clone(),
        net.knot_vector(ParamAxis::V).clone(),
        Net::new(m, n, near.iter().map(|q| [q[0], q[1], q[2]]).collect()).unwrap(),
        net.weights()
            .map(|_| Net::new(m, n, near.iter().map(|q| q[3]).collect()).unwrap()),
    )
    .unwrap();
    let of = NurbsCurve::new(
        of.knot_vector().clone(),
        of.points().iter().map(less).collect(),
        of.weights().map(<[f64]>::to_vec),
    )
    .unwrap();
    let ks: Vec<f64> = of.knot_vector().breakpoints().map(|(k, _)| k).collect();
    let mut line = vec![of.point(ks[0], Approach::Above).unwrap()];
    for k in ks.windows(2) {
        for i in 1..=16 {
            let u = k[0] + (k[1] - k[0]) * f64::from(i) / 16.0;
            line.push(of.point(u, Approach::Below).unwrap());
        }
    }
    let ends = [ParamAxis::U, ParamAxis::V].map(|a| near.knot_vector(a).ends());
    let mut most = 0.0_f64;
    for i in 0..=16 {
        for j in 0..=16 {
            let [u, v] = [(ends[0], i), (ends[1], j)]
                .map(|((lo, hi), i)| lo + (hi - lo) * f64::from(i) / 16.0);
            let q = near.point([u, v], [Approach::Below; 2]).unwrap();
            let off = line
                .windows(2)
                .map(|w| {
                    let [dx, dy] = [w[1][0] - w[0][0], w[1][1] - w[0][1]];
                    let [x, y] = [q[0] - w[0][0], q[1] - w[0][1]];
                    let l = dx * dx + dy * dy;
                    let t = if l > 0.0 { (x * dx + y * dy) / l } else { 0.0 };
                    let t = t.clamp(0.0, 1.0);
                    fmath::hypot(x - t * dx, y - t * dy)
                })
                .fold(f64::INFINITY, f64::min);
            most = most.max(off);
        }
    }
    most
}

/// How far off its section the net is, [`miss`], where it is read.
fn read_off_by(net: &NurbsSurface<3>) -> Option<f64> {
    swept(net, Vec3::Z, ZONE, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .map(|s| miss(net, &s.section))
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

/// A flat wall whose top reaches past the foot, its direction (3, 4), `lean` further along at the top. The
/// section goes on past the foot, by a new point that is rounded where the wall stands: a step of the
/// coordinates is 3.1e-5 at 2e11 and 1.5e-5 at 1e11. What is returned holds the wall to the zone or the wall
/// is not read. Every point of the net is exact at each place.
#[test]
fn a_section_that_goes_on_is_held_as_stored() {
    let wall = |lean: f64| {
        points(2, 2, |i, j| {
            let h = i as f64 + lean * j as f64;
            [3.0 * h, 4.0 * h, 5.0 * j as f64, 1.0]
        })
    };
    // whether read at 0, 1e5, 1e11 and 2e11; at 2e11 the first would be 1.8e-5 off
    let far = [0.0, 1e5, 1e11, 2e11];
    for (lean, shown) in [
        (3.0 / 256.0, [true, true, true, false]),
        (1.0 / 8.0, [true; 4]),
    ] {
        for (i, (size, degrees, of)) in ways([2, 2], [1, 1], &wall(lean)).into_iter().enumerate() {
            for (o, shown) in far.into_iter().zip(shown) {
                let off = read_off_by(&net(size, degrees, &of, 1.0, o));
                assert!(off.is_none_or(|x| x <= ZONE), "{lean} {i} {o}: {off:?}");
                assert_eq!(off.is_some(), shown, "{lean} {i} {o}");
            }
        }
    }
}

/// Wherever a wall that leans is read, its section holds it to the zone: over directions, leans and
/// places, of one degree and of two with weights of their own along it. Near the origin all are read.
#[test]
fn a_leaning_wall_is_read_to_the_zone_or_not_at_all() {
    let (mut read, mut not) = (0, 0);
    for (x, y) in [
        (3.0, 4.0),
        (4.0, -3.0),
        (1.0, 0.0),
        (5.0, 0.25),
        (-2.0, 7.0),
    ] {
        for lean in [3.0 / 256.0, 0.125, 0.75, -0.375] {
            for degree in [1, 2] {
                let of = points(degree + 1, 2, |i, j| {
                    let h = 2.0 * i as f64 + lean * j as f64;
                    let w = if (degree, i) == (2, 1) { 1.5 } else { 1.0 };
                    [x * h, y * h, 5.0 * j as f64, w]
                });
                for (size, degrees, of) in ways([degree + 1, 2], [degree, 1], &of) {
                    for o in [0.0, 1e3, 1e6, 1e9, 2.5e10, 1e11, 2e11] {
                        let off = read_off_by(&net(size, degrees, &of, 1.0, o));
                        let said = format!("({x}, {y}) {lean} {degree} at {o}: {off:?}");
                        assert!(off.is_none_or(|x| x <= ZONE), "{said}");
                        assert!(off.is_some() || o > 1e9, "{said}");
                        if off.is_some() {
                            read += 1;
                        } else {
                            not += 1;
                        }
                    }
                }
            }
        }
    }
    assert!(read > 0 && not > 0);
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
