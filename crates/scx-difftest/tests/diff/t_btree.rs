// Written for solidcorex. Apache-2.0.
//! `scx-algo`: `box_tree.rs`, against the brute force (80 QK13: no pin).
//!
//! `BoxTree::overlapping`, `self_pairs` and `pairs` must give the brute-force answer on every
//! input: every item (or pair) whose boxes are not disjoint within `tol`, each pair tested in
//! scx's documented orientation. This was checked against the pin's `SpatialIndex`
//! (`boxes_in_box`) too, which agrees except where it returns every item for a negative or
//! non-finite `tol` (its index finds candidates, and returns all of them when it cannot
//! cull) and where it tests the query box against the item's where scx tests the item's
//! against the query (a rounding apart when a gap is within an ulp of `tol`). Those were the
//! only inputs the old check held to the brute force; the brute force is now held on all of
//! them, so the comparison with the pin adds nothing the truth does not already say.
//!
//! The sets: random boxes, boxes on an integer grid (ties and touching faces), boxes on a
//! grid of tenths (gaps within an ulp of a decimal `tol`), signed zeros, one box repeated,
//! points, and boxes near the largest finite `f64`; each at sizes 0 to 130.

use crate::harness::{Args, Gen, SplitMix64, seed_of};
use scx_algo::box_tree::BoxTree;
use scx_num::extent3d::Extent3d as XE;
use scx_num::vector3d::Point3 as XP;

/// A box as `[x_min, y_min, z_min, x_max, y_max, z_max]`, `min <= max` and finite.
type B6 = [f64; 6];

/// The ways a box is drawn.
const KINDS: usize = 7;

/// One box of kind `kind`, among `n` (the region grows with `n`, so the density stays put).
fn draw(rng: &mut SplitMix64, kind: usize, n: usize) -> B6 {
    let side = 1.5 * scx_num::fmath::cbrt(n.max(1) as f64);
    let corner = |lo: [f64; 3], w: [f64; 3]| {
        [
            lo[0],
            lo[1],
            lo[2],
            lo[0] + w[0],
            lo[1] + w[1],
            lo[2] + w[2],
        ]
    };
    let mut c3 = |f: &mut dyn FnMut(&mut SplitMix64) -> f64| [f(rng), f(rng), f(rng)];
    match kind {
        // Random.
        0 => {
            let lo = c3(&mut |r| r.uniform(0.0, side));
            let w = c3(&mut |r| r.uniform(0.0, 1.0));
            corner(lo, w)
        }
        // An integer grid: equal keys and faces that touch.
        1 => {
            let m = side.ceil() as usize + 1;
            let lo = c3(&mut |r| r.below(m) as f64);
            let w = c3(&mut |r| r.below(3) as f64);
            corner(lo, w)
        }
        // A grid of tenths: gaps within an ulp of 0.1, 0.3 and their sums.
        2 => {
            let m = (10.0 * side) as usize + 1;
            let lo = c3(&mut |r| r.below(m) as f64 * 0.1);
            let w = c3(&mut |r| r.below(4) as f64 * 0.1);
            corner(lo, w)
        }
        // Signed zeros as bounds.
        3 => {
            const V: [f64; 4] = [-1.0, -0.0, 0.0, 1.0];
            let mut b = [0.0; 6];
            for a in 0..3 {
                let (p, q) = (V[rng.below(4)], V[rng.below(4)]);
                let (p, q) = if q < p { (q, p) } else { (p, q) };
                b[a] = p;
                b[a + 3] = q;
            }
            b
        }
        // One box.
        4 => [0.25, -0.5, 1.0, 1.25, 0.5, 1.0],
        // Points.
        5 => {
            let p = c3(&mut |r| r.below(4) as f64 * 0.5);
            corner(p, [0.0; 3])
        }
        // Near the largest finite value, where `max + tol` rounds.
        _ => {
            let big = f64::MAX / 2.0;
            let lo = c3(&mut |r| big * (0.5 + r.below(3) as f64 * 0.5));
            let w = c3(&mut |r| big * r.below(2) as f64 * 0.25);
            corner(lo, w)
        }
    }
}

/// A set of boxes.
#[derive(Clone, Debug)]
pub struct Set(Vec<B6>);

impl Gen for Set {
    fn pool(rng: &mut SplitMix64) -> Vec<Self> {
        let mut v = Vec::new();
        for kind in 0..KINDS {
            for n in [0, 1, 2, 5, 9, 17, 40, 130] {
                v.push(Set((0..n).map(|_| draw(rng, kind, n)).collect()));
            }
        }
        // A mix of every kind.
        v.push(Set((0..64).map(|i| draw(rng, i % KINDS, 64)).collect()));
        v
    }
}

/// A query box.
#[derive(Clone, Debug)]
pub struct Query(B6);

impl Gen for Query {
    fn pool(rng: &mut SplitMix64) -> Vec<Self> {
        let mut v = vec![Query([-1e300, -1e300, -1e300, 1e300, 1e300, 1e300])];
        for kind in 0..KINDS {
            for n in [1, 17, 130] {
                for _ in 0..2 {
                    v.push(Query(draw(rng, kind, n)));
                }
            }
        }
        v
    }
}

/// A tolerance.
#[derive(Clone, Copy, Debug)]
pub struct T(f64);

impl Gen for T {
    fn pool(_: &mut SplitMix64) -> Vec<Self> {
        [
            0.0,
            -0.0,
            1e-300,
            0.1,
            0.3,
            0.5,
            1.0,
            1e300,
            -0.1,
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
        ]
        .map(T)
        .to_vec()
    }
}

fn xbox(b: &B6) -> XE {
    XE::from_corners(XP::new(b[0], b[1], b[2]), XP::new(b[3], b[4], b[5]))
        // The sets hold finite boxes with min <= max.
        .unwrap()
}

fn xboxes(s: &Set) -> Vec<XE> {
    s.0.iter().map(xbox).collect()
}

/// The brute force: the items whose box is not disjoint from `q` within `tol`.
fn true_overlapping(s: &Set, q: &B6, tol: f64) -> Vec<usize> {
    let q = xbox(q);
    let b = xboxes(s);
    (0..b.len())
        .filter(|&i| !b[i].are_disjoint(&q, tol))
        .collect()
}

/// The brute force: the pairs `(i, j)` whose boxes are not disjoint within `tol`, `a`'s box
/// tested against `b`'s.
fn true_pairs(a: &[XE], b: &[XE], tol: f64, later_only: bool) -> Vec<(usize, usize)> {
    let mut out = Vec::new();
    for (i, p) in a.iter().enumerate() {
        for (j, q) in b.iter().enumerate() {
            if (!later_only || j > i) && !p.are_disjoint(q, tol) {
                out.push((i, j));
            }
        }
    }
    out
}

/// Runs `scx` twice on every input of the pool `name` draws, and holds each answer to
/// `truth`: the answer must be deterministic and the brute force's.
fn holds<A: Args, R: PartialEq + std::fmt::Debug>(
    name: &str,
    scx: impl Fn(&A) -> R,
    truth: impl Fn(&A) -> R,
) {
    let cases = A::cases(&mut SplitMix64(seed_of(name)));
    let mut bad = Vec::new();
    for c in &cases {
        let (got, again, want) = (scx(c), scx(c), truth(c));
        if got != again {
            bad.push(format!("{c:?}\n    run 1 {got:?}\n    run 2 {again:?}"));
        } else if got != want {
            bad.push(format!(
                "{c:?}\n    scx {got:?}\n    the brute force gives {want:?}"
            ));
        }
    }
    println!(
        "difftest {name}: {} inputs, {} not the brute force's",
        cases.len(),
        bad.len()
    );
    assert!(bad.is_empty(), "{name}: {:#?}", &bad[..bad.len().min(10)]);
}

#[test]
fn overlapping() {
    holds::<(Set, Query, T), _>(
        "t_btree::overlapping",
        |(s, q, t)| BoxTree::new(&xboxes(s)).overlapping(&xbox(&q.0), t.0),
        |(s, q, t)| true_overlapping(s, &q.0, t.0),
    );
}

#[test]
fn self_pairs() {
    holds::<(Set, T), _>(
        "t_btree::self_pairs",
        |(s, t)| BoxTree::new(&xboxes(s)).self_pairs(t.0),
        |(s, t)| {
            let b = xboxes(s);
            true_pairs(&b, &b, t.0, true)
        },
    );
}

#[test]
fn pairs() {
    holds::<(Set, Set, T), _>(
        "t_btree::pairs",
        |(a, b, t)| BoxTree::new(&xboxes(a)).pairs(&BoxTree::new(&xboxes(b)), t.0),
        |(a, b, t)| true_pairs(&xboxes(a), &xboxes(b), t.0, false),
    );
}
