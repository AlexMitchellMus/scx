// Written for solidcorex. Apache-2.0.
//! PF33's checks of the patch index (research 88): a patch blossomed alone is bit for bit
//! the one blossomed with the rest, and on a surface of 16384 patches the search reaches a
//! handful of them yet no point of any patch is nearer than its foot (brute force over
//! every patch).

use super::*;
use scx_num::fmath;
use scx_num::hash::Rng;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::Net;
use scx_testkit::sample::{self, Knots, Spec, Weights};

/// Random surfaces of every knot and weight kind.
fn randoms(seed: u64) -> Vec<NurbsSurface<3>> {
    let mut rng = Rng::new(seed);
    let mut out = Vec::new();
    for (pu, pv) in [(1, 1), (2, 2), (3, 3), (2, 4), (5, 1)] {
        for knots in [
            Knots::Uniform,
            Knots::Random,
            Knots::Clustered,
            Knots::Multiple,
        ] {
            for weights in [Weights::Unit, Weights::Moderate, Weights::NearZero] {
                let spec = |degree| Spec {
                    degree,
                    count: degree + 4,
                    knots,
                };
                let d = sample::surface::<3>(&mut rng, (spec(pu), spec(pv)), weights);
                let u = KnotVector::new(d.degrees.0, d.knots_u.clone());
                let v = KnotVector::new(d.degrees.1, d.knots_v.clone());
                let (Ok(u), Ok(v)) = (u, v) else { continue };
                let (rows, cols) = (u.point_count(), v.point_count());
                let w = d.weights.clone().map(|w| Net::new(rows, cols, w).unwrap());
                let points = Net::new(rows, cols, d.points.clone()).unwrap();
                if let Ok(n) = NurbsSurface::new(u, v, points, w) {
                    out.push(n);
                }
            }
        }
    }
    assert!(out.len() > 40, "{}", out.len());
    out
}

/// A bicubic of `m` x `m` uniform spans over the unit square, with low bumps; rational
/// with weights between 1 and 2 when `rational`.
fn many_spans(m: usize, rational: bool) -> NurbsSurface<3> {
    let mut knots = vec![0.0; 4];
    knots.extend((1..m).map(|i| i as f64));
    knots.extend([m as f64; 4]);
    let k = m + 3;
    let mut points = Vec::with_capacity(k * k);
    let mut weights = Vec::with_capacity(k * k);
    for i in 0..k {
        for j in 0..k {
            let (x, y) = (i as f64 / (k - 1) as f64, j as f64 / (k - 1) as f64);
            points.push([x, y, 0.05 * fmath::sin(7.0 * x) * fmath::cos(5.0 * y)]);
            weights.push(1.0 + 0.5 * (1.0 + fmath::sin(3.0 * x + 2.0 * y)));
        }
    }
    let u = KnotVector::new(3, knots.clone()).unwrap();
    let v = KnotVector::new(3, knots).unwrap();
    let w = rational.then(|| Net::new(k, k, weights).unwrap());
    NurbsSurface::new(u, v, Net::new(k, k, points).unwrap(), w).unwrap()
}

fn bits(net: &[Hb]) -> Vec<u64> {
    net.iter()
        .flat_map(|(h, e)| h.iter().chain(e).map(|x| x.to_bits()).collect::<Vec<_>>())
        .collect()
}

#[test]
fn a_patch_blossomed_alone_is_the_one_blossomed_with_the_rest() {
    let mut surfaces = randoms(0x33);
    surfaces.push(many_spans(9, true));
    for n in &surfaces {
        let all = patches(n);
        let tree = n.patch_tree();
        assert_eq!(tree.patches().len(), all.len(), "{n:?}");
        for (patch, &[su, sv]) in all.iter().zip(tree.patches()) {
            let alone = patch_at(n, su, sv).unwrap();
            assert_eq!((alone.lo, alone.hi), (patch.lo, patch.hi));
            assert_eq!(alone.degrees, patch.degrees);
            assert_eq!(bits(&alone.net), bits(&patch.net));
        }
    }
}

/// Whether some point of some patch of `n` is nearer `p` than `d`: each patch's pieces
/// are split until their bounds pass `d` or a corner is within it.
fn any_nearer(n: &NurbsSurface<3>, p: Point3, d: f64) -> bool {
    let mut work: Vec<Piece> = patches(n)
        .iter()
        .map(|patch| Piece::of_patch(patch, p).unwrap())
        .collect();
    let mut steps = 0;
    while let Some(piece) = work.pop() {
        steps += 1;
        assert!(steps < 4_000_000, "the brute force does not end");
        if piece.lb_sq >= d * d {
            continue;
        }
        if piece.corners().iter().any(|(sq, _)| *sq < d * d) {
            return true;
        }
        work.extend(piece.split().unwrap());
    }
    false
}

#[test]
fn a_query_on_16384_patches_reaches_a_handful_and_no_patch_is_nearer() {
    for rational in [false, true] {
        let n = many_spans(128, rational);
        assert_eq!(n.patch_tree().patches().len(), 16384);
        let mut rng = Rng::new(0x16384);
        for _ in 0..4 {
            let mut r = |lo: f64, hi: f64| lo + (hi - lo) * rng.next_f64();
            let p = Point3::new(r(-0.2, 1.2), r(-0.2, 1.2), r(-0.3, 0.3));
            let mut budget = Budget::unlimited();
            let (uv, _) = nearest(&n, p, None, &mut budget, &Stop::new()).unwrap();
            let [x, y, z] = n.point(uv.to_array(), ABOVE).unwrap();
            let d = (Point3::new(x, y, z) - p).length();
            // A few hundred units: a handful of patches, not 16384.
            assert!(budget.used() < 2000, "{rational} {p:?}: {}", budget.used());
            // Certified to the gap: nothing nearer by more than 1e-12 of the size.
            assert!(!any_nearer(&n, p, d - 1e-11), "{rational} {p:?} {d}");
        }
    }
}

/// A bicubic of `m` x `m` uniform spans, half a millimetre across and gently curved, its
/// corner at `origin`.
fn far_patch(m: usize, origin: Point3) -> NurbsSurface<3> {
    let mut knots = vec![0.0; 4];
    knots.extend((1..m).map(|i| i as f64));
    knots.extend([m as f64; 4]);
    let k = m + 3;
    let mut points = Vec::with_capacity(k * k);
    for i in 0..k {
        for j in 0..k {
            let (x, y) = (
                0.5 * i as f64 / (k - 1) as f64,
                0.5 * j as f64 / (k - 1) as f64,
            );
            let z = 0.05 * fmath::sin(5.0 * x + 0.3) * fmath::cos(4.0 * y - 0.2);
            points.push([origin.x + x, origin.y + y, origin.z + z]);
        }
    }
    let u = KnotVector::new(3, knots.clone()).unwrap();
    let v = KnotVector::new(3, knots).unwrap();
    NurbsSurface::new(u, v, Net::new(k, k, points).unwrap(), None).unwrap()
}

/// Row PF1836: a query 1.5e-5 mm off a small bicubic net 356 mm from the origin. The gap
/// relative to the size (about 1e-12) is below the rounding the blossomed and shifted net
/// carries into every bound, so a search held to it kept every piece around the foot open
/// down to the ulp, millions of them. Closing a piece at its rounding ([`Piece::rounding`])
/// ends it in a few hundred units, and nothing of the surface is nearer than the foot less
/// the gap the search reports.
#[test]
fn a_query_just_off_a_net_far_from_the_origin_closes_its_pieces_at_their_rounding() {
    let origin = Point3::new(9.7, 16.4, 356.0);
    for m in [1, 4] {
        let n = far_patch(m, origin);
        for (s, t) in [(0.31, 0.62), (0.5, 0.5), (0.77, 0.18)] {
            let uv = [s * m as f64, t * m as f64];
            let j = n.jet::<1>(uv, ABOVE).unwrap();
            let at = |i, k| j.get(i, k).map(|a| Vec3::new(a[0], a[1], a[2])).unwrap();
            let c = at(1, 0).cross(at(0, 1));
            let k = 1.5e-5 / c.length();
            let s0 = at(0, 0);
            let p = Point3::new(s0.x + k * c.x, s0.y + k * c.y, s0.z + k * c.z);
            let mut budget = Budget::new(1 << 20);
            let found = nearest(&n, p, None, &mut budget, &Stop::new());
            let (found, gap) = found.unwrap_or_else(|e| panic!("{m} {uv:?}: {e:?}"));
            assert!(gap < 1e-10, "{m} {uv:?}: {gap}");
            let [x, y, z] = n.point(found.to_array(), ABOVE).unwrap();
            let d = (Point3::new(x, y, z) - p).length();
            assert!((d - 1.5e-5).abs() < 1e-9, "{m} {uv:?}: {d}");
            assert!(budget.used() < 20_000, "{m} {uv:?}: {}", budget.used());
            assert!(!any_nearer(&n, p, d - gap), "{m} {uv:?} {d}");
        }
    }
}
