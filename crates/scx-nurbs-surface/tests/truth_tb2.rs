// Written for solidcorex. Apache-2.0.
//! Truth tests for the NURBS surface behaviours the pin's `nurbs_srf.rs`, `srf_adv` and
//! `srf_tool` tests hold (TP-surface-b, B2), judged on closed forms and invariants:
//!
//! - the control hull of the piece over a rectangle holds the surface over it and shrinks with
//!   it (the convex hull property, through [`NurbsSurface::restrict`]);
//! - the pieces over the knot cells are Bezier pieces that tile the surface;
//! - surfaces with different knots are made compatible on exactly the union of their knots,
//!   and each is its source;
//! - a plane's net evaluated outside its domain is the plane.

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

use scx_num::extent2d::Extent2d;
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{CompatibleSurfaces, Net, NurbsSurface, ParamAxis};

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

fn kv(p: usize, knots: &[f64]) -> KnotVector {
    KnotVector::new(p, knots.to_vec()).unwrap()
}

/// A bicubic-by-quadratic surface with an interior knot each way and a bumpy net.
fn bicubic() -> NurbsSurface<3> {
    let pts: Vec<[f64; 3]> = (0..5)
        .flat_map(|i| (0..4).map(move |j| [i as f64, j as f64, ((i * j) % 3) as f64 * 0.5]))
        .collect();
    NurbsSurface::new(
        kv(3, &[0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0]),
        kv(2, &[0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]),
        Net::new(5, 4, pts).unwrap(),
        None,
    )
    .unwrap()
}

/// A rational biquadratic Bezier patch (a bulging sheet): weight `centre` on the middle point,
/// 1 elsewhere.
fn bulge(centre: f64) -> NurbsSurface<3> {
    let mut pts = Vec::new();
    let mut ws = Vec::new();
    for i in 0..3 {
        for j in 0..3 {
            let mid = (i, j) == (1, 1);
            pts.push([i as f64, j as f64 * 1.5, if mid { 2.0 } else { 0.0 }]);
            ws.push(if mid { centre } else { 1.0 });
        }
    }
    let k = kv(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]);
    NurbsSurface::new(
        k.clone(),
        k,
        Net::new(3, 3, pts).unwrap(),
        Some(Net::new(3, 3, ws).unwrap()),
    )
    .unwrap()
}

type Box3 = ([f64; 3], [f64; 3]);

/// The box of the Euclidean control points.
fn hull(s: &NurbsSurface<3>) -> Box3 {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for p in s.points().points() {
        for k in 0..3 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    (lo, hi)
}

fn holds(b: &Box3, p: &[f64; 3], slack: f64) -> bool {
    (0..3).all(|k| b.0[k] - slack <= p[k] && p[k] <= b.1[k] + slack)
}

fn diagonal(b: &Box3) -> f64 {
    (0..3)
        .map(|k| (b.1[k] - b.0[k]).powi(2))
        .sum::<f64>()
        .sqrt()
}

fn piece(s: &NurbsSurface<3>, u: (f64, f64), v: (f64, f64)) -> NurbsSurface<3> {
    s.restrict(&Extent2d::from_bounds(u.0, v.0, u.1, v.1).unwrap())
        .unwrap()
}

/// The control hull of the piece over a rectangle holds the surface there, lies in the whole
/// net's hull, and halving the rectangle about a point shrinks it to the point.
#[test]
fn a_pieces_hull_holds_its_rectangle_and_shrinks_with_it() {
    for s in [bicubic(), bulge(3.0)] {
        let whole = hull(&s);
        for (u, v) in [
            ((0.1, 0.3), (0.1, 0.4)),
            ((0.3, 0.7), (0.2, 0.9)),
            ((0.4, 0.5), (0.5, 0.75)),
            ((0.0, 0.2), (0.6, 1.0)),
            ((0.9, 1.0), (0.0, 0.05)),
        ] {
            let bx = hull(&piece(&s, u, v));
            for a in 0..=12 {
                for b in 0..=12 {
                    let uv = [
                        u.0 + (u.1 - u.0) * f64::from(a) / 12.0,
                        v.0 + (v.1 - v.0) * f64::from(b) / 12.0,
                    ];
                    let p = s.point(uv, ABOVE).unwrap();
                    assert!(holds(&bx, &p, 1e-13), "u={u:?} v={v:?} p={p:?}");
                }
            }
            // The piece's hull is inside the whole net's.
            assert!(holds(&whole, &bx.0, 1e-12) && holds(&whole, &bx.1, 1e-12));
        }
        let (cu, cv) = (0.45, 0.55);
        let centre = s.point([cu, cv], ABOVE).unwrap();
        let (mut half, mut last) = (0.25_f64, f64::INFINITY);
        for _ in 0..20 {
            let bx = hull(&piece(&s, (cu - half, cu + half), (cv - half, cv + half)));
            assert!(holds(&bx, &centre, 1e-13), "half={half}");
            let size = diagonal(&bx);
            assert!(size < 0.75 * last, "half={half}: {size} after {last}");
            last = size;
            half *= 0.5;
        }
        assert!(last < 1e-4, "{last}");
    }
}

/// The pieces over the cells between distinct knots are Bezier pieces (no interior knot, one
/// row and column of points more than the degree) that are the surface on their own cells.
#[test]
fn the_pieces_over_the_knot_cells_are_bezier_and_tile_the_surface() {
    for s in [bicubic(), bulge(3.0)] {
        let cuts = |axis| {
            let mut c: Vec<f64> = s.knots(axis).to_vec();
            c.dedup();
            c
        };
        let (us, vs) = (cuts(ParamAxis::U), cuts(ParamAxis::V));
        let (p, q) = (s.degree(ParamAxis::U), s.degree(ParamAxis::V));
        assert_eq!(us.len() - 1, if p == 3 { 2 } else { 1 });
        for u in us.windows(2) {
            for v in vs.windows(2) {
                let b = piece(&s, (u[0], u[1]), (v[0], v[1]));
                assert_eq!(b.points().rows().len(), p + 1, "{u:?} {v:?}");
                assert_eq!(b.points().rows().next().unwrap().len(), q + 1);
                for a in 0..=8 {
                    for c in 0..=8 {
                        let uv = [
                            u[0] + (u[1] - u[0]) * f64::from(a) / 8.0,
                            v[0] + (v[1] - v[0]) * f64::from(c) / 8.0,
                        ];
                        let (got, want) =
                            (b.point(uv, ABOVE).unwrap(), s.point(uv, ABOVE).unwrap());
                        assert!((0..3).all(|k| (got[k] - want[k]).abs() < 1e-12), "{uv:?}");
                    }
                }
            }
        }
    }
}

/// A sheet `S(u, v) = (u, v, 0)` of degree 2 in `u` on `knots`, with `columns` v-points.
fn sheet(knots: &[f64], z: f64) -> NurbsSurface<3> {
    let n = knots.len() - 3;
    let k = kv(2, knots);
    // Greville points of the u knots: the sheet is x = u exactly.
    let xs: Vec<f64> = (0..n)
        .map(|i| (knots[i + 1] + knots[i + 2]) / 2.0)
        .collect();
    let pts: Vec<[f64; 3]> = xs
        .iter()
        .flat_map(|&x| [[x, 0.0, z * x], [x, 1.0, z * x]])
        .collect();
    NurbsSurface::new(
        k,
        kv(1, &[0.0, 0.0, 1.0, 1.0]),
        Net::new(n, 2, pts).unwrap(),
        None,
    )
    .unwrap()
}

/// Two surfaces with different knots in `u` are made compatible on the union of the knots at the
/// larger multiplicity, nothing moved, and each is its source; a surface on another domain is
/// relabelled onto the first one's.
#[test]
fn surfaces_are_made_compatible_on_the_union_of_their_knots() {
    let r = sheet(&[0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0], 1.0);
    let s = sheet(&[0.0, 0.0, 0.0, 0.25, 0.5, 0.5, 1.0, 1.0, 1.0], 2.0);
    let c = CompatibleSurfaces::from_surfaces(ParamAxis::U, &[r.clone(), s.clone()]).unwrap();
    assert_eq!(
        c.knot_vector().knots(),
        &[0.0, 0.0, 0.0, 0.25, 0.5, 0.5, 1.0, 1.0, 1.0]
    );
    for (got, src) in c.surfaces().iter().zip([&r, &s]) {
        for a in 0..=10 {
            for b in 0..=4 {
                let uv = [f64::from(a) / 10.0, f64::from(b) / 4.0];
                let (g, w) = (got.point(uv, ABOVE).unwrap(), src.point(uv, ABOVE).unwrap());
                assert!((0..3).all(|k| (g[k] - w[k]).abs() < 1e-12), "{uv:?}");
            }
        }
    }
    // The same sheet over [0, 2] is relabelled onto [0, 1]: its point at u is the source's at 2u.
    let wide = sheet(&[0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0], 1.0);
    let c = CompatibleSurfaces::from_surfaces(ParamAxis::U, &[r, wide.clone()]).unwrap();
    for a in 0..=10 {
        let u = f64::from(a) / 10.0;
        let (g, w) = (
            c.surfaces()[1].point([u, 0.5], ABOVE).unwrap(),
            wide.point([2.0 * u, 0.5], ABOVE).unwrap(),
        );
        assert!((0..3).all(|k| (g[k] - w[k]).abs() < 1e-12), "{u}");
    }
}

/// A degree-2 plane net `(i, j, 0)` evaluated outside its domain continues the end pieces, which
/// are the plane: `(1.5, -0.25)` of a surface whose point at `(u, v)` is `(2u, 2v, 0)` is
/// `(3, -0.5, 0)`.
#[test]
fn a_plane_evaluated_outside_its_domain_is_the_plane() {
    let pts: Vec<[f64; 3]> = (0..3)
        .flat_map(|i| (0..3).map(move |j| [i as f64, j as f64, 0.0]))
        .collect();
    let k = kv(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]);
    let s = NurbsSurface::new(k.clone(), k, Net::new(3, 3, pts).unwrap(), None).unwrap();
    for (uv, want) in [
        ([1.5, -0.25], [3.0, -0.5, 0.0]),
        ([-0.5, 1.25], [-1.0, 2.5, 0.0]),
        ([0.5, 0.5], [1.0, 1.0, 0.0]),
    ] {
        let got = s.point(uv, ABOVE).unwrap();
        assert!(
            (0..3).all(|k| (got[k] - want[k]).abs() < 1e-9),
            "{uv:?}: {got:?}"
        );
    }
}
