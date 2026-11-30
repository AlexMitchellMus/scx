// Written for solidcorex. Apache-2.0.
//! Truth tests for NURBS surface evaluation and editing on closed forms (research 83, TV14;
//! 02 §8.5): a bilinear saddle `S(u, v) = (u, v, u v)` and its partials, a plane, and a surface
//! cut into sub-patches that are the surface on each piece's own domain. No number is read from
//! the pin or from an earlier run of scx.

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
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

fn kv(p: usize, knots: &[f64]) -> KnotVector {
    KnotVector::new(p, knots.to_vec()).unwrap()
}

/// `S(u, v) = (u, v, u v)` on the unit square: net rows run along `u`.
fn saddle() -> NurbsSurface<3> {
    let net = Net::new(
        2,
        2,
        vec![
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 1.0],
        ],
    )
    .unwrap();
    let k = kv(1, &[0.0, 0.0, 1.0, 1.0]);
    NurbsSurface::new(k.clone(), k, net, None).unwrap()
}

fn near(a: [f64; 3], b: [f64; 3]) -> bool {
    (0..3).all(|k| (a[k] - b[k]).abs() < 1e-14)
}

/// The saddle's point and every partial are `(u, v, uv)`, `(1, 0, v)`, `(0, 1, u)`, `(0, 0, 1)`
/// and zero for the pure second partials, at two parameters.
#[test]
fn a_bilinear_saddle_has_its_closed_form_point_and_partials() {
    let s = saddle();
    for (u, v) in [(0.25, 0.5), (0.5, 0.5), (0.9, 0.1)] {
        let jet = s.jet::<2>([u, v], ABOVE).unwrap();
        assert!(near(jet.get(0, 0).unwrap(), [u, v, u * v]), "{u} {v}");
        assert!(near(s.point([u, v], ABOVE).unwrap(), [u, v, u * v]));
        assert!(near(jet.get(1, 0).unwrap(), [1.0, 0.0, v]));
        assert!(near(jet.get(0, 1).unwrap(), [0.0, 1.0, u]));
        assert!(near(jet.get(1, 1).unwrap(), [0.0, 0.0, 1.0]));
        assert!(near(jet.get(2, 0).unwrap(), [0.0; 3]));
        assert!(near(jet.get(0, 2).unwrap(), [0.0; 3]));
    }
}

/// A plane `(2u, 3v, 0)` on `[0, 2] x [0, 1]` evaluates to its closed form, and a parameter
/// outside the domain continues the same plane.
#[test]
fn a_plane_evaluates_to_its_closed_form_inside_and_past_its_domain() {
    let net = Net::new(
        2,
        2,
        vec![
            [0.0, 0.0, 0.0],
            [0.0, 3.0, 0.0],
            [4.0, 0.0, 0.0],
            [4.0, 3.0, 0.0],
        ],
    )
    .unwrap();
    let s = NurbsSurface::new(
        kv(1, &[0.0, 0.0, 2.0, 2.0]),
        kv(1, &[0.0, 0.0, 1.0, 1.0]),
        net,
        None,
    )
    .unwrap();
    for (u, v) in [(0.0, 0.0), (1.0, 0.5), (2.0, 1.0), (2.5, -0.5)] {
        assert!(
            near(s.point([u, v], ABOVE).unwrap(), [2.0 * u, 3.0 * v, 0.0]),
            "{u} {v}"
        );
    }
}

/// A biquadratic patch split along `u` gives pieces whose domains end and start at the split,
/// that are the surface on their own domains, and a split at an end of the domain is refused. A
/// sub-patch over a box is the surface on that box, its domain exactly the box.
#[test]
fn a_split_and_a_sub_patch_are_the_surface_on_their_own_domains() {
    let mut pts = Vec::new();
    for i in 0..3 {
        for j in 0..3 {
            let (x, y) = (f64::from(i) * 1.0, f64::from(j));
            pts.push([x, y, 0.25 * x * y + 0.1 * x * x]);
        }
    }
    let s = NurbsSurface::new(
        kv(2, &[0.0, 0.0, 0.0, 2.0, 2.0, 2.0]),
        kv(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
        Net::new(3, 3, pts).unwrap(),
        None,
    )
    .unwrap();
    let (l, r) = s.split(ParamAxis::U, 1.0).unwrap();
    assert_eq!(l.domain().x_max(), 1.0);
    assert_eq!(r.domain().x_min(), 1.0);
    assert!(s.split(ParamAxis::U, 0.0).is_err());
    assert!(s.split(ParamAxis::U, 2.0).is_err());
    for (piece, lo, hi) in [(&l, 0.0, 1.0), (&r, 1.0, 2.0)] {
        for i in 0..=8 {
            for j in 0..=8 {
                let uv = [lo + (hi - lo) * f64::from(i) / 8.0, f64::from(j) / 8.0];
                let (p, q) = (piece.point(uv, ABOVE).unwrap(), s.point(uv, ABOVE).unwrap());
                assert!((0..3).all(|k| (p[k] - q[k]).abs() < 1e-13), "{uv:?}");
            }
        }
    }
    let boxed = Extent2d::from_bounds(0.5, 0.25, 1.5, 0.75).unwrap();
    let sub = s.restrict(&boxed).unwrap();
    let d = sub.domain();
    assert_eq!(
        (d.x_min(), d.x_max(), d.y_min(), d.y_max()),
        (0.5, 1.5, 0.25, 0.75)
    );
    for i in 0..=6 {
        for j in 0..=6 {
            let uv = [0.5 + f64::from(i) / 6.0, 0.25 + 0.5 * f64::from(j) / 6.0];
            let (p, q) = (sub.point(uv, ABOVE).unwrap(), s.point(uv, ABOVE).unwrap());
            assert!((0..3).all(|k| (p[k] - q[k]).abs() < 1e-13), "{uv:?}");
        }
    }
    // a box wholly outside the domain gives no patch
    assert!(
        s.restrict(&Extent2d::from_bounds(5.0, 5.0, 6.0, 6.0).unwrap())
            .is_err()
    );
}
