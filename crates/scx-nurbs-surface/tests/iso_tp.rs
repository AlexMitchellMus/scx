// Written for solidcorex. Apache-2.0.
//! Truth test for an iso curve across surfaces whose two directions have unequal knot counts
//! (TP-sctests-a, research 81 §47): the pin's `iso_curve_continuity`. A degree-(1, 1) net of
//! two rows and three columns (or three and two), with one extra interior knot `0.5` in the
//! long direction (`[0, 0, 0.5, 2, 2]`) and `[0, 0, 1, 1]` in the short one, whose points are
//! `(x, y, z)` with `z = 0` on one row and `1` on the other and `(x, y)` one of
//! `(-1/4, 0)`, `(0, 1)`, `(1/4, 0)` along the long direction. The curve at the middle of the
//! short direction varies along the long one: its knots are the long direction's, its domain
//! is `[0, 2]`, it is a polyline through the points halfway between the rows
//! (`z = 1/2`), and its point at the middle knot is `(0, 1, 1/2)`.
//! The pin's continuity labels (`C0`, `Discontinuous` per knot) have no counterpart: a curve
//! here carries knots and points only.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

const XY: [(f64, f64); 3] = [(-0.25, 0.0), (0.0, 1.0), (0.25, 0.0)];
const SHORT: [f64; 4] = [0.0, 0.0, 1.0, 1.0];
const LONG: [f64; 5] = [0.0, 0.0, 0.5, 2.0, 2.0];

/// The net whose long direction is `along`; its short direction runs between `z = 0` and `1`.
fn surface(along: ParamAxis) -> NurbsSurface<3> {
    let kv = |k: &[f64]| KnotVector::new(1, k.to_vec()).unwrap();
    match along {
        // rows (u) are the short direction: 2 rows of 3 points along v
        ParamAxis::V => {
            let pts: Vec<[f64; 3]> = [0.0, 1.0]
                .iter()
                .flat_map(|&z| XY.iter().map(move |&(x, y)| [x, y, z]))
                .collect();
            NurbsSurface::<3>::new(kv(&SHORT), kv(&LONG), Net::new(2, 3, pts).unwrap(), None)
                .unwrap()
        }
        // rows (u) are the long direction: 3 rows of 2 points along v
        ParamAxis::U => {
            let pts: Vec<[f64; 3]> = XY
                .iter()
                .flat_map(|&(x, y)| [0.0, 1.0].map(move |z| [x, y, z]))
                .collect();
            NurbsSurface::<3>::new(kv(&LONG), kv(&SHORT), Net::new(3, 2, pts).unwrap(), None)
                .unwrap()
        }
    }
}

/// Both fixed-coordinate choices give the curve along the long direction, with its knots.
#[test]
fn an_iso_curve_follows_the_varying_direction_with_unequal_knot_counts() {
    for (along, fixed) in [(ParamAxis::V, ParamAxis::U), (ParamAxis::U, ParamAxis::V)] {
        let s = surface(along);
        let c = s.iso(fixed, 0.5).unwrap();
        assert_eq!((c.domain().min(), c.domain().max()), (0.0, 2.0), "{fixed}");
        // the knots the long direction has, and no knot of the short one
        let mut interior: Vec<f64> = c.knots().to_vec();
        interior.dedup();
        assert_eq!(interior, vec![0.0, 0.5, 2.0], "{fixed}: {:?}", c.knots());
        // at the middle knot the curve is the middle point, halfway between the rows
        let p = c.point(0.5, Approach::Above).unwrap();
        assert_eq!(p, [0.0, 1.0, 0.5], "{fixed}");
        // along the curve z = 1/2 and (x, y) is the polyline of XY on the knots 0, 0.5, 2
        for (t, want) in [
            (0.0, XY[0]),
            (0.5, XY[1]),
            (2.0, XY[2]),
            (1.25, (0.125, 0.5)),
        ] {
            let q = c.point(t, Approach::Above).unwrap();
            assert!(
                (q[0] - want.0).abs() < 1e-15 && (q[1] - want.1).abs() < 1e-15,
                "{fixed} at {t}: {q:?}"
            );
            assert!((q[2] - 0.5).abs() < 1e-15, "{fixed} at {t}: {q:?}");
        }
    }
}
