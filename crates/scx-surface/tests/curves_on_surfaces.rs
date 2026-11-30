// Written for solidcorex. Apache-2.0.
//! Curves defined on surfaces, against closed forms (TP-surface-b, curve kinds). A uv iso
//! line lifts to the surface's iso curve on a patch whose domain is neither square nor at
//! the origin, and a surface with knots a rounding apart is evaluated as written, through a
//! curve on it and through a copy of that curve.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

use scx_curve::{Curve2, Line2};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{AnyCurve, CurveOnSurface, Surface};

/// The bilinear patch with corners `(0,0,0)`, `(0,1,0)`, `(1,0,1)`, `(1,1,2)` (first index u)
/// over `[u0, u0 + du] x [v0, v0 + dv]`. With `s = (u - u0) / du` and `r = (v - v0) / dv` it is
/// `(s, r, s (1 + r))`.
fn patch(u0: f64, du: f64, v0: f64, dv: f64) -> NurbsSurface<3> {
    let ku = KnotVector::new(1, vec![u0, u0, u0 + du, u0 + du]).unwrap();
    let kv = KnotVector::new(1, vec![v0, v0, v0 + dv, v0 + dv]).unwrap();
    let pts = vec![
        [0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 2.0],
    ];
    NurbsSurface::new(ku, kv, Net::new(2, 2, pts).unwrap(), None).unwrap()
}

fn form(s: f64, r: f64) -> Point3 {
    Point3::new(s, r, s * (1.0 + r))
}

fn near(a: Point3, b: Point3) -> bool {
    (a - b).length() < 1e-12
}

/// A uv line at constant `u` (or `v`) over the other direction's whole interval lifts to
/// the closed form of the patch there and to the surface's own iso curve, whose parameter
/// is the varying direction's own: the interval and the origin of that direction, not the
/// other's. Square at the origin, translated, and unequal intervals.
#[test]
fn a_uv_iso_line_is_the_iso_curve_on_any_patch_domain() {
    for (u0, du, v0, dv) in [
        (0.0, 2.0, 0.0, 2.0),
        (0.0, 2.0, -1.0, 4.0),
        (1.0, 2.0, 2.0, 4.0),
        (-7.5, 0.5, 100.0, 3.0),
    ] {
        let n = patch(u0, du, v0, dv);
        let s = Surface::from(n.clone());
        for frac in [0.0, 0.25, 0.5, 1.0] {
            // Constant u: uv(t) = (u, v0 + dv t), t over [0, 1].
            let u = u0 + du * frac;
            let uv = Line2::through(Point2::new(u, v0), Point2::new(u, v0 + dv)).unwrap();
            let c = CurveOnSurface::new(Curve2::from(uv), s.clone());
            let iso = n.iso(ParamAxis::U, u).unwrap();
            assert_eq!(iso.knots().first().copied(), Some(v0));
            assert_eq!(iso.knots().last().copied(), Some(v0 + dv));
            for t in [0.0, 0.1, 0.5, 0.9, 1.0] {
                let p = c.point(t);
                assert!(near(p, form(frac, t)), "u {u} t {t}: {p:?}");
                let q = iso.point(v0 + dv * t, Approach::Above).unwrap();
                assert!(near(p, Point3::new(q[0], q[1], q[2])), "u {u} t {t}");
            }
            // Constant v: uv(t) = (u0 + du t, v).
            let v = v0 + dv * frac;
            let uv = Line2::through(Point2::new(u0, v), Point2::new(u0 + du, v)).unwrap();
            let c = CurveOnSurface::new(Curve2::from(uv), s.clone());
            let iso = n.iso(ParamAxis::V, v).unwrap();
            assert_eq!(iso.knots().first().copied(), Some(u0));
            assert_eq!(iso.knots().last().copied(), Some(u0 + du));
            for t in [0.0, 0.1, 0.5, 0.9, 1.0] {
                let p = c.point(t);
                assert!(near(p, form(t, frac)), "v {v} t {t}: {p:?}");
                let q = iso.point(u0 + du * t, Approach::Above).unwrap();
                assert!(near(p, Point3::new(q[0], q[1], q[2])), "v {v} t {t}");
            }
        }
    }
}

/// A surface whose first u span is a billionth long: the curve across that span is the
/// surface at its points as written (`x = u / delta` on the span), and the copy of the curve
/// is the same curve bit for bit (no knot is moved, merged or normalised).
#[test]
fn knots_a_rounding_apart_are_evaluated_as_written() {
    let delta = 1.0e-9;
    let ku = KnotVector::new(1, vec![0.0, 0.0, delta, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let pts: Vec<[f64; 3]> = (0..3)
        .flat_map(|i| (0..2).map(move |j| [f64::from(i), f64::from(j), 0.0]))
        .collect();
    let n = NurbsSurface::new(ku, kv, Net::new(3, 2, pts).unwrap(), None).unwrap();
    let s = Surface::from(n);
    let uv = Line2::through(Point2::new(0.0, 0.25), Point2::new(delta, 0.25)).unwrap();
    let c = CurveOnSurface::new(Curve2::from(uv), s.clone());
    let copy = c.clone();
    assert_eq!(copy, c);
    for t in [0.0, 0.25, 0.75, 1.0] {
        let want = Point3::new(t, 0.25, 0.0);
        assert!((c.point(t) - want).length() < 1e-12, "{t}");
        assert_eq!(copy.point(t), c.point(t));
        assert_eq!(c.point(t), s.point(Point2::new(delta * t, 0.25)));
        let any = AnyCurve::from(copy.clone());
        assert_eq!(any.point(t), c.point(t));
    }
    // Past the span the next piece runs from the second control point to the third.
    let p = s.point(Point2::new(0.5 + 0.5 * delta, 0.25));
    assert!((p.x - (1.0 + (0.5 + 0.5 * delta - delta) / (1.0 - delta))).abs() < 1e-9);
}
