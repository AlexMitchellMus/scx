// Written for solidcorex. Apache-2.0.
//! Truth tests for the exact pcurve of a NURBS surface's iso curve on that surface (row ST1):
//! the pin's `DropIsoCurve` with its exact ends. A curve that is the surface's iso curve at
//! `u = f` (or `v = f`) has the pcurve `t -> (f, t)` (or `(t, f)`): the expected lines are
//! the iso's own parameter, and every lift is checked against the surface evaluated at that
//! closed form. None is read from the pin or from an earlier run of scx.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic,
    clippy::disallowed_methods
)]

use std::sync::Arc;

use scx_curve::{Curve, Curve2};
use scx_num::extent1d::Extent1d;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{PcurveError, Surface, pcurve_of};

fn res() -> Resolution {
    Resolution::default()
}

/// A clamped knot vector of degree `d` for `n` points, its inner knots uneven.
fn knots(d: usize, n: usize) -> KnotVector {
    let mut v = vec![0.0; d + 1];
    let inner = n - d - 1;
    for i in 1..=inner {
        let x = i as f64 / (inner + 1) as f64;
        v.push(x * x * 0.4 + x * 0.6);
    }
    v.extend(vec![1.0; d + 1]);
    KnotVector::new(d, v).unwrap()
}

/// A bicubic over `[0, 1]^2` with a curved net, polynomial, or rational with uneven weights.
fn surface(rational: bool) -> NurbsSurface<3> {
    let (rows, cols) = (5, 6);
    let mut pts = Vec::new();
    let mut w = Vec::new();
    for i in 0..rows {
        for j in 0..cols {
            let (x, y) = (i as f64 * 2.0, j as f64 * 1.5);
            pts.push([
                x,
                y + 0.3 * x.sin(),
                0.4 * (x * 0.7).cos() * (y * 0.9).sin(),
            ]);
            w.push(1.0 + 0.25 * ((i + 2 * j) % 3) as f64);
        }
    }
    let weights = rational.then(|| Net::new(rows, cols, w).unwrap());
    NurbsSurface::new(
        knots(3, rows),
        knots(3, cols),
        Net::new(rows, cols, pts).unwrap(),
        weights,
    )
    .unwrap()
}

/// The pcurve of `curve` on `s` over `over` is the line `t -> (f, t)` (`ParamAxis::U`) or
/// `(t, f)`, `f` within `df`; it lifts onto the curve at every sampled `t`.
fn is_iso_line(
    s: &NurbsSurface<3>,
    curve: NurbsCurve<3>,
    over: Extent1d,
    axis: ParamAxis,
    f: f64,
    df: f64,
) {
    let surf = Surface::Nurbs(Arc::new(s.clone()));
    let c = Curve::Nurbs(Arc::new(curve));
    let pc = pcurve_of(&c, &surf, over, res()).unwrap();
    let Curve2::Line(_) = &pc else {
        panic!("not a line: {pc:?}")
    };
    for k in 0..=40 {
        let t = over.min() + (over.max() - over.min()) * (k as f64 / 40.0);
        let uv = pc.point(t);
        let want = match axis {
            ParamAxis::U => Point2::new(f, t),
            ParamAxis::V => Point2::new(t, f),
        };
        assert!(
            (uv.x - want.x).abs() <= df && (uv.y - want.y).abs() <= 1e-15,
            "{uv:?} against {want:?}"
        );
        let gap = (surf.point(uv) - c.point(t)).length();
        assert!(gap <= 1e-9, "lifts {gap} off at {t}");
    }
}

#[test]
fn a_side_row_is_the_exact_line_on_its_side() {
    for rational in [false, true] {
        let s = surface(rational);
        for (axis, f) in [
            (ParamAxis::U, 0.0),
            (ParamAxis::U, 1.0),
            (ParamAxis::V, 0.0),
            (ParamAxis::V, 1.0),
        ] {
            let iso = s.iso(axis, f).unwrap();
            // The whole row, and a piece of it (a split edge keeps the iso's parameter).
            for over in [
                Extent1d::new(0.0, 1.0).unwrap(),
                Extent1d::new(0.2, 0.65).unwrap(),
            ] {
                is_iso_line(&s, iso.clone(), over, axis, f, 0.0);
            }
        }
    }
}

#[test]
fn an_inner_iso_is_the_line_at_its_parameter() {
    // Not a knot: the iso is found from the start's nearest point, its `f` within the
    // inversion's gap of the parameter it was made at.
    for rational in [false, true] {
        let s = surface(rational);
        for (axis, f) in [(ParamAxis::U, 0.37), (ParamAxis::V, 0.61)] {
            let iso = s.iso(axis, f).unwrap();
            is_iso_line(&s, iso, Extent1d::new(0.1, 0.9).unwrap(), axis, f, 1e-7);
        }
    }
}

#[test]
fn a_row_of_other_knots_on_the_same_parameter_is_the_line() {
    // The side row raised a degree and given a knot: the same curve at the same parameter
    // in another basis, as a neighbour's row is.
    let s = surface(false);
    let iso = s.iso(ParamAxis::V, 1.0).unwrap();
    let other = iso.elevate(1).unwrap().insert_knot(0.5, 1).unwrap();
    assert_ne!(other.knots(), iso.knots());
    is_iso_line(
        &s,
        other,
        Extent1d::new(0.0, 1.0).unwrap(),
        ParamAxis::V,
        1.0,
        0.0,
    );
}

#[test]
fn a_curve_off_every_iso_has_no_closed_form() {
    let s = surface(false);
    let surf = Surface::Nurbs(Arc::new(s.clone()));
    // A diagonal of the surface, sampled into a cubic: on the surface but on no iso.
    let pts: Vec<[f64; 3]> = (0..6)
        .map(|k| {
            let t = k as f64 / 5.0;
            surf.point(Point2::new(t, t)).to_array()
        })
        .collect();
    let diag = NurbsCurve::new(knots(3, 6), pts, None).unwrap();
    let r = pcurve_of(
        &Curve::Nurbs(Arc::new(diag)),
        &surf,
        Extent1d::new(0.0, 1.0).unwrap(),
        res(),
    );
    assert!(matches!(r, Err(PcurveError::NoClosedForm { .. })), "{r:?}");
    // The side row moved off the surface by ten times the tolerance is not it either.
    let iso = s.iso(ParamAxis::U, 0.0).unwrap();
    let moved: Vec<[f64; 3]> = iso
        .points()
        .iter()
        .map(|p| [p[0], p[1], p[2] + 1e-5])
        .collect();
    let off = NurbsCurve::new(iso.knot_vector().clone(), moved, None).unwrap();
    let r = pcurve_of(
        &Curve::Nurbs(Arc::new(off)),
        &surf,
        Extent1d::new(0.0, 1.0).unwrap(),
        res(),
    );
    assert!(matches!(r, Err(PcurveError::NoClosedForm { .. })), "{r:?}");
}

#[test]
fn a_seam_row_on_both_sides_is_left_to_the_fit() {
    // The net closed along u (its last row its first): the row is the iso at u = 0 and at
    // u = 1, and which side a use takes is the face loop's to decide, not the curve's.
    let s = surface(false);
    let (rows, cols) = (5, 6);
    let mut pts: Vec<[f64; 3]> = s.points().points().to_vec();
    for j in 0..cols {
        pts[(rows - 1) * cols + j] = pts[j];
    }
    let closed = s.with_points(Net::new(rows, cols, pts).unwrap()).unwrap();
    let surf = Surface::Nurbs(Arc::new(closed.clone()));
    let seam = closed.iso(ParamAxis::U, 0.0).unwrap();
    let r = pcurve_of(
        &Curve::Nurbs(Arc::new(seam)),
        &surf,
        Extent1d::new(0.0, 1.0).unwrap(),
        res(),
    );
    assert!(matches!(r, Err(PcurveError::NoClosedForm { .. })), "{r:?}");
    // Its other rows keep their lines.
    let side = closed.iso(ParamAxis::V, 1.0).unwrap();
    is_iso_line(
        &closed,
        side,
        Extent1d::new(0.0, 1.0).unwrap(),
        ParamAxis::V,
        1.0,
        0.0,
    );
}
