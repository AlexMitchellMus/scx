// Written for solidcorex. Apache-2.0.
//! A NURBS face's point queries and pcurves on the cases that broke the pin's solver
//! (TP-surface-b E3), judged against truth:
//! - a point of a rational strip whose control net lies off the surface between knots (stacked
//!   straight runs joined by weighted turns, pin #1164) inverts to a foot at distance zero,
//!   wherever it is taken, with and without a warm start;
//! - a point of a biquadratic whose `u = 0` row collapses to a point (pin #18325) inverts with
//!   its own `uv` as a hint to a foot on it, at its own place;
//! - the iso-curve of that surface at a side of the face's box fits a pcurve whose image is
//!   within the aim of the edge, whose ends are the box's corner parameters, and the same
//!   edge reparameterised fits the same geometric ends at the shifted parameters.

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

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{PcurveAim, Surface, spline_pcurve};

const ABOVE: [Approach; 2] = [Approach::Above; 2];

fn at(n: &NurbsSurface<3>, uv: Point2) -> Point3 {
    let [x, y, z] = n.point(uv.to_array(), ABOVE).unwrap();
    Point3::new(x, y, z)
}

/// The pin's #1164 strip: `runs` straight runs stacked 5 apart in z, joined end to end by
/// turns of weight 0.7; along a run the control points are 20 to 40 apart, staggered from one
/// run to the next, and the inner ones sit 1.5 above the run, so the net is off the surface
/// between knots. Quadratic in u, linear in v over `[0, 1]`.
fn stacked_runs(runs: usize) -> NurbsSurface<3> {
    let sag = 1.5;
    let mut path: Vec<(f64, f64, f64)> = Vec::new();
    for r in 0..runs {
        let z = 5.0 * r as f64;
        let xs: Vec<f64> = if r % 2 == 0 {
            vec![0.0, 40.0, 80.0, 120.0, 160.0]
        } else {
            vec![160.0, 140.0, 100.0, 60.0, 20.0, 0.0]
        };
        let n = xs.len();
        for (i, x) in xs.into_iter().enumerate() {
            let zz = if i > 0 && i + 1 < n { z + sag } else { z };
            path.push((x, zz, 1.0));
        }
        if r + 1 < runs {
            let xt = if r % 2 == 0 { 170.0 } else { -10.0 };
            path.push((xt, z + 2.5, 0.7));
        }
    }
    let n = path.len();
    let (mut pts, mut w) = (Vec::new(), Vec::new());
    for &(x, z, wt) in &path {
        for y in [0.0, 1.0] {
            pts.push([x, y, z]);
            w.push(wt);
        }
    }
    let spans = n - 2;
    let mut ku = vec![0.0; 3];
    ku.extend((1..spans).map(|i| i as f64));
    ku.extend(vec![spans as f64; 3]);
    let u = KnotVector::new(2, ku).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    NurbsSurface::new(
        u,
        v,
        Net::new(n, 2, pts).unwrap(),
        Some(Net::new(n, 2, w).unwrap()),
    )
    .unwrap()
}

#[test]
fn every_point_of_a_strip_with_its_net_off_the_surface_is_found_on_it() {
    let n = stacked_runs(4);
    let s = Surface::from(n.clone());
    let top = n.domain().max().x;
    let tol = 1e-6;
    let mut budget = Budget::unlimited();
    let mut check = |uv: Point2, near: Option<Point2>| {
        let target = at(&n, uv);
        let f = s
            .invert(target, near, None, &mut budget, &Stop::new())
            .unwrap()
            .into_foot();
        assert!(f.distance <= tol, "{uv:?}: the foot is {} away", f.distance);
        assert!((f.point - target).length() <= tol, "{uv:?} {f:?}");
        assert_eq!(
            f.point,
            at(&n, f.at),
            "{uv:?}: the foot is the surface's own point"
        );
        // The strip is a graph over its runs, so the foot's place is the point's own wherever
        // the runs are apart (5 in z); the places of a turn are within the tolerance.
        assert!((f.at.x - uv.x).abs() <= 1e-3, "{uv:?} {:?}", f.at);
        assert!((f.at.y - uv.y).abs() <= 1e-3, "{uv:?} {:?}", f.at);
    };
    // the point of the first run inside the second span, where the pin lost it
    check(Point2::new(0.8395, 0.5), None);
    // every point along the strip, cold and warm-started at the wrong run
    for i in 0..400 {
        let u = top * (f64::from(i) + 0.5) / 400.0;
        check(Point2::new(u, 0.5), None);
        check(Point2::new(u, 0.5), Some(Point2::new(top - u, 0.5)));
    }
}

/// The pin's #18325 surface: control point `(0.01 i, 0.01 j, z[i][j])`, row 0 collapsed to the
/// point `(0, 0)` in x and y, biquadratic on interior knots `0.1116` and `0.4809`.
fn collapsed_row() -> NurbsSurface<3> {
    let z = [
        [
            -0.018312366950226835,
            0.01071154283020613,
            0.0025677038194224047,
            -0.012671751225806162,
        ],
        [
            0.007209397218335374,
            -0.0012793880455714746,
            0.01683268638338247,
            0.0070781513750238605,
        ],
        [
            0.003377609487654132,
            0.002398042956638,
            -0.00011398683205153581,
            -0.0052018205137808506,
        ],
        [
            -0.0036062392242838114,
            -0.016842755072325893,
            -0.012347925951995312,
            -0.013455795300022402,
        ],
    ];
    let mut pts = Vec::new();
    for (i, row) in z.iter().enumerate() {
        for (j, &h) in row.iter().enumerate() {
            let (x, y) = if i == 0 {
                (0.0, 0.0)
            } else {
                (0.01 * i as f64, 0.01 * j as f64)
            };
            pts.push([x, y, h]);
        }
    }
    let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.1116114584111405, 1.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.48093325471811293, 1.0, 1.0, 1.0]).unwrap();
    NurbsSurface::new(u, v, Net::new(4, 4, pts).unwrap(), None).unwrap()
}

/// The face's box on the surface.
fn face_box() -> Extent2d {
    Extent2d::from_bounds(0.1, 0.2, 0.8, 0.9).unwrap()
}

#[test]
fn a_point_of_a_surface_with_a_collapsed_row_inverts_to_its_own_place_from_its_hint() {
    let n = collapsed_row();
    let s = Surface::from(n.clone());
    let b = face_box();
    let mut budget = Budget::unlimited();
    for i in 0..=10 {
        for j in 0..=10 {
            let uv = Point2::new(
                b.min().x + (b.max().x - b.min().x) * f64::from(i) / 10.0,
                b.min().y + (b.max().y - b.min().y) * f64::from(j) / 10.0,
            );
            let target = at(&n, uv);
            let f = s
                .invert(target, Some(uv), Some(&b), &mut budget, &Stop::new())
                .unwrap()
                .into_foot();
            assert!(f.distance <= 1e-12, "{uv:?}: {}", f.distance);
            assert!((f.at - uv).length() <= 1e-6, "{uv:?}: foot at {:?}", f.at);
        }
    }
}

fn resolution() -> Resolution {
    Resolution::new(Length::from_mm(2e-9)).unwrap()
}

/// The iso-curve `v -> S(f, v)` of the surface, as an edge curve whose parameter is `v + shift`.
fn iso_edge(n: &NurbsSurface<3>, f: f64, shift: f64) -> Curve {
    let c = n.iso(ParamAxis::U, f).unwrap();
    let knots: Vec<f64> = c.knots().iter().map(|k| k + shift).collect();
    let kv = KnotVector::new(c.degree(), knots).unwrap();
    let moved =
        NurbsCurve::<3>::new(kv, c.points().to_vec(), c.weights().map(<[f64]>::to_vec)).unwrap();
    Curve::Nurbs(Arc::new(moved))
}

const AIM: f64 = 1e-7;

#[test]
fn an_iso_edge_of_a_face_fits_a_pcurve_between_its_exact_box_corners() {
    let n = collapsed_row();
    let s = Surface::Nurbs(Arc::new(n.clone()));
    let b = face_box();
    for f in [b.min().x, b.max().x] {
        let edge = iso_edge(&n, f, 0.0);
        // the whole side of the box, and a sub-interval of it
        for (t0, t1) in [(b.min().y, b.max().y), (b.min().y + 0.1, b.max().y - 1e-9)] {
            let over = Extent1d::new(t0, t1).unwrap();
            let fit = spline_pcurve(
                &edge,
                &s,
                over,
                PcurveAim::within(AIM),
                resolution(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            assert!(fit.bound <= AIM, "{}", fit.bound);
            let pc = fit.curve();
            for (t, want) in [(t0, Point2::new(f, t0)), (t1, Point2::new(f, t1))] {
                let got = pc.point(t);
                assert!((got - want).length() <= 1e-6, "side {f} at {t}: {got:?}");
            }
            // the image is the edge, at the same parameter, all along
            for i in 0..=200 {
                let t = t0 + (t1 - t0) * f64::from(i) / 200.0;
                let d = (s.point(pc.point(t)) - edge.point(t)).length();
                assert!(d <= AIM, "side {f} at {t}: {d}");
            }
        }
    }
}

#[test]
fn the_same_edge_with_its_parameter_shifted_fits_the_same_geometric_ends() {
    let n = collapsed_row();
    let s = Surface::Nurbs(Arc::new(n.clone()));
    let b = face_box();
    let shift = 1.0;
    let edge = iso_edge(&n, b.min().x, shift);
    let over = Extent1d::new(b.min().y + shift, b.max().y + shift).unwrap();
    let fit = spline_pcurve(
        &edge,
        &s,
        over,
        PcurveAim::within(AIM),
        resolution(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(fit.bound <= AIM, "{}", fit.bound);
    let pc = fit.curve();
    // The pcurve's parameter is the edge's (shifted); its values are the surface's own uv, so
    // its end is the box's corner, not the edge's parameter.
    let end = pc.point(over.max());
    assert!(
        (end - Point2::new(b.min().x, b.max().y)).length() <= 1e-6,
        "{end:?}"
    );
    assert!(
        (end.y - over.max()).abs() > 0.5,
        "the pcurve ran off the edge's parameter"
    );
    let start = pc.point(over.min());
    assert!(
        (start - Point2::new(b.min().x, b.min().y)).length() <= 1e-6,
        "{start:?}"
    );
}

/// A bent sheet, degree two by one, `x = 2u` and `y = 2v`.
fn bent_sheet() -> NurbsSurface<3> {
    let pts: Vec<[f64; 3]> = [0.0, 0.5, -0.2]
        .into_iter()
        .enumerate()
        .flat_map(|(i, z)| {
            let x = i as f64;
            [[x, 0.0, z], [x, 2.0, 0.4 - z]]
        })
        .collect();
    NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(3, 2, pts).unwrap(),
        None,
    )
    .unwrap()
}

/// The cubic B-spline whose piece `i` (over `[i, i + 1]`) is the sheet along the uv line
/// from `corners[i]` to `corners[i + 1]`: each a cubic (the sheet is of degree three along
/// a line), interpolated at four parameters, the corners knots of multiplicity three.
fn made_on_through(n: &NurbsSurface<3>, corners: &[Point2]) -> Curve {
    let inverse = [
        [1.0, 0.0, 0.0, 0.0],
        [-5.0 / 6.0, 3.0, -1.5, 1.0 / 3.0],
        [1.0 / 3.0, -1.5, 3.0, -5.0 / 6.0],
        [0.0, 0.0, 0.0, 1.0],
    ];
    let pieces = corners.len() - 1;
    let mut points: Vec<[f64; 3]> = Vec::new();
    let mut knots = vec![0.0; 4];
    for (i, w) in corners.windows(2).enumerate() {
        let f: Vec<Point3> = (0..4)
            .map(|k| at(n, w[0] + (w[1] - w[0]) * (f64::from(k) / 3.0)))
            .collect();
        for (r, row) in inverse.iter().enumerate() {
            if i > 0 && r == 0 {
                continue;
            }
            let q = row.iter().zip(&f).fold([0.0; 3], |q, (c, p)| {
                [q[0] + c * p.x, q[1] + c * p.y, q[2] + c * p.z]
            });
            points.push(q);
        }
        let k = (i + 1) as f64;
        knots.extend(if i + 1 == pieces {
            [k; 4].to_vec()
        } else {
            [k; 3].to_vec()
        });
    }
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap(),
    ))
}

#[test]
fn a_curve_with_corners_fits_one_piece_between_each_two() {
    let n = bent_sheet();
    let s = Surface::Nurbs(Arc::new(n.clone()));
    let corners = [
        (0.2, 0.2),
        (0.8, 0.25),
        (0.75, 0.8),
        (0.25, 0.7),
        (0.2, 0.2),
    ]
    .map(|(u, v)| Point2::new(u, v));
    let edge = made_on_through(&n, &corners);
    let over = Extent1d::new(0.0, 4.0).unwrap();
    let fit = spline_pcurve(
        &edge,
        &s,
        over,
        PcurveAim::within(AIM),
        resolution(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(fit.bound <= AIM, "{}", fit.bound);
    // One fit a piece; a fit across a corner halves toward it, round after round.
    assert!(fit.fits <= 8, "{} fits", fit.fits);
    let knots = fit.pcurve.knot_vector();
    for k in [1.0, 2.0, 3.0] {
        assert_eq!(knots.multiplicity(k), 3, "{k}");
    }
    // The corners are the pcurve's own, to the fit's aim.
    for (i, c) in corners.iter().enumerate() {
        let d = (fit.curve().point(i as f64) - *c).length();
        assert!(d <= 1e-6, "corner {i}: {d}");
    }
}

#[test]
fn a_knot_that_turns_less_than_the_parallel_angle_is_fitted_across() {
    let n = bent_sheet();
    let s = Surface::Nurbs(Arc::new(n.clone()));
    // Two pieces along one line of the chart: their knot is C0 by its multiplicity, but
    // the curve's direction barely turns there.
    let along = [(0.2, 0.2), (0.5, 0.5), (0.8, 0.8)].map(|(u, v)| Point2::new(u, v));
    let edge = made_on_through(&n, &along);
    let Curve::Nurbs(c) = &edge else {
        panic!("a NURBS curve")
    };
    assert_eq!(c.c0_knots(), vec![1.0]);
    assert!(c.corner_knots(PARALLEL_ANGLE_RAD).unwrap().is_empty());
    let fit = spline_pcurve(
        &edge,
        &s,
        Extent1d::new(0.0, 2.0).unwrap(),
        PcurveAim::within(AIM),
        resolution(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(fit.bound <= AIM, "{}", fit.bound);
    // One fit of the whole curve: no corner of multiplicity the degree is kept at the knot.
    assert!(fit.pcurve.knot_vector().multiplicity(1.0) < 3);
}
