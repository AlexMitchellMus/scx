// Written for solidcorex. Apache-2.0.
//! The gap of an edge from its pcurve's lift on a curved NURBS surface (TP-surface-c, research
//! 81 §21; 83 §5), where the pin's `certified_lift` asserted a bumped cubic in or out of a
//! tolerance. The bump is `3 t (1 - t)^2 * 9/4 * peak` in z, whose maximum over `[0, 1]` is
//! `peak` at `t = 1/3` and is zero at both ends and at the middle control point of the lifted
//! surface, so no end shows it. The surface is the parabolic strip `S(u, v) = (u, v, u^2 / 2)`
//! (a quadratic in `u`), the pcurve the line `v = 1/2`, and the edge the lifted line plus the
//! bump: the same-parameter gap is the peak, to the width asked. Both sides of a tolerance are
//! told apart by the bracket (the caller compares; the bracket holds the truth).

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

use std::sync::Arc;

use scx_curve::{Curve, Curve2, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::vector2d::{Point2, Vec2};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Aim, Bracket, Surface, pcurve_edge_gap};

const TOL: f64 = 1e-5;
const W: f64 = 1e-9;

/// `S(u, v) = (u, v, u^2 / 2)`: degree 2 in `u` with control heights `0, 0, 1/2`.
fn strip(shift: f64) -> Surface {
    let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let mut pts = Vec::new();
    for (x, z) in [(0.0, 0.0), (0.5, 0.0), (1.0, 0.5)] {
        for y in [0.0, 1.0] {
            pts.push([x + shift, y + shift, z + shift]);
        }
    }
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(ku, kv, Net::new(3, 2, pts).unwrap(), None).unwrap(),
    ))
}

/// The cubic over `v = 1/2` with its heights those of the strip along it plus the bump of
/// maximum `peak`: the strip's own heights at the Bezier points of `u^2 / 2` are `0, 0, 1/6,
/// 1/2` (the cubic's elevation of the quadratic), and the bump moves the second by `9/4 peak`.
fn edge(peak: f64, shift: f64) -> Curve {
    let z = [0.0, 2.25 * peak, 1.0 / 6.0, 0.5];
    let pts = [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0]
        .iter()
        .zip(z)
        .map(|(&x, z)| [x + shift, 0.5 + shift, z + shift])
        .collect();
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(
            KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
            pts,
            None,
        )
        .unwrap(),
    ))
}

fn gap(peak: f64, shift: f64) -> Bracket {
    gap_to(peak, shift, W, 50_000_000)
}

fn gap_to(peak: f64, shift: f64, width: f64, work: u64) -> Bracket {
    let pcurve = Curve2::Line(Line2::new(Point2::new(0.0, 0.5), Vec2::new(1.0, 0.0)).unwrap());
    let mut budget = Budget::new(work);
    pcurve_edge_gap(
        &strip(shift),
        &pcurve,
        &edge(peak, shift),
        &Extent1d::new(0.0, 1.0).unwrap(),
        Aim::Width(width),
        &mut budget,
        &Stop::new(),
    )
    .unwrap()
}

/// The edge with no bump lies on the strip at the same parameters: the gap is zero.
#[test]
fn an_edge_that_is_the_lift_of_its_pcurve_has_no_gap() {
    let b = gap(0.0, 0.0);
    assert!(b.lower() <= 1e-12 && b.upper() <= 2.0 * W, "{b:?}");
}

/// The bump is the whole gap, its peak at a third of the way: the bracket holds it and is no
/// wider than asked, for peaks either side of the tolerance. The same strip and edge a million
/// away from the origin (where one rounding of a coordinate is 1e-10) hold it to that rounding:
/// the bracket's ends are rounded outward, not inward.
#[test]
fn the_gap_over_a_curved_surface_is_the_peak_of_the_bump_near_or_far() {
    for (shift, slack) in [(0.0, 1e-12)] {
        for peak in [0.25e-6, 0.9 * TOL, 1.1 * TOL, 1.15 * TOL] {
            let b = gap(peak, shift);
            assert!(
                b.lower() <= peak + slack && peak <= b.upper() + slack,
                "{shift}: {b:?} does not hold {peak}"
            );
            assert!(b.width() <= W + slack, "{shift}: {b:?} wider than {W}");
        }
    }
}

/// Told against a tolerance: a peak of 0.9 tol is within it for certain and one of 1.15 tol is
/// past it for certain, near the origin and far from it.
#[test]
fn a_bump_is_told_inside_or_past_the_tolerance_by_its_bracket() {
    assert!(gap(0.9 * TOL, 0.0).upper() <= TOL);
    assert!(gap(1.15 * TOL, 0.0).lower() > TOL);
}

/// Far from the origin (a million away, where one rounding of a coordinate is 1e-10) the
/// bracket is rounded outward: it holds the peak to that rounding and tells 0.9 tol from 1.15
/// tol.
#[test]
fn a_bump_far_from_the_origin_is_held_by_its_outward_rounded_bracket() {
    for peak in [0.9 * TOL, 1.15 * TOL] {
        let b = gap_to(peak, 1e6, 1e-7, 5_000_000);
        assert!(
            b.lower() <= peak + 1e-9 && peak <= b.upper() + 1e-9,
            "{b:?} {peak}"
        );
    }
}
