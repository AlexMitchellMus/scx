// Written for solidcorex. Apache-2.0.
//! The edge-to-face gap's question at the zone (row PF2027).

use std::sync::Arc;

use scx_brep::EdgeId;
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;

use super::Assembler;

/// The zone of the default resolution, in mm.
const ZONE: f64 = 1e-5;

/// The plane z = 0 over [0, 10]², as a bilinear spline.
fn flat() -> Surface {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let pts = vec![
        [0.0, 0.0, 0.0],
        [0.0, 10.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, 10.0, 0.0],
    ];
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(k(), k(), Net::new(2, 2, pts).unwrap(), None).unwrap(),
    ))
}

/// The straight spline from (1, 2, z) to (8, 9, z): `z` from the plane everywhere.
fn above(z: f64) -> Curve {
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(kv, vec![[1.0, 2.0, z], [8.0, 9.0, z]], None).unwrap(),
    ))
}

fn gap_of(z: f64, budget: &mut Budget) -> Option<f64> {
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let (g, _) = Assembler::edge_gap(
        ZONE,
        1,
        (EdgeId::from_raw(0), &above(z), over),
        &flat(),
        budget,
        &Stop::new(),
    )
    .unwrap();
    g
}

/// A gap equal to the zone is never decided against it: the search ends where the bracket
/// straddling it is as narrow as the record the gap keeps, and the edge keeps its upper
/// bound, on a few thousand units (it ran on to the build's whole budget before).
#[test]
fn a_gap_at_the_zone_ends_at_the_width_it_is_recorded_to() {
    let mut budget = Budget::new(1 << 20);
    let g = gap_of(ZONE, &mut budget).expect("recorded");
    assert!((ZONE..=1.5 * ZONE).contains(&g), "{g}");
    assert!(budget.used() < 1 << 16, "{}", budget.used());
}

/// Gaps clear of the zone are decided as before: within it, nothing kept; past it, the
/// upper bound to within half the zone.
#[test]
fn gaps_clear_of_the_zone_are_decided() {
    assert_eq!(gap_of(0.25 * ZONE, &mut Budget::new(1 << 20)), None);
    let g = gap_of(4.0 * ZONE, &mut Budget::new(1 << 20)).expect("past");
    assert!((4.0 * ZONE..=4.5 * ZONE).contains(&g), "{g}");
}
