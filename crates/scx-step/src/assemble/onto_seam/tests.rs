// Written for solidcorex. Apache-2.0.
//! The pin's `a_pcurve_its_fit_leaves_past_a_closed_surfaces_seam_is_put_on_it`
//! (`solidcore_step::topology_tests`), on a closed `u` of period `2 pi` from 0: a rectangle in
//! uv whose seam side lies at or past the seam, the sides beside it ending at `to`.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::float_cmp)]

use core::f64::consts::TAU;

use scx_brep::UseGeom;
use scx_curve::Curve2;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_nurbs::{KnotVector, NurbsCurve};
use std::sync::Arc;

use super::{Closed, seated};

const CLOSED: [Closed; 1] = [Closed {
    k: 0,
    lo: 0.0,
    period: TAU,
}];
const HI: f64 = TAU;

fn side(a: [f64; 2], b: [f64; 2]) -> (Sense, UseGeom) {
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let c = NurbsCurve::new(knots, vec![a, b], None).unwrap();
    (
        Sense::Forward,
        UseGeom::Pcurve {
            curve: Curve2::Nurbs(Arc::new(c)),
            interval: Extent1d::new(0.0, 1.0).unwrap(),
        },
    )
}

/// The seam side at `seam`, the sides beside it ending at `to`.
fn rectangle(seam: f64, to: f64) -> Vec<(Sense, UseGeom)> {
    vec![
        side([HI - 1.0, 0.2], [to, 0.2]),
        side([seam, 0.2], [seam, 0.8]),
        side([to, 0.8], [HI - 1.0, 0.8]),
        side([HI - 1.0, 0.8], [HI - 1.0, 0.2]),
    ]
}

#[test]
fn a_pcurve_past_a_closed_seam_by_its_rounding_is_put_on_it() {
    // 2.5e-9 of a turn past: on the seam.
    let past = 2.5e-9 * TAU;
    let mut uses = rectangle(HI + past, HI);
    assert_eq!(seated(&mut uses, &CLOSED), vec![1]);
    assert_eq!(uses, rectangle(HI, HI));
    // Half a billionth of a turn past: the base period holds it.
    let near = rectangle(HI + 0.5e-9 * TAU, HI);
    let mut uses = near.clone();
    assert!(seated(&mut uses, &CLOSED).is_empty());
    assert_eq!(uses, near);
    // The loop runs on 0.5 past the seam, its sides meeting there: it crosses the seam.
    let across = rectangle(HI + 0.5, HI + 0.5);
    let mut uses = across.clone();
    assert!(seated(&mut uses, &CLOSED).is_empty());
    assert_eq!(uses, across);
    // A loop of one use has no neighbour to be put beside.
    let alone = vec![side([HI - 1.0, 0.2], [HI + past, 0.2])];
    let mut uses = alone.clone();
    assert!(seated(&mut uses, &CLOSED).is_empty());
    assert_eq!(uses, alone);
}

/// A loop lifted a quarter turn past the seam: its side there misses the next side by a whole
/// turn, which starts a turn back, and neither side beside it ends on the seam. And one whose
/// side before it ends on the seam while the next starts a turn back: the side runs from the
/// seam a quarter turn past it, which no rounding is, so it stays.
#[test]
fn a_loop_lifted_past_the_seam_is_no_rounding() {
    let q = HI + 0.25 * TAU;
    let lifted = vec![
        side([HI - 1.0, 0.2], [q, 0.2]),
        side([q, 0.2], [q, 0.8]),
        side([0.25 * TAU, 0.8], [HI - 1.0, 0.8]),
        side([HI - 1.0, 0.8], [HI - 1.0, 0.2]),
    ];
    let mut uses = lifted.clone();
    assert!(seated(&mut uses, &CLOSED).is_empty());
    assert_eq!(uses, lifted);
    let mixed = vec![
        side([HI - 1.0, 0.2], [HI, 0.2]),
        side([HI, 0.2], [q, 0.8]),
        side([0.25 * TAU, 0.8], [HI - 1.0, 0.8]),
        side([HI - 1.0, 0.8], [HI - 1.0, 0.2]),
    ];
    let mut uses = mixed.clone();
    assert!(seated(&mut uses, &CLOSED).is_empty());
    assert_eq!(uses, mixed);
}

/// A use from the seam's far side beside one ending on its near side misses it by nothing
/// round the period: a use running past `hi` by more than that stays.
#[test]
fn a_use_beside_the_other_side_of_the_seam_misses_it_by_nothing() {
    let past = 1e-6;
    let mut uses = vec![
        side([1.0, 0.2], [HI + past, 0.2]),
        side([0.0, 0.2], [0.0, 0.8]),
        side([HI, 0.8], [1.0, 0.8]),
        side([1.0, 0.8], [1.0, 0.2]),
    ];
    // Its end misses the next use's start (0.0, the seam's other side) by `past`: moved.
    assert_eq!(seated(&mut uses, &CLOSED), vec![0]);
    let UseGeom::Pcurve { curve, .. } = &uses[0].1 else {
        panic!()
    };
    assert_eq!(curve.point(1.0).x, HI);
}
