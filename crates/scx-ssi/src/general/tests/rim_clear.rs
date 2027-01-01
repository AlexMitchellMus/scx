// Written for solidcorex. Apache-2.0.
//! A round's rim on its support's plane, a rounding or more off it (row PF13152): no point of the
//! round is on the plane, and along the rim the two are within the coincidence, so they touch there as
//! they do where the rim lies in the plane to the last place.
//!
//! The round is `z = lift + 5 (1 - v)^2`, 10 long, with its rim `v = 1` at the height `lift` over the
//! plane `z = 0`, where it starts level.

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Resolution, coincident};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Plane, Surface};

use super::super::{Traced, intersect};
use super::{frame, mm};
use crate::SsiError;
use crate::analytic::Contact;

const TOL: f64 = 1e-5;

/// The round, its rim through the heights `lifts` at even steps over its length.
fn round(lifts: &[f64]) -> (Surface, Extent2d) {
    let n = lifts.len();
    let at = |i: usize| i as f64 / (n - 1) as f64;
    let pts = (0..n)
        .zip(lifts)
        .map(|(i, h)| (10.0 * at(i), *h))
        .flat_map(|(x, h)| [[x, 5.0, h + 5.0], [x, 2.5, h], [x, 0.0, h]])
        .collect();
    let inner = (0..n).map(at);
    let knots = [0.0].into_iter().chain(inner).chain([1.0]).collect();
    let s = NurbsSurface::new(
        KnotVector::new(1, knots).unwrap(),
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        Net::new(n, 3, pts).unwrap(),
        None,
    )
    .unwrap();
    let e = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    (Surface::Nurbs(Arc::new(s)), e)
}

fn with_plane(
    lifts: &[f64],
    swapped: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Traced, SsiError> {
    let net = round(lifts);
    let flat = Plane::new(frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]));
    let flat = (
        Surface::Plane(flat),
        Extent2d::from_bounds(-20.0, -20.0, 20.0, 20.0).unwrap(),
    );
    let [(a, ae), (b, be)] = if swapped {
        [&flat, &net]
    } else {
        [&net, &flat]
    };
    let res = Resolution::new(mm(TOL)).unwrap();
    let acc = [Accuracy::new(mm(TOL)).unwrap(); 2];
    let within = coincident(res, acc[0], acc[1]);
    intersect(a, ae, b, be, acc, res, within, budget, stop)
}

/// The stretch of `x` the one tangent curve of the answer runs over, along `y = 0`.
fn touched(lifts: &[f64], swapped: bool) -> [f64; 2] {
    let t = with_plane(lifts, swapped, &mut Budget::unlimited(), &Stop::new())
        .unwrap_or_else(|e| panic!("{lifts:?} {swapped}: {e}"));
    assert_eq!(t.branches.len(), 1, "{lifts:?} {swapped}");
    let b = &t.branches[0];
    assert_eq!(b.contact(), Contact::Tangent, "{lifts:?} {swapped}");
    let ends = [b.curve.points().first(), b.curve.points().last()].map(|p| *p.unwrap());
    for [_, y, z] in ends {
        assert!(y.abs() <= 1e-3 && z.abs() <= TOL, "{lifts:?}: {y} {z}");
    }
    let [[p, ..], [q, ..]] = ends;
    [p.min(q), p.max(q)]
}

#[test]
fn a_rim_within_the_coincidence_of_the_plane_touches_it_all_along() {
    for lift in [-3e-12, 0.0, 3e-12, 1e-9, 5e-6, 9e-6] {
        for swapped in [false, true] {
            let [from, to] = touched(&[lift; 2], swapped);
            assert!(
                from.abs() < 1e-6 && (to - 10.0).abs() < 1e-6,
                "{lift}: {from} {to}"
            );
        }
    }
}

#[test]
fn a_rim_past_the_coincidence_is_clear_of_the_plane() {
    for lift in [1.2e-5, 1e-3] {
        for swapped in [false, true] {
            let t =
                with_plane(&[lift; 2], swapped, &mut Budget::unlimited(), &Stop::new()).unwrap();
            assert!(t.branches.is_empty() && t.touches.is_empty(), "{lift}");
        }
    }
}

/// The rim is level to x = 5 and sinks from there to 1e-3 under the plane at x = 10: the round touches
/// the plane up to 5 and crosses it past there, along `y = 5 sqrt(depth / 5)`, whether the level part
/// lies in the plane or a rounding over it.
#[test]
fn a_rim_a_rounding_off_beside_a_part_that_crosses() {
    for lift in [0.0, 3e-12] {
        for swapped in [false, true] {
            let what = format!("{lift} {swapped}");
            let t = with_plane(
                &[lift, lift, -1e-3],
                swapped,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap_or_else(|e| panic!("{what}: {e}"));
            let past = t.branches.iter().flat_map(|b| b.curve.points());
            let far = past.fold([0.0; 3], |m: [f64; 3], p| if p[0] > m[0] { *p } else { m });
            let y = 5.0 * (1e-3_f64 / 5.0).sqrt();
            assert!((far[0] - 10.0).abs() < 1e-6, "{what}: {far:?}");
            assert!((far[1] - y).abs() < 5e-4, "{what}: {far:?} {y}");
            let meets = |c: Contact| t.branches.iter().any(|b| b.contact() == c);
            assert!(
                meets(Contact::Tangent) && meets(Contact::Transversal),
                "{what}"
            );
        }
    }
}

/// The work is paid for before it is done: the exact grant gives the answer, one unit less and a stop
/// come out as themselves.
#[test]
fn the_search_along_the_rim_is_paid_for_and_stops() {
    let ask = |units: u64| {
        let mut budget = Budget::new(units);
        let out = with_plane(&[3e-12; 2], false, &mut budget, &Stop::new());
        (out, budget.used())
    };
    let (out, spent) = ask(u64::MAX);
    assert!(out.is_ok() && spent > 0);
    assert!(ask(spent).0.is_ok());
    assert!(matches!(ask(spent - 1).0, Err(SsiError::Budget(_))));
    let stop = Stop::new();
    stop.set();
    let out = with_plane(&[3e-12; 2], false, &mut Budget::unlimited(), &stop);
    assert!(matches!(out, Err(SsiError::Stopped)));
}
