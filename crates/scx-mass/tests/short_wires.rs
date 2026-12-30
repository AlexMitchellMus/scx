// Written for solidcorex. Apache-2.0.
//! The length of a wire that is one spline piece, over a range of two floats (t2 1385P). At five even
//! places the wire lies on the axis it leaves by up to 1.3 mm in between, so no such places tell
//! that it runs at all: 6.435 mm were measured as 0.000244 and said to be within 1e-3.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_brep::record::{EdgeGeom, EdgeShape, ShellRecord, VertexRecord};
use scx_brep::{Brep, Document, Draft, RegionId};
use scx_curve::Curve;
use scx_mass::{Estimate, MassError, RelAccuracy, edge_length};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve};

const Y: [f64; 9] = [0.0, 0.0, 15.0, -40.0, 52.0, -40.0, 15.0, 0.0, 0.0];

/// The wire over `[lo, hi]`: `x` even up to 1 / 4096, `y` the numbers above times `size`.
fn wire((lo, hi): (f64, f64), size: f64) -> Brep {
    let points: Vec<[f64; 3]> = (0..9)
        .map(|i| [i as f64 / 32768.0, Y[i] * size, 0.0])
        .collect();
    let knots = [vec![lo; 9], vec![hi; 9]].concat();
    let curve = NurbsCurve::new(KnotVector::new(8, knots).unwrap(), points, None).unwrap();
    let mut d = Draft::new();
    let ends = [0.0, 8.0 / 32768.0].map(|x| {
        d.add_vertex(VertexRecord::new(Point3::new(x, 0.0, 0.0)))
            .unwrap()
    });
    let shape = EdgeShape::Curve {
        curve: Curve::Nurbs(Arc::new(curve)),
        interval: Extent1d::new(lo, hi).unwrap(),
    };
    let edge = d.add_edge(EdgeGeom::new(shape, ends)).unwrap();
    let mut shell = ShellRecord::new(RegionId::OUTSIDE);
    shell.wires = vec![edge];
    d.add_shell(shell).unwrap();
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// The wire's length from its closed form, `y` 8960 s^2 (1 - s)^2 (s - 1/2)^2 (s - 1/4) (s - 3/4),
/// by Simpson's rule on 200,000 steps.
fn truth(size: f64) -> f64 {
    let speed = |s: f64| {
        // s (1 - s) (s - 1/2) = q, its square times w = (s - 1/4) (s - 3/4)
        let (q, w) = (s * (1.0 - s) * (s - 0.5), (s - 0.25) * (s - 0.75));
        let dq = -3.0 * s * s + 3.0 * s - 0.5;
        let dy = 8960.0 * size * (2.0 * q * dq * w + q * q * (2.0 * s - 1.0));
        let dx = 1.0 / 4096.0;
        (dx * dx + dy * dy).sqrt()
    };
    let n = 200_000;
    let sum: f64 = (0..=n)
        .map(|i| {
            let weight = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            weight * speed(i as f64 / n as f64)
        })
        .sum();
    sum / (3.0 * n as f64)
}

fn length(b: &Brep, asked: f64, budget: &mut Budget) -> Result<Estimate, MassError> {
    let e = b.edges().next().unwrap();
    edge_length(e, RelAccuracy::new(asked).unwrap(), budget, &Stop::new())
}

fn narrow() -> (f64, f64) {
    (1.0, 1.0 + 2.0 * f64::EPSILON)
}

/// The lengths are the closed form's, but for one: past the size 2^20 asked 1e-9
/// ([`a_turn_past_the_outermost_node_is_missed`]) the narrow wire is held to the wide one alone.
#[test]
fn a_wire_over_two_floats_is_as_long_as_over_a_unit() {
    assert_eq!(narrow().1.to_bits() - narrow().0.to_bits(), 2);
    assert!((truth(1.0) - 6.4351463).abs() < 1e-6, "{}", truth(1.0));
    for size in [1.0, 1_048_576.0] {
        let want = truth(size);
        for asked in [1e-3, 1e-6, 1e-9] {
            let [wide, thin] = [(0.0, 1.0), narrow()].map(|range| {
                let l = length(&wire(range, size), asked, &mut Budget::unlimited()).unwrap();
                let near = (l.value - want).abs() <= asked * want;
                let missed = size > 1.0 && asked < 1e-8;
                assert!(
                    l.reached && (near || missed),
                    "{range:?} by {size} at {asked}: {l:?} for {want}"
                );
                l
            });
            assert!(
                (wide.value - thin.value).abs() <= asked * want,
                "{size} at {asked}: {thin:?} and over a unit {wide:?}"
            );
        }
    }
}

/// A miss as it is, over a whole unit and older than the short spans: where a wire all but stops and
/// turns back between a piece's end and the rule's outermost node, both rules see it run on, and
/// neither the length's error nor `reached` tells. The turn at 0.3358 lies so in [0.328125,
/// 0.3359375]. Whoever finds it turns this test round.
#[test]
fn a_turn_past_the_outermost_node_is_missed() {
    let size = 1_048_576.0;
    let b = wire((0.0, 1.0), size);
    let l = length(&b, 1e-9, &mut Budget::unlimited()).unwrap();
    let off = (l.value - truth(size)).abs();
    assert!(
        l.reached && off > 1000.0 * l.error && off < 1e-6 * l.value,
        "{off}: {l:?}"
    );
}

/// What looks at the spans is paid before it is done: with any less than the whole work there is no
/// length, and with none the look is refused before the rule is.
#[test]
fn a_short_grant_ends_before_the_length() {
    let b = wire(narrow(), 1.0);
    let mut all = Budget::unlimited();
    length(&b, 1e-3, &mut all).unwrap();
    for limit in 0..all.used() {
        let mut budget = Budget::new(limit);
        let l = length(&b, 1e-3, &mut budget);
        assert!(
            matches!(l, Err(MassError::Exhausted { .. })),
            "{limit}: {l:?}"
        );
        // a piece of the 7-point rule is charged 7
        assert!(limit > 0 || budget.used() < 7, "{}", budget.used());
    }
    let mut budget = Budget::new(all.used());
    length(&b, 1e-3, &mut budget).unwrap();
}
