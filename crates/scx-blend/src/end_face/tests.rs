// Written for solidcorex. Apache-2.0.
//! The end-face mitre's refusal names and side-edge reach (the pin's
//! `end_face_mitre::classify` and `rail_end_on_side_edge`).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::sync::Arc;

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId, VertexId};
use scx_num::cert::{Basis, Recorded};
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::Point3;

use super::{EndFaceStep, not_crossing, side_reach};

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn poly(c: &[Point3], rings: &[&[usize]]) -> Brep {
    scx_make::polyhedron(c, rings, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

/// The edge of `b` from `s` to `t` (either way) and the vertex at `s`.
fn edge(b: &Brep, s: Point3, t: Point3) -> (EdgeId, VertexId) {
    let near = |a: Point3, q: Point3| (a - q).length() < 1e-9;
    let e = b
        .edges()
        .find(|e| {
            let (x, y) = (e.start().point(), e.end().point());
            (near(x, s) && near(y, t)) || (near(x, t) && near(y, s))
        })
        .unwrap();
    let v = if near(e.start().point(), s) {
        e.start().id()
    } else {
        e.end().id()
    };
    (e.id(), v)
}

/// A prism 4 x 4 x 1 whose top's front edge is two edges in one line, meeting at (2, 0, 1).
fn split_front() -> Brep {
    let c = [
        p(0.0, 0.0, 0.0), // 0
        p(4.0, 0.0, 0.0), // 1
        p(4.0, 4.0, 0.0), // 2
        p(0.0, 4.0, 0.0), // 3
        p(0.0, 0.0, 1.0), // 4
        p(2.0, 0.0, 1.0), // 5: the vertex in the line
        p(4.0, 0.0, 1.0), // 6
        p(4.0, 4.0, 1.0), // 7
        p(0.0, 4.0, 1.0), // 8
    ];
    poly(
        &c,
        &[
            &[0, 3, 2, 1],
            &[4, 5, 6, 7, 8],
            &[0, 1, 6, 5, 4],
            &[1, 2, 7, 6],
            &[2, 3, 8, 7],
            &[3, 0, 4, 8],
        ],
    )
}

/// The pin's `EndFaceMitreRailsRunOn`: blended edges that run on into each other at the
/// vertex (parallel tangents, leaving it in opposite senses).
#[test]
fn edges_in_one_line_are_named_run_on() {
    let b = split_front();
    let (a, v) = edge(&b, p(2.0, 0.0, 1.0), p(0.0, 0.0, 1.0));
    let (c, _) = edge(&b, p(2.0, 0.0, 1.0), p(4.0, 0.0, 1.0));
    assert_eq!(not_crossing(&b, [a, c], v), EndFaceStep::RailsRunOn);
    assert_eq!(not_crossing(&b, [c, a], v), EndFaceStep::RailsRunOn);
}

/// Any other pair: the pin's `EndFaceMitreRailsDoNotCrossAhead`.
#[test]
fn edges_at_an_angle_are_named_not_crossing() {
    let b = split_front();
    let (a, v) = edge(&b, p(4.0, 0.0, 1.0), p(2.0, 0.0, 1.0));
    let (c, _) = edge(&b, p(4.0, 0.0, 1.0), p(4.0, 4.0, 1.0));
    assert_eq!(not_crossing(&b, [a, c], v), EndFaceStep::RailsDoNotCross);
}

/// The pin's `rail_end_on_side_edge` reach: the vertex reach, or a side edge's recorded
/// accuracy where that is larger (`tol.max(zone_tol3d(edge tolerance))`).
#[test]
fn a_tolerant_side_edge_widens_the_reach_to_its_accuracy() {
    let b = split_front();
    let (e, _) = edge(&b, p(4.0, 0.0, 0.0), p(4.0, 0.0, 1.0));
    let reach = 4e-7;
    assert_eq!(side_reach(&b, e, reach), reach);
    let mut d = b.edit();
    let loose = Accuracy::new(Length::from_mm(1e-4)).unwrap();
    d.edge_mut(e).unwrap().accuracy = Some(Arc::new(Recorded {
        acc: loose,
        basis: Basis::Stated,
    }));
    let (t, _) = d.finish(&Document::default()).unwrap();
    assert_eq!(side_reach(&t, e, reach), 1e-4);
    assert_eq!(side_reach(&t, e, 1e-3), 1e-3);
}
