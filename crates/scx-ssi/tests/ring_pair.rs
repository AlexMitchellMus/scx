// Written for solidcorex. Apache-2.0.
//! PF2205: a ring torus and its translate square to its axis (a sweep's copies), against
//! the closed form (`general::ring_pair`): every branch's points lie within its claim of
//! both tori, every closed-form point inside the extents lies within a branch's claim, and
//! the four tangent nodes each join four branch ends.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::float_cmp,
    clippy::indexing_slicing
)]

mod common;

use core::f64::consts::TAU;

use common::{Side, frame, p, torus, v};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, hypot, sin};
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::Point3;
use scx_ssi::general::{End, Ends, NodeKind};
use scx_ssi::{Answer, intersect};

const TOL: f64 = 1e-6;
const BIG: f64 = 10.0;
const SMALL: f64 = 2.0;

fn ask(a: &Side, b: &Side) -> Answer {
    let acc = Accuracy::new(Length::from_mm(TOL)).unwrap();
    let res = Resolution::new(Length::from_mm(TOL)).unwrap();
    intersect(
        &a.surface,
        &a.extent,
        &b.surface,
        &b.extent,
        [acc, acc],
        res,
        res.approx(),
        &mut Budget::new(2_000_000),
        &Stop::new(),
    )
    .unwrap()
}

fn ring_at(x: f64, sense: Sense) -> Side {
    let f = frame(p(x, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    torus(f, BIG, SMALL, sense, [0.0, TAU], [0.0, TAU])
}

fn on_ring(q: Point3, x: f64) -> f64 {
    (hypot(hypot(q.x - x, q.y) - BIG, q.z) - SMALL).abs()
}

/// The closed form's points, both families and both sides, for centres `0` and `2 c`.
fn truth(c: f64) -> Vec<Point3> {
    let mut out = Vec::new();
    for k in [0.0, BIG * SMALL / c] {
        for i in 0..720 {
            let t = TAU * f64::from(i) / 720.0;
            let x = k * cos(t);
            let rho = BIG + SMALL * cos(t);
            let yy = (rho - x - c) * (rho + x + c);
            assert!(yy > 0.0);
            for s in [1.0, -1.0] {
                out.push(p(c + x, s * yy.sqrt(), SMALL * sin(t)));
            }
        }
    }
    out
}

fn seg_dist(q: Point3, a: Point3, b: Point3) -> f64 {
    let d = b - a;
    let l = d.dot(d);
    let s = if l == 0.0 {
        0.0
    } else {
        ((q - a).dot(d) / l).clamp(0.0, 1.0)
    };
    (a + d * s - q).length()
}

fn check(name: &str, h: f64, sense: Sense) {
    let (a, b) = (ring_at(0.0, Sense::Forward), ring_at(h, sense));
    let ans = ask(&a, &b);
    assert_eq!(
        format!("{ans:?}"),
        format!("{:?}", ask(&a, &b)),
        "{name}: not deterministic"
    );
    let Answer::Traced(t) = ans else {
        panic!("{name}: {ans:?}")
    };
    let polys: Vec<(Vec<Point3>, f64)> = t
        .branches
        .iter()
        .map(|br| {
            let claim = br.certificate.curve.to_surfaces().mm();
            assert!(claim <= TOL, "{name}: claim {claim}");
            let pts: Vec<Point3> = br
                .curve
                .points()
                .iter()
                .map(|q| p(q[0], q[1], q[2]))
                .collect();
            for q in &pts {
                for (x, side) in [(0.0, "first"), (h, "second")] {
                    let d = on_ring(*q, x);
                    assert!(d <= claim.max(1e-9), "{name}: off the {side} torus {d}");
                }
            }
            (pts, claim)
        })
        .collect();
    for q in truth(0.5 * h) {
        let near = polys
            .iter()
            .map(|(pts, claim)| {
                pts.windows(2)
                    .map(|w| seg_dist(q, w[0], w[1]))
                    .fold(f64::INFINITY, f64::min)
                    - claim
            })
            .fold(f64::INFINITY, f64::min);
        assert!(
            near <= 1e-9,
            "{name}: truth point {q:?} {near} past every claim"
        );
    }
    // the four tangent nodes, each where four branch ends meet
    let c = 0.5 * h;
    let y = ((BIG - c) * (BIG + c)).sqrt();
    let crossing: Vec<usize> = (0..t.nodes.len())
        .filter(|&i| t.nodes[i].kind == NodeKind::Crossing)
        .collect();
    assert_eq!(crossing.len(), 4, "{name}: {:?}", t.nodes);
    for &k in &crossing {
        let n = t.nodes[k].point;
        let near = [y, -y]
            .iter()
            .flat_map(|&yy| [SMALL, -SMALL].map(|z| (n - p(c, yy, z)).length()))
            .fold(f64::INFINITY, f64::min);
        assert!(near <= 1e-12, "{name}: node {n:?}");
        let ends = t
            .branches
            .iter()
            .flat_map(|br| match br.ends {
                Ends::Open { start, end } => vec![start, end],
                Ends::Closed => vec![],
            })
            .filter(|e| *e == End::Node(k))
            .count();
        assert_eq!(ends, 4, "{name}: node {k}");
    }
}

/// Copies `h = 5` apart (`c = 2.5`, between `r` and `R - r`): two loops on the bisector
/// plane and two through the tubes' far sides, meeting in four tangent nodes.
#[test]
fn a_torus_and_its_translate() {
    check("h5", 5.0, Sense::Forward);
}

/// The second copy reversed, and further apart: the same curves.
#[test]
fn reversed_and_further() {
    check("h11 reversed", 11.0, Sense::Reversed);
}
