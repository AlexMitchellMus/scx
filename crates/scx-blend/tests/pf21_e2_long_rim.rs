// Written for solidcorex. Apache-2.0.
//! PM1-4-e2 (solidcore #23496, #22590): rounding a rim of 426 edges finishes. The pin's band
//! check boxed every edge round the whole rim's curve and tested every pair; here the plan
//! reads each edge on its own, and the round of a rim of 426 straight edges builds at once
//! with the closed-form volume.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::disallowed_methods
)]

use core::f64::consts::PI;
use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

/// A regular `n`-gon prism of circumradius 100 and height 10, its corners on the circle.
fn prism(n: usize) -> Brep {
    let mut corners = Vec::new();
    for z in [0.0, 10.0] {
        for i in 0..n {
            let a = 2.0 * PI * i as f64 / n as f64;
            corners.push(Point3::new(100.0 * fmath::cos(a), 100.0 * fmath::sin(a), z));
        }
    }
    let mut rings: Vec<Vec<usize>> = vec![(0..n).rev().collect(), (n..2 * n).collect()];
    for i in 0..n {
        let j = (i + 1) % n;
        rings.push(vec![i, j, n + j, n + i]);
    }
    scx_make::polyhedron(
        &corners,
        &rings,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// The top rim of 426 edges, rounded 0.3: the walls, the two caps and one round a rim edge,
/// closed and valid, the volume the prism less the round's section along the perimeter (the
/// corners between edges turn 0.84 degrees, so the ends add under 3e-8 of the volume).
#[test]
fn a_rim_of_426_edges_rounds() {
    let (n, r) = (426usize, 0.3);
    let b = prism(n);
    let top: Vec<EdgeId> = b
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                curve.point(interval.min()).z > 9.9 && curve.point(interval.max()).z > 9.9
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(top.len(), n);
    let ask = BlendAsk {
        edges: top,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let out = with_cx(|cx| blend(&b, &[ask], cx)).unwrap().done.body;
    assert_eq!(class(&out), Class::Solid);
    assert_eq!(out.faces().count(), 2 + 2 * n);
    let side = 2.0 * 100.0 * fmath::sin(PI / n as f64);
    let area = 0.5 * n as f64 * 100.0 * 100.0 * fmath::sin(2.0 * PI / n as f64);
    let want = area * 10.0 - n as f64 * side * r * r * (1.0 - PI / 4.0);
    let got = vol(&out);
    assert!((got - want).abs() / want < 1e-7, "{got} against {want}");
}
