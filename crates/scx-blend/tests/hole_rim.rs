// Written for solidcorex. Apache-2.0.
//! The top rim of an elliptic hole cut through a plate, rounded or chamfered all round
//! (row `BL31c`'s truth). The cut makes the rim a traced intersection curve, a cubic of
//! thousands of short spans: the march over it must see the spine's derivatives over a
//! step as tightly as they vary, not as the interval evaluator's per-knot dependency
//! widens them (research 80, `BL31c as built`).
//!
//! The volume is a closed form (Pappus along a planar spine): a section of area `A` whose
//! centroid stands `c` in from the edge, swept around a closed edge of length `L` in its
//! normal planes, removes `A (L + 2 pi c)` where the material lies outside the closed
//! curve, as around a hole (the centroid's path is the parallel curve `c` outside):
//!
//! - a round `r`: the spandrel, `A = r² (1 - pi/4)`, `c = r (10 - 3 pi) / (3 (4 - pi))`;
//! - an equal chamfer `d`: the triangle, `A = d²/2`, `c = d/3`.
//!
//! `L` is the ellipse's perimeter, the trapezoid rule over its whole turn (a periodic
//! analytic integrand, so the rule converges geometrically; 4096 points reach rounding).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

/// The hole's half axes and the plate's thickness; the plate is 30 by 20.
const A: f64 = 6.0;
const B: f64 = 3.0;
const H: f64 = 4.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn extruded(segs: Vec<Segment>, z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(z0), mm(z1)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The plate `[-15, 15] x [-10, 10] x [0, H]` less the elliptic prism
/// `x²/A² + y²/B² <= 1` run through it.
fn plate() -> Brep {
    let corners = [[-15.0, -10.0], [15.0, -10.0], [15.0, 10.0], [-15.0, 10.0]];
    let block = extruded(
        (0..4)
            .map(|i| {
                let (a, b) = (corners[i], corners[(i + 1) % 4]);
                Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
            })
            .collect(),
        0.0,
        H,
    );
    let c = Point2::new(0.0, 0.0);
    let ends = [
        Point2::new(A, 0.0),
        Point2::new(0.0, B),
        Point2::new(-A, 0.0),
        Point2::new(0.0, -B),
    ];
    let hole = extruded(
        (0..4)
            .map(|i| {
                Segment::ellipse(
                    c,
                    Vec2::new(A, 0.0),
                    B / A,
                    [ends[i], ends[(i + 1) % 4]],
                    Sense::Forward,
                )
            })
            .collect(),
        -1.0,
        H + 2.0,
    );
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&block, &hole, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body
}

/// The hole's top rim: the edges at `z = H` within the ellipse's reach.
fn rim(body: &Brep) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            [interval.min(), interval.mid(), interval.max()]
                .iter()
                .all(|t| {
                    let p = curve.point(*t);
                    (p.z - H).abs() < 1e-9 && p.x.abs() < A + 0.01 && p.y.abs() < B + 0.01
                })
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn perimeter() -> f64 {
    let n: u32 = 4096;
    let step = 2.0 * PI / f64::from(n);
    (0..n)
        .map(|k| {
            let (s, c) = fmath::sin_cos(step * f64::from(k));
            (A * A * s * s + B * B * c * c).sqrt()
        })
        .sum::<f64>()
        * step
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The plate before the blend: the block less the hole.
fn before() -> f64 {
    30.0 * 20.0 * H - PI * A * B * H
}

/// Blended: a solid that passes the contract.
fn built(body: &Brep, size: &Size, section: Section) -> Brep {
    let asks = [BlendAsk {
        edges: rim(body),
        size: size.clone(),
        section,
    }];
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend_with(body, &asks, &BlendOptions::default(), &mut cx)
        .unwrap()
        .done
        .body;
    let report = scx_check::check(&out, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(&out, &mut cx, Contacts::Refused).unwrap();
    out
}

fn close(got: f64, want: f64, rel: f64) {
    assert!((got - want).abs() <= rel * want.abs(), "{got} != {want}");
}

#[test]
fn the_cut_leaves_the_rim_and_the_plate() {
    let body = plate();
    assert!(!rim(&body).is_empty());
    close(vol(&body), before(), 1e-9);
}

#[test]
fn a_round_on_a_traced_hole_rim_removes_the_pappus_volume() {
    let r = 1.0;
    let area = r * r * (1.0 - PI / 4.0);
    let c = r * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
    let want = before() - area * (perimeter() + 2.0 * PI * c);
    let got = vol(&built(&plate(), &Size::Radius(mm(r)), Section::Circle));
    close(got, want, 1e-6);
}

#[test]
fn an_equal_chamfer_on_a_traced_hole_rim_removes_the_pappus_volume() {
    let d = 1.0;
    let want = before() - 0.5 * d * d * (perimeter() + 2.0 * PI * d / 3.0);
    let got = vol(&built(
        &plate(),
        &Size::Chamfer(Chamfer::Equal(mm(d))),
        Section::Chord,
    ));
    close(got, want, 1e-6);
}
