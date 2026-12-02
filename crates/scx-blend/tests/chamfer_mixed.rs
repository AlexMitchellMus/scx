// Written for solidcorex. Apache-2.0.
//! Three chamfers of both convexities mitred at a vertex (row `BL22b`; the pin's #23136
//! mitre, solidcore #23152). The L block of the pin's test: `40 x 30 x 20` less the notch
//! `x > 20, y > 15`; at its top inside corner `V = (20, 15, 20)` the upright edge is concave
//! (chamfer `c`) and the two top edges convex (`a` along `x`, `b` along `y`). The top's angle
//! at `V` is reflex, so the convex chamfers' rails on it lie on the far side of their edges
//! from the other edge. The corner is the concave chamfer's wedge added and the convex ones'
//! taken off, their planes running on over the wedge until all three meet in one point `M`.
//! In `V`'s frame (`u = x - 20`, `v = y - 15`, `w = 20 - z`) the wedge adds `10 c^2` and the
//! convex planes `v = w - a` and `u = w - b` take off what lies above both, down to `M` at
//! `w = (a + b + c) / 2` (the pin's closed forms):
//!
//! - `c = a = b = s = 2`: `18000 - 15 s^2 / 2 - 11 s^3 / 12` = 17962.6667, 11 faces;
//! - `3, 1, 2`: `18000 + 90 - 49` = 18041, 11 faces;
//! - `0.5, 1, 2`: `M` leaves the concave chamfer's rails, refused; the chamfer of 2 fits up
//!   to `a + c` = 1.5.
//!
//! A facet asked there is refused, as the pin refuses it.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, ChamferCorner, CornerKind, InsertError, Size, blend_with,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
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

fn block(o: [f64; 3], s: [f64; 3]) -> Brep {
    let frame = Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_make::block(&frame, s.map(mm), &Document::default())
        .unwrap()
        .body
}

/// The edge of `b` through `p`: a sample of its line within half a step of `p`, `p` not at
/// either end.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    let n = 400;
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let at = |i: u32| {
                    curve.point(interval.min() + interval.length() * f64::from(i) / f64::from(n))
                };
                let step = (1..=n)
                    .map(|i| (at(i) - at(i - 1)).length())
                    .fold(0.0, f64::max);
                (2..n - 1).any(|i| (at(i) - p).length() <= 0.51 * step + 1e-9)
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap_or_else(|| panic!("no edge at {p:?}"))
        .id()
}

/// The L block and its edges at the top inside corner: upright, along `x`, along `y`.
fn l_block() -> (Brep, [EdgeId; 3]) {
    let blk = block([0.0, 0.0, 0.0], [40.0, 30.0, 20.0]);
    let notch = block([20.0, 15.0, -1.0], [21.0, 16.0, 22.0]);
    let l = with_cx(|cx| boolean(&blk, &notch, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let up = edge_at(&l, [20.0, 15.0, 10.0]);
    let ex = edge_at(&l, [30.0, 15.0, 20.0]);
    let ey = edge_at(&l, [20.0, 22.5, 20.0]);
    (l, [up, ex, ey])
}

fn chamfered(
    l: &Brep,
    [up, ex, ey]: [EdgeId; 3],
    [c, a, b]: [f64; 3],
    opts: &BlendOptions,
) -> Result<Brep, InsertError> {
    let ask = |e: EdgeId, x: f64| BlendAsk {
        edges: vec![e],
        size: Size::Chamfer(Chamfer::Equal(mm(x))),
        section: Section::Chord,
    };
    let asks = [ask(up, c), ask(ex, a), ask(ey, b)];
    with_cx(|cx| blend_with(l, &asks, opts, cx)).map(|d| d.done.body)
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

#[test]
fn a_concave_and_two_convex_chamfers_mitre_at_the_point_their_planes_meet() {
    let (l, edges) = l_block();
    assert!(rel(vol(&l), 18_000.0) < 1e-12);
    let s: f64 = 2.0;
    let equal = 18_000.0 - 15.0 * s * s / 2.0 - 11.0 * fmath::powi(s, 3) / 12.0;
    assert!((equal - 17_962.666_666_666_67).abs() < 1e-9);
    for (sizes, truth) in [([2.0, 2.0, 2.0], equal), ([3.0, 1.0, 2.0], 18_041.0)] {
        let out = chamfered(&l, edges, sizes, &BlendOptions::default())
            .unwrap_or_else(|e| panic!("{sizes:?}: {e:?}"));
        assert_eq!(class(&out), Class::Solid, "{sizes:?}");
        assert_eq!(out.faces().len(), 11, "{sizes:?}");
        let got = vol(&out);
        assert!(rel(got, truth) < 1e-10, "{sizes:?}: {got} against {truth}");
        // the same body again, bit for bit
        let again = chamfered(&l, edges, sizes, &BlendOptions::default()).unwrap();
        assert_eq!(vol(&again).to_bits(), got.to_bits(), "{sizes:?}");
    }
}

#[test]
fn a_convex_chamfer_wider_than_the_others_allow_is_refused_with_its_fit() {
    let (l, [up, ex, ey]) = l_block();
    match chamfered(&l, [up, ex, ey], [0.5, 1.0, 2.0], &BlendOptions::default()) {
        Err(InsertError::TooLarge { edge, fits }) => {
            assert_eq!(edge, ey);
            assert!(fits < 1.5 && fits > 1.5 - 1e-4, "{fits}");
        }
        other => panic!("{:?}", other.map(|b| b.faces().len())),
    }
}

#[test]
fn a_facet_of_chamfers_of_both_convexities_is_refused() {
    let (l, edges) = l_block();
    let facet = BlendOptions {
        chamfer_corner: ChamferCorner::Facet,
        ..BlendOptions::default()
    };
    match chamfered(&l, edges, [2.0, 2.0, 2.0], &facet) {
        Err(InsertError::Corner {
            kind: CornerKind::Meet { bend: None },
            ..
        }) => {}
        other => panic!("{:?}", other.map(|b| b.faces().len())),
    }
}
