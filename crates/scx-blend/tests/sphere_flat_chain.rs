// Written for solidcorex. Apache-2.0.
//! The pin's #26026 (#17379) test `sphere_cut_flats_chain_over_torus_end_curves_builds_corner_balls`:
//! a ball of radius 20 less z > 10 and less x < -17.08, its side flat's rim rounded 1, then the
//! z = 10 chain rounded 1 over the first round's two end curves, which are torus arcs.
//!
//! The body is convex and every edge ends up rounded 1, so both orders (the side's rim first,
//! then the top's chain; or every edge at once) are the inner body, the ball of radius 19 less
//! z > 9 and less x < -16.08, grown by 1: Steiner's volume `V + S + M + 4/3 π` with its volume,
//! area and mean curvature. The inner body has two corners, where the two flats meet the
//! sphere, so each order has a ball of radius 1 about each,
//! `C = (-16.08, ±sqrt(19^2 - 16.08^2 - 9^2), 9)`. (The pin checks the sequential volume
//! against the one-fillet volume to 1e-8 and the balls to 1e-9; this checks both against
//! Steiner's.)

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

/// The ball's radius, the round's, the top cut's height and the side cut's place.
const BIG: f64 = 20.0;
const R: f64 = 1.0;
const TOP: f64 = 10.0;
const SIDE: f64 = -17.08;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn frame(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The block from `lo` to `hi`.
fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    with_cx(|cx| {
        scx_make::block(
            &frame(lo),
            [mm(hi[0] - lo[0]), mm(hi[1] - lo[1]), mm(hi[2] - lo[2])],
            cx,
        )
    })
    .unwrap()
    .body
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The ball less z > 10 and less x < -17.08 (the pin's `make_part`).
fn part() -> Brep {
    let ball = with_cx(|cx| scx_make::sphere(&frame([0.0; 3]), mm(BIG), cx))
        .unwrap()
        .body;
    let topped = cut(&ball, &block([-30.0, -30.0, TOP], [30.0, 30.0, 30.0]));
    cut(&topped, &block([-37.08, -30.0, -30.0], [SIDE, 30.0, 30.0]))
}

/// The edges every point of which (ends and middle) `on` takes.
fn edges_where(body: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            [interval.min(), interval.mid(), interval.max()]
                .iter()
                .all(|t| on(curve.point(*t)))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The side flat's rim below the top (the pin's `side_arc_edges`).
fn side_rim(body: &Brep) -> Vec<EdgeId> {
    let on = edges_where(body, |q| (q.x - SIDE).abs() < 1e-6);
    on.into_iter()
        .filter(|&e| {
            let EdgeShape::Curve { curve, interval } = body.edge(e).unwrap().shape() else {
                return false;
            };
            curve.point(interval.mid()).z < TOP - 0.1
        })
        .collect()
}

/// The edges on the top flat (the pin's `convex_edges_on_z_plane`: all are convex here).
fn top_chain(body: &Brep) -> Vec<EdgeId> {
    edges_where(body, |q| (q.z - TOP).abs() < 1e-6)
}

/// `body` with `edges` rounded `R` in one ask.
fn rounded(body: &Brep, edges: Vec<EdgeId>, what: &str) -> Brep {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(R)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(body, &[ask], cx))
        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
        .done
        .body
}

/// Simpson's rule on `n` (even) steps.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: u32) -> f64 {
    let h = (b - a) / f64::from(n);
    let mut s = f(a) + f(b);
    for i in 1..n {
        s += f(a + h * f64::from(i)) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    s * h / 3.0
}

/// The area a disc of radius `rho` loses past a chord `d` from its centre.
fn segment(rho: f64, d: f64) -> f64 {
    if rho <= d {
        0.0
    } else {
        rho * rho * fmath::acos(d / rho) - d * (rho * rho - d * d).sqrt()
    }
}

/// Steiner's volume of the inner body (module docs) grown by `R`.
fn steiner() -> f64 {
    let big = BIG - R;
    let (top, side) = (TOP - R, -(SIDE + R));
    let rho = |z: f64| (big * big - z * z).sqrt();
    // below `low` the side flat takes nothing; above it the section loses a segment, whose
    // angle goes as the root of z - low: in s, z = low + s^2, it is smooth
    let low = -(big * big - side * side).sqrt();
    let over = |f: &dyn Fn(f64) -> f64| {
        simpson(|s| f(low + s * s) * 2.0 * s, 0.0, (top - low).sqrt(), 4000)
    };
    let below_v = PI * (big * big * (low + big) - (low * low * low + big * big * big) / 3.0);
    let v = below_v + over(&|z| PI * rho(z) * rho(z) - segment(rho(z), side));
    // the sphere's zone: big dz dphi, the side flat taking 2 acos(side / rho) of phi
    let ball = 2.0 * PI * big * (low + big)
        + over(&|z| big * (2.0 * PI - 2.0 * fmath::acos(side / rho(z))));
    let (rho_top, rho_side) = (rho(top), -low);
    let top_face = PI * rho_top * rho_top - segment(rho_top, side);
    let side_face = PI * rho_side * rho_side - segment(rho_side, top);
    let s = ball + top_face + side_face;
    // the edges, each its exterior angle times half its length
    let top_rim = fmath::acos(top / big) * rho_top * (2.0 * PI - 2.0 * fmath::acos(side / rho_top));
    let side_rim =
        fmath::acos(side / big) * rho_side * (2.0 * PI - 2.0 * fmath::acos(top / rho_side));
    let line = PI / 2.0 * 2.0 * (rho_side * rho_side - top * top).sqrt();
    let m = ball / big + (top_rim + side_rim + line) / 2.0;
    v + s * R + m * R * R + 4.0 / 3.0 * PI * R * R * R
}

/// One checked solid of Steiner's volume to 1e-10, sampled nowhere, with one ball of radius
/// `R` about each corner.
fn judge(body: &Brep, what: &str, want: f64) {
    let class = with_cx(|cx| scx_check::check(body, cx, Scope::Full).unwrap().class);
    assert_eq!(class, Class::Solid, "{what}");
    let owed: Vec<_> = scx_brep::op::sampled_warnings(body)
        .into_iter()
        .filter_map(|w| match w.kind {
            WarningKind::Sampled { owed } => Some(owed),
            _ => None,
        })
        .collect();
    let v = volume(
        body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!(
        (v - want).abs() <= 1e-10 * want,
        "{what}: volume {v}, want {want} (owed {owed:?})"
    );
    assert!(owed.is_empty(), "{what}: sampled, owing {owed:?}");
    let (top, side) = (TOP - R, SIDE + R);
    let y = ((BIG - R) * (BIG - R) - side * side - top * top).sqrt();
    for c in [-y, y].map(|y| Point3::new(side, y, top)) {
        let n = body
            .faces()
            .filter(|f| {
                matches!(f.surface(), Surface::Sphere(s)
                    if (s.frame().origin() - c).length() < 1e-9 && s.radius().mm() == R)
            })
            .count();
        assert_eq!(n, 1, "{what}: balls about {c:?}");
    }
}

#[test]
fn a_chain_over_a_round_s_torus_end_curves_ends_on_corner_balls() {
    let want = steiner();
    let body = part();

    let mut all = top_chain(&body);
    all.extend(side_rim(&body));
    judge(&rounded(&body, all, "at once"), "at once", want);

    let rim = side_rim(&body);
    assert!(!rim.is_empty(), "the side flat's rim");
    let first = rounded(&body, rim, "the side's rim");
    let chain = top_chain(&first);
    // the short line, the side round's two torus end curves and the sphere's rim
    assert!(chain.len() >= 4, "the top chain: {}", chain.len());
    judge(&rounded(&first, chain, "the top chain"), "in turn", want);
}
