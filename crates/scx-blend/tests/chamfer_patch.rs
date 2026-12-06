// Written for solidcorex. Apache-2.0.
//! The corner patch of four chamfers whose rails' crossings are skew (row `PF1298`, the pin's
//! `classify_chamfer` corner patch, `chamfer.rs` `corner_patch`), on the pin's square pyramid
//! (`wr697_ball_corner.rs`: base `[-10, 10]^2` at `z = 0`, apex `(0, 0, 10)`, so each apex
//! edge is a 120 degree edge). Each apex edge's chamfer is the pin's ball of radius `r`, which
//! touches each face `r cot 60 = r / sqrt 3` from the edge: here the equal setback `r / sqrt 3`.
//!
//! With the Facet asked, the four crossings skew, the corner is the bilinear patch through them
//! (scx refused it before, row `BL22b`). With the Mitre asked the pin builds the same patch,
//! ignoring the type asked; scx builds the mitre asked (ruled 12-06, docs/12
//! `chamfer-corner-type-ignored-at-skew`), so that case is not asserted here.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, ChamferCorner, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::Surface;
use scx_surface::blend::Section;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// The pin's `create_pyramid(origin, 20, 10)`, and its apex edges towards `(+, +)`, `(-, +)`,
/// `(-, -)` and `(+, -)`.
fn pyramid() -> (Brep, [EdgeId; 4]) {
    let c = [
        p(10.0, 10.0, 0.0),
        p(-10.0, 10.0, 0.0),
        p(-10.0, -10.0, 0.0),
        p(10.0, -10.0, 0.0),
        p(0.0, 0.0, 10.0),
    ];
    let rings: [&[usize]; 5] = [
        &[3, 2, 1, 0],
        &[0, 1, 4],
        &[1, 2, 4],
        &[2, 3, 4],
        &[3, 0, 4],
    ];
    let body = scx_make::polyhedron(&c, &rings, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body;
    let edge = |q: Point3| {
        body.edges()
            .find(|e| {
                let (s, t) = (e.start().point(), e.end().point());
                ((s - c[4]).length() < 1e-9 && (t - q).length() < 1e-9)
                    || ((t - c[4]).length() < 1e-9 && (s - q).length() < 1e-9)
            })
            .map(scx_brep::Edge::id)
            .unwrap()
    };
    let edges = [edge(c[0]), edge(c[1]), edge(c[2]), edge(c[3])];
    (body, edges)
}

/// The pin's chamfers of ball radius `r` on each apex edge, as equal setbacks `r / sqrt 3`.
fn chamfers(edges: &[EdgeId; 4], r: [f64; 4]) -> Vec<BlendAsk> {
    edges
        .iter()
        .zip(r)
        .map(|(&e, r)| BlendAsk {
            edges: vec![e],
            size: Size::Chamfer(Chamfer::Equal(Length::from_mm(r / 3f64.sqrt()))),
            section: Section::Chord,
        })
        .collect()
}

fn blended(body: &Brep, asks: &[BlendAsk], corner: ChamferCorner) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let opts = BlendOptions {
        chamfer_corner: corner,
        ..BlendOptions::default()
    };
    blend_with(body, asks, &opts, &mut cx).unwrap().done.body
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-13).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The pin's `pyramid_apex_of_four_equal_chamfers_is_a_facet`: four equal chamfers of
/// `r = 2 sqrt 2`, crossings `(+-2, 0, 8)`, `(0, +-2, 8)` in the plane `z = 8`, so the facet
/// is that plane. Volume `3776 / 3` (the pin's derivation); faces 5 + 4 + 1.
#[test]
fn the_pyramid_apex_of_four_equal_chamfers_is_a_facet() {
    let (body, edges) = pyramid();
    let r = 2.0 * std::f64::consts::SQRT_2;
    let out = blended(&body, &chamfers(&edges, [r; 4]), ChamferCorner::Facet);
    assert_eq!(out.faces().count(), 10);
    let want = 3776.0 / 3.0;
    let v = vol(&out);
    assert!((v - want).abs() <= 1e-12 * want, "{v} against {want}");
}

/// The pin's `an_irregular_apex_of_four_chamfers_is_a_corner_patch` (Facet asked): cuts of
/// `l = r / sqrt 2` of 1, 3, 2, 2, so the crossings `(3/2, 1/2, 17/2)`, `(1, 2, 8)`,
/// `(-5/2, -1/2, 15/2)`, `(0, -2, 8)` lie on no plane. The corner is one bilinear face through
/// them, its sides the chamfers' straight end sections; the body's volume is the mean of
/// the two triangulated polyhedra's, `1251` (the pin's derivation). Faces 5 + 4 + 1.
#[test]
fn an_irregular_apex_of_four_chamfers_is_a_bilinear_patch() {
    let (body, edges) = pyramid();
    let s2 = std::f64::consts::SQRT_2;
    let asks = chamfers(&edges, [s2, 3.0 * s2, 2.0 * s2, 2.0 * s2]);
    let out = blended(&body, &asks, ChamferCorner::Facet);
    assert_eq!(out.faces().count(), 10);
    let xs = [
        p(1.5, 0.5, 8.5),
        p(1.0, 2.0, 8.0),
        p(-2.5, -0.5, 7.5),
        p(0.0, -2.0, 8.0),
    ];
    // one NURBS face whose vertices are the four crossings
    let patches: Vec<_> = out
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
        .collect();
    assert_eq!(patches.len(), 1, "one corner patch");
    let corners: Vec<Point3> = patches[0].uses().map(|u| u.end().point()).collect();
    assert_eq!(corners.len(), 4);
    for x in xs {
        assert!(
            corners.iter().any(|c| (*c - x).length() < 1e-9),
            "{x:?} not a corner of {corners:?}"
        );
    }
    let v = vol(&out);
    assert!((v - 1251.0).abs() <= 1e-12 * 1251.0, "{v} against 1251");
}

/// The pin's `five_and_six_chamfers_at_an_apex_are_bilinear_quadrilaterals`: five or more
/// skew crossings take `n` bilinear quadrilaterals round their centre, with the pin's volumes.
#[test]
fn five_and_six_skew_chamfers_at_an_apex_are_bilinear_quadrilaterals() {
    skew_apex(&[1.0, 2.0, 1.5, 2.5, 1.0], 771.134_275_412_8);
    skew_apex(&[1.0, 2.0, 1.5, 2.5, 1.0, 2.0], 850.337_838_782_0);
}

/// A pyramid on a regular `r.len()`-gon of radius 10 and height 10, each apex edge chamfered
/// with the ball of radius `r[i]` (setback `r cot(phi / 2)`), the Facet asked.
fn skew_apex(r: &[f64], want: f64) {
    let n = r.len();
    let apex = p(0.0, 0.0, 10.0);
    let mut c: Vec<Point3> = (0..n)
        .map(|i| {
            let a = 2.0 * std::f64::consts::PI * i as f64 / n as f64;
            p(10.0 * fmath::cos(a), 10.0 * fmath::sin(a), 0.0)
        })
        .collect();
    c.push(apex);
    let base: Vec<usize> = (0..n).rev().collect();
    let sides: Vec<Vec<usize>> = (0..n).map(|i| vec![i, (i + 1) % n, n]).collect();
    let mut rings: Vec<&[usize]> = vec![&base];
    rings.extend(sides.iter().map(Vec::as_slice));
    let body = scx_make::polyhedron(&c, &rings, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body;
    // each apex edge's dihedral angle, its ball's setback r cot(phi / 2)
    let asks: Vec<BlendAsk> = (0..n)
        .map(|i| {
            let e = body
                .edges()
                .find(|e| {
                    let (s, t) = (e.start().point(), e.end().point());
                    ((s - apex).length() < 1e-9 && (t - c[i]).length() < 1e-9)
                        || ((t - apex).length() < 1e-9 && (s - c[i]).length() < 1e-9)
                })
                .unwrap();
            let normal = |a: Point3, b: Point3| (a - apex).cross(b - apex).normalized().unwrap();
            let (m0, m1) = (
                normal(c[(i + n - 1) % n], c[i]),
                normal(c[i], c[(i + 1) % n]),
            );
            let cos_phi = -m0.as_vec().dot(m1.as_vec());
            let cot_half = ((1.0 + cos_phi) / (1.0 - cos_phi)).sqrt();
            BlendAsk {
                edges: vec![e.id()],
                size: Size::Chamfer(Chamfer::Equal(Length::from_mm(r[i] * cot_half))),
                section: Section::Chord,
            }
        })
        .collect();
    let out = blended(&body, &asks, ChamferCorner::Facet);
    let quads = out
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
        .count();
    assert_eq!(quads, n, "one bilinear quadrilateral per chamfer");
    // the base, the n sides, the n chamfers and the n quadrilaterals
    assert_eq!(out.faces().count(), 3 * n + 1);
    let v = vol(&out);
    assert!((v - want).abs() <= 1e-9 * want, "{v} against {want}");
}
