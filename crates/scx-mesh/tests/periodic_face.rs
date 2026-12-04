// Written for solidcorex. Apache-2.0.
//! A face that runs across the cut of a closed net ([`NurbsSurface::with_period`]): its mesh
//! is within the chord past the cut as before it. The net is a barrel over a square with
//! rounded corners, cut where a straight side meets a corner, so the spans on the two sides of
//! the cut bend very differently; truth is the net itself, read inside its domain.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_curve::Curve;
use scx_make::{BodyKind, SplineBody, SplineEdge, SplineFace, spline_body};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::Surface;
use scx_tess::{TessSpec, tessellate};

/// The section's control points but the last, which is the first: a span for each side and
/// each corner, from the end of the right side.
const SECTION: [[f64; 2]; 16] = [
    [5.0, 2.0],
    [5.0, 5.0],
    [2.0, 5.0],
    [0.0, 5.0],
    [-2.0, 5.0],
    [-5.0, 5.0],
    [-5.0, 2.0],
    [-5.0, 0.0],
    [-5.0, -2.0],
    [-5.0, -5.0],
    [-2.0, -5.0],
    [0.0, -5.0],
    [2.0, -5.0],
    [5.0, -5.0],
    [5.0, -2.0],
    [5.0, 0.0],
];
/// The barrel's height, and how much wider its middle control row is.
const HEIGHT: f64 = 10.0;
const WIDER: f64 = 1.4;

/// The closed section's knots: eight quadratic spans.
fn around() -> KnotVector {
    let inner = (1..8).flat_map(|k| [f64::from(k); 2]);
    let knots = [0.0; 3].into_iter().chain(inner).chain([8.0; 3]);
    KnotVector::new(2, knots.collect()).unwrap()
}

fn upright() -> KnotVector {
    KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap()
}

/// The section's points from the `from`th round to it again.
fn ring(from: usize) -> impl Iterator<Item = [f64; 2]> {
    (0..=16).map(move |k| SECTION[(from + k) % 16])
}

/// The barrel's net, cut at the section's start.
fn barrel() -> NurbsSurface<3> {
    let pts = ring(0).flat_map(|[x, y]| {
        [(1.0, 0.0), (WIDER, 0.5), (1.0, 1.0)].map(|(w, z)| [w * x, w * y, z * HEIGHT])
    });
    let net = Net::new(17, 3, pts.collect()).unwrap();
    NurbsSurface::new(around(), upright(), net, None).unwrap()
}

/// The sheet of the barrel over its last side and the corner past the cut.
fn over_the_cut() -> Brep {
    // The section from the right side's start, its first two spans the side and the corner.
    let arc = |z: f64| {
        let pts = ring(14).map(|[x, y]| [x, y, z]).collect();
        Curve::Nurbs(Arc::new(NurbsCurve::new(around(), pts, None).unwrap()))
    };
    let side = |[x, y]: [f64; 2]| {
        let pts = vec![
            [x, y, 0.0],
            [WIDER * x, WIDER * y, 0.5 * HEIGHT],
            [x, y, HEIGHT],
        ];
        Curve::Nurbs(Arc::new(NurbsCurve::new(upright(), pts, None).unwrap()))
    };
    let edge = |curve, to, ends| SplineEdge {
        curve,
        interval: Extent1d::new(0.0, to).unwrap(),
        ends,
        accuracy: None,
    };
    let (a, b) = (SECTION[14], SECTION[2]);
    let corner = |[x, y]: [f64; 2], z| Point3::new(x, y, z);
    let body = SplineBody {
        collapsed: Vec::new(),
        points: vec![
            corner(a, 0.0),
            corner(b, 0.0),
            corner(b, HEIGHT),
            corner(a, HEIGHT),
        ],
        edges: vec![
            edge(arc(0.0), 2.0, [0, 1]),
            edge(side(b), 1.0, [1, 2]),
            edge(arc(HEIGHT), 2.0, [3, 2]),
            edge(side(a), 1.0, [0, 3]),
        ],
        faces: vec![SplineFace {
            pcurves: Vec::new(),
            surface: Surface::Nurbs(Arc::new(barrel())),
            front: Sense::Forward,
            loops: vec![vec![
                (0, Sense::Forward),
                (1, Sense::Forward),
                (2, Sense::Reversed),
                (3, Sense::Reversed),
            ]],
        }],
        kind: BodyKind::Sheet,
    };
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    spline_body(&body, &cx).unwrap().body
}

/// The most a point of the barrel over the face is off the mesh, over a fine grid of the two
/// spans: each grid point's distance to the nearest triangle.
fn farthest(net: &NurbsSurface<3>, mesh: &scx_tess::Mesh) -> f64 {
    let n = 24;
    let mut worst = 0.0_f64;
    for i in 0..=2 * n {
        let u = 7.0 + f64::from(i) / f64::from(n);
        // Read inside the domain: the corner's span is the first.
        let u = if u > 8.0 { u - 8.0 } else { u };
        for j in 0..=n {
            let p = net
                .point([u, f64::from(j) / f64::from(n)], [Approach::Above; 2])
                .unwrap();
            let p = Vec3::from_array(p);
            let near = mesh.triangles.iter().map(|t| {
                let [a, b, c] = t.map(|k| {
                    let q = mesh.positions[k as usize];
                    Vec3::new(q.x, q.y, q.z)
                });
                to_triangle(p, a, b, c)
            });
            worst = worst.max(near.fold(f64::INFINITY, f64::min));
        }
    }
    worst
}

/// The distance from `p` to the triangle `a b c`.
fn to_triangle(p: Vec3, a: Vec3, b: Vec3, c: Vec3) -> f64 {
    let n = (b - a).cross(c - a);
    let inside = |x: Vec3, y: Vec3| (y - x).cross(p - x).dot(n) >= 0.0;
    if inside(a, b) && inside(b, c) && inside(c, a) {
        return ((p - a).dot(n) / n.length()).abs();
    }
    let to_side = |x: Vec3, y: Vec3| {
        let d = y - x;
        let t = ((p - x).dot(d) / d.length_squared()).clamp(0.0, 1.0);
        (p - (x + d * t)).length()
    };
    to_side(a, b).min(to_side(b, c)).min(to_side(c, a))
}

#[test]
fn a_face_across_its_nets_cut_is_within_the_chord_past_it() {
    let body = over_the_cut();
    let face = body.faces().next().unwrap();
    let uv = face.uv_box().unwrap();
    assert!(uv.x_min() < 8.0 && uv.x_max() > 8.5, "{uv:?}");
    let Surface::Nurbs(net) = face.surface() else {
        panic!("a NURBS face");
    };
    assert_eq!(net.period(ParamAxis::U), Some(8.0));
    for angle in [None, Some(0.2)] {
        for chord in [0.1, 0.01, 0.001] {
            let mut spec = TessSpec::new(Length::from_mm(chord), Resolution::default()).unwrap();
            if let Some(a) = angle {
                spec = spec.with_angle(a).unwrap();
            }
            let mesh = tessellate(&body, &spec, &mut Budget::unlimited(), &Stop::new())
                .unwrap_or_else(|e| panic!("chord {chord} angle {angle:?}: {e:?}"));
            let off = farthest(&barrel(), &mesh);
            let (_, bound) = mesh.chord_bound[0];
            assert!(
                off <= bound.mm() * (1.0 + 1e-9),
                "chord {chord} angle {angle:?}: {off} past the stated {bound:?}"
            );
        }
    }
}
