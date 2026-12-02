// Written for solidcorex. Apache-2.0.
//! A round that ends on two end faces meeting along an edge (row `BL14h`), against closed
//! forms. The bar along `x` over `y, z in [-W, 0]` is cut at its near end by two planes,
//! `x = c z` (meeting the top `z = 0`) and `x = c y` (meeting the front `y = 0`), which meet
//! along the diagonal `y = z`. Its top front edge, rounded to radius `r`, ends on both
//! planes: each rail leaves onto its own, each plane cuts the round from that rail's end to
//! where the diagonal crosses the round, and the diagonal ends there.
//!
//! Truth: the material removed at each slice `x` is the corner region `D` (the square
//! `[-r, 0]^2` outside the round's circle) where `x >= c max(y, z)`. With `u = -y, v = -z`,
//! `∫∫_D min(u, v) = r^3 (1 + √2) / 3 - π r^3 / 4`, so the removed volume is
//! `L (1 - π/4) r^2 + c (r^3 (1 + √2) / 3 - π r^3 / 4)`, and the bar's is `L W^2 + c W^3 / 3`.
//! Each body passes the check as a solid and repeats byte for byte.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_4, SQRT_2};
use std::collections::BTreeMap;

use scx_blend::{
    BlendAsk, BlendFace, BlendOptions, Blended, CornerEvent, CornerRoute, EndKind, FaceEnd,
    InsertError, Size, blend, classify, faces, plan,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceRecord, RegionId, ShellRecord,
    VertexRecord,
};
use scx_check::{Class, Contacts, Scope};
use scx_curve::{Curve, Line};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::NetFit;
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};

const L: f64 = 10.0;
const W: f64 = 4.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// The solid bounded by `faces`, each a polygon of indices into `points` counter-clockwise
/// seen from outside, its edges lines.
fn polyhedron(points: &[Point3], faces: &[&[usize]]) -> Brep {
    let doc = Document::default();
    let mut draft = Draft::new();
    let outside = draft
        .add_shell(ShellRecord::new(RegionId::OUTSIDE))
        .unwrap();
    let region = draft.add_region(true).unwrap();
    let solid = draft.add_shell(ShellRecord::new(region)).unwrap();
    let vertices: Vec<_> = points
        .iter()
        .map(|&q| draft.add_vertex(VertexRecord::new(q)).unwrap())
        .collect();
    let mut edges: BTreeMap<(usize, usize), EdgeId> = BTreeMap::new();
    for face in faces {
        let mut uses = Vec::new();
        for k in 0..face.len() {
            let (a, b) = (face[k], face[(k + 1) % face.len()]);
            let (lo, hi) = (a.min(b), a.max(b));
            let edge = *edges.entry((lo, hi)).or_insert_with(|| {
                let line = Line::new(points[lo], points[hi] - points[lo]).unwrap();
                let shape = EdgeShape::Curve {
                    curve: Curve::Line(line),
                    interval: Extent1d::new(0.0, 1.0).unwrap(),
                };
                draft
                    .add_edge(EdgeGeom::new(shape, [vertices[lo], vertices[hi]]))
                    .unwrap()
            });
            let sense = if a < b {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            uses.push((edge, sense));
        }
        let (p0, p1, p2) = (points[face[0]], points[face[1]], points[face[2]]);
        let normal = (p1 - p0).cross(p2 - p0);
        let surface = Surface::Plane(Plane::new(Frame::new(p0, normal, p1 - p0).unwrap()));
        let records = draft.exact_loops(&surface, &[uses], &doc).unwrap();
        draft
            .add_face(FaceRecord::new(surface, [outside, solid], records))
            .unwrap();
    }
    draft.finish(&doc).expect("a closed polyhedron").0
}

/// The bar `x >= c max(y, z)`, `x <= L`, `y, z in [-W, 0]`.
fn bar(c: f64) -> Brep {
    let pts = [
        p(0.0, 0.0, 0.0),
        p(0.0, -W, 0.0),
        p(-c * W, -W, -W),
        p(0.0, 0.0, -W),
        p(L, 0.0, 0.0),
        p(L, -W, 0.0),
        p(L, -W, -W),
        p(L, 0.0, -W),
    ];
    polyhedron(
        &pts,
        &[
            &[0, 1, 5, 4], // top, z = 0
            &[0, 4, 7, 3], // front, y = 0
            &[1, 2, 6, 5], // back, y = -W
            &[3, 7, 6, 2], // bottom, z = -W
            &[4, 5, 6, 7], // far end, x = L
            &[0, 2, 1],    // x = c z
            &[0, 3, 2],    // x = c y
        ],
    )
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

fn ask(edge: EdgeId, r: f64) -> BlendAsk {
    BlendAsk {
        edges: vec![edge],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

fn run(body: &Brep, asks: &[BlendAsk]) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, asks, &mut cx)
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

fn sound(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

/// The bar's volume, and the volume the round of radius `r` removes from it.
fn truth(c: f64, r: f64) -> (f64, f64) {
    let bar = L * W * W + c * W * W * W / 3.0;
    let min_uv = r * r * r * (1.0 + SQRT_2) / 3.0 - FRAC_PI_4 * r * r * r;
    (bar, L * (1.0 - FRAC_PI_4) * r * r + c * min_uv)
}

#[test]
fn the_corner_of_two_end_faces_routes_to_the_built_end() {
    let body = bar(0.5);
    let e = edge_at(&body, p(L / 2.0, 0.0, 0.0));
    let asks = [ask(e, 1.0)];
    let pl = plan(
        &body,
        &asks,
        mm(1e-5),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let near = pl
        .corners()
        .iter()
        .find(|c| (body.vertex(c.vertex()).unwrap().point() - p(0.0, 0.0, 0.0)).length() < 1e-9)
        .unwrap();
    assert_eq!(near.others().len(), 3);
    let route = classify(&body, &pl, &asks, near, &BlendOptions::default());
    assert_eq!(
        route,
        CornerRoute::Built(CornerEvent::End(EndKind::OnEndFace))
    );
    // the near end is two cuts, each by its rail's face, through the diagonal
    let got = faces(
        &body,
        &pl,
        0,
        mm(1e-5),
        NetFit::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let ends: Vec<_> = got.iter().flat_map(BlendFace::ends).collect();
    let cuts = ends
        .iter()
        .find_map(|e| match e {
            FaceEnd::Cuts { edges, cuts, .. } => Some((edges[0], cuts)),
            _ => None,
        })
        .expect("a two-face end");
    assert_eq!(cuts.0, edge_at(&body, p(-0.25 * W, -W / 2.0, -W / 2.0)));
    let s = 1.0 - 1.0 / SQRT_2;
    let crossing = p(-0.5 * s, -s, -s);
    for (k, (_, rib)) in cuts.1.iter().enumerate() {
        let o = rib.over();
        let ends = [rib.curve().point(o.min()), rib.curve().point(o.max())];
        let rail = if k == 0 {
            p(0.0, -1.0, 0.0)
        } else {
            p(0.0, 0.0, -1.0)
        };
        for q in [rail, crossing] {
            assert!(
                ends.iter().any(|x| (*x - q).length() < 1e-9),
                "rib {k} misses {q:?}: {ends:?}"
            );
        }
    }
}

#[test]
fn a_round_ending_on_two_end_faces_removes_the_clipped_corner() {
    for (c, r) in [(0.5, 1.0), (0.25, 2.0), (1.0, 0.5)] {
        let body = bar(c);
        let (bar_vol, removed) = truth(c, r);
        close(vol(&body), bar_vol);
        let e = edge_at(&body, p(L / 2.0, 0.0, 0.0));
        let asks = [ask(e, r)];
        let a = run(&body, &asks).unwrap().done.body;
        let b = run(&body, &asks).unwrap().done.body;
        sound(&a);
        assert_eq!(
            scx_record::encode(&a).unwrap(),
            scx_record::encode(&b).unwrap()
        );
        close(vol(&a), bar_vol - removed);
        // the round joins the bar's seven faces; the diagonal ends where it crosses it
        assert_eq!(a.faces().len(), 8);
        let s = r * (1.0 - 1.0 / SQRT_2);
        let crossing = p(-c * s, -s, -s);
        assert!(a.vertices().any(|v| (v.point() - crossing).length() < 1e-9));
        assert!(
            !a.vertices()
                .any(|v| (v.point() - p(0.0, 0.0, 0.0)).length() < 1e-6)
        );
    }
}
