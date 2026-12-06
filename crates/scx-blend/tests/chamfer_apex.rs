// Written for solidcorex. Apache-2.0.
//! Chamfers mitred at a corner of three or more (row `BL22`'s truth; `BL29`, every edge of
//! a convex polyhedron). Each built body passes the check as a solid and repeats bit for bit,
//! its faces are the body's and the chamfers' planes (no face added under the mitre), and its
//! volume is a closed form:
//!
//! - a cube corner `(10, 10, 10)` with equal chamfers `d` on its three edges, writing
//!   `a, b, c` for the depths below it: the cut is the union of the prisms `b + c < d`,
//!   `a + c < d`, `a + b < d`, each `10 d²/2`, any two overlapping in `d³/3` and all three in
//!   `d³/4` (six orderings of `a ≥ b ≥ c` under `a + b < d`, each `d³/24`), so the volume
//!   is `1000 - 15 d² + 3 d³/4`, the apex at `10 - d/2` on each axis;
//! - an inside corner of three concave chamfers: the same union, filled, along edges 6, 4
//!   and 5 long, `7.5 d² - 3 d³/4` added;
//! - a convex polyhedron with every edge chamfered (`BL29`): the polytope its face planes and
//!   its chamfers' planes bound (each chamfer plane through its two rails `d` into its faces
//!   from the edge), its volume summed independently here from the planes alone (every
//!   vertex the three planes it lies on, each face's polygon a pyramid's base); with the
//!   facet's planes added under [`ChamferCorner::Facet`].

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::collections::BTreeMap;

use scx_blend::{
    BlendAsk, BlendOptions, Blended, Chamfer, ChamferCorner, CornerEvent, CornerRoute, InsertError,
    Size, blend_with, classify, plan,
};
use scx_boolean::{BooleanOp, boolean};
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
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

fn block() -> Brep {
    let frame = Frame::new(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)).unwrap();
    made::block(&frame, [mm(10.0); 3], &Document::default())
        .unwrap()
        .body
}

fn prism(pts: &[[f64; 2]], z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let segs = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(z0), mm(z1)), &doc)
        .unwrap()
        .body
}

/// A plate 10 by 10 by 5 with an L wall 5 high on it, open over `[4, 10] x [0, 4]`: the
/// inside corner `(4, 4, 5)` is three concave edges.
fn pocket() -> Brep {
    let base = prism(
        &[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]],
        0.0,
        5.0,
    );
    let wall = prism(
        &[
            [0.0, 0.0],
            [4.0, 0.0],
            [4.0, 4.0],
            [10.0, 4.0],
            [10.0, 10.0],
            [0.0, 10.0],
        ],
        5.0,
        10.0,
    );
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&base, &wall, BooleanOp::Union, &mut cx)
        .unwrap()
        .body
}

/// The L block: the notch `[5, 10] x [5, 10]` cut from a 10 cube.
fn ell() -> Brep {
    prism(
        &[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 5.0],
            [5.0, 5.0],
            [5.0, 10.0],
            [0.0, 10.0],
        ],
        0.0,
        10.0,
    )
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

const OCTA_FACES: [&[usize]; 8] = [
    &[0, 2, 4],
    &[2, 1, 4],
    &[1, 3, 4],
    &[3, 0, 4],
    &[2, 0, 5],
    &[1, 2, 5],
    &[3, 1, 5],
    &[0, 3, 5],
];

/// The octahedron of vertices `±r` on the axes: `+x, -x, +y, -y, +z, -z`.
fn octa_points(r: f64) -> [Point3; 6] {
    [
        p(r, 0.0, 0.0),
        p(-r, 0.0, 0.0),
        p(0.0, r, 0.0),
        p(0.0, -r, 0.0),
        p(0.0, 0.0, r),
        p(0.0, 0.0, -r),
    ]
}

fn octa(r: f64) -> Brep {
    polyhedron(&octa_points(r), &OCTA_FACES)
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

fn chord(edges: Vec<EdgeId>, size: &Size) -> BlendAsk {
    BlendAsk {
        edges,
        size: size.clone(),
        section: Section::Chord,
    }
}

fn equal(edges: Vec<EdgeId>, d: f64) -> BlendAsk {
    chord(edges, &Size::Chamfer(Chamfer::Equal(mm(d))))
}

fn facet() -> BlendOptions {
    BlendOptions {
        chamfer_corner: ChamferCorner::Facet,
        ..BlendOptions::default()
    }
}

fn run(body: &Brep, asks: &[BlendAsk], opts: &BlendOptions) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(body, asks, opts, &mut cx)
}

/// The route of the corner at `at`.
fn route(body: &Brep, asks: &[BlendAsk], opts: &BlendOptions, at: Point3) -> CornerRoute {
    let doc = Document::default();
    let plan = plan(
        body,
        asks,
        doc.resolution().approx(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let corner = plan
        .corners()
        .iter()
        .find(|c| {
            body.vertex(c.vertex())
                .is_some_and(|x| (x.point() - at).length() < 1e-9)
        })
        .unwrap();
    classify(body, &plan, asks, corner, opts)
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

/// Built twice: a solid that passes the contract, the same record bytes both times.
fn built(body: &Brep, asks: &[BlendAsk], opts: &BlendOptions) -> Brep {
    let a = run(body, asks, opts).unwrap().done.body;
    let b = run(body, asks, opts).unwrap().done.body;
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&a, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(&a, &mut cx, Contacts::Refused).unwrap();
    assert_eq!(
        scx_record::encode(&a).unwrap(),
        scx_record::encode(&b).unwrap()
    );
    a
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

fn has_vertex(b: &Brep, q: Point3) -> bool {
    b.vertices().any(|x| (x.point() - q).length() < 1e-9)
}

/// Every face of `b` a plane, one of `planes` (`n · x = c`, `n` a unit normal).
fn faces_on(b: &Brep, planes: &[(Vec3, f64)]) {
    for f in b.faces() {
        let Surface::Plane(s) = f.surface() else {
            panic!("a face not a plane: {:?}", f.surface());
        };
        let (o, z) = (s.frame().origin(), s.frame().z().as_vec());
        assert!(
            planes
                .iter()
                .any(|(n, c)| n.cross(z).length() < 1e-9 && (n.dot(o.to_vec()) - c).abs() < 1e-9),
            "a face off the planes: {o:?} {z:?}"
        );
    }
}

/// The volume of the polytope `n · x <= c` over `planes` (bounded, each `n` a unit
/// normal): its vertices the feasible points three planes meet in; each face the vertices
/// on its plane, ordered about their centre, a pyramid's base to the vertices' centre.
fn polytope_volume(planes: &[(Vec3, f64)]) -> f64 {
    let det = |a: Vec3, b: Vec3, c: Vec3| a.dot(b.cross(c));
    let mut verts: Vec<Point3> = Vec::new();
    for i in 0..planes.len() {
        for j in i + 1..planes.len() {
            for k in j + 1..planes.len() {
                let ((a, ca), (b, cb), (c, cc)) = (planes[i], planes[j], planes[k]);
                let d = det(a, b, c);
                if d.abs() < 1e-12 {
                    continue;
                }
                // Cramer: x = (ca (b × c) + cb (c × a) + cc (a × b)) / det
                let x = (b.cross(c) * ca + c.cross(a) * cb + a.cross(b) * cc) * (1.0 / d);
                let q = Point3::new(x.x, x.y, x.z);
                let inside = planes.iter().all(|(n, c)| n.dot(x) <= c + 1e-9);
                if inside && !verts.iter().any(|w| (*w - q).length() < 1e-9) {
                    verts.push(q);
                }
            }
        }
    }
    let mid = |ps: &[Point3]| {
        let s = ps.iter().fold(v(0.0, 0.0, 0.0), |s, q| s + q.to_vec());
        s * (1.0 / ps.len() as f64)
    };
    let centre = mid(&verts);
    let mut total = 0.0;
    for (n, c) in planes {
        let on: Vec<Point3> = verts
            .iter()
            .copied()
            .filter(|q| (n.dot(q.to_vec()) - c).abs() < 1e-9)
            .collect();
        if on.len() < 3 {
            continue;
        }
        let fc = mid(&on);
        let u = (on[0].to_vec() - fc).normalized().unwrap().as_vec();
        let w = n.cross(u);
        let mut ring: Vec<(f64, Vec3)> = on
            .iter()
            .map(|q| {
                let r = q.to_vec() - fc;
                (fmath::atan2(r.dot(w), r.dot(u)), r)
            })
            .collect();
        ring.sort_by(|a, b| a.0.total_cmp(&b.0));
        let area = (0..ring.len())
            .map(|i| ring[i].1.cross(ring[(i + 1) % ring.len()].1).dot(*n))
            .sum::<f64>()
            * 0.5;
        total += area.abs() * (c - n.dot(centre)) / 3.0;
    }
    total
}

/// The plane `n · x = c` through `q`, `n` along `dir`.
fn plane_at(dir: Vec3, q: Point3) -> (Vec3, f64) {
    let n = dir.normalized().unwrap().as_vec();
    (n, n.dot(q.to_vec()))
}

/// The octahedron's face planes, outward.
fn octa_planes(r: f64) -> Vec<(Vec3, f64)> {
    let mut out = Vec::new();
    for sx in [1.0, -1.0] {
        for sy in [1.0, -1.0] {
            for sz in [1.0, -1.0] {
                out.push(plane_at(v(sx, sy, sz), p(sx * r, 0.0, 0.0)));
            }
        }
    }
    out
}

/// The chamfer plane of the line edge `a`-`b` between the face planes `f1` and `f2`
/// (outward) of a convex body: through the rails `d1` into `f1` and `d2` into `f2` from the
/// edge, outward.
fn chamfer_plane(a: Point3, b: Point3, f1: Vec3, f2: Vec3, d1: f64, d2: f64) -> (Vec3, f64) {
    let e = (b - a).normalized().unwrap().as_vec();
    let into = |f: Vec3, g: Vec3| {
        let w = e.cross(f).normalized().unwrap().as_vec();
        if w.dot(g) < 0.0 { w } else { -w }
    };
    let (r1, r2) = (a + into(f1, f2) * d1, a + into(f2, f1) * d2);
    let n = e.cross(r2 - r1).normalized().unwrap().as_vec();
    let n = if n.dot(f1 + f2) > 0.0 { n } else { -n };
    (n, n.dot(r1.to_vec()))
}

/// The octahedron's edges, each with its two face planes' outward normals.
fn octa_edges(r: f64) -> Vec<(Point3, Point3, Vec3, Vec3)> {
    let pts = octa_points(r);
    let mut out = Vec::new();
    for i in 0..6 {
        for j in i + 1..6 {
            if (pts[i] + pts[j].to_vec()).to_vec().length() < 1e-12 {
                continue; // opposite vertices
            }
            // the two faces on the edge: the third vertex either way along the remaining axis
            let s = pts[i].to_vec() + pts[j].to_vec();
            let rest = v(1.0, 1.0, 1.0) - v(s.x.abs(), s.y.abs(), s.z.abs()) * (1.0 / r);
            let f1 = s * (1.0 / r) + rest;
            let f2 = s * (1.0 / r) - rest;
            out.push((pts[i], pts[j], f1, f2));
        }
    }
    out
}

#[test]
fn the_polytope_volume_is_right_on_known_solids() {
    let cube: Vec<(Vec3, f64)> = [
        (v(1.0, 0.0, 0.0), 10.0),
        (v(-1.0, 0.0, 0.0), 0.0),
        (v(0.0, 1.0, 0.0), 10.0),
        (v(0.0, -1.0, 0.0), 0.0),
        (v(0.0, 0.0, 1.0), 10.0),
        (v(0.0, 0.0, -1.0), 0.0),
    ]
    .to_vec();
    close(polytope_volume(&cube), 1000.0);
    close(polytope_volume(&octa_planes(3.0)), 4.0 / 3.0 * 27.0);
    assert_eq!(octa_edges(3.0).len(), 12);
}

#[test]
fn three_equal_chamfers_mitre_at_their_apex() {
    for d in [0.5, 1.0, 2.5] {
        let body = block();
        let edges = [p(5.0, 10.0, 10.0), p(10.0, 5.0, 10.0), p(10.0, 10.0, 5.0)]
            .map(|q| edge_at(&body, q))
            .to_vec();
        let asks = [equal(edges, d)];
        let corner = p(10.0, 10.0, 10.0);
        assert_eq!(
            route(&body, &asks, &BlendOptions::default(), corner),
            CornerRoute::Built(CornerEvent::Apex)
        );
        let out = built(&body, &asks, &BlendOptions::default());
        close(vol(&out), 1000.0 - 15.0 * d * d + 0.75 * d * d * d);
        // the hand form is the planes' polytope too
        let mut planes = vec![
            (v(1.0, 0.0, 0.0), 10.0),
            (v(-1.0, 0.0, 0.0), 0.0),
            (v(0.0, 1.0, 0.0), 10.0),
            (v(0.0, -1.0, 0.0), 0.0),
            (v(0.0, 0.0, 1.0), 10.0),
            (v(0.0, 0.0, -1.0), 0.0),
        ];
        for n in [v(0.0, 1.0, 1.0), v(1.0, 0.0, 1.0), v(1.0, 1.0, 0.0)] {
            planes.push(plane_at(n, p(10.0, 10.0, 10.0) - n * (d / 2.0)));
        }
        close(
            polytope_volume(&planes),
            1000.0 - 15.0 * d * d + 0.75 * d * d * d,
        );
        faces_on(&out, &planes);
        assert_eq!(out.faces().count(), 9, "{d}");
        let m = 10.0 - d / 2.0;
        assert!(has_vertex(&out, p(m, m, m)), "{d}");
        for q in [
            p(10.0, 10.0 - d, 10.0 - d),
            p(10.0 - d, 10.0, 10.0 - d),
            p(10.0 - d, 10.0 - d, 10.0),
        ] {
            assert!(has_vertex(&out, q), "{d}: {q:?}");
        }
    }
}

#[test]
fn three_concave_chamfers_mitre_at_an_inside_corner() {
    let body = pocket();
    let before = vol(&body);
    let corner = p(4.0, 4.0, 5.0);
    let edges = [p(7.0, 4.0, 5.0), p(4.0, 2.0, 5.0), p(4.0, 4.0, 7.5)]
        .map(|q| edge_at(&body, q))
        .to_vec();
    for d in [0.5, 1.0] {
        let asks = [equal(edges.clone(), d)];
        assert_eq!(
            route(&body, &asks, &BlendOptions::default(), corner),
            CornerRoute::Built(CornerEvent::Apex)
        );
        let out = built(&body, &asks, &BlendOptions::default());
        close(vol(&out), before + 7.5 * d * d - 0.75 * d * d * d);
        let h = d / 2.0;
        assert!(has_vertex(&out, p(4.0 + h, 4.0 - h, 5.0 + h)), "{d}");
    }
}

#[test]
fn every_edge_of_an_octahedron_chamfered_mitres_at_each_vertex() {
    // BL29: four chamfers at each vertex, all four planes through one point on the axis
    let r = 10.0;
    let body = octa(r);
    let all: Vec<EdgeId> = octa_edges(r)
        .iter()
        .map(|(a, b, _, _)| edge_at(&body, a.midpoint(*b)))
        .collect();
    for d in [0.5, 1.5] {
        let asks = [equal(all.clone(), d)];
        assert_eq!(
            route(&body, &asks, &BlendOptions::default(), p(0.0, 0.0, r)),
            CornerRoute::Built(CornerEvent::Apex)
        );
        let out = built(&body, &asks, &BlendOptions::default());
        let mut planes = octa_planes(r);
        for (a, b, f1, f2) in octa_edges(r) {
            planes.push(chamfer_plane(a, b, f1, f2, d, d));
        }
        faces_on(&out, &planes);
        assert_eq!(out.faces().count(), 20, "{d}");
        close(vol(&out), polytope_volume(&planes));
        assert!(vol(&out) < 4.0 / 3.0 * r * r * r);
    }
}

#[test]
fn every_edge_of_an_octahedron_chamfered_meets_on_square_facets() {
    let r = 10.0;
    let body = octa(r);
    let all: Vec<EdgeId> = octa_edges(r)
        .iter()
        .map(|(a, b, _, _)| edge_at(&body, a.midpoint(*b)))
        .collect();
    let d = 1.0;
    let asks = [equal(all, d)];
    assert_eq!(
        route(&body, &asks, &facet(), p(0.0, 0.0, r)),
        CornerRoute::Built(CornerEvent::Facet)
    );
    let out = built(&body, &asks, &facet());
    let mut planes = octa_planes(r);
    let chamfers: Vec<_> = octa_edges(r)
        .into_iter()
        .map(|(a, b, f1, f2)| chamfer_plane(a, b, f1, f2, d, d))
        .collect();
    planes.extend(chamfers.iter().copied());
    // each vertex's facet: square to its axis, through the crossing of two chamfers on a
    // face, the point all three planes meet in
    let (f, c1, c2) = (
        plane_at(v(1.0, 1.0, 1.0), p(r, 0.0, 0.0)),
        chamfer_plane(
            p(0.0, 0.0, r),
            p(r, 0.0, 0.0),
            v(1.0, 1.0, 1.0),
            v(1.0, -1.0, 1.0),
            d,
            d,
        ),
        chamfer_plane(
            p(0.0, 0.0, r),
            p(0.0, r, 0.0),
            v(1.0, 1.0, 1.0),
            v(-1.0, 1.0, 1.0),
            d,
            d,
        ),
    );
    let three = [f, c1, c2];
    let height = {
        let det = |a: Vec3, b: Vec3, c: Vec3| a.dot(b.cross(c));
        let (a, b, c) = (three[0].0, three[1].0, three[2].0);
        let x = (b.cross(c) * three[0].1 + c.cross(a) * three[1].1 + a.cross(b) * three[2].1)
            * (1.0 / det(a, b, c));
        x.z
    };
    for axis in [
        v(1.0, 0.0, 0.0),
        v(-1.0, 0.0, 0.0),
        v(0.0, 1.0, 0.0),
        v(0.0, -1.0, 0.0),
        v(0.0, 0.0, 1.0),
        v(0.0, 0.0, -1.0),
    ] {
        planes.push((axis, height));
    }
    faces_on(&out, &planes);
    assert_eq!(out.faces().count(), 26);
    close(vol(&out), polytope_volume(&planes));
}

#[test]
fn unequal_chamfers_at_four_edges_mitre_where_the_facet_is_skew() {
    // F14: the edges from +z to +x and to +y deeper than the rest. At +z the crossings on
    // the faces between a deep and a plain edge mirror each other across x = y, and the two
    // on the faces between two deep and two plain edges lie on that plane at different
    // heights: no one plane holds all four, so the Facet asked is the pin's bilinear patch
    // through them (row PF1298, `chamfer_patch`, `pf1297_pin_built_corners`) and the Mitre
    // builds (the pin builds the patch there too, whatever is asked: docs/12
    // `chamfer-corner-type-ignored-at-skew`)
    let r = 10.0;
    let body = octa(r);
    let edges = octa_edges(r);
    let top = p(0.0, 0.0, r);
    let is_deep = |a: Point3, b: Point3| {
        [p(r, 0.0, 0.0), p(0.0, r, 0.0)]
            .iter()
            .any(|q| (a.midpoint(b) - top.midpoint(*q)).length() < 1e-9)
    };
    let (d, deeper) = (1.0, 1.75);
    let (deep, rest): (Vec<_>, Vec<_>) = edges.iter().partition(|(a, b, _, _)| is_deep(*a, *b));
    let ids = |es: Vec<&(Point3, Point3, Vec3, Vec3)>| {
        es.iter()
            .map(|(a, b, _, _)| edge_at(&body, a.midpoint(*b)))
            .collect::<Vec<_>>()
    };
    let asks = [equal(ids(rest), d), equal(ids(deep), deeper)];
    assert_eq!(
        route(&body, &asks, &facet(), top),
        CornerRoute::Built(CornerEvent::Facet)
    );
    assert_eq!(
        route(&body, &asks, &BlendOptions::default(), top),
        CornerRoute::Built(CornerEvent::Apex)
    );
    let out = built(&body, &asks, &BlendOptions::default());
    let mut planes = octa_planes(r);
    for (a, b, f1, f2) in edges {
        let k = if is_deep(a, b) { deeper } else { d };
        planes.push(chamfer_plane(a, b, f1, f2, k, k));
    }
    faces_on(&out, &planes);
    close(vol(&out), polytope_volume(&planes));
}

#[test]
fn three_chamfers_of_both_convexities_mitre_at_an_inside_top_corner() {
    // row BL22b (the pin's #23136 mitre): at the L block's inside top corner the concave
    // chamfer's wedge is added and the convex ones' taken off, their planes running on over
    // the wedge to the point all three meet. The edges' wedges add 5 and take off 2.5 and
    // 2.5; the corner takes off 11/12 more (the pin's closed form `11 s^3 / 12`).
    let body = ell();
    let mixed = [equal(
        [p(5.0, 5.0, 5.0), p(7.5, 5.0, 10.0), p(5.0, 7.5, 10.0)]
            .map(|q| edge_at(&body, q))
            .to_vec(),
        1.0,
    )];
    assert_eq!(
        route(&body, &mixed, &BlendOptions::default(), p(5.0, 5.0, 10.0)),
        CornerRoute::Built(CornerEvent::Apex)
    );
    let out = built(&body, &mixed, &BlendOptions::default());
    close(vol(&out), 750.0 - 11.0 / 12.0);
    // the point the three planes meet: `(c + a - b) / 2`, `(c - a + b) / 2` off the
    // vertex in plan, `(a + b + c) / 2` down
    assert!(has_vertex(&out, p(5.5, 5.5, 8.5)));
    // a facet there is refused, as the pin refuses it
    assert_eq!(
        route(&body, &mixed, &facet(), p(5.0, 5.0, 10.0)),
        CornerRoute::Unsupported {
            event: CornerEvent::Mixed,
            row: "BL22b"
        }
    );
}

#[test]
fn chamfer_corners_off_the_closed_forms_stay_refused_by_name() {
    // a crowded vertex: three of an octahedron vertex's four edges, the rails beside its
    // sharp edge reaching it apart (the chamfer to -x deeper), the Facet asked: no one facet
    // holds the corner's points. The Mitre there is built, the half-space polytope (row
    // PF1297, `pf1297_pin_built_corners`).
    let r = 10.0;
    let o = octa(r);
    let top = p(0.0, 0.0, r);
    let three: Vec<EdgeId> = [p(r, 0.0, 0.0), p(-r, 0.0, 0.0), p(0.0, r, 0.0)]
        .iter()
        .map(|q| edge_at(&o, top.midpoint(*q)))
        .collect();
    let asks = [
        equal(vec![three[0], three[2]], 1.0),
        equal(vec![three[1]], 1.5),
    ];
    assert_eq!(
        route(&o, &asks, &facet(), top),
        CornerRoute::Unsupported {
            event: CornerEvent::Facet,
            row: "BL22b"
        }
    );
    assert_eq!(
        route(&o, &asks, &BlendOptions::default(), top),
        CornerRoute::Built(CornerEvent::Apex)
    );
}

#[test]
fn the_octahedron_chamfered_everywhere_has_the_closed_form_volume() {
    // BL29: |x|+|y|+|z| <= 10, every edge chamfered by sqrt 6 on both faces (brep-bench's
    // chamfer/octahedron-all-edges and its mitred form). Closed forms, as a set:
    // mitred 2944/3 with 20 faces; cut by |x|,|y|,|z| <= 6 as well, 2752/3 with 26 faces.
    let r = 10.0;
    let body = octa(r);
    let all: Vec<EdgeId> = octa_edges(r)
        .iter()
        .map(|(a, b, _, _)| edge_at(&body, a.midpoint(*b)))
        .collect();
    let asks = [equal(all, 6.0_f64.sqrt())];
    let mitred = built(&body, &asks, &BlendOptions::default());
    assert_eq!(mitred.faces().count(), 20);
    close(vol(&mitred), 2944.0 / 3.0);
    let cornered = built(&body, &asks, &facet());
    assert_eq!(cornered.faces().count(), 26);
    close(vol(&cornered), 2752.0 / 3.0);
}
