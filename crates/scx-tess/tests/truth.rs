// Written for solidcorex. Apache-2.0.
//! Truth checks the pin's mesher tests asked for, stated against the exact body (research 81
//! §15, TP-tess-mass): the Euler characteristic of a closed mesh is `2 - 2g` per shell of the
//! body it meshes; the mesh area converges to the closed form at the rate the chord sets; the
//! turning bound holds at the corners of every curved triangle, against the closed-form surface
//! normal; planar faces with awkward outlines (a vertex under a reflex corner, a hole far below
//! the chord, holes touching at a vertex) cover exactly the polygon they bound; a body placed
//! elsewhere, or mirrored, meshes as the original moved.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use std::collections::{BTreeSet, HashMap};
use std::f64::consts::PI;

use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_planar::{PlanarError, Region, Segment};
use scx_surface::Surface;
use scx_tess::{Mesh, TessSpec, tessellate};
use scx_testkit::bodies::made::{Span, cone, cut_sphere, cylinder, extrude, sphere, torus};
use scx_testkit::bodies::{Kind, generate, loose};
use scx_testkit::mesh as oracle;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn at() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn tilted() -> Frame {
    Frame::new(
        Point3::new(1250.0, -2125.0, 600.0),
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::new(-3.0, 0.5, 1.0),
    )
    .unwrap()
}

fn spec(chord: f64) -> TessSpec {
    TessSpec::new(mm(chord), Resolution::DEFAULT).unwrap()
}

fn mesh_of(body: &Brep, spec: &TessSpec) -> Mesh {
    tessellate(body, spec, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

fn adapt(mesh: &Mesh) -> oracle::Mesh {
    oracle::Mesh {
        vertices: mesh.positions.iter().map(|q| [q.x, q.y, q.z]).collect(),
        triangles: mesh.triangles.clone(),
    }
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn polygon(pts: &[Point2]) -> Vec<Segment> {
    (0..pts.len())
        .map(|k| Segment::line(pts[k], pts[(k + 1) % pts.len()]))
        .collect()
}

/// The shoelace area of a polygon.
fn shoelace(pts: &[Point2]) -> f64 {
    let n = pts.len();
    (0..n)
        .map(|k| pts[k].x * pts[(k + 1) % n].y - pts[(k + 1) % n].x * pts[k].y)
        .sum::<f64>()
        / 2.0
}

fn tri_area(mesh: &Mesh, t: [u32; 3]) -> f64 {
    let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
    (b - a).cross(c - a).length() / 2.0
}

fn area_of(mesh: &Mesh) -> f64 {
    mesh.triangles.iter().map(|&t| tri_area(mesh, t)).sum()
}

fn area_on(mesh: &Mesh, face: FaceId) -> f64 {
    mesh.triangles
        .iter()
        .zip(&mesh.face_of)
        .filter(|&(_, &f)| f == scx_tess::face_index(face))
        .map(|(&t, _)| tri_area(mesh, t))
        .sum()
}

/// The volume the triangles enclose, about the first vertex.
fn enclosed(mesh: &Mesh) -> f64 {
    let o = mesh.positions[0];
    mesh.triangles
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|i| mesh.positions[i as usize] - o);
            a.dot(b.cross(c)) / 6.0
        })
        .sum()
}

/// `V - E + F` of a closed triangle mesh, counting the vertices the triangles use.
fn euler(mesh: &Mesh) -> i64 {
    let used: BTreeSet<u32> = mesh.triangles.iter().flatten().copied().collect();
    let sides: BTreeSet<(u32, u32)> = mesh
        .triangles
        .iter()
        .flat_map(|t| (0..3).map(move |k| (t[k].min(t[(k + 1) % 3]), t[k].max(t[(k + 1) % 3]))))
        .collect();
    used.len() as i64 - sides.len() as i64 + mesh.triangles.len() as i64
}

fn assert_clean(mesh: &Mesh, name: &str) {
    let v = oracle::violations(&adapt(mesh), oracle::Limits::default());
    assert!(v.is_empty(), "{name}: {v:?}");
}

/// The same with no fold test, for a body with a knife edge (two walls meeting at a tip at a
/// fraction of a degree: their triangles do turn back over each other, truly).
fn assert_clean_with_tips(mesh: &Mesh, name: &str) {
    let limits = oracle::Limits {
        fold_cos: -1.0,
        ..oracle::Limits::default()
    };
    let v = oracle::violations(&adapt(mesh), limits);
    assert!(v.is_empty(), "{name}: {v:?}");
}

/// A block-sided generator's body, and the same mapped by `map`.
fn generated(kind: Kind, size: usize, map: Option<&Affine>) -> Brep {
    let doc = Document::default();
    let mut d = generate(kind, 0, size).unwrap().draft;
    if let Some(m) = map {
        d.transform(m, &doc).unwrap();
    }
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

// ---------------------------------------------------------------------------------------
// Euler characteristic.

/// The Euler characteristic of a closed mesh is the body's: `2` a ball, `0` a torus or a
/// slab with a through hole, `2 - 2k` a plate with `k` through holes, `4` a block with a
/// sealed void (two spheres). The pin asked only that the mesh be closed; a closed mesh of
/// the wrong genus would pass that.
#[test]
fn a_closed_mesh_has_the_euler_characteristic_of_its_body() {
    for chord in [0.1, 0.01] {
        for (kind, size, chi) in [
            (Kind::Block, 1, 2),
            (Kind::Block, 3, 2),
            (Kind::Prism, 2, 2),
            (Kind::Cylinder, 4, 2),
            (Kind::Cone, 4, 2),
            (Kind::Sphere, 4, 2),
            (Kind::Torus, 3, 0),
            (Kind::Holed, 2, 0),
            (Kind::Cavity, 1, 4),
        ] {
            let body = generated(kind, size, None);
            let mesh = mesh_of(&body, &spec(chord));
            assert_clean(&mesh, &format!("{kind:?}"));
            assert_eq!(euler(&mesh), chi, "{kind:?} {size} at {chord}");
        }
    }
    let d = Document::default();
    for (name, body, chi) in [
        ("sphere", sphere(&tilted(), mm(7.0), &d).unwrap().body, 2),
        (
            "torus",
            torus(&tilted(), mm(10.0), mm(3.0), &d).unwrap().body,
            0,
        ),
        (
            "cylinder",
            cylinder(&tilted(), mm(5.0), mm(10.0), &d).unwrap().body,
            2,
        ),
        (
            "cone",
            cone(&tilted(), [mm(4.0), mm(0.0)], mm(10.0), &d)
                .unwrap()
                .body,
            2,
        ),
    ] {
        for chord in [0.1, 0.01] {
            let mesh = mesh_of(&body, &spec(chord));
            assert_eq!(euler(&mesh), chi, "{name} at {chord}");
        }
    }
    // A plate with k round through holes has genus k.
    for k in 1..=4 {
        let holes: Vec<Vec<Segment>> = (0..k)
            .map(|j| {
                vec![Segment::circle(
                    p(-12.0 + 8.0 * f64::from(j), 0.0),
                    2.0,
                    Sense::Reversed,
                )]
            })
            .collect();
        let outer = polygon(&[p(-15.0, -5.0), p(25.0, -5.0), p(25.0, 5.0), p(-15.0, 5.0)]);
        let r = Region::new(outer, holes, d.resolution()).unwrap();
        let body = extrude(&r, &at(), Span::new(mm(0.0), mm(3.0)), &d)
            .unwrap()
            .body;
        let mesh = mesh_of(&body, &spec(0.02));
        assert_clean(&mesh, "holed plate");
        assert_eq!(euler(&mesh), 2 - 2 * i64::from(k), "{k} holes");
    }
}

// ---------------------------------------------------------------------------------------
// Area converges to the closed form.

struct Closed {
    name: &'static str,
    body: Brep,
    area: f64,
}

fn closed_forms(frame: &Frame) -> Vec<Closed> {
    let d = Document::default();
    let (r, h) = (5.0, 10.0);
    let slant = sqrt(h * h + 1.5 * 1.5);
    vec![
        Closed {
            name: "cylinder",
            body: cylinder(frame, mm(r), mm(h), &d).unwrap().body,
            area: 2.0 * PI * r * h + 2.0 * PI * r * r,
        },
        Closed {
            name: "frustum",
            body: cone(frame, [mm(4.0), mm(2.5)], mm(h), &d).unwrap().body,
            area: PI * (4.0 + 2.5) * slant + PI * (16.0 + 6.25),
        },
        Closed {
            name: "sphere",
            body: sphere(frame, mm(7.0), &d).unwrap().body,
            area: 4.0 * PI * 49.0,
        },
        Closed {
            name: "torus",
            body: torus(frame, mm(10.0), mm(3.0), &d).unwrap().body,
            area: 4.0 * PI * PI * 30.0,
        },
    ]
}

/// A triangulation's area is the closed form to a gap the chord bounds, and the gap closes
/// in proportion to the chord: every vertex is on the surface, so the triangles' area is
/// below the surface's by a deficit `O(chord)`, which a ten times finer chord cuts to about a
/// tenth.
#[test]
fn the_mesh_area_converges_to_the_closed_form_in_proportion_to_the_chord() {
    for frame in [at(), tilted()] {
        for case in closed_forms(&frame) {
            let mut gaps = Vec::new();
            for chord in [0.1, 0.01, 0.001] {
                let mesh = mesh_of(&case.body, &spec(chord));
                let gap = (area_of(&mesh) - case.area).abs();
                let bound = oracle::chord_bound(chord, case.area);
                assert!(
                    gap <= bound,
                    "{} at {chord}: gap {gap} past chord times area {bound}",
                    case.name
                );
                gaps.push(gap);
            }
            // A chord ten times finer leaves under a third of the gap (about a tenth).
            for w in gaps.windows(2) {
                assert!(
                    w[1] < w[0] / 3.0,
                    "{}: gaps {gaps:?} do not close with the chord",
                    case.name
                );
            }
        }
    }
}

// ---------------------------------------------------------------------------------------
// The turning bound against the closed-form normal.

/// The unit normal of `surface` at `q`, in closed form, for the kinds the mesher fills.
fn normal(surface: &Surface, q: Point3) -> Vec3 {
    let local = |f: &Frame| {
        let d = q - f.origin();
        (
            d.dot(f.x().as_vec()),
            d.dot(f.y().as_vec()),
            d.dot(f.z().as_vec()),
            *f,
        )
    };
    let world = |f: &Frame, x: f64, y: f64, z: f64| {
        let v = f.x().as_vec() * x + f.y().as_vec() * y + f.z().as_vec() * z;
        v * (1.0 / v.length())
    };
    match surface {
        Surface::Cylinder(s) => {
            let (x, y, _, f) = local(s.frame());
            world(&f, x, y, 0.0)
        }
        Surface::Sphere(s) => {
            let (x, y, z, f) = local(s.frame());
            world(&f, x, y, z)
        }
        Surface::Torus(s) => {
            let (x, y, z, f) = local(s.frame());
            let rho = sqrt(x * x + y * y);
            let (cx, cy) = (x * s.major().mm() / rho, y * s.major().mm() / rho);
            world(&f, x - cx, y - cy, z)
        }
        _ => panic!("no closed form"),
    }
}

/// With a turning bound `a`, no triangle of a cylinder, sphere or torus face has corners
/// whose true surface normals differ by more than `a`: the spec's own statement of what the
/// bound means. (A chord of length `a rho` turns a normal by `2 asin(a / 2)`, a rounding over
/// `a`; the check allows 1% for it.)
#[test]
fn the_turning_bound_holds_at_the_corners_of_every_curved_triangle() {
    let d = Document::default();
    let bodies = [
        (
            "cylinder",
            cylinder(&tilted(), mm(3.0), mm(8.0), &d).unwrap().body,
        ),
        ("sphere", sphere(&tilted(), mm(4.0), &d).unwrap().body),
        (
            "torus",
            torus(&tilted(), mm(9.0), mm(2.5), &d).unwrap().body,
        ),
    ];
    for (name, body) in &bodies {
        for a in [0.1, 0.3, 0.6] {
            let s = spec(0.5).with_angle(a).unwrap();
            let mesh = mesh_of(body, &s);
            assert_clean(&mesh, name);
            let mut worst = 0.0_f64;
            let mut count = 0;
            for (t, f) in mesh.triangles.iter().zip(&mesh.face_of) {
                let surface = body.face(scx_tess::face_id(*f)).unwrap().surface();
                if matches!(surface, Surface::Plane(_)) {
                    continue;
                }
                let n = t.map(|i| normal(surface, mesh.positions[i as usize]));
                for k in 0..3 {
                    let turn = fmath::acos(n[k].dot(n[(k + 1) % 3]).clamp(-1.0, 1.0));
                    worst = worst.max(turn);
                }
                count += 1;
            }
            assert!(count > 0, "{name}: no curved triangles");
            assert!(
                worst <= a * 1.01,
                "{name} at angle {a}: a triangle turns its normal by {worst}"
            );
            // The bound binds: an unbounded mesh at the same chord turns more.
            let free = mesh_of(body, &spec(0.5));
            let mut free_worst = 0.0_f64;
            for (t, f) in free.triangles.iter().zip(&free.face_of) {
                let surface = body.face(scx_tess::face_id(*f)).unwrap().surface();
                if matches!(surface, Surface::Plane(_)) {
                    continue;
                }
                let n = t.map(|i| normal(surface, free.positions[i as usize]));
                for k in 0..3 {
                    free_worst =
                        free_worst.max(fmath::acos(n[k].dot(n[(k + 1) % 3]).clamp(-1.0, 1.0)));
                }
            }
            if a < 0.5 {
                assert!(free_worst > worst, "{name}: {free_worst} against {worst}");
            }
        }
    }
}

// ---------------------------------------------------------------------------------------
// Planar outlines.

fn prism(outer: Vec<Segment>, holes: Vec<Vec<Segment>>, depth: f64) -> (Brep, FaceId, FaceId) {
    let d = Document::default();
    let r = Region::new(outer, holes, d.resolution()).unwrap();
    let m = extrude(&r, &at(), Span::new(mm(0.0), mm(depth)), &d).unwrap();
    (m.body, m.faces.start, m.faces.end)
}

/// An L whose reflex corner sits straight above a vertex of its bottom edge (a collinear
/// vertex on the bottom): each cap covers the polygon exactly, the prism holds its closed
/// form volume, and nothing is cut across the notch (the pin's STEP part: an ear taken
/// across the corner left a triangle facing down).
#[test]
fn a_reflex_corner_over_a_vertex_of_the_bottom_edge_is_not_cut_across() {
    let pts = [
        p(0.0, 100.0),
        p(0.0, 0.0),
        p(10.0, 0.0),
        p(100.0, 0.0),
        p(100.0, 9.0),
        p(10.0, 9.0),
        p(10.0, 100.0),
    ];
    // Wound the other way round, the same L.
    let mut reversed = pts;
    reversed.reverse();
    for ring in [pts, reversed] {
        let (body, start, end) = prism(polygon(&ring), vec![], 4.0);
        let area = shoelace(&pts).abs();
        assert!((area - 1810.0).abs() < 1e-9, "the L's own area {area}");
        let mesh = mesh_of(&body, &spec(0.01));
        assert_clean(&mesh, "L");
        assert_eq!(euler(&mesh), 2);
        for cap in [start, end] {
            let got = area_on(&mesh, cap);
            assert!(
                (got - area).abs() <= 1e-9 * area,
                "cap {cap}: {got} against {area}"
            );
        }
        let v = enclosed(&mesh);
        assert!((v - 4.0 * area).abs() <= 1e-9 * 4.0 * area, "{v}");
    }
}

/// A hole far below the chord keeps its area: its circle is sampled to a polygon with area
/// (never two chords on one line), so the cap is the plate less that polygon, to rounding,
/// and the body stays closed with its genus.
#[test]
fn a_hole_far_below_the_chord_keeps_its_area() {
    let r = 0.0005;
    let hole = vec![Segment::circle(p(1.0, 2.0), r, Sense::Reversed)];
    let (body, start, end) = prism(
        polygon(&[
            p(-495.0, -495.0),
            p(495.0, -495.0),
            p(495.0, 495.0),
            p(-495.0, 495.0),
        ]),
        vec![hole],
        10.0,
    );
    for chord in [2.0, 0.05] {
        let mesh = mesh_of(&body, &spec(chord));
        assert_clean(&mesh, "tiny hole");
        assert_eq!(euler(&mesh), 0, "genus one at {chord}");
        // The rim's polygon: the polyline the wall's edge was sampled to.
        let rim: f64 = {
            let lines: Vec<_> = mesh
                .edges
                .iter()
                .filter(|l| {
                    l.points.iter().all(|&i| {
                        let q = mesh.positions[i as usize];
                        sqrt((q.x - 1.0) * (q.x - 1.0) + (q.y - 2.0) * (q.y - 2.0)) < 2.0 * r
                    })
                })
                .collect();
            assert!(!lines.is_empty(), "no rim edge at {chord}");
            let pts: Vec<Point2> = lines
                .iter()
                .flat_map(|l| {
                    l.points.iter().map(|&i| {
                        let q = mesh.positions[i as usize];
                        p(q.x, q.y)
                    })
                })
                .collect();
            // Distinct points of the circle, in angle order, enclose the polygon.
            let mut uniq: Vec<(f64, Point2)> = Vec::new();
            for q in pts {
                if !uniq
                    .iter()
                    .any(|(_, o)| (o.x - q.x).abs() + (o.y - q.y).abs() < 1e-12)
                {
                    uniq.push((fmath::atan2(q.y - 2.0, q.x - 1.0), q));
                }
            }
            uniq.sort_by(|a, b| a.0.total_cmp(&b.0));
            let ring: Vec<Point2> = uniq.iter().map(|&(_, q)| q).collect();
            assert!(ring.len() >= 3, "a rim of {} points at {chord}", ring.len());
            shoelace(&ring)
        };
        assert!(rim > 0.0, "the hole's polygon has no area at {chord}");
        let plate = 990.0 * 990.0;
        for cap in [start, end] {
            let got = area_on(&mesh, cap);
            let want = plate - rim;
            assert!(
                (got - want).abs() <= 1e-9 * plate,
                "cap {cap} at {chord}: {got} against {want}"
            );
        }
    }
}

/// Two holes that touch at a vertex they share are refused by the region, by name, before any
/// face exists to mesh: the pin's mesher had to bound such a face (`loops_touching_at_a_shared_vertex`),
/// here the loops that could would not make a face. The same holes a hair apart mesh, to the
/// square less both triangles.
#[test]
fn holes_touching_at_a_vertex_are_refused_and_a_hair_apart_they_mesh() {
    let d = Document::default();
    let outer = || polygon(&[p(0.0, 0.0), p(4.0, 0.0), p(4.0, 4.0), p(0.0, 4.0)]);
    let left = || polygon(&[p(1.0, 1.0), p(1.0, 3.0), p(2.0, 2.0)]);
    let touching = polygon(&[p(2.0, 2.0), p(3.0, 3.0), p(3.0, 1.0)]);
    let e = Region::new(outer(), vec![left(), touching], d.resolution()).unwrap_err();
    assert!(matches!(e, PlanarError::Touching { .. }), "{e:?}");
    let apart = polygon(&[p(2.001, 2.0), p(3.0, 3.0), p(3.0, 1.0)]);
    let region = Region::new(outer(), vec![left(), apart], d.resolution()).unwrap();
    let m = extrude(&region, &at(), Span::new(mm(0.0), mm(1.0)), &d).unwrap();
    let mesh = mesh_of(&m.body, &spec(0.01));
    assert_clean(&mesh, "holes a hair apart");
    assert_eq!(euler(&mesh), -2, "genus two");
    let want = 16.0
        - shoelace(&[p(1.0, 1.0), p(1.0, 3.0), p(2.0, 2.0)]).abs()
        - shoelace(&[p(2.001, 2.0), p(3.0, 3.0), p(3.0, 1.0)]).abs();
    for cap in [m.faces.start, m.faces.end] {
        let got = area_on(&mesh, cap);
        assert!((got - want).abs() < 1e-9, "{got} against {want}");
    }
}

// ---------------------------------------------------------------------------------------
// A placed or mirrored body is the original moved.

/// The same primitives at the origin and at a tilted far frame mesh to the same triangles
/// per face, the vertices of one the other's moved (the pin: a placed body meshes like the
/// original, `tri_face` equal).
#[test]
fn a_placed_body_meshes_like_the_original_moved() {
    let (home, away) = (at(), tilted());
    for (a, b) in closed_forms(&home).iter().zip(closed_forms(&away).iter()) {
        for chord in [0.05, 0.005] {
            let ma = mesh_of(&a.body, &spec(chord));
            let mb = mesh_of(&b.body, &spec(chord));
            assert_eq!(ma.positions.len(), mb.positions.len(), "{} {chord}", a.name);
            assert_eq!(ma.triangles.len(), mb.triangles.len(), "{} {chord}", a.name);
            let per_face = |m: &Mesh| {
                let mut c: HashMap<FaceId, usize> = HashMap::new();
                for f in &m.face_of {
                    *c.entry(scx_tess::face_id(*f)).or_default() += 1;
                }
                let mut v: Vec<(FaceId, usize)> = c.into_iter().collect();
                v.sort();
                v
            };
            assert_eq!(per_face(&ma), per_face(&mb), "{} {chord}", a.name);
            // Rigid: areas and enclosed volume are the same to rounding at the far origin.
            let (aa, ab) = (area_of(&ma), area_of(&mb));
            assert!(
                (aa - ab).abs() <= 1e-9 * aa,
                "{}: {aa} against {ab}",
                a.name
            );
            let (va, vb) = (enclosed(&ma), enclosed(&mb));
            assert!(
                (va - vb).abs() <= 1e-8 * va.abs(),
                "{}: {va} against {vb}",
                a.name
            );
        }
    }
}

/// A mirrored body meshes closed, wound outward, with the original's volume, area and Euler
/// characteristic: a mirror swaps every face's sides, so a mesh that kept its winding would
/// come out inside out.
#[test]
fn a_mirrored_body_meshes_outward_like_the_original() {
    let flip = Affine::from_axes(
        Vec3::new(-1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Point3::new(3.0, -2.0, 1.0),
    );
    for (kind, size) in [
        (Kind::Block, 2),
        (Kind::Cylinder, 4),
        (Kind::Cone, 4),
        (Kind::Sphere, 4),
        (Kind::Torus, 3),
        (Kind::Holed, 2),
        (Kind::Cavity, 1),
    ] {
        let plain = generated(kind, size, None);
        let mirror = generated(kind, size, Some(&flip));
        for chord in [0.1, 0.01] {
            let (a, b) = (
                mesh_of(&plain, &spec(chord)),
                mesh_of(&mirror, &spec(chord)),
            );
            assert_clean(&b, &format!("{kind:?} mirrored"));
            assert_eq!(euler(&a), euler(&b), "{kind:?}");
            let (va, vb) = (enclosed(&a), enclosed(&b));
            assert!(vb > 0.0, "{kind:?}: mirrored volume {vb}");
            assert!((va - vb).abs() <= 1e-9 * va, "{kind:?}: {va} against {vb}");
            let (aa, ab) = (area_of(&a), area_of(&b));
            assert!((aa - ab).abs() <= 1e-9 * aa, "{kind:?}: {aa} against {ab}");
        }
    }
}

// ---------------------------------------------------------------------------------------
// Faces between arcs, and a sphere with a hole.

/// A circular segment's area: the part of a circle of radius `r` beyond the chord at
/// distance `a` from its centre.
fn circular_segment(r: f64, a: f64) -> f64 {
    r * r * fmath::acos(a / r) - a * sqrt(r * r - a * a)
}

/// A thin lune, a half disc of radius 2.5 less a circle through the same ends 0.03 inside it
/// at the middle (the pin's `a_thin_lune_whose_chords_cross_meshes`: the outer arc's chords
/// sag more than the curves are apart), and one 1e-4 thin (`a_sliver_narrower_than_the_chord_
/// is_not_split_without_end`: the work stays bounded where the pin split sides toward the width). The prism meshes closed, each cap holds the lune's
/// closed-form area to the chord's sweep of its boundary, and its genus is none.
#[test]
fn a_thin_lune_between_two_arcs_meshes_with_its_area() {
    for gap in [0.03, 1e-4] {
        a_lune(gap);
    }
}

fn a_lune(gap: f64) {
    let (r, depth, chord) = (2.5, 5.0, 0.1);
    let d = (r * r - (r - gap) * (r - gap)) / (2.0 * (r - gap));
    let r2 = r - gap + d;
    let outer = vec![
        Segment::arc(p(0.0, 0.0), p(0.0, -r), p(0.0, r), Sense::Forward),
        Segment::arc(p(-d, 0.0), p(0.0, r), p(0.0, -r), Sense::Reversed),
    ];
    let doc = Document::default();
    let region = Region::new(outer, vec![], doc.resolution()).unwrap();
    let m = extrude(&region, &at(), Span::new(mm(0.0), mm(depth)), &doc).unwrap();
    let mesh = mesh_of(&m.body, &spec(chord));
    assert_clean_with_tips(&mesh, "lune");
    assert_eq!(euler(&mesh), 2);
    // The half disc less the inner circle's part beyond x = 0 (its segment at distance d).
    let lune = PI * r * r / 2.0 - circular_segment(r2, d);
    for cap in [m.faces.start, m.faces.end] {
        let got = area_on(&mesh, cap);
        // The mesh's boundary is chords: inside the arcs by their sag, at most the chord.
        let room = 2.0 * PI * r * chord / 2.0 + 1e-9;
        assert!(got > 0.0, "the lune keeps an area");
        assert!(
            got <= lune + 1e-9 && lune - got <= room,
            "{got} against {lune}"
        );
    }
}

/// A lens between two radius-1000 arcs crossing at `(+-10, 0)`: each arc sags 0.05 off its
/// chord, inside a 0.5 chord, so one chord apiece would leave a two-sided loop of no area.
/// A face with a boundary of no area cannot be meshed to its area; the mesh must keep the
/// lens its closed-form area or refuse it by name.
#[test]
fn a_lens_between_two_short_arcs_keeps_an_area_or_is_refused() {
    let (r, half) = (1000.0, 10.0);
    let c = sqrt(r * r - half * half);
    let outer = vec![
        Segment::arc(p(0.0, -c), p(half, 0.0), p(-half, 0.0), Sense::Forward),
        Segment::arc(p(0.0, c), p(-half, 0.0), p(half, 0.0), Sense::Forward),
    ];
    let doc = Document::default();
    let region = Region::new(outer, vec![], doc.resolution()).unwrap();
    let m = extrude(&region, &at(), Span::new(mm(0.0), mm(2.0)), &doc).unwrap();
    let lens = 2.0 * circular_segment(r, c);
    match tessellate(&m.body, &spec(0.5), &mut Budget::unlimited(), &Stop::new()) {
        Ok(mesh) => {
            assert_clean_with_tips(&mesh, "lens");
            for cap in [m.faces.start, m.faces.end] {
                let got = area_on(&mesh, cap);
                assert!(got > 0.0, "the lens cap has no area");
                assert!(
                    (got - lens).abs() <= 0.05 * 2.0 * 2.0 * half + 1e-9,
                    "{got} against {lens}"
                );
            }
        }
        Err(e) => panic!("the lens is refused: {e:?}"),
    }
}

/// A ball with a round hole cut in it (the pin's half sphere from SMLib, closed along its
/// seam): the sphere's face has its seam, its poles and an inner loop, the disc closes the cut.
/// The mesh is closed, one sphere's Euler characteristic, within the chord of the surface,
/// and encloses the ball less its cap, the closed form to the chord times the area.
#[test]
fn a_ball_with_a_round_hole_meshes_closed_along_its_seam() {
    let d = Document::default();
    let (r, offset) = (12.0, 4.0);
    let made = cut_sphere(&tilted(), mm(r), mm(offset), &d).unwrap();
    // The ball less the cap beyond y = offset: 4/3 pi r^3 less the cap's pi h^2 (3r - h) / 3.
    let h = r - offset;
    let volume = 4.0 / 3.0 * PI * r * r * r - PI * h * h * (3.0 * r - h) / 3.0;
    let area = 4.0 * PI * r * r - 2.0 * PI * r * h + PI * (r * r - offset * offset);
    for chord in [0.1, 0.01] {
        let mesh = mesh_of(&made.body, &spec(chord));
        assert_clean(&mesh, "cut sphere");
        assert_eq!(euler(&mesh), 2);
        let gap = oracle::volume_gap(&adapt(&mesh), volume, oracle::chord_bound(chord, area));
        assert!(gap.holds(), "{chord}: {gap:?}");
        for &(face, bound) in &mesh.chord_bound {
            assert!(bound.mm() <= chord * (1.0 + 1e-9), "{face:?}");
        }
    }
}

/// A cylinder shorter than the chord (the pin's `a_short_cylinder_keeps_both_rims_when_its_
/// vertices_have_a_larger_tolerance`): both rims are boundaries, the body is closed with the
/// genus of a ball and a volume (a polygon's area times the height, under the circle's).
#[test]
fn a_cylinder_shorter_than_the_chord_keeps_both_rims() {
    let d = Document::default();
    let (r, h) = (0.65, 0.00044);
    let made = cylinder(&at(), mm(r), mm(h), &d).unwrap();
    let mesh = mesh_of(&made.body, &spec(0.01));
    assert_clean(&mesh, "short cylinder");
    assert_eq!(euler(&mesh), 2);
    let v = enclosed(&mesh);
    assert!(
        v > 0.9 * PI * r * r * h && v <= PI * r * r * h,
        "volume {v}"
    );
    for cap in [made.faces.bottom, made.faces.top] {
        let a = area_on(&mesh, cap);
        assert!(
            a > 0.9 * PI * r * r && a <= PI * r * r * (1.0 + 1e-12),
            "cap {a}"
        );
    }
}

/// Bodies whose pcurves lie off their edges by a recorded accuracy (the pin's displaced
/// rims, `sag_refinement_keeps_displaced_cylinder_rims_and_reports_their_gap`) mesh closed on
/// the edges' own samples, within the chord of the closed-form volume, whatever the offset:
/// the mesh follows the shared edge, the displacement being the faces' gap and not the
/// mesh's.
#[test]
fn bodies_with_loose_pcurves_mesh_closed_on_their_edges() {
    let doc = Document::default();
    for (kind, volume, area) in [
        (Kind::Block, 1.0, 6.0),
        (Kind::Cylinder, 2.0 * PI, 6.0 * PI),
        (Kind::Sphere, 4.0 / 3.0 * PI, 4.0 * PI),
    ] {
        for offset in [1e-4, 0.02, 0.05] {
            let d = loose(kind, 0, 2, offset).unwrap();
            let body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
            let chord = 0.001;
            let mesh = mesh_of(&body, &spec(chord));
            assert_clean(&mesh, &format!("{kind:?} off by {offset}"));
            let gap = oracle::volume_gap(&adapt(&mesh), volume, oracle::chord_bound(chord, area));
            assert!(gap.holds(), "{kind:?} off by {offset}: {gap:?}");
        }
    }
}

/// A turning bound the chord already meets changes nothing (the pin's `an_arc_the_chord_
/// tolerance_already_divides_finely_is_left_alone`): a cylinder of radius 20 at a chord of
/// 0.01 is cut in far finer steps than a 0.5 rad turn, so the same mesh comes with the bound
/// as without it; a block, with nothing curved, comes the same at any angle.
#[test]
fn a_turning_bound_the_chord_already_meets_changes_nothing() {
    let d = Document::default();
    let cyl = cylinder(&at(), mm(20.0), mm(30.0), &d).unwrap().body;
    let plain = mesh_of(&cyl, &spec(0.01));
    let bounded = mesh_of(&cyl, &spec(0.01).with_angle(0.5).unwrap());
    assert_eq!(plain, bounded);
    let block = scx_testkit::bodies::made::block(&tilted(), [mm(30.0), mm(10.0), mm(2.0)], &d)
        .unwrap()
        .body;
    for a in [0.01, 0.5] {
        assert_eq!(
            mesh_of(&block, &spec(0.01)),
            mesh_of(&block, &spec(0.01).with_angle(a).unwrap())
        );
    }
}

/// A body's exact box, read without meshing, holds its mesh, and is not much larger (the
/// pin's `outline_bounds_hold_the_display_mesh`).
#[test]
fn the_exact_box_holds_the_mesh_and_is_not_much_larger() {
    let d = Document::default();
    let bodies = [
        cylinder(&tilted(), mm(4.0), mm(25.0), &d).unwrap().body,
        sphere(&tilted(), mm(7.0), &d).unwrap().body,
        torus(&tilted(), mm(10.0), mm(3.0), &d).unwrap().body,
        cone(&at(), [mm(4.0), mm(1.0)], mm(9.0), &d).unwrap().body,
    ];
    for body in &bodies {
        let bx = body.bounding_box().unwrap();
        let mesh = mesh_of(body, &spec(0.01));
        let slack = 1e-6;
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for q in &mesh.positions {
            assert!(bx.contains_point(*q, slack), "{q:?} outside {bx:?}");
            for (k, v) in [q.x, q.y, q.z].into_iter().enumerate() {
                lo[k] = lo[k].min(v);
                hi[k] = hi[k].max(v);
            }
        }
        let diag = |l: [f64; 3], h: [f64; 3]| {
            sqrt(
                (h[0] - l[0]) * (h[0] - l[0])
                    + (h[1] - l[1]) * (h[1] - l[1])
                    + (h[2] - l[2]) * (h[2] - l[2]),
            )
        };
        let box_diag = diag(
            [bx.x_min(), bx.y_min(), bx.z_min()],
            [bx.x_max(), bx.y_max(), bx.z_max()],
        );
        assert!(
            box_diag <= 1.5 * diag(lo, hi),
            "{box_diag} against {}",
            diag(lo, hi)
        );
    }
}
