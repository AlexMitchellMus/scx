// Written for solidcorex. Apache-2.0.
//! [`section`] and [`face_section`] (BO14) judged against closed forms: the areas of a
//! plane's sections of a box, sphere, cylinder, cone and torus, the lengths of their
//! boundaries, the boundary on both the plane and the body's surface, a sheet's section as a
//! wire, one face's section, and the typed refusals. No answer is read from the pin; its
//! `box_section_is_four_lines_ten_long` and `a_box_s_record_faces_section_at_their_index`
//! are ported as the box and face cases.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{PI, TAU};

use scx_boolean::{
    BooleanError, BooleanOp, BooleanRefusal, BooleanUnsupported, NoItems, SectionRefusal,
    SectionUnsupported, boolean, face_section, section,
};
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceId, FaceRecord, RegionId, ShellRecord,
    VertexId, VertexRecord,
};
use scx_check::{Class, Scope};
use scx_curve::{Curve, Line};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Sphere, Surface, SurfaceKind};
use scx_testkit::bodies::made::{block, cone, cylinder, sphere, torus};

fn frame(o: [f64; 3], z: [f64; 3]) -> Frame {
    let x = if z[2].abs() > 0.5 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 0.0, 1.0]
    };
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// The plane through `o` square to `n`.
fn plane(o: [f64; 3], n: [f64; 3]) -> Surface {
    Surface::Plane(Plane::new(frame(o, n)))
}

fn cuboid(lo: [f64; 3], hi: [f64; 3], doc: Document) -> Brep {
    let size = [0, 1, 2].map(|i| Length::from_mm(hi[i] - lo[i]));
    block(&frame(lo, [0.0, 0.0, 1.0]), size, &doc).unwrap().body
}

fn cyl(o: [f64; 3], r: f64, h: f64, doc: Document) -> Brep {
    cylinder(
        &frame(o, [0.0, 0.0, 1.0]),
        Length::from_mm(r),
        Length::from_mm(h),
        &doc,
    )
    .unwrap()
    .body
}

fn ball(o: [f64; 3], r: f64, doc: Document) -> Brep {
    sphere(&frame(o, [0.0, 0.0, 1.0]), Length::from_mm(r), &doc)
        .unwrap()
        .body
}

fn ring(major: f64, minor: f64, doc: Document) -> Brep {
    torus(
        &frame([0.0; 3], [0.0, 0.0, 1.0]),
        Length::from_mm(major),
        Length::from_mm(minor),
        &doc,
    )
    .unwrap()
    .body
}

fn run(body: &Brep, by: &Surface, doc: Document) -> Result<Done<NoItems>, BooleanError> {
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    section(body, by, &mut cx)
}

fn run_face(
    body: &Brep,
    face: FaceId,
    by: &Surface,
    doc: Document,
) -> Result<Done<NoItems>, BooleanError> {
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    face_section(body, face, by, &mut cx)
}

fn cut(body: &Brep, by: &Surface, doc: Document) -> Brep {
    run(body, by, doc).unwrap_or_else(|e| panic!("{e:?}")).body
}

fn acc() -> RelAccuracy {
    RelAccuracy::new(1e-10).unwrap()
}

fn area(body: &Brep) -> f64 {
    body.faces()
        .map(|f| {
            scx_mass::face_area(
                f,
                acc(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        })
        .sum()
}

/// Each edge's length, ascending.
fn lengths(body: &Brep) -> Vec<f64> {
    let mut v: Vec<f64> = body
        .edges()
        .map(|e| {
            scx_mass::edge_length(e, acc(), &mut Budget::unlimited(), &Stop::new())
                .unwrap()
                .value
        })
        .collect();
    v.sort_by(f64::total_cmp);
    v
}

#[track_caller]
fn near(got: f64, want: f64, tol: f64) {
    assert!(
        (got - want).abs() <= tol * want.abs().max(1.0),
        "{got} against {want}"
    );
}

#[track_caller]
fn same(got: &[f64], want: &[f64]) {
    let mut want = want.to_vec();
    want.sort_by(f64::total_cmp);
    assert_eq!(got.len(), want.len(), "{got:?} against {want:?}");
    for (g, w) in got.iter().zip(&want) {
        near(*g, *w, 1e-7);
    }
}

/// A sheet: every face void on both sides, every edge free (one fin), and scx-check's
/// class `Sheet`.
#[track_caller]
fn is_sheet(body: &Brep, doc: Document) {
    assert!(body.edges().all(|e| e.fins().len() == 1));
    is_joined_sheet(body, doc);
}

/// `body` checks as a sheet, its edges open or between two of its faces.
fn is_joined_sheet(body: &Brep, doc: Document) {
    assert!(body.faces().len() > 0);
    assert!(body.regions().all(|r| !r.is_solid()));
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let class = scx_check::check(body, &mut cx, Scope::Import)
        .unwrap()
        .class;
    assert_eq!(class, Class::Sheet);
}

/// Every edge of `body` sampled at nine points lies within `tol` of the plane (`o`, `n`)
/// and has `on(p)` (its distance to the body's surface) within `tol`.
#[track_caller]
fn on_both(body: &Brep, o: [f64; 3], n: [f64; 3], on: impl Fn(Point3) -> f64, tol: f64) {
    let o = Point3::new(o[0], o[1], o[2]);
    let n = Vec3::new(n[0], n[1], n[2]);
    for e in body.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        for k in 0..=8 {
            let p = curve.point(interval.min() + interval.length() * f64::from(k) / 8.0);
            assert!((p - o).dot(n).abs() <= tol, "{p:?} off the plane");
            assert!(on(p) <= tol, "{p:?} off the body by {}", on(p));
        }
    }
}

/// The pin's `box_section_is_four_lines_ten_long`: a 10 mm box cut by x = 5 is a 10 by 10
/// square, its four edges ten long at x = 5 on the box's side faces.
#[test]
fn a_box_s_section_is_a_square_of_four_lines_ten_long() {
    let doc = Document::default();
    let b = cuboid([0.0; 3], [10.0; 3], doc);
    let s = cut(&b, &plane([5.0, 5.0, 5.0], [1.0, 0.0, 0.0]), doc);
    is_sheet(&s, doc);
    assert_eq!(s.faces().len(), 1);
    near(area(&s), 100.0, 1e-12);
    same(&lengths(&s), &[10.0; 4]);
    let off_box = |p: Point3| {
        [p.y, 10.0 - p.y, p.z, 10.0 - p.z]
            .into_iter()
            .map(f64::abs)
            .fold(f64::INFINITY, f64::min)
    };
    on_both(&s, [5.0; 3], [1.0, 0.0, 0.0], off_box, 1e-9);
}

/// A plane at a slant through a box: x + y + z = 15 cuts a 10 mm cube through the middles of
/// six edges, a regular hexagon of side 5 sqrt 2 and area (3 sqrt 3 / 2) s^2.
#[test]
fn a_cube_s_middle_section_on_its_diagonal_is_a_regular_hexagon() {
    let doc = Document::default();
    let b = cuboid([0.0; 3], [10.0; 3], doc);
    let s = cut(&b, &plane([5.0; 3], [1.0, 1.0, 1.0]), doc);
    is_sheet(&s, doc);
    let side = 5.0 * 2f64.sqrt();
    near(area(&s), 1.5 * 3f64.sqrt() * side * side, 1e-10);
    same(&lengths(&s), &[side; 6]);
}

/// A sphere of radius 2 cut at height d from its centre: a disc of area pi (r^2 - d^2),
/// bounded by a circle of that radius on the sphere.
#[test]
fn a_sphere_s_section_is_a_disc() {
    let doc = Document::default();
    let b = ball([1.0, 2.0, 3.0], 2.0, doc);
    for d in [0.0, 1.0, -1.5] {
        let s = cut(&b, &plane([1.0, 2.0, 3.0 + d], [0.0, 0.0, 1.0]), doc);
        is_sheet(&s, doc);
        near(area(&s), PI * (4.0 - d * d), 1e-9);
        let c = Point3::new(1.0, 2.0, 3.0);
        on_both(
            &s,
            [1.0, 2.0, 3.0 + d],
            [0.0, 0.0, 1.0],
            |p| ((p - c).length() - 2.0).abs(),
            1e-9,
        );
        let total: f64 = lengths(&s).iter().sum();
        near(total, TAU * (4.0 - d * d).sqrt(), 1e-9);
    }
}

/// A cylinder of radius 1.5 and height 4: across its axis a disc of pi r^2; along it, through
/// the axis, a 3 by 4 rectangle; at a slant through the wall only, an ellipse of area
/// pi r^2 / cos(theta).
#[test]
fn a_cylinder_s_sections() {
    let doc = Document::default();
    let r = 1.5;
    let b = cyl([0.0; 3], r, 4.0, doc);
    let on_wall = |p: Point3| ((p.x * p.x + p.y * p.y).sqrt() - r).abs();

    let disc = cut(&b, &plane([0.0, 0.0, 2.5], [0.0, 0.0, 1.0]), doc);
    is_sheet(&disc, doc);
    near(area(&disc), PI * r * r, 1e-9);
    on_both(&disc, [0.0, 0.0, 2.5], [0.0, 0.0, 1.0], on_wall, 1e-9);

    let along = cut(&b, &plane([0.0; 3], [1.0, 0.0, 0.0]), doc);
    is_sheet(&along, doc);
    near(area(&along), 2.0 * r * 4.0, 1e-9);

    let theta = 0.3_f64;
    let n = [fmath::sin(theta), 0.0, fmath::cos(theta)];
    let slant = cut(&b, &plane([0.0, 0.0, 2.0], n), doc);
    is_sheet(&slant, doc);
    near(area(&slant), PI * r * r / fmath::cos(theta), 1e-9);
    on_both(&slant, [0.0, 0.0, 2.0], n, on_wall, 1e-9);
}

/// A cone of radii 2 and 1 over height 2, cut across its axis at height 1: a disc of
/// radius 1.5.
#[test]
fn a_cone_s_section_across_its_axis_is_a_disc() {
    let doc = Document::default();
    let b = cone(
        &frame([0.0; 3], [0.0, 0.0, 1.0]),
        [Length::from_mm(2.0), Length::from_mm(1.0)],
        Length::from_mm(2.0),
        &doc,
    )
    .unwrap()
    .body;
    let s = cut(&b, &plane([0.0, 0.0, 1.0], [0.0, 0.0, 1.0]), doc);
    is_sheet(&s, doc);
    near(area(&s), PI * 1.5 * 1.5, 1e-9);
}

/// A torus of radii 3 and 1: across its axis at height d, an annulus of area
/// 4 pi R sqrt(r^2 - d^2); through its axis, two discs of pi r^2.
#[test]
fn a_torus_s_sections() {
    let doc = Document::default();
    let (big, small) = (3.0, 1.0);
    let b = ring(big, small, doc);
    let on_tube = |p: Point3| {
        let rho = (p.x * p.x + p.y * p.y).sqrt() - big;
        ((rho * rho + p.z * p.z).sqrt() - small).abs()
    };
    for d in [0.0, 0.5] {
        let s = cut(&b, &plane([0.0, 0.0, d], [0.0, 0.0, 1.0]), doc);
        is_sheet(&s, doc);
        near(
            area(&s),
            4.0 * PI * big * (small * small - d * d).sqrt(),
            1e-9,
        );
        on_both(&s, [0.0, 0.0, d], [0.0, 0.0, 1.0], on_tube, 1e-9);
    }
    let s = cut(&b, &plane([0.0; 3], [1.0, 0.0, 0.0]), doc);
    is_sheet(&s, doc);
    assert_eq!(s.faces().len(), 2);
    near(area(&s), 2.0 * PI * small * small, 1e-9);
    on_both(&s, [0.0; 3], [1.0, 0.0, 0.0], on_tube, 1e-9);
}

/// A plane that misses the body gives a body of nothing.
#[test]
fn a_plane_that_misses_gives_nothing() {
    let doc = Document::default();
    let b = cuboid([0.0; 3], [1.0; 3], doc);
    let s = cut(&b, &plane([0.0, 0.0, 3.0], [0.0, 0.0, 1.0]), doc);
    assert_eq!(s.faces().len(), 0);
    assert_eq!(s.edges().len(), 0);
    assert_eq!(s.vertices().len(), 0);
}

/// A plane on a face of the box: the section is that face, the closure of the meet.
#[test]
fn a_plane_on_a_face_gives_the_face() {
    let doc = Document::default();
    let b = cuboid([0.0; 3], [2.0, 3.0, 1.0], doc);
    for z in [0.0, 1.0] {
        let s = cut(&b, &plane([0.0, 0.0, z], [0.0, 0.0, 1.0]), doc);
        is_sheet(&s, doc);
        near(area(&s), 6.0, 1e-12);
        same(&lengths(&s), &[2.0, 2.0, 3.0, 3.0]);
    }
}

/// A plane that only touches a solid: the closure of the meet is lower-dimensional. A
/// tangent plane on a sphere's pole is that point; a plane through a box's edge and outside
/// it, the edge; one through its corner, the corner; a plane tangent to a cylinder's wall, the
/// line of contact as long as the cylinder.
#[test]
fn a_plane_that_touches_gives_points_and_wires() {
    let doc = Document::default();
    let pole = cut(
        &ball([0.0; 3], 2.0, doc),
        &plane([0.0, 0.0, 2.0], [0.0, 0.0, 1.0]),
        doc,
    );
    assert_eq!((pole.faces().len(), pole.edges().len()), (0, 0));
    let points: Vec<Point3> = pole.vertices().map(scx_brep::Vertex::point).collect();
    assert_eq!(points.len(), 1);
    assert!((points[0] - Point3::new(0.0, 0.0, 2.0)).length() <= 1e-9);

    let b = cuboid([0.0; 3], [10.0; 3], doc);
    let edge = cut(&b, &plane([0.0; 3], [1.0, 1.0, 0.0]), doc);
    assert_eq!(edge.faces().len(), 0);
    same(&lengths(&edge), &[10.0]);
    on_both(
        &edge,
        [0.0; 3],
        [1.0, 1.0, 0.0],
        |p| fmath::hypot(p.x, p.y),
        1e-12,
    );

    let corner = cut(&b, &plane([0.0; 3], [1.0, 1.0, 1.0]), doc);
    assert_eq!((corner.faces().len(), corner.edges().len()), (0, 0));
    let points: Vec<Point3> = corner.vertices().map(scx_brep::Vertex::point).collect();
    assert_eq!(points.len(), 1);
    assert!((points[0] - Point3::new(0.0, 0.0, 0.0)).length() <= 1e-12);

    let wall = cut(
        &cyl([0.0; 3], 1.5, 4.0, doc),
        &plane([1.5, 0.0, 0.0], [1.0, 0.0, 0.0]),
        doc,
    );
    assert_eq!(wall.faces().len(), 0);
    same(&lengths(&wall), &[4.0]);
    on_both(&wall, [1.5, 0.0, 0.0], [1.0, 0.0, 0.0], |p| p.y.abs(), 1e-9);
}

/// A plane on one solid's face that touches another solid of the same body at a point
/// (PF1304, the pin's `create_planar_section_curves` keeps a touch point beside the
/// crossings): the sheet with the point beside it, a lone vertex of its own shell.
#[test]
fn a_touch_beside_the_sheet_is_a_lone_vertex_beside_it() {
    let doc = Document::default();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let two = boolean(
        &cuboid([0.0; 3], [1.0; 3], doc),
        &ball([5.0, 0.0, 0.0], 1.0, doc),
        BooleanOp::Union,
        &mut cx,
    )
    .unwrap()
    .body;
    let s = cut(&two, &plane([0.0, 0.0, 1.0], [0.0, 0.0, 1.0]), doc);
    assert_eq!((s.faces().len(), s.edges().len()), (1, 4));
    near(area(&s), 1.0, 1e-9);
    let lone: Vec<Point3> = s
        .shells()
        .flat_map(|sh| sh.record().lone_vertices.clone())
        .map(|v| s.vertex(v).unwrap().point())
        .collect();
    assert_eq!(lone.len(), 1);
    assert!((lone[0] - Point3::new(5.0, 0.0, 1.0)).length() <= 1e-9);
    // Lower, the plane crosses both: a square and a disc.
    let s = cut(&two, &plane([0.0, 0.0, 0.5], [0.0, 0.0, 1.0]), doc);
    is_sheet(&s, doc);
    near(area(&s), 1.0 + PI * 0.75, 1e-9);
}

/// A sheet cut by a plane is a wire: the box's square section, cut by z = 5, is the line
/// across it, ten long; the sphere's disc, cut through its centre, its diameter.
#[test]
fn a_sheet_s_section_is_a_wire() {
    let doc = Document::default();
    let b = cuboid([0.0; 3], [10.0; 3], doc);
    let square = cut(&b, &plane([5.0; 3], [1.0, 0.0, 0.0]), doc);
    let line = cut(&square, &plane([0.0, 0.0, 5.0], [0.0, 0.0, 1.0]), doc);
    assert_eq!(line.faces().len(), 0);
    same(&lengths(&line), &[10.0]);
    on_both(
        &line,
        [5.0, 0.0, 5.0],
        [1.0, 0.0, 0.0],
        |p| (p.z - 5.0).abs(),
        1e-9,
    );

    let disc = cut(
        &ball([0.0; 3], 2.0, doc),
        &plane([0.0; 3], [0.0, 0.0, 1.0]),
        doc,
    );
    let chord = cut(&disc, &plane([0.0, 1.0, 0.0], [0.0, 1.0, 0.0]), doc);
    assert_eq!(chord.faces().len(), 0);
    same(&lengths(&chord), &[2.0 * 3f64.sqrt()]);
}

/// The pin's `a_box_s_record_faces_section_at_their_index`: z = 5 cuts each of a 10 mm box's
/// four side faces in one line at z = 5, ten long, and misses the top and bottom.
#[test]
fn one_face_s_section() {
    let doc = Document::default();
    let b = cuboid([0.0; 3], [10.0; 3], doc);
    let by = plane([0.0, 0.0, 5.0], [0.0, 0.0, 2.0]);
    let mut cut_faces = 0;
    for f in b.faces() {
        let w = run_face(&b, f.id(), &by, doc).unwrap().body;
        assert_eq!(w.faces().len(), 0);
        match lengths(&w).as_slice() {
            [] => {}
            [l] => {
                near(*l, 10.0, 1e-12);
                on_both(&w, [0.0, 0.0, 5.0], [0.0, 0.0, 1.0], |_| 0.0, 1e-12);
                cut_faces += 1;
            }
            other => panic!("{other:?}"),
        }
    }
    assert_eq!(cut_faces, 4);
}

/// One face of a sphere through its centre: the great circle, 2 pi r long.
#[test]
fn one_face_of_a_sphere() {
    let doc = Document::default();
    let b = ball([0.0; 3], 2.0, doc);
    let f = b.faces().next().unwrap().id();
    let w = run_face(&b, f, &plane([0.0; 3], [0.0, 0.0, 1.0]), doc)
        .unwrap()
        .body;
    let total: f64 = lengths(&w).iter().sum();
    near(total, TAU * 2.0, 1e-9);
}

#[test]
fn refusals() {
    let doc = Document::default();
    let b = cuboid([0.0; 3], [1.0; 3], doc);
    let ball_surface = Surface::Sphere(
        Sphere::new(
            frame([0.0; 3], [0.0, 0.0, 1.0]),
            Length::from_mm(1.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    assert_eq!(
        run(&b, &ball_surface, doc).err(),
        Some(BooleanError::Unsupported(BooleanUnsupported::Section(
            SectionUnsupported::Surface(SurfaceKind::Sphere)
        )))
    );
    let by = plane([0.0, 0.0, 0.5], [0.0, 0.0, 1.0]);
    let missing = FaceId::from_raw(99);
    assert_eq!(
        run_face(&b, missing, &by, doc).err(),
        Some(BooleanError::Refused(BooleanRefusal::Section(
            SectionRefusal::NoFace(missing)
        )))
    );
}

/// A sheet of planar polygons, each a ring of corners counter-clockwise about its front,
/// every face void on both sides, all in one shell (they must join across edges or at
/// vertices). Corners are shared where they are equal; each straight edge is written once.
fn polygons(rings: &[&[[f64; 3]]], doc: Document) -> Brep {
    bodies(&[(rings, false)], doc)
}

/// A body of planar polygons in groups: each group one shell of its faces, a closed solid
/// (rings counter-clockwise about their outward normals) bounding a region of its own when
/// its flag is set, else a sheet void on both sides. Corners are shared where they are
/// equal; each straight edge is written once.
fn bodies(groups: &[(&[&[[f64; 3]]], bool)], doc: Document) -> Brep {
    let mut draft = Draft::new();
    let mut verts: Vec<([f64; 3], VertexId)> = Vec::new();
    let mut lines: Vec<((VertexId, VertexId), EdgeId)> = Vec::new();
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    for &(rings, solid) in groups {
        let outer = draft
            .add_shell(ShellRecord::new(RegionId::OUTSIDE))
            .unwrap();
        let sides = if solid {
            let region = draft.add_region(true).unwrap();
            [outer, draft.add_shell(ShellRecord::new(region)).unwrap()]
        } else {
            [outer, outer]
        };
        for ring in rings {
            let ids: Vec<VertexId> = ring
                .iter()
                .map(|c| {
                    if let Some(&(_, v)) = verts.iter().find(|(p, _)| p == c) {
                        v
                    } else {
                        let v = draft
                            .add_vertex(VertexRecord::new(Point3::new(c[0], c[1], c[2])))
                            .unwrap();
                        verts.push((*c, v));
                        v
                    }
                })
                .collect();
            let mut uses = Vec::new();
            for (&a, &b) in ids.iter().zip(ids.iter().cycle().skip(1)) {
                let (lo, hi, sense) = if a < b {
                    (a, b, Sense::Forward)
                } else {
                    (b, a, Sense::Reversed)
                };
                let e = if let Some(&(_, e)) = lines.iter().find(|(k, _)| *k == (lo, hi)) {
                    e
                } else {
                    let p = draft.vertex(lo).unwrap().point();
                    let q = draft.vertex(hi).unwrap().point();
                    let e = draft
                        .add_edge(EdgeGeom::new(
                            EdgeShape::Curve {
                                curve: Curve::Line(Line::new(p, q - p).unwrap()),
                                interval: unit,
                            },
                            [lo, hi],
                        ))
                        .unwrap();
                    lines.push(((lo, hi), e));
                    e
                };
                uses.push((e, sense));
            }
            let p = |k: usize| Point3::new(ring[k][0], ring[k][1], ring[k][2]);
            let (p0, p1, p2) = (p(0), p(1), p(2));
            let normal = (p1 - p0).cross(p2 - p1);
            let frame = Frame::new(p0, normal, p1 - p0).unwrap();
            let surface = Surface::Plane(Plane::new(frame));
            let loops = draft.exact_loops(&surface, &[uses], &doc).unwrap();
            draft
                .add_face(FaceRecord::new(surface, sides, loops))
                .unwrap();
        }
    }
    draft.finish(&doc).unwrap().0
}

/// The unit box's faces, each counter-clockwise about its outward normal.
const UNIT_BOX: [&[[f64; 3]]; 6] = [
    &[
        [0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
    ],
    &[
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
    ],
    &[
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 0.0, 1.0],
        [0.0, 0.0, 1.0],
    ],
    &[
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [1.0, 1.0, 1.0],
        [1.0, 0.0, 1.0],
    ],
    &[
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 1.0, 1.0],
        [1.0, 1.0, 1.0],
    ],
    &[
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 1.0],
        [0.0, 1.0, 1.0],
    ],
];

/// Each wire edge's length (edges of no face), ascending.
fn wire_lengths(body: &Brep) -> Vec<f64> {
    let mut v: Vec<f64> = body
        .shells()
        .flat_map(|sh| sh.record().wires.clone())
        .map(|e| {
            scx_mass::edge_length(
                body.edge(e).unwrap(),
                acc(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        })
        .collect();
    v.sort_by(f64::total_cmp);
    v
}

/// A sheet lying in the plane is its own section (PF1304; the pin skips such a face and
/// answers nothing for it): the unit square cut from the box by z = 0.5, cut again by the
/// same plane, is that square, and so is its one face's section.
#[test]
fn a_sheet_in_the_plane_is_its_own_section() {
    let doc = Document::default();
    let by = plane([0.0, 0.0, 0.5], [0.0, 0.0, 1.0]);
    let square = cut(&cuboid([0.0; 3], [1.0; 3], doc), &by, doc);
    let again = cut(&square, &by, doc);
    is_sheet(&again, doc);
    near(area(&again), 1.0, 1e-12);
    same(&lengths(&again), &[1.0; 4]);
    assert!(wire_lengths(&again).is_empty());
    let f = square.faces().next().unwrap().id();
    let one = run_face(&square, f, &by, doc).unwrap().body;
    is_sheet(&one, doc);
    near(area(&one), 1.0, 1e-12);
    // A solid's face lying in the plane, sectioned alone, is that face as a sheet.
    let b = cuboid([0.0; 3], [2.0, 3.0, 1.0], doc);
    let bottom = plane([0.0; 3], [0.0, 0.0, 1.0]);
    let mut lying = 0;
    for f in b.faces() {
        let w = run_face(&b, f.id(), &bottom, doc).unwrap().body;
        if w.faces().len() > 0 {
            is_sheet(&w, doc);
            near(area(&w), 6.0, 1e-12);
            lying += 1;
        }
    }
    assert_eq!(lying, 1);
}

/// A sheet folded up off the plane along an edge of its face in the plane: the section is
/// the flat face alone, the fold edge being its own edge, not a wire beside it.
#[test]
fn a_fold_off_the_plane_adds_nothing_beside_the_face() {
    let doc = Document::default();
    let l = polygons(
        &[
            &[
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [1.0, 1.0, 0.0],
                [0.0, 1.0, 0.0],
            ],
            &[
                [1.0, 0.0, 0.0],
                [1.0, 0.0, 1.0],
                [1.0, 1.0, 1.0],
                [1.0, 1.0, 0.0],
            ],
        ],
        doc,
    );
    let s = cut(&l, &plane([0.0; 3], [0.0, 0.0, 1.0]), doc);
    is_sheet(&s, doc);
    near(area(&s), 1.0, 1e-12);
    same(&lengths(&s), &[1.0; 4]);
    assert!(wire_lengths(&s).is_empty());
}

/// A sheet with a face in the plane and, beyond a ridge, a face that crosses it: the flat
/// face and the crossing's line beside it, a wire of its own shell.
#[test]
fn a_crossing_beside_a_face_in_the_plane_is_a_wire_beside_it() {
    let doc = Document::default();
    let ridge = polygons(
        &[
            &[
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [1.0, 1.0, 0.0],
                [0.0, 1.0, 0.0],
            ],
            &[
                [1.0, 0.0, 0.0],
                [2.0, 0.0, 1.0],
                [2.0, 1.0, 1.0],
                [1.0, 1.0, 0.0],
            ],
            &[
                [2.0, 0.0, 1.0],
                [3.0, 0.0, -1.0],
                [3.0, 1.0, -1.0],
                [2.0, 1.0, 1.0],
            ],
        ],
        doc,
    );
    let s = cut(&ridge, &plane([0.0; 3], [0.0, 0.0, 1.0]), doc);
    assert_eq!(s.faces().len(), 1);
    near(area(&s), 1.0, 1e-12);
    same(&wire_lengths(&s), &[1.0]);
    assert_eq!(s.shells().count(), 2);
    on_both(&s, [0.0; 3], [0.0, 0.0, 1.0], |_| 0.0, 1e-12);
    let wire_at = s
        .shells()
        .flat_map(|sh| sh.record().wires.clone())
        .map(|e| s.edge(e).unwrap())
        .flat_map(scx_brep::Edge::ends)
        .map(|v| s.vertex(v).unwrap().point().x)
        .collect::<Vec<_>>();
    for x in wire_at {
        near(x, 2.5, 1e-12);
    }
}

/// A face that crosses the plane in a line from a corner of the face lying in it (the two
/// faces joined at that vertex alone): the line ends at the face's corner and is a wire of
/// the face's shell.
#[test]
fn a_crossing_from_a_corner_of_the_face_in_the_plane_joins_its_shell() {
    let doc = Document::default();
    let pinched = polygons(
        &[
            &[
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [1.0, 1.0, 0.0],
                [0.0, 1.0, 0.0],
            ],
            &[
                [1.0, 1.0, -1.0],
                [1.0, 2.0, -1.0],
                [1.0, 2.0, 1.0],
                [1.0, 1.0, 1.0],
                [1.0, 1.0, 0.0],
            ],
        ],
        doc,
    );
    let s = cut(&pinched, &plane([0.0; 3], [0.0, 0.0, 1.0]), doc);
    assert_eq!(s.faces().len(), 1);
    near(area(&s), 1.0, 1e-12);
    same(&wire_lengths(&s), &[1.0]);
    assert_eq!(s.shells().count(), 1);
    assert_eq!(s.vertices().len(), 5);
}

/// A unit box and, apart from it, the sheet `fin`: a body of a solid and a sheet.
fn with_fin(fin: &[&[[f64; 3]]], doc: Document) -> Brep {
    bodies(&[(&UNIT_BOX, true), (fin, false)], doc)
}

/// A body of a solid and a sheet (PF1304; the pin sections every face and keeps the curves):
/// a unit box and a unit fin standing apart from it in y = 0.5. Across both (z = 0.5) the
/// section is the box's square with the fin's line beside it, a shell of its own; across the
/// fin alone (x = 2.5) it is the fin's line; in the fin's plane, the square and the fin.
#[test]
fn a_body_of_a_solid_and_a_sheet_is_sectioned_as_both() {
    let doc = Document::default();
    let b = with_fin(
        &[&[
            [2.0, 0.5, 0.0],
            [3.0, 0.5, 0.0],
            [3.0, 0.5, 1.0],
            [2.0, 0.5, 1.0],
        ]],
        doc,
    );
    let s = cut(&b, &plane([0.0, 0.0, 0.5], [0.0, 0.0, 1.0]), doc);
    near(area(&s), 1.0, 1e-12);
    same(&wire_lengths(&s), &[1.0]);
    assert_eq!(s.shells().count(), 2);
    on_both(&s, [0.0, 0.0, 0.5], [0.0, 0.0, 1.0], |_| 0.0, 1e-12);

    let fin_only = cut(&b, &plane([2.5, 0.0, 0.0], [1.0, 0.0, 0.0]), doc);
    assert_eq!(fin_only.faces().len(), 0);
    same(&lengths(&fin_only), &[1.0]);

    // The fin in the plane while the plane crosses the box: the box's unit square and the
    // fin's face, each a shell of its own.
    let both = cut(&b, &plane([0.0, 0.5, 0.0], [0.0, 1.0, 0.0]), doc);
    assert_eq!(both.faces().len(), 2);
    near(area(&both), 2.0, 1e-12);
    assert_eq!(both.shells().count(), 2);
    assert!(wire_lengths(&both).is_empty());
    is_sheet(&both, doc);

    // A fin in the box's top plane sharing the box's corner: the top face and the fin, one
    // shell joined at that vertex.
    let corner = with_fin(
        &[&[
            [1.0, 1.0, 1.0],
            [2.0, 1.0, 1.0],
            [2.0, 2.0, 1.0],
            [1.0, 2.0, 1.0],
        ]],
        doc,
    );
    let joined = cut(&corner, &plane([0.0, 0.0, 1.0], [0.0, 0.0, 1.0]), doc);
    assert_eq!(joined.faces().len(), 2);
    near(area(&joined), 2.0, 1e-12);
    assert_eq!(joined.shells().count(), 1);
    assert_eq!(joined.vertices().len(), 7);
    is_sheet(&joined, doc);
}

/// Every edge of `body` a straight piece lying on one of the segments `pin` (the pin's
/// section curves, ends as the probe printed them), and each segment covered end to end once
/// by the edges lying on it: the edges are the pin's curve set, cut where another curve's end
/// falls inside one, a piece two curves share one edge.
fn pin_curves(body: &Brep, pin: &[[[f64; 2]; 2]], z: f64) {
    let p = |q: [f64; 2]| Point3::new(q[0], q[1], z);
    let on = |s: &[[f64; 2]; 2], x: Point3| {
        let (a, b) = (p(s[0]), p(s[1]));
        let d = b - a;
        let t = (x - a).dot(d) / d.length_squared();
        (-1e-12..=1.0 + 1e-12).contains(&t) && (a + d * t).distance(x) < 1e-12
    };
    let mut covered = vec![0.0; pin.len()];
    for e in body.edges() {
        let (a, b) = (e.start().point(), e.end().point());
        let mut any = false;
        for (s, c) in pin.iter().zip(&mut covered) {
            if on(s, a) && on(s, b) {
                *c += a.distance(b);
                any = true;
            }
        }
        assert!(any, "edge {a:?} {b:?} on no pin curve");
    }
    for (s, c) in pin.iter().zip(covered) {
        near(c, p(s[0]).distance(p(s[1])), 1e-12);
    }
}

/// The box's top square, the pin's first four curves in every case below.
const TOP: [[[f64; 2]; 2]; 4] = [
    [[0.0, 0.0], [0.0, 1.0]],
    [[0.0, 0.0], [1.0, 0.0]],
    [[1.0, 0.0], [1.0, 1.0]],
    [[0.0, 1.0], [1.0, 1.0]],
];

/// A body of a solid and a sheet whose sheet lies in the plane meeting the solid's section
/// along an edge (PF1304, the pin's `create_planar_section_curves`, probed 12-06): a unit
/// box and a fin x 1..2 in its top plane, `y` its span. The section is one sheet of the top
/// face and the fin joined where the fin's edge runs along the box's top edge x = 1, that
/// edge cut at the fin's corners inside it (and the fin's at the box's), and its curves are
/// the pin's (`fin` the pin's curves after the top square's: the fin's edge lying whole on
/// the box's is not among them).
fn fin_along(y: [f64; 2], fin: &[[[f64; 2]; 2]], faces: usize, edges: usize) {
    let doc = Document::default();
    let b = with_fin(
        &[&[
            [1.0, y[0], 1.0],
            [2.0, y[0], 1.0],
            [2.0, y[1], 1.0],
            [1.0, y[1], 1.0],
        ]],
        doc,
    );
    let s = cut(&b, &plane([0.0, 0.0, 1.0], [0.0, 0.0, 1.0]), doc);
    is_joined_sheet(&s, doc);
    // The joined edge is one, between the top's face and the fin's.
    assert_eq!(
        s.edges().filter(|e| e.fins().len() == 2).count(),
        1,
        "{y:?}"
    );
    assert_eq!(s.faces().len(), faces, "{y:?}");
    assert_eq!(s.edges().len(), edges, "{y:?}");
    assert_eq!(s.shells().count(), 1, "{y:?}");
    near(area(&s), 1.0 + (y[1] - y[0]), 1e-12);
    assert!(wire_lengths(&s).is_empty());
    let pin: Vec<_> = TOP.iter().chain(fin).copied().collect();
    pin_curves(&s, &pin, 1.0);
}

#[test]
fn a_fin_along_the_solid_s_section_in_the_plane_joins_it() {
    // Corners inside the box's edge: the pin keeps 7 curves (the fin's edge on the box's
    // is dropped); the box's edge is cut in three, its middle the fin's.
    fin_along(
        [0.25, 0.75],
        &[
            [[1.0, 0.25], [2.0, 0.25]],
            [[2.0, 0.25], [2.0, 0.75]],
            [[1.0, 0.75], [2.0, 0.75]],
        ],
        2,
        9,
    );
    // (Along the whole edge, the pin's 7 curves, is not a body here: the box's edge would
    // hold three faces of two shells.)
    // Longer than the edge, past both its ends: the pin keeps the fin's edge too (8 curves,
    // the box's lying on it), so the fin's edge is cut at the box's corners.
    fin_along(
        [-0.5, 1.5],
        &[
            [[1.0, -0.5], [1.0, 1.5]],
            [[1.0, -0.5], [2.0, -0.5]],
            [[2.0, -0.5], [2.0, 1.5]],
            [[1.0, 1.5], [2.0, 1.5]],
        ],
        2,
        9,
    );
    // One corner inside the box's edge, past its other end: 8 curves.
    fin_along(
        [0.5, 1.5],
        &[
            [[1.0, 0.5], [1.0, 1.5]],
            [[1.0, 0.5], [2.0, 0.5]],
            [[2.0, 0.5], [2.0, 1.5]],
            [[1.0, 1.5], [2.0, 1.5]],
        ],
        2,
        9,
    );
}

/// A body of a solid and a sheet whose sheet lies in the plane clear of the solid: the
/// sheet's face is the section.
#[test]
fn a_sheet_in_the_plane_clear_of_the_solid_is_the_section() {
    let doc = Document::default();
    let b = with_fin(
        &[&[
            [0.0, 0.0, 2.0],
            [1.0, 0.0, 2.0],
            [1.0, 1.0, 2.0],
            [0.0, 1.0, 2.0],
        ]],
        doc,
    );
    let s = cut(&b, &plane([0.0, 0.0, 2.0], [0.0, 0.0, 1.0]), doc);
    is_sheet(&s, doc);
    near(area(&s), 1.0, 1e-12);
    same(&lengths(&s), &[1.0; 4]);
}

/// A plane on one solid's face and tangent to a cylinder of the same body along a line
/// (PF1304): the square sheet with the line beside it, a wire of its own shell.
#[test]
fn a_tangent_line_beside_the_sheet_is_a_wire_beside_it() {
    let doc = Document::default();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let two = boolean(
        &cuboid([0.0; 3], [1.0; 3], doc),
        &cyl([3.0, 5.0, 0.0], 2.0, 4.0, doc),
        BooleanOp::Union,
        &mut cx,
    )
    .unwrap()
    .body;
    let s = cut(&two, &plane([1.0, 0.0, 0.0], [1.0, 0.0, 0.0]), doc);
    assert_eq!(s.faces().len(), 1);
    near(area(&s), 1.0, 1e-9);
    let wires: Vec<f64> = s
        .shells()
        .flat_map(|sh| sh.record().wires.clone())
        .map(|e| {
            scx_mass::edge_length(
                s.edge(e).unwrap(),
                acc(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        })
        .collect();
    same(&wires, &[4.0]);
    on_both(&s, [1.0, 0.0, 0.0], [1.0, 0.0, 0.0], |_| 0.0, 1e-9);
}

/// The same body and plane give the same answer and the same work.
#[test]
fn deterministic() {
    let doc = Document::default();
    let b = ring(3.0, 1.0, doc);
    let by = plane([0.0, 0.0, 0.25], [0.0, 0.0, 1.0]);
    let one = run(&b, &by, doc).unwrap();
    let two = run(&b, &by, doc).unwrap();
    assert_eq!(one.report.work, two.report.work);
    assert_eq!(lengths(&one.body), lengths(&two.body));
    assert_eq!(one.body.faces().len(), two.body.faces().len());
}

/// A plane crossing a block and tangent to a cylinder standing on it, the tangent line
/// ending inside the section's top edge (PF1304, once `TouchBesideSheet`; the pin's
/// `create_planar_section_curves` answers the rectangle's four lines and the tangent line):
/// the 4 x 2 rectangle with its top edge cut where the line meets it, and the line, 3 long,
/// a wire of the sheet's own shell ending at the cut.
#[test]
fn a_tangent_line_ending_inside_the_sheet_s_edge_cuts_it() {
    let doc = Document::default();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let two = boolean(
        &cuboid([0.0; 3], [4.0, 4.0, 2.0], doc),
        &cyl([1.0, 2.0, 2.0], 1.0, 3.0, doc),
        BooleanOp::Union,
        &mut cx,
    )
    .unwrap()
    .body;
    let s = cut(&two, &plane([2.0, 0.0, 0.0], [1.0, 0.0, 0.0]), doc);
    assert_eq!(s.faces().len(), 1);
    assert_eq!(s.shells().len(), 1);
    near(area(&s), 8.0, 1e-9);
    same(&wire_lengths(&s), &[3.0]);
    same(&lengths(&s), &[2.0, 2.0, 2.0, 2.0, 3.0, 4.0]);
    let foot = Point3::new(2.0, 2.0, 2.0);
    let at = s
        .vertices()
        .filter(|v| v.point().distance(foot) <= 1e-9)
        .collect::<Vec<_>>();
    assert_eq!(at.len(), 1, "one vertex where the line meets the edge");
    assert_eq!(
        at[0].edges().count(),
        3,
        "the edge's two pieces and the line"
    );
    on_both(&s, [2.0, 0.0, 0.0], [1.0, 0.0, 0.0], |_| 0.0, 1e-9);
}

/// The same with a second block on the cylinder's top: the tangent line runs from inside
/// one rectangle's top edge to inside the other's bottom edge, joining the two pieces of
/// the section into one shell.
#[test]
fn a_tangent_line_between_two_sections_joins_their_shells() {
    let doc = Document::default();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let low = boolean(
        &cuboid([0.0; 3], [4.0, 4.0, 2.0], doc),
        &cyl([1.0, 2.0, 2.0], 1.0, 3.0, doc),
        BooleanOp::Union,
        &mut cx,
    )
    .unwrap()
    .body;
    let three = boolean(
        &low,
        &cuboid([0.0, 0.0, 5.0], [4.0, 4.0, 7.0], doc),
        BooleanOp::Union,
        &mut cx,
    )
    .unwrap()
    .body;
    let s = cut(&three, &plane([2.0, 0.0, 0.0], [1.0, 0.0, 0.0]), doc);
    assert_eq!(s.faces().len(), 2);
    assert_eq!(s.shells().len(), 1);
    near(area(&s), 16.0, 1e-9);
    same(&wire_lengths(&s), &[3.0]);
    same(
        &lengths(&s),
        &[2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 3.0, 4.0, 4.0],
    );
    on_both(&s, [2.0, 0.0, 0.0], [1.0, 0.0, 0.0], |_| 0.0, 1e-9);
}
