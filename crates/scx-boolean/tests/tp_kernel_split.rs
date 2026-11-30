// Written for solidcorex. Apache-2.0.
//! The pin's kernel `splitface` cases (TP-kernel-c, 81 §46) that `split` and `split_faces`
//! answer, judged against closed forms:
//!
//! - one plane through a box top, or through a plate's top round a hole, makes two pieces of
//!   the areas the geometry gives, and no other face changes area;
//! - a hole cut through a split top removes the pin's volume (later features work on it);
//! - a bent sheet of two faces divides a cube 437.5 to 562.5 (a trapezoid under it);
//! - a quarter circle (a bounded arc) cuts a quarter disc off a top;
//! - what a split reports: one split face and one new line, or four cut faces and one wall.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, Cut, Tool, boolean, imprint_curves, split, split_faces};
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceId, FaceRecord, RegionId, ShellRecord,
    VertexId, VertexRecord,
};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made::{Hole, block, cylinder, plate};
use std::collections::BTreeMap;

fn frame(o: [f64; 3], z: [f64; 3]) -> Frame {
    let x = if z[2].abs() > 0.5 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 0.0, 1.0]
    };
    let z = Vec3::new(z[0], z[1], z[2]);
    let x = Vec3::new(x[0], x[1], x[2]);
    let x = x - z * (x.dot(z) / z.dot(z));
    Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap()
}

fn plane(o: [f64; 3], n: [f64; 3]) -> Surface {
    Surface::Plane(Plane::new(frame(o, n)))
}

fn cuboid(lo: [f64; 3], hi: [f64; 3], doc: Document) -> Brep {
    let size = [0, 1, 2].map(|i| Length::from_mm(hi[i] - lo[i]));
    block(&frame(lo, [0.0, 0.0, 1.0]), size, &doc).unwrap().body
}

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn area(b: &Brep, f: FaceId) -> f64 {
    scx_mass::face_area(
        b.face(f).unwrap(),
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn close(got: f64, want: f64, rel: f64) {
    assert!(
        (got - want).abs() <= rel * want.abs().max(1.0),
        "got {got}, want {want}"
    );
}

/// The face of `b` that is a plane at `z` (every vertex there).
fn cap_at(b: &Brep, z: f64) -> FaceId {
    b.faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(_))
                && f.loops()
                    .all(|l| l.uses().all(|u| (u.start().point().z - z).abs() < 1e-9))
        })
        .unwrap()
        .id()
}

fn pieces(done: &Done<scx_boolean::NoItems>, f: FaceId) -> Vec<FaceId> {
    done.changes
        .faces
        .split_of(f)
        .map_or_else(|| vec![f], |s| s.pieces.clone())
}

fn piece_areas(done: &Done<scx_boolean::NoItems>, f: FaceId) -> Vec<f64> {
    let mut a: Vec<f64> = pieces(done, f)
        .into_iter()
        .map(|p| area(&done.body, p))
        .collect();
    a.sort_by(f64::total_cmp);
    a
}

#[test]
fn a_plane_through_a_box_top_makes_two_pieces_and_changes_nothing_else() {
    // Box 10 x 20 x 30, the plane x = 4 through its top: 4 x 20 and 6 x 20; volume and the
    // other five faces are as they were.
    let doc = Document::default();
    let body = cuboid([0.0; 3], [10.0, 20.0, 30.0], doc);
    let top = cap_at(&body, 30.0);
    let p = plane([4.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let done = run(|cx| split_faces(&body, &[top], &[Tool::Surface(&p)], cx)).unwrap();
    let got = piece_areas(&done, top);
    assert_eq!(got.len(), 2);
    close(got[0], 80.0, 1e-9);
    close(got[1], 120.0, 1e-9);
    close(volume(&done.body), 6000.0, 1e-9);
    // Seven faces: the five untouched and the two pieces.
    assert_eq!(done.body.faces().count(), 7);
    let all: f64 = done.body.faces().map(|f| area(&done.body, f.id())).sum();
    close(all, 2.0 * (200.0 + 300.0 + 600.0), 1e-9);
}

#[test]
fn a_plane_through_a_hole_splits_the_top_in_two_equal_halves() {
    // A plate 40 x 30 x 10 with a hole of radius 5 at (20, 15); the plane x = 20 runs through
    // the hole's centre: each half of the top is half of (1200 - 25 pi).
    let doc = Document::default();
    let made = plate(
        &frame([0.0; 3], [0.0, 0.0, 1.0]),
        [40.0, 30.0],
        Length::from_mm(10.0),
        &[Hole {
            centre: [20.0, 15.0],
            radius: 5.0,
        }],
        &doc,
    )
    .unwrap();
    let body = made.body;
    let top = cap_at(&body, 10.0);
    let p = plane([20.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let done = run(|cx| split_faces(&body, &[top], &[Tool::Surface(&p)], cx)).unwrap();
    let half = (1200.0 - 25.0 * PI) / 2.0;
    let got = piece_areas(&done, top);
    assert_eq!(got.len(), 2, "{got:?}");
    close(got[0], half, 1e-6);
    close(got[1], half, 1e-6);
    close(volume(&done.body), volume(&body), 1e-9);
}

/// The sheet of planar polygons, each anticlockwise about its normal.
fn sheet(polys: &[(&[[f64; 3]], [f64; 3])], doc: Document) -> (Brep, Vec<FaceId>) {
    let mut draft = Draft::new();
    let mut vertices: BTreeMap<[u64; 3], VertexId> = BTreeMap::new();
    let mut edges: BTreeMap<([u64; 3], [u64; 3]), EdgeId> = BTreeMap::new();
    let key = |p: [f64; 3]| p.map(f64::to_bits);
    let outside = draft
        .add_shell(ShellRecord::new(RegionId::OUTSIDE))
        .unwrap();
    let mut faces = Vec::new();
    for &(corners, n) in polys {
        let mut uses = Vec::new();
        for i in 0..corners.len() {
            let (p, q) = (corners[i], corners[(i + 1) % corners.len()]);
            for c in [p, q] {
                if let std::collections::btree_map::Entry::Vacant(slot) = vertices.entry(key(c)) {
                    let v = draft
                        .add_vertex(VertexRecord::new(Point3::new(c[0], c[1], c[2])))
                        .unwrap();
                    slot.insert(v);
                }
            }
            if let Some(&e) = edges.get(&(key(q), key(p))) {
                uses.push((e, Sense::Reversed));
                continue;
            }
            let (a, b) = (Point3::new(p[0], p[1], p[2]), Point3::new(q[0], q[1], q[2]));
            let shape = EdgeShape::Curve {
                curve: Curve::Line(Line::new(a, b - a).unwrap()),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            };
            let e = draft
                .add_edge(EdgeGeom::new(shape, [vertices[&key(p)], vertices[&key(q)]]))
                .unwrap();
            edges.insert((key(p), key(q)), e);
            uses.push((e, Sense::Forward));
        }
        let surface = plane(corners[0], n);
        let loops = draft.exact_loops(&surface, &[uses], &doc).unwrap();
        let f = draft
            .add_face(FaceRecord::new(surface, [outside, outside], loops))
            .unwrap();
        faces.push(f);
    }
    let (body, _) = draft.finish(&doc).unwrap();
    (body, faces)
}

#[test]
fn a_bent_sheet_divides_a_cube_by_the_trapezoid_under_it() {
    // The cube 0..10; a wall along y = 5 from x = -3 to 5, then rising 1 in 2 to (13, 9),
    // from z = -5 to 15. Under it: 10 * (5*5 + int_5^10 (5 + (x-5)/2) dx) = 10 * (25 + 31.25)
    // = 562.5, above it 437.5 (a trapezoid of mean height 5 + 1.25).
    let doc = Document::default();
    let body = cuboid([0.0; 3], [10.0; 3], doc);
    // Wall 1 faces +y (its corners anticlockwise seen from +y), so "front" is above.
    let w1: [[f64; 3]; 4] = [
        [5.0, 5.0, 15.0],
        [5.0, 5.0, -5.0],
        [-3.0, 5.0, -5.0],
        [-3.0, 5.0, 15.0],
    ];
    let w2: [[f64; 3]; 4] = [
        [13.0, 9.0, 15.0],
        [13.0, 9.0, -5.0],
        [5.0, 5.0, -5.0],
        [5.0, 5.0, 15.0],
    ];
    let n1 = [0.0, 1.0, 0.0];
    let n2 = [-0.447_213_595_499_957_9, 0.894_427_190_999_915_9, 0.0];
    let (s, faces) = sheet(&[(&w1, n1), (&w2, n2)], doc);
    for &facing in &faces {
        let got = run(|cx| split(&body, &Tool::Sheet { sheet: &s, facing }, cx)).unwrap();
        let region = |rs: &[RegionId]| -> f64 {
            rs.iter()
                .map(|&r| {
                    got.done
                        .body
                        .region(r)
                        .unwrap()
                        .shells()
                        .map(|sh| {
                            let e = scx_mass::enclose_shell(
                                &got.done.body,
                                sh.id(),
                                1e-4,
                                &mut Budget::unlimited(),
                                &Stop::new(),
                            )
                            .unwrap();
                            0.5 * (e.lo + e.hi)
                        })
                        .sum::<f64>()
                })
                .sum()
        };
        close(region(&got.front), 437.5, 1e-6);
        close(region(&got.back), 562.5, 1e-6);
    }
}

#[test]
fn a_hole_cut_through_a_split_top_removes_a_pin_of_volume() {
    // The pin's follow-on: a hole through the split top. The split top is cut by a pin of
    // r 2 through (5, 10); the volume is 6000 - pi 4 30.
    let doc = Document::default();
    let body = cuboid([0.0; 3], [10.0, 20.0, 30.0], doc);
    let top = cap_at(&body, 30.0);
    let p = plane([4.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let done = run(|cx| split_faces(&body, &[top], &[Tool::Surface(&p)], cx)).unwrap();
    let pin = cylinder(
        &frame([5.0, 10.0, -1.0], [0.0, 0.0, 1.0]),
        Length::from_mm(2.0),
        Length::from_mm(40.0),
        &doc,
    )
    .unwrap()
    .body;
    let holed = run(|cx| boolean(&done.body, &pin, BooleanOp::Subtract, cx)).unwrap();
    close(volume(&holed.body), 6000.0 - PI * 4.0 * 30.0, 1e-6);
}

#[test]
fn a_split_face_reports_two_pieces_and_every_other_face_whole() {
    // The pin's `split_a_face` history: the top is cut into two pieces; the faces whose
    // edges the split line ends on are whole (the same faces), as is the rest; the split
    // line, between pieces of one face, comes from nothing.
    let doc = Document::default();
    let body = cuboid([0.0; 3], [40.0, 30.0, 20.0], doc);
    let top = cap_at(&body, 20.0);
    let p = plane([10.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let done = run(|cx| split_faces(&body, &[top], &[Tool::Surface(&p)], cx)).unwrap();
    let changes = &done.changes;
    assert_eq!(pieces(&done, top).len(), 2);
    assert_eq!(changes.faces.split.len(), 1, "only the top is split");
    assert!(
        changes.faces.created.len() <= 1,
        "no face is made but a piece: {:?}",
        changes.faces.created
    );
    assert!(changes.faces.removed.is_empty() && changes.faces.merged.is_empty());
    // Faces: the five untouched and the two pieces.
    assert_eq!(done.body.faces().count(), 7);
    // Three new edges: the two halves of the side edge the line ends on... each end meets an
    // edge it cuts (two pieces of one edge each), and the split line itself, which comes from
    // the face it lies in and the tool's face.
    let line: Vec<_> = changes
        .edges
        .created
        .iter()
        .filter(|(_, o)| format!("{o:?}").contains("Operand"))
        .collect();
    assert_eq!(line.len(), 1, "one split line: {:?}", changes.edges.created);
    assert!(
        format!("{:?}", line[0].1).contains("Face("),
        "{:?}",
        line[0].1
    );
}

#[test]
fn a_body_split_by_a_plane_reports_one_new_wall_and_the_faces_it_cut() {
    // The pin's `split_a_body` history: each part has one section face, new; the rest are the
    // box's faces or pieces of them. Box 20 x 20 x 20 cut by x = 10: the four faces the plane
    // crosses are cut (each into two pieces, one of which is a new face), the two faces across
    // it are whole, and one wall is made from the tool.
    let doc = Document::default();
    let body = cuboid([0.0; 3], [20.0; 3], doc);
    let s = by_plane_sides(&body, [10.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let changes = &s.done.changes;
    assert_eq!(
        changes.faces.split.len(),
        4,
        "the four faces the plane crosses"
    );
    assert_eq!(
        changes.faces.created.len(),
        5,
        "four new pieces and one wall"
    );
    let walls = changes
        .faces
        .created
        .iter()
        .filter(|(_, o)| format!("{o:?}").contains("Operand"))
        .count();
    assert_eq!(
        walls, 1,
        "one face comes from the tool: {:?}",
        changes.faces.created
    );
    assert!(changes.faces.removed.is_empty());
}

fn by_plane_sides(body: &Brep, o: [f64; 3], n: [f64; 3]) -> scx_boolean::Sides {
    let s = plane(o, n);
    run(|cx| split(body, &Tool::Surface(&s), cx)).unwrap()
}

#[test]
fn a_quarter_circle_from_the_corner_cuts_a_quarter_disc_off_a_top() {
    // The pin's `sketch_arc_splits_exactly`: on the top of a 10 x 20 x 30 box, the arc of
    // radius 6 about the corner from angle 0 to a quarter turn runs from the bottom edge to
    // the left edge: a quarter disc 9 pi and the rest of 200. The arc is a bounded circle.
    let doc = Document::default();
    let body = cuboid([0.0; 3], [10.0, 20.0, 30.0], doc);
    let top = cap_at(&body, 30.0);
    let circle = Circle::new(
        frame([0.0, 0.0, 30.0], [0.0, 0.0, 1.0]),
        Length::from_mm(6.0),
        Sense::Forward,
    )
    .unwrap();
    let cut = Cut::over(
        Curve::Circle(circle),
        Extent1d::new(0.0, core::f64::consts::FRAC_PI_2).unwrap(),
    );
    let r = run(|cx| imprint_curves(&body, top, &[cut], cx)).unwrap();
    let mut got: Vec<f64> = r
        .regions
        .iter()
        .map(|g| area(&r.done.body, g.face))
        .collect();
    got.sort_by(f64::total_cmp);
    assert_eq!(got.len(), 2, "{got:?}");
    close(got[0], 9.0 * PI, 1e-7);
    close(got[1], 200.0 - 9.0 * PI, 1e-7);
    close(volume(&r.done.body), 6000.0, 1e-9);
}
