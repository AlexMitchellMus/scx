// Written for solidcorex. Apache-2.0.
//! An operand's own edges stay (`PF1686`, SolidCraft's split-face repros): the Boolean never
//! merges two faces of one operand across the edge between them unless the rule asks
//! ([`MergeFaces::AcrossOperandEdges`]), as the pin tests only edges with a mate in the other
//! operand (`boolean_post_process`, `check_all_edges` false). Faces of two operands brought
//! onto one surface still merge. The kept split's faces are kept, not merged, in the lineage.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, Rule, Tool, boolean, combine, split_faces};
use scx_brep::op::{Cx, MergeFaces, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made::{block, cylinder};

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

fn cuboid(lo: [f64; 3], hi: [f64; 3], doc: Document) -> Brep {
    let size = [0, 1, 2].map(|i| Length::from_mm(hi[i] - lo[i]));
    block(&frame(lo, [0.0, 0.0, 1.0]), size, &doc).unwrap().body
}

fn run<T>(doc: Document, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The faces of `body` on a plane through `o` with normal along `n` (either way).
fn on_plane(body: &Brep, o: [f64; 3], n: [f64; 3]) -> Vec<FaceId> {
    let n = Vec3::new(n[0], n[1], n[2]);
    let o = Point3::new(o[0], o[1], o[2]);
    body.faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => {
                let z = p.frame().z().as_vec();
                z.cross(n).length() < 1e-12 && (o - p.frame().origin()).dot(z).abs() < 1e-9
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect()
}

/// `body` with its faces on `face_plane` split by the plane through `at` with normal `n`.
fn split_by(body: &Brep, faces: &[FaceId], at: [f64; 3], n: [f64; 3], doc: Document) -> Brep {
    let tool = Surface::Plane(Plane::new(frame(at, n)));
    run(doc, |cx| {
        split_faces(body, faces, &[Tool::Surface(&tool)], cx)
    })
    .unwrap()
    .body
}

/// SolidCraft's union repro (`partial_contact_retains_an_authored_split`): a block whose +X
/// face is split at z = 15, united with a short boss on its -X face, far from the split.
fn split_block(doc: Document) -> Brep {
    let body = cuboid([0.0; 3], [25.0, 47.5, 37.5], doc);
    let side = on_plane(&body, [25.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    assert_eq!(side.len(), 1);
    let split = split_by(&body, &side, [0.0, 0.0, 15.0], [0.0, 0.0, 1.0], doc);
    assert_eq!(on_plane(&split, [25.0, 0.0, 0.0], [1.0, 0.0, 0.0]).len(), 2);
    split
}

fn boss(doc: Document) -> Brep {
    cylinder(
        &frame([0.0, 7.5, 7.5], [-1.0, 0.0, 0.0]),
        Length::from_mm(5.0),
        Length::from_mm(2.5),
        &doc,
    )
    .unwrap()
    .body
}

#[test]
fn union_keeps_a_split_far_from_the_contact() {
    let doc = Document::default();
    let (a, b) = (split_block(doc), boss(doc));
    let done = run(doc, |cx| boolean(&a, &b, BooleanOp::Union, cx)).unwrap();
    let side = on_plane(&done.body, [25.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    assert_eq!(side.len(), 2, "the split x = 25 face stays two faces");
    for f in &side {
        assert!(a.face(*f).is_some(), "each piece keeps its operand id");
    }
    assert!(
        done.changes.faces.merged.is_empty(),
        "no face is merged: {:?}",
        done.changes.faces.merged
    );
}

#[test]
fn union_merges_the_split_when_asked() {
    let doc = Document::default();
    let (a, b) = (split_block(doc), boss(doc));
    let rule = Rule {
        merge: MergeFaces::AcrossOperandEdges,
        ..Rule::of(BooleanOp::Union)
    };
    let done = run(doc, |cx| combine(&a, &b, &rule, cx)).unwrap();
    assert_eq!(
        on_plane(&done.body, [25.0, 0.0, 0.0], [1.0, 0.0, 0.0]).len(),
        1
    );
    assert_eq!(done.changes.faces.merged.len(), 1);
}

#[test]
fn flush_faces_of_two_operands_still_merge() {
    let doc = Document::default();
    let a = cuboid([0.0; 3], [10.0, 10.0, 10.0], doc);
    let b = cuboid([10.0, 0.0, 0.0], [20.0, 10.0, 10.0], doc);
    let done = run(doc, |cx| boolean(&a, &b, BooleanOp::Union, cx)).unwrap();
    assert_eq!(done.body.faces().count(), 6);
}

/// SolidCraft's subtract repro (`delete_face::two_flats_at_different_angles`): a shaft with a
/// flat at x >= 8, its side split at z = 20, less a block from z = 20 up across the flat.
fn split_shaft(doc: Document) -> Brep {
    let rod = cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0]),
        Length::from_mm(10.0),
        Length::from_mm(40.0),
        &doc,
    )
    .unwrap()
    .body;
    let flat = cuboid([8.0, -11.0, -1.0], [11.0, 11.0, 41.0], doc);
    let shaft = run(doc, |cx| boolean(&rod, &flat, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let sides: Vec<FaceId> = shaft
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(sides.len(), 1);
    let split = split_by(&shaft, &sides, [0.0, 0.0, 20.0], [0.0, 0.0, 1.0], doc);
    assert_eq!(cylinders(&split), 2);
    split
}

fn cylinders(body: &Brep) -> usize {
    body.faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .count()
}

#[test]
fn subtract_keeps_the_split_arc() {
    let doc = Document::default();
    let shaft = split_shaft(doc);
    let tool = cuboid([6.0, -11.0, 20.0], [13.0, 11.0, 41.0], doc);
    let done = run(doc, |cx| boolean(&shaft, &tool, BooleanOp::Subtract, cx)).unwrap();
    assert_eq!(cylinders(&done.body), 2, "the split side stays two faces");
    assert!(done.changes.faces.merged.is_empty());
    let asked = Rule {
        merge: MergeFaces::AcrossOperandEdges,
        ..Rule::of(BooleanOp::Subtract)
    };
    let merged = run(doc, |cx| combine(&shaft, &tool, &asked, cx)).unwrap();
    assert_eq!(cylinders(&merged.body), 1);
}

/// Whether `body` has a vertex at `p`.
fn vertex_at(body: &Brep, p: [f64; 3]) -> bool {
    let p = Point3::new(p[0], p[1], p[2]);
    body.vertices().any(|v| (v.point() - p).length() < 1e-9)
}

/// The split block with its split merged away by hand: the split's two ends stay, each a
/// vertex between two edges on one line, as an imported body may have them.
fn block_with_lone_vertices(doc: Document) -> Brep {
    let a = split_block(doc);
    let split = a
        .edges()
        .find(|e| {
            let [s, t] = e.ends();
            let z = |v| a.vertex(v).unwrap().point().z;
            (z(s) - 15.0).abs() < 1e-9 && (z(t) - 15.0).abs() < 1e-9 && {
                let x = |v| a.vertex(v).unwrap().point().x;
                (x(s) - 25.0).abs() < 1e-9 && (x(t) - 25.0).abs() < 1e-9
            }
        })
        .unwrap()
        .id();
    let mut draft = a.edit();
    draft
        .merge_faces_across(split, &std::collections::BTreeSet::new(), &doc)
        .unwrap();
    let (body, _) = draft.finish(&doc).unwrap();
    assert_eq!(on_plane(&body, [25.0, 0.0, 0.0], [1.0, 0.0, 0.0]).len(), 1);
    assert!(vertex_at(&body, [25.0, 0.0, 15.0]));
    body
}

#[test]
fn an_operands_own_vertex_on_an_edge_stays() {
    let doc = Document::default();
    let (a, b) = (block_with_lone_vertices(doc), boss(doc));
    let done = run(doc, |cx| boolean(&a, &b, BooleanOp::Union, cx)).unwrap();
    assert!(vertex_at(&done.body, [25.0, 0.0, 15.0]));
    assert!(vertex_at(&done.body, [25.0, 47.5, 15.0]));
}

#[test]
fn a_merged_splits_ends_go_with_it() {
    let doc = Document::default();
    let (a, b) = (split_block(doc), boss(doc));
    let rule = Rule {
        merge: MergeFaces::AcrossOperandEdges,
        ..Rule::of(BooleanOp::Union)
    };
    let done = run(doc, |cx| combine(&a, &b, &rule, cx)).unwrap();
    assert!(!vertex_at(&done.body, [25.0, 0.0, 15.0]));
    assert!(!vertex_at(&done.body, [25.0, 47.5, 15.0]));
}
