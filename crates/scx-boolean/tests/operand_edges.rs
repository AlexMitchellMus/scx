// Written for solidcorex. Apache-2.0.
//! An operand's own edges stay (`PF1686`, SolidCraft's split-face repros): the Boolean never
//! merges two faces of one operand across the edge between them unless the caller asks
//! ([`MergeFaces::AcrossOperandEdges`], `boolean_with`), as the pin tests only edges with a mate in the other
//! operand (`boolean_post_process`, `check_all_edges` false). Faces of two operands brought
//! onto one surface still merge. The kept split's faces are kept, not merged, in the lineage.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, Tool, boolean, boolean_with, split_faces};
use scx_brep::op::{Cx, MergeFaces, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId, Origin};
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

/// The edge of `body` whose two ends both satisfy `at`.
fn edge_where(body: &Brep, at: impl Fn(Point3) -> bool) -> Option<EdgeId> {
    body.edges()
        .find(|e| {
            e.ends()
                .iter()
                .all(|&v| at(body.vertex(v).unwrap().point()))
        })
        .map(scx_brep::Edge::id)
}

/// The block's split: the edge along y at x = 25, z = 15.
fn block_split(body: &Brep) -> Option<EdgeId> {
    edge_where(body, |p| {
        (p.x - 25.0).abs() < 1e-9 && (p.z - 15.0).abs() < 1e-9
    })
}

/// Whether each of `faces` goes on in `done`'s body as itself and no other face: under its
/// own id (kept or modified) or as one new face made from it alone, and in no merge.
fn kept(done: &scx_brep::op::Done<scx_boolean::NoItems>, faces: &[FaceId]) -> bool {
    let c = &done.changes.faces;
    let own = |f: FaceId| {
        done.body.face(f).is_some() && !c.removed.contains(&f)
            || c.created
                .iter()
                .any(|(_, o)| o.as_slice() == [Origin::Face(f)])
    };
    faces.iter().all(|&f| {
        own(f)
            && !c.merged.iter().any(|m| {
                m.survivor == f || m.absorbed.contains(&f) || m.taken.contains(&Origin::Face(f))
            })
    })
}

/// Whether `done`'s history merges the faces `pieces` into one: each the survivor, one it
/// absorbed, or the origin of a new piece it took in.
fn merged(done: &scx_brep::op::Done<scx_boolean::NoItems>, pieces: &[FaceId]) -> bool {
    done.changes.faces.merged.iter().any(|m| {
        pieces.iter().all(|&f| {
            m.survivor == f || m.absorbed.contains(&f) || m.taken.contains(&Origin::Face(f))
        })
    })
}

#[test]
fn union_keeps_a_split_far_from_the_contact() {
    let doc = Document::default();
    let (a, b) = (split_block(doc), boss(doc));
    let done = run(doc, |cx| boolean(&a, &b, BooleanOp::Union, cx)).unwrap();
    let side = on_plane(&done.body, [25.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    assert_eq!(side.len(), 2, "the split x = 25 face stays two faces");
    assert!(block_split(&done.body).is_some(), "the split edge stays");
    assert!(
        kept(&done, &side),
        "each piece is kept under its operand id"
    );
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
    let pieces = on_plane(&a, [25.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let done = run(doc, |cx| {
        boolean_with(&a, &b, BooleanOp::Union, MergeFaces::AcrossOperandEdges, cx)
    })
    .unwrap();
    assert_eq!(
        on_plane(&done.body, [25.0, 0.0, 0.0], [1.0, 0.0, 0.0]).len(),
        1
    );
    assert!(block_split(&done.body).is_none(), "the split edge is gone");
    assert_eq!(done.changes.faces.merged.len(), 1);
    assert!(merged(&done, &pieces), "the history merges the two pieces");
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

/// The shaft's split: the arc at z = 20 between its two cylinder faces.
fn shaft_split(body: &Brep) -> Option<EdgeId> {
    let on = |p: Point3| (p.z - 20.0).abs() < 1e-9 && (p.x * p.x + p.y * p.y - 100.0).abs() < 1e-6;
    body.edges()
        .find(|e| {
            e.ends()
                .iter()
                .all(|&v| on(body.vertex(v).unwrap().point()))
                && e.fins()
                    .all(|f| matches!(body.face(f.face).unwrap().surface(), Surface::Cylinder(_)))
        })
        .map(scx_brep::Edge::id)
}

fn cylinder_faces(body: &Brep) -> Vec<FaceId> {
    body.faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .collect()
}

#[test]
fn subtract_keeps_the_split_arc() {
    let doc = Document::default();
    let shaft = split_shaft(doc);
    let tool = cuboid([6.0, -11.0, 20.0], [13.0, 11.0, 41.0], doc);
    let done = run(doc, |cx| boolean(&shaft, &tool, BooleanOp::Subtract, cx)).unwrap();
    assert_eq!(cylinders(&done.body), 2, "the split side stays two faces");
    assert!(shaft_split(&done.body).is_some(), "the split arc stays");
    assert!(kept(&done, &cylinder_faces(&shaft)));
    assert!(done.changes.faces.merged.is_empty());
}

#[test]
fn subtract_merges_the_split_arc_when_asked() {
    let doc = Document::default();
    let shaft = split_shaft(doc);
    let tool = cuboid([6.0, -11.0, 20.0], [13.0, 11.0, 41.0], doc);
    let done = run(doc, |cx| {
        boolean_with(
            &shaft,
            &tool,
            BooleanOp::Subtract,
            MergeFaces::AcrossOperandEdges,
            cx,
        )
    })
    .unwrap();
    assert_eq!(cylinders(&done.body), 1);
    assert!(shaft_split(&done.body).is_none(), "the split arc is gone");
    assert!(
        merged(&done, &cylinder_faces(&shaft)),
        "the history merges the two sides"
    );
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
    let done = run(doc, |cx| {
        boolean_with(&a, &b, BooleanOp::Union, MergeFaces::AcrossOperandEdges, cx)
    })
    .unwrap();
    assert!(!vertex_at(&done.body, [25.0, 0.0, 15.0]));
    assert!(!vertex_at(&done.body, [25.0, 47.5, 15.0]));
}
