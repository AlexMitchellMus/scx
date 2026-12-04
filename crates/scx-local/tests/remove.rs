// Written for solidcorex. Apache-2.0.
//! `remove_faces` (research 78 LO2; the pin's `remove_faces_leaves_the_gap_open`,
//! `A/surfaces.rs:2355`) judged against truth:
//!
//! - the sheet's area is the solid's less the removed faces';
//! - the open edges are exactly the removed faces' boundary with the faces left;
//! - the faces left keep their surfaces, loops and edge ids; the sheet passes the check as
//!   class `Sheet`;
//! - every face, none, an unknown face and another document's body are typed refusals.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use scx_brep::op::PlainCx;
use std::collections::BTreeSet;

use common::{class, doc, mm, one_area, plain, rel, total_area, with_cx};
use scx_brep::{Brep, EdgeId, FaceId};
use scx_check::Class;
use scx_local::{LocalCause, LocalError, LocalRefusal, remove_faces};
use scx_make::{block, cylinder};
use scx_num::units::Resolution;

fn cube() -> (Brep, scx_make::BlockFaces) {
    let m = block(
        &plain(),
        [mm(10.0), mm(10.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    (m.body, m.faces)
}

/// The edges that bound a face of `gone` and a face not in it.
fn boundary(b: &Brep, gone: &[FaceId]) -> Vec<EdgeId> {
    let gone: BTreeSet<FaceId> = gone.iter().copied().collect();
    b.edges()
        .filter(|e| {
            e.fins().any(|f| gone.contains(&f.face)) && e.fins().any(|f| !gone.contains(&f.face))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

#[track_caller]
fn truths(b: &Brep, gone: &[FaceId], r: &scx_local::Removal) {
    let sheet = &r.done.body;
    assert_eq!(class(sheet), Class::Sheet);
    let want = total_area(b) - gone.iter().map(|&f| one_area(b, f)).sum::<f64>();
    let got = total_area(sheet);
    assert!(rel(got, want) < 1e-12, "area {got} vs {want}");
    assert_eq!(r.open, boundary(b, gone), "the open edges");
    // Each open edge is used by one face now, and no other edge is that was not before.
    for e in sheet.edges() {
        let was = b.edge(e.id()).unwrap().fins().len() == 1;
        assert_eq!(
            e.fins().len() == 1,
            was || r.open.contains(&e.id()),
            "{:?}",
            e.id()
        );
    }
    // The faces left are the input's, unchanged but for their sides.
    assert_eq!(sheet.faces().len(), b.faces().len() - gone.len());
    for f in sheet.faces() {
        let was = b.face(f.id()).unwrap();
        assert_eq!(f.record().surface, was.record().surface);
        assert_eq!(f.record().loops, was.record().loops);
        assert_eq!(f.record().sides[0], f.record().sides[1]);
    }
}

#[test]
fn a_box_without_its_top_is_five_faces_and_four_open_edges() {
    let (b, f) = cube();
    let r = with_cx(|cx| remove_faces(&b, &[f.top], cx)).unwrap();
    truths(&b, &[f.top], &r);
    assert!(rel(total_area(&r.done.body), 500.0) < 1e-12);
    assert_eq!(r.open.len(), 4);
    assert_eq!(r.done.body.faces().len(), 5);
    // The input was not touched.
    assert_eq!(class(&b), Class::Solid);
    assert_eq!(b.faces().len(), 6);
}

#[test]
fn two_adjacent_faces_share_an_edge_that_goes() {
    let (b, f) = cube();
    let gone = [f.top, f.sides[1]];
    let r = with_cx(|cx| remove_faces(&b, &gone, cx)).unwrap();
    truths(&b, &gone, &r);
    // 12 edges, the shared one gone; 6 around the union of the two faces.
    assert_eq!(r.done.body.edges().len(), 11);
    assert_eq!(r.open.len(), 6);
    assert!(rel(total_area(&r.done.body), 400.0) < 1e-12);
}

#[test]
fn a_face_with_every_edge_open_takes_its_vertices_with_it_when_alone() {
    // Taking the five faces round the bottom leaves the bottom alone: the 4 vertices of the
    // top, the 4 edges of the top and the 4 sides' vertical edges go.
    let (b, f) = cube();
    let gone = [f.top, f.sides[0], f.sides[1], f.sides[2], f.sides[3]];
    let r = with_cx(|cx| remove_faces(&b, &gone, cx)).unwrap();
    truths(&b, &gone, &r);
    assert_eq!(
        (
            r.done.body.faces().len(),
            r.done.body.edges().len(),
            r.done.body.vertices().len()
        ),
        (1, 4, 4)
    );
    assert!(rel(total_area(&r.done.body), 100.0) < 1e-12);
}

#[test]
fn faces_left_in_two_pieces_are_two_shells() {
    let (b, f) = cube();
    let gone = f.sides;
    let r = with_cx(|cx| remove_faces(&b, &gone, cx)).unwrap();
    truths(&b, &gone, &r);
    assert_eq!(r.open.len(), 8);
    assert_eq!(r.done.body.shells().len(), 2);
    assert_eq!(r.done.body.regions().len(), 1);
    assert!(rel(total_area(&r.done.body), 200.0) < 1e-12);
}

#[test]
fn a_sheet_loses_a_face_in_place() {
    let (b, f) = cube();
    let open = with_cx(|cx| remove_faces(&b, &[f.top], cx))
        .unwrap()
        .done
        .body;
    let r = with_cx(|cx| remove_faces(&open, &[f.sides[0]], cx)).unwrap();
    truths(&open, &[f.sides[0]], &r);
    // The sheet's one shell stays one shell: no face is written but the faces it never had to.
    assert!(
        r.done.changes.faces.replaced.is_empty(),
        "{:?}",
        r.done.changes.faces.replaced
    );
    assert_eq!(r.done.changes.faces.removed, vec![f.sides[0]]);
}

#[test]
fn a_cylinders_cap_comes_away() {
    let m = cylinder(&plain(), mm(3.0), mm(7.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let (b, f) = (m.body, m.faces);
    let r = with_cx(|cx| remove_faces(&b, &[f.top], cx)).unwrap();
    truths(&b, &[f.top], &r);
    assert_eq!(r.open.len(), 1, "the rim circle");
    let want = 2.0 * core::f64::consts::PI * 3.0 * 7.0 + core::f64::consts::PI * 9.0;
    assert!(rel(total_area(&r.done.body), want) < 1e-10);
}

#[test]
fn the_order_of_the_faces_does_not_matter() {
    let (b, f) = cube();
    let a = with_cx(|cx| remove_faces(&b, &[f.top, f.sides[2], f.sides[0]], cx)).unwrap();
    let c = with_cx(|cx| remove_faces(&b, &[f.sides[0], f.top, f.sides[2], f.top], cx)).unwrap();
    assert_eq!(a.open, c.open);
    assert_eq!(a.done.changes, c.done.changes);
    assert_eq!(
        scx_record_bytes(&a.done.body),
        scx_record_bytes(&c.done.body)
    );
}

fn scx_record_bytes(b: &Brep) -> Vec<u8> {
    format!(
        "{:?}",
        b.faces()
            .map(|f| (f.id(), f.record().clone()))
            .collect::<Vec<_>>()
    )
    .into_bytes()
}

#[test]
fn bad_asks_are_refused() {
    let (b, f) = cube();
    let refused = |faces: &[FaceId]| with_cx(|cx| remove_faces(&b, faces, cx)).unwrap_err();
    assert_eq!(refused(&[]), LocalError::Refused(LocalRefusal::NoFaces));
    let all: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    assert_eq!(refused(&all), LocalError::Refused(LocalRefusal::EveryFace));
    let nine = FaceId::from_raw(99);
    assert_eq!(
        refused(&[f.top, nine]),
        LocalError::Refused(LocalRefusal::NoFace(nine))
    );
    // Another document's body.
    let fine = scx_brep::Document::with_resolution(Resolution::new(mm(1e-3)).unwrap());
    let other = block(
        &plain(),
        [mm(10.0), mm(10.0), mm(10.0)],
        &mut PlainCx::new().cx(&fine),
    )
    .unwrap()
    .body;
    assert_eq!(
        with_cx(|cx| remove_faces(&other, &[f.top], cx)).unwrap_err(),
        LocalError::Refused(LocalRefusal::OtherDocument)
    );
    let _ = LocalCause::WireOrVertex;
}
