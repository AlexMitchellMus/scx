//! Draft reads must not publish edited geometry through the parent (#969).
//! Keep these fills out of structure.rs, which measures a process-wide counter.

use scx_body_structure::body::{Body, ChunkF, FaceBody, FaceFate, PlainF, TableBody};
use scx_body_structure::model::{FaceCells, Geo, Source};
use std::sync::Arc;

fn surface(x: f64) -> Geo {
    [x, x + 1., x + 2., 1.].repeat(25).into()
}

fn check(body: &impl Body, x: f64) -> Geo {
    assert_eq!(body.bbox(0), [x, x + 1., x + 2., x, x + 1., x + 2.]);
    let tree = body.tree(0);
    // Compute the reference from the intended coefficients in independent cells.
    assert_eq!(tree, FaceCells::default().tree(&surface(x), &body.trims(0)));
    tree
}

fn surface_edits<B: Body>(warm: bool, finish: bool) {
    let mut src = Source::torus(16, 16);
    src.faces[0].surface = surface(1.);
    let parent = B::build(src);
    let original = warm.then(|| check(&parent, 1.));
    let neighbour = parent.tree(1);
    let mut draft = parent.edit();
    for x in [7., 13.] {
        draft.set_surface(0, surface(x));
        let edited = draft.read();
        assert!(!std::ptr::eq(parent.cells(0), edited.cells(0)));
        assert!(std::ptr::eq(parent.cells(1), edited.cells(1)));
        check(edited, x);
        assert!(Arc::ptr_eq(&neighbour, &edited.tree(1)));
        assert_eq!(parent.cells(0).bbox.get().is_some(), warm);
        assert_eq!(parent.cells(0).tree.get().is_some(), warm);
    }
    if finish {
        let (next, outcome) = draft.finish();
        assert_eq!(outcome.fates.len(), 1);
        assert!(next.cells(0).bbox.get().is_none());
        assert!(next.cells(0).tree.get().is_none());
        check(&next, 13.);
        assert!(std::ptr::eq(parent.cells(1), next.cells(1)));
        assert!(Arc::ptr_eq(&neighbour, &next.tree(1)));
    } else {
        drop(draft);
    }
    let after = check(&parent, 1.);
    if let Some(before) = original {
        assert!(Arc::ptr_eq(&before, &after));
    }
}

#[test]
fn reads_between_writes_are_private_even_if_the_draft_is_dropped() {
    for warm in [false, true] {
        for finish in [false, true] {
            surface_edits::<TableBody<PlainF>>(warm, finish);
            surface_edits::<FaceBody<PlainF>>(warm, finish);
        }
    }
}

fn boundary_edits<B: Body>() {
    let parent = B::build(Source::torus(16, 16));
    let [a, b] = parent.edge(0).faces;
    let original = parent.tree(b);
    let mut draft = parent.edit();
    draft.apply_patch(&[a], 2.);
    // The adjacent face keeps its surface, but the shared edge has a new trim.
    let edited = draft.read().tree(b);
    assert_ne!(original, edited);
    assert!(Arc::ptr_eq(&original, &parent.tree(b)));
    draft.read().tree(a);
    draft.set_edge_tol(0, 1e-5);
    for f in [a, b] {
        assert!(draft.read().cells(f).tree.get().is_none());
    }
    let (next, outcome) = draft.finish();
    assert_eq!(next.tree(b), edited);
    assert_eq!(outcome.fates[&a], FaceFate::Modified { geometry: true });
    assert_eq!(outcome.fates[&b], FaceFate::Modified { geometry: false });
}

#[test]
fn trims_and_tolerance_invalidate_incident_faces_before_finish() {
    boundary_edits::<TableBody<ChunkF>>();
    boundary_edits::<FaceBody<ChunkF>>();
}
