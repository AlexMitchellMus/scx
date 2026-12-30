// Written for solidcorex. Apache-2.0.
//! What a step's check tells apart as the body's own old faults (`Findings::carried`, row `PF12554`, scx issue
//! #3221): records past the ratio limit on an edge and a vertex of a block, as an import leaves them, and a
//! step that changes something else, widens them, or makes one of its own.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, Edge, EdgeId, Vertex, VertexId};
use scx_check::{Finding, Findings, Scope, check, check_edit, check_feature, check_since};
use scx_num::cert::{Basis, Recorded};
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::Vec3;
use scx_testkit::bodies::made::block;

fn recorded(mm: f64) -> Arc<Recorded> {
    let acc = Accuracy::new(Length::from_mm(mm)).unwrap();
    let basis = Basis::Stated;
    Arc::new(Recorded { acc, basis })
}

/// `body` with these records written.
fn with(body: &Brep, edges: &[(EdgeId, f64)], vertices: &[(VertexId, f64)]) -> Brep {
    let mut d = body.edit();
    for &(e, mm) in edges {
        d.edge_mut(e).unwrap().accuracy = Some(recorded(mm));
    }
    for &(v, mm) in vertices {
        d.vertex_mut(v).unwrap().accuracy = Some(recorded(mm));
    }
    d.finish(&Document::default()).unwrap().0
}

fn plain() -> Brep {
    let size = [40.0, 30.0, 20.0].map(Length::from_mm);
    block(&Frame::WORLD, size, &Document::default())
        .unwrap()
        .body
}

/// The step's check of `now` from `was`, the same answer from each entry that is given `was`.
fn step(now: &Brep, was: &Brep) -> Findings {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let found = check_edit(now, was, &mut plain.cx(&doc), Scope::Feature).unwrap();
    let since = check_since(now, was, &[], &mut plain.cx(&doc), Scope::Feature).unwrap();
    let feature = check_feature(now, was, &[], &mut plain.cx(&doc)).unwrap();
    for other in [&since, &feature] {
        assert_eq!((&other.list, &other.carried), (&found.list, &found.carried));
    }
    found
}

/// The entities named: edges past the limit, then vertices.
fn named(list: &[Finding]) -> (Vec<EdgeId>, Vec<VertexId>) {
    let (mut edges, mut vertices) = (Vec::new(), Vec::new());
    for f in list {
        match *f {
            Finding::WideEdge { edge, .. } => edges.push(edge),
            Finding::WideVertex { vertex, .. } => vertices.push(vertex),
            ref other => panic!("{other:?}"),
        }
    }
    (edges, vertices)
}

/// Two edges that share no vertex, and a vertex on neither.
fn picked(b: &Brep) -> (EdgeId, EdgeId, VertexId) {
    let ids: Vec<EdgeId> = b.edges().map(Edge::id).collect();
    let ends = |e: EdgeId| b.edge(e).unwrap().ends();
    let apart = |e: EdgeId, v: VertexId| !ends(e).contains(&v);
    let first = ids[0];
    let other = (ids.iter().copied())
        .find(|&e| ends(e).into_iter().all(|v| apart(first, v)))
        .unwrap();
    let corner = (b.vertices().map(Vertex::id))
        .find(|&v| apart(first, v) && apart(other, v))
        .unwrap();
    (first, other, corner)
}

#[test]
fn only_what_the_body_had_no_wider_is_carried() {
    let whole = plain();
    let (edge, other, corner) = picked(&whole);
    let was = with(&whole, &[(edge, 0.015)], &[(corner, 0.025)]);

    // a step on another edge leaves both, and one that narrows them does too
    for (e, v) in [(0.015, 0.025), (0.012, 0.022)] {
        let now = with(&whole, &[(edge, e), (other, 5e-5)], &[(corner, v)]);
        let found = step(&now, &was);
        assert!(found.list.is_empty(), "{:?}", found.list);
        assert_eq!(named(&found.carried), (vec![edge], vec![corner]));
        assert!(!found.is_clean());
        // asked without the body before, both are findings
        let doc = Document::default();
        for scope in [Scope::Feature, Scope::Full] {
            let alone = check(&now, &mut PlainCx::new().cx(&doc), scope).unwrap();
            assert_eq!(alone.list, found.carried);
            assert!(alone.carried.is_empty());
        }
    }

    // wider than before
    let now = with(&whole, &[(edge, 0.0151)], &[(corner, 0.0251)]);
    let found = step(&now, &was);
    assert_eq!(named(&found.list), (vec![edge], vec![corner]));
    assert!(found.carried.is_empty());

    // the step's own beside the old one
    let now = with(&was, &[(other, 0.015)], &[]);
    let found = step(&now, &was);
    assert_eq!(named(&found.list), (vec![other], vec![]));
    assert_eq!(named(&found.carried), (vec![edge], vec![corner]));

    // a body with none reads as it did
    let now = with(&whole, &[(other, 5e-5)], &[]);
    assert!(step(&now, &whole).is_clean());
}

/// The same record on an edge or a corner that the step moved is the step's.
#[test]
fn a_moved_edge_or_corner_is_the_step_s() {
    let whole = plain();
    let (edge, _, corner) = picked(&whole);
    let was = with(&whole, &[(edge, 0.015)], &[(corner, 0.025)]);
    let mut d = was.edit();
    let by = scx_num::math::Affine::translation(Vec3::new(0.0, 0.0, 1.0));
    d.transform(&by, &Document::default()).unwrap();
    let now = d.finish(&Document::default()).unwrap().0;
    let found = step(&now, &was);
    assert_eq!(named(&found.list), (vec![edge], vec![corner]));
    assert!(found.carried.is_empty());
}
