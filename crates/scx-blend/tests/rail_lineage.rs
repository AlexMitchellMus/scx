// Written for solidcorex. Apache-2.0.
//! A blend's rails in its lineage (row `PF1702`): a rail is made along the blended edge but
//! lies on its support face, so it names that face (`Origin::Face`), never the edge. An edge
//! named `Origin::Edge(e)` is a piece of `e`, so a rail named so made the blended edge
//! "split" into its rails and handed them what the edge held, which the pin's
//! `issue_1462_fillet_attributes.rs` forbids (scx-brep's port of it:
//! `a_blend_keeps_the_faces_and_drops_the_blended_edge`). The blend face itself is still
//! made from the edge (`Origin::Edge`, a cross-kind origin that carries nothing).

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::collections::BTreeSet;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::op::{Cx, PlainCx};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, Origin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

fn mid(b: &Brep, e: EdgeId) -> Option<Point3> {
    match b.edge(e)?.shape() {
        EdgeShape::Curve { curve, interval } => Some(curve.point(interval.mid())),
        EdgeShape::Collapsed => None,
    }
}

fn near(b: &Brep, at: [f64; 3]) -> EdgeId {
    let at = Point3::new(at[0], at[1], at[2]);
    b.edges()
        .find(|e| mid(b, e.id()).is_some_and(|p| (p - at).length() < 1e-9))
        .unwrap()
        .id()
}

fn faces_of(b: &Brep, e: EdgeId) -> BTreeSet<FaceId> {
    b.edge(e).unwrap().fins().map(|f| f.face).collect()
}

#[test]
fn rails_name_the_faces_they_lie_on() {
    let block =
        with_cx(|cx| scx_make::block(&Frame::WORLD, [40.0, 30.0, 20.0].map(Length::from_mm), cx))
            .unwrap()
            .body;
    // the top's front edge, between the top (z = 20) and the front (y = 0)
    let e = near(&block, [20.0, 0.0, 20.0]);
    let beside = faces_of(&block, e);
    let top = *faces_of(&block, near(&block, [20.0, 30.0, 20.0]))
        .intersection(&beside)
        .next()
        .unwrap();
    for (name, size, section) in [
        ("round", Size::Radius(Length::from_mm(5.0)), Section::Circle),
        (
            "chamfer",
            Size::Chamfer(Chamfer::Equal(Length::from_mm(5.0))),
            Section::Chord,
        ),
    ] {
        let ask = BlendAsk {
            edges: vec![e],
            size,
            section,
        };
        let made = with_cx(|cx| blend(&block, &[ask], cx)).unwrap();
        let (body, changes) = (&made.done.body, &made.done.changes);
        assert!(changes.edges.split_of(e).is_none(), "{name}");
        assert!(changes.edges.removed.contains(&e), "{name}");
        let mut rails = Vec::new();
        for (id, os) in &changes.edges.created {
            assert!(!os.contains(Origin::Edge(e)), "{name}: {id:?} {os:?}");
            if let [Origin::Face(f)] = os.as_slice() {
                rails.push((*f, mid(body, *id).unwrap()));
            }
        }
        // the two rails, each on its own face: the top's at z = 20, the front's at y = 0
        assert_eq!(rails.len(), 2, "{name}: {rails:?}");
        let named: BTreeSet<FaceId> = rails.iter().map(|r| r.0).collect();
        assert_eq!(named, beside, "{name}");
        for (f, p) in rails {
            if f == top {
                assert!(
                    (p.z - 20.0).abs() < 1e-9 && (p.y - 5.0).abs() < 1e-9,
                    "{p:?}"
                );
            } else {
                assert!(p.y.abs() < 1e-9 && (p.z - 15.0).abs() < 1e-9, "{p:?}");
            }
        }
        // the blend face is still made from the edge
        assert!(
            changes
                .faces
                .created
                .iter()
                .any(|(_, os)| os.as_slice() == [Origin::Edge(e)]),
            "{name}"
        );
    }
}
