// Written for solidcorex. Apache-2.0.
//! The wireframe of a box (the pin's `tessellate_boundaries_of_a_box`, `boolean/api_brep.rs`):
//! a box of 10 has 12 straight edges, and each is its two end vertices and nothing between, at a
//! chord of 5 as at any chord, so the 8 vertices are all the points there are. The pin's second
//! half, an edge with no curve left in the record, cannot be built here (an edge is its curve).
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_brep::Document;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_tess::{TessSpec, wireframe};
use scx_testkit::bodies::made::block;

#[test]
fn a_boxs_twelve_edges_are_their_end_vertices_alone() {
    let body = block(
        &Frame::WORLD,
        [10.0; 3].map(Length::from_mm),
        &Document::default(),
    )
    .unwrap()
    .body;
    for chord in [5.0, 0.01] {
        let spec = TessSpec::new(Length::from_mm(chord), Resolution::DEFAULT).unwrap();
        let mesh = wireframe(&body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert_eq!(mesh.edges.len(), 12);
        assert_eq!(mesh.positions.len(), 8, "no interior point on a line");
        for e in &mesh.edges {
            assert_eq!(e.points.len(), 2, "{e:?}");
            assert_ne!(e.points[0], e.points[1]);
            assert_eq!(e.chord.mm(), 0.0, "a line has no chord error");
            let [a, b] = [e.points[0], e.points[1]].map(|i| mesh.positions[i as usize]);
            assert!((a.distance(b) - 10.0).abs() < 1e-12, "{e:?}");
        }
    }
}
