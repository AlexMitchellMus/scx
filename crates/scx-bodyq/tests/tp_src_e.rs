// Written for solidcorex. Apache-2.0.
//! A face's boundary is measured in space, not in its parameters (the pin's
//! `a_faces_boundary_is_measured_in_space`, `solidcore-ops/src/query/tests.rs`). The pin took a
//! caller's tolerance; here the one coincidence rule decides (09 §3.1), so the same truth reads:
//! on a block 1000 long and 1 wide, a point a fraction of the coincidence past an end or a long
//! edge is on the body, and one a few coincidences past is outside, at either scale.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_bodyq::{PointClass, classify_point};
use scx_brep::{Brep, Document, Entity};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_testkit::bodies::made::block;

/// The coincidence distance: the default resolution.
const C: f64 = 1e-5;

fn long_block() -> Brep {
    let size = [1000.0, 1.0, 1.0].map(Length::from_mm);
    block(&Frame::WORLD, size, &Document::default())
        .unwrap()
        .body
}

fn class(body: &Brep, p: [f64; 3]) -> PointClass {
    classify_point(
        body,
        Point3::new(p[0], p[1], p[2]),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

#[test]
fn a_point_past_a_long_faces_end_or_edge_is_on_it_only_within_coincidence() {
    let body = long_block();
    let outside = PointClass::In(body.outside().id());
    // The middle of the top face, a thousand units from either end: on a face.
    assert!(matches!(
        class(&body, [500.0, 0.5, 1.0]),
        PointClass::On(Entity::Face(_))
    ));
    // Past the far end of the top face's edge (x = 1000, z = 1): on that edge within the
    // coincidence, outside beyond it. The same holds past the long edge (y = 1, z = 1), whose
    // length is 1000 times the width the distance is judged against.
    for (near, far) in [
        ([1000.0 + 0.3 * C, 0.5, 1.0], [1000.0 + 3.0 * C, 0.5, 1.0]),
        ([500.0, 1.0 + 0.3 * C, 1.0], [500.0, 1.0 + 3.0 * C, 1.0]),
        ([-0.3 * C, 0.5, 1.0], [-3.0 * C, 0.5, 1.0]),
    ] {
        assert!(
            matches!(class(&body, near), PointClass::On(_)),
            "{near:?}: {:?}",
            class(&body, near)
        );
        assert_eq!(class(&body, far), outside, "{far:?}");
    }
}
