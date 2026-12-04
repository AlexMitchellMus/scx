// Written for solidcorex. Apache-2.0.
//! Where a ray does not meet a body, and a vertex at the ray's own start (TP-ssi-b, 81 §24),
//! against the world block (3 by 2 by 1.5 from the origin) and closed forms.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

#[path = "along_common/mod.rs"]
mod along_common;
#[path = "common/mod.rs"]
mod common;

use scx_bodyq::{RayPicked, pick};
use scx_brep::{Brep, EntityKind};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

fn block() -> Brep {
    common::primitives()
        .into_iter()
        .find(|(n, ..)| n == "block world")
        .unwrap()
        .1
}

fn go(b: &Brep, o: [f64; 3], d: [f64; 3], want: EntityKind, aperture: f64) -> Vec<RayPicked> {
    pick(
        b,
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(d[0], d[1], d[2]),
        want,
        Length::from_mm(aperture),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn depths(h: &[RayPicked]) -> Vec<f64> {
    h.iter().map(|h| h.depth).collect()
}

/// A ray meets the faces ahead of it that it crosses within their trims, and no more: not the
/// ones behind its start, not the planes of faces it passes beside, not the faces it runs
/// parallel to between them.
#[test]
fn a_ray_meets_only_the_faces_ahead_that_it_crosses() {
    let b = block();
    let z = [0.0, 0.0, 1.0];
    // Up through the block: the floor and the roof, at the closed-form depths.
    let h = go(&b, [1.0, 0.5, -3.0], z, EntityKind::Face, 0.0);
    assert_eq!(depths(&h).len(), 2, "{h:?}");
    assert!(
        (h[0].depth - 3.0).abs() < 1e-7 && (h[1].depth - 4.5).abs() < 1e-7,
        "{h:?}"
    );
    // The same line backwards, and the same line from past the roof: nothing ahead.
    assert!(
        go(
            &b,
            [1.0, 0.5, -3.0],
            [0.0, 0.0, -1.0],
            EntityKind::Face,
            0.0
        )
        .is_empty()
    );
    assert!(go(&b, [1.0, 0.5, 6.0], z, EntityKind::Face, 0.0).is_empty());
    // Through the planes of the floor and the roof but outside their squares.
    assert!(go(&b, [9.0, 0.5, -3.0], z, EntityKind::Face, 0.0).is_empty());
    assert!(go(&b, [1.0, -4.0, -3.0], z, EntityKind::Face, 0.0).is_empty());
    // Level between the floor and the roof, along x: the two walls it crosses, not the floor
    // or the roof it runs parallel to.
    let h = go(
        &b,
        [-2.0, 0.5, 0.75],
        [1.0, 0.0, 0.0],
        EntityKind::Face,
        0.0,
    );
    assert_eq!(h.len(), 2, "{h:?}");
    assert!(
        (h[0].depth - 2.0).abs() < 1e-7 && (h[1].depth - 5.0).abs() < 1e-7,
        "{h:?}"
    );
    // Beside the block, above it and parallel to its roof: nothing.
    assert!(go(&b, [-2.0, 0.5, 4.0], [1.0, 0.0, 0.0], EntityKind::Face, 0.0).is_empty());
}

/// A vertex a hair behind the ray's start is met at the start (depth zero), one that is a
/// real distance behind it is not met at all.
#[test]
fn a_vertex_behind_the_start_is_met_at_zero_only_within_coincidence() {
    let b = block();
    // The block's corner at the origin; the ray starts `behind` above it and points up.
    let up = [0.0, 0.0, 1.0];
    for behind in [0.0, 1e-13, 1e-11] {
        let h = go(&b, [0.0, 0.0, behind], up, EntityKind::Vertex, 0.0);
        let corner = h
            .iter()
            .find(|h| h.depth.abs() < 1e-9)
            .unwrap_or_else(|| panic!("{behind}: {h:?}"));
        assert!(corner.distance <= behind + 1e-12, "{behind}: {corner:?}");
        assert!(corner.depth >= 0.0, "{behind}: {corner:?}");
        // The corner above it, 1.5 up, is ahead at the depth the closed form gives.
        assert!(
            h.iter().any(|h| (h.depth - (1.5 - behind)).abs() < 1e-9),
            "{behind}: {h:?}"
        );
    }
    // A tenth of a millimetre behind the start is not at the start.
    let h = go(&b, [0.0, 0.0, 0.1], up, EntityKind::Vertex, 0.0);
    assert!(h.iter().all(|h| h.depth > 1.0), "{h:?}");
}
