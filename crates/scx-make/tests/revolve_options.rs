// Written for solidcorex. Apache-2.0.
//! `revolve_with` (PF1273 part): `RevolveOptions::join_arcs` off turns each arc as a wall
//! of its own (the pin's `Brep::revolve`), on joins each run of arcs of one circle into its
//! one wall (the pin's `join_profile_arcs`, #18538), as `revolve` does.
//!
//! Truths: the face count and the walls named per segment; both bodies pass the kernel's
//! check and enclose the same volume (Pappus); joined is `revolve`'s body.

#![allow(
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_make::{RevolveOptions, Turn, Wall, revolve, revolve_with};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::check::{Tolerance, violations};

fn doc() -> Document {
    Document::default()
}

fn frame() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// A circle of radius 1 about (5, 0), off the axis, drawn as two half arcs.
fn halves() -> Region {
    let (big, r) = (5.0, 1.0);
    Region::new(
        vec![
            Segment::arc(
                p(big, 0.0),
                p(big + r, 0.0),
                p(big - r, 0.0),
                Sense::Forward,
            ),
            Segment::arc(
                p(big, 0.0),
                p(big - r, 0.0),
                p(big + r, 0.0),
                Sense::Forward,
            ),
        ],
        vec![],
        doc().resolution(),
    )
    .unwrap()
}

fn face(w: Wall) -> scx_brep::FaceId {
    match w {
        Wall::Face(f) => f,
        other => panic!("{other:?}"),
    }
}

#[test]
fn arcs_not_joined_turn_as_walls_of_their_own() {
    let region = halves();
    let want = 2.0 * PI * PI * 5.0;
    for turn in [
        Turn::Full,
        Turn::Partial {
            from: 0.0,
            to: 0.5 * PI,
        },
    ] {
        let caps = usize::from(turn != Turn::Full) * 2;
        let share = if turn == Turn::Full { 1.0 } else { 0.25 };
        let apart = revolve_with(
            &region,
            &frame(),
            turn,
            RevolveOptions { join_arcs: false },
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        let bad = violations(&apart.body.edit(), Tolerance::default());
        assert!(bad.is_empty(), "{bad:?}");
        assert_eq!(apart.body.faces().len(), 2 + caps);
        let w = &apart.faces.walls[0];
        assert_ne!(face(w[0]), face(w[1]));
        let v = volume(&apart.body);
        assert!((v - share * want).abs() <= 1e-8 * want, "{v}");

        let joined = revolve_with(
            &region,
            &frame(),
            turn,
            RevolveOptions::default(),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        assert_eq!(joined.body.faces().len(), 1 + caps);
        let w = &joined.faces.walls[0];
        assert_eq!(face(w[0]), face(w[1]));
        let plain = revolve(&region, &frame(), turn, &mut PlainCx::new().cx(&doc())).unwrap();
        assert!(joined.body.same_content(&plain.body));
    }
}
