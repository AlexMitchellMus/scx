// Written for solidcorex. Apache-2.0.
//! A face moved past a coplanar face it touches at one corner (the pin's #26124): a plate on
//! z 2..4 (x 0..10, y 0..5), a narrower plate behind it (x 0..9, y 5..10) and a boss under
//! it (x 5..9, y 0..5, z 0..2). The front plate's back strip (y = 5, x 9..10) and the boss's
//! back face (y = 5, x 5..9) touch at (9, 5, 2) only, where the planes x = 9 and z = 2 are
//! each two faces too. Moving either back face in 0.2 splits that corner with a new edge
//! along x = 9, z = 2 between the two faces of the plane the pin's step splits (row PF1447):
//! each result held to its closed-form volume, the check, and its face, edge and vertex
//! counts.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_offset::{Join, offset_faces};

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The three plates, 230 mm^3, built from their corners; faces in ring order, the front
/// plate's back strip (y = 5) second and the boss's back face (y = 5) eleventh.
fn plates() -> (Brep, Vec<FaceId>) {
    let corners = [
        [10.0, 5.0, 4.0],
        [9.0, 5.0, 4.0],
        [9.0, 10.0, 4.0],
        [0.0, 10.0, 4.0],
        [0.0, 0.0, 4.0],
        [10.0, 0.0, 4.0],
        [9.0, 5.0, 2.0],
        [10.0, 5.0, 2.0],
        [0.0, 0.0, 2.0],
        [5.0, 0.0, 2.0],
        [5.0, 0.0, 0.0],
        [9.0, 0.0, 0.0],
        [9.0, 0.0, 2.0],
        [10.0, 0.0, 2.0],
        [9.0, 10.0, 2.0],
        [0.0, 10.0, 2.0],
        [5.0, 5.0, 2.0],
        [9.0, 5.0, 0.0],
        [5.0, 5.0, 0.0],
    ]
    .map(|p| Point3::new(p[0], p[1], p[2]));
    let rings: [&[usize]; 13] = [
        &[0, 1, 2, 3, 4, 5],
        &[6, 1, 0, 7],
        &[8, 9, 10, 11, 12, 13, 5, 4],
        &[5, 13, 7, 0],
        &[2, 14, 15, 3],
        &[12, 6, 7, 13],
        &[1, 6, 14, 2],
        &[15, 8, 4, 3],
        &[6, 16, 9, 8, 15, 14],
        &[12, 11, 17, 6],
        &[6, 17, 18, 16],
        &[10, 18, 17, 11],
        &[16, 18, 10, 9],
    ];
    let made = scx_make::polyhedron(
        &corners,
        &rings,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    (made.body, made.faces.faces)
}

fn moved_in(face: usize, want: f64) {
    let (b, faces) = plates();
    let out = with_cx(|cx| {
        offset_faces(
            &b,
            &[(faces[face], Length::from_mm(-0.2))],
            Join::Extend,
            cx,
        )
    })
    .unwrap()
    .body;
    let v = volume(
        &out,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
    let class = with_cx(|cx| scx_check::check(&out, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
    // The corner is two vertices joined by one new edge.
    assert_eq!(
        (
            out.faces().count(),
            out.edges().count(),
            out.vertices().count()
        ),
        (13, 31, 20)
    );
}

#[test]
fn the_plates_back_strip_moved_in_splits_the_coplanar_corner() {
    // The strip x 9..10, y 4.8..5, z 2..4 leaves: 230 - 0.4.
    moved_in(1, 229.6);
}

#[test]
fn the_boss_back_moved_in_splits_the_coplanar_corner() {
    // The strip x 5..9, y 4.8..5, z 0..2 leaves: 230 - 1.6.
    moved_in(10, 228.4);
}
