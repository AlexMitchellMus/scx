// Written for solidcorex. Apache-2.0.
//! `split_faces` against closed forms where the pin's `split/tests.rs` reads the same cases:
//! the faces asked in any order are split the same (`a_face_list_out_of_id_order_splits_the_faces_asked`),
//! and a cylinder as the tool (`faces_by_a_cylinder`; ignored, the tool is not built).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanError, Tool, split_faces};
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Plane, Surface};
use scx_testkit::bodies::made::block;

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

fn cube() -> Brep {
    let size = [10.0; 3].map(Length::from_mm);
    block(&Frame::WORLD, size, &Document::default())
        .unwrap()
        .body
}

fn cut(
    body: &Brep,
    faces: &[FaceId],
    tools: &[Tool<'_>],
) -> Result<Done<scx_boolean::NoItems>, BooleanError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    split_faces(body, faces, tools, &mut cx)
}

fn area(b: &Brep, f: FaceId) -> f64 {
    scx_mass::face_area(
        b.face(f).unwrap(),
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn all_faces(b: &Brep) -> Vec<FaceId> {
    b.faces().map(scx_brep::Face::id).collect()
}

/// The areas of the pieces `f` became in `done`, ascending (the face itself if it was not split).
fn piece_areas(done: &Done<scx_boolean::NoItems>, f: FaceId) -> Vec<f64> {
    let pieces = done
        .changes
        .faces
        .split_of(f)
        .map_or_else(|| vec![f], |s| s.pieces.clone());
    let mut a: Vec<f64> = pieces.into_iter().map(|p| area(&done.body, p)).collect();
    a.sort_by(f64::total_cmp);
    a
}

fn same(got: &[f64], want: &[f64]) {
    assert_eq!(got.len(), want.len(), "pieces {got:?}, want {want:?}");
    for (g, w) in got.iter().zip(want) {
        assert!((g - w).abs() <= 1e-6 * w.max(1.0), "{got:?} vs {want:?}");
    }
}

/// The faces of a cube asked in id order and in reverse are split alike by the plane x = 5: the
/// four faces it crosses into halves of 50, the two ends whole, ten faces, volume 1000.
#[test]
fn the_faces_asked_in_any_order_are_split_alike() {
    let body = cube();
    let x = Surface::Plane(Plane::new(frame([5.0, 0.0, 0.0], [1.0, 0.0, 0.0])));
    let tools = [Tool::Surface(&x)];
    let forward = all_faces(&body);
    let mut backward = forward.clone();
    backward.reverse();
    let mut rotated = forward.clone();
    rotated.rotate_left(2);
    let done = cut(&body, &forward, &tools).unwrap();
    assert_eq!(done.body.faces().len(), 10);
    assert!((volume(&done.body) - 1000.0).abs() < 1e-6);
    for order in [&backward, &rotated] {
        let other = cut(&body, order, &tools).unwrap();
        assert_eq!(other.body.faces().len(), 10);
        assert!((volume(&other.body) - 1000.0).abs() < 1e-6);
        for &f in &forward {
            assert_eq!(piece_areas(&other, f).len(), piece_areas(&done, f).len());
            same(&piece_areas(&other, f), &piece_areas(&done, f));
        }
    }
    let halves = forward
        .iter()
        .filter(|&&f| piece_areas(&done, f).len() == 2)
        .count();
    assert_eq!(halves, 4);
    for &f in &forward {
        let a = piece_areas(&done, f);
        if a.len() == 2 {
            same(&a, &[50.0, 50.0]);
        } else {
            same(&a, &[100.0]);
        }
    }
}

/// A cylinder of radius 3 standing through the cube's top and bottom (axis z through (5, 5)):
/// each of those faces becomes a disc of 9 pi and the face around it, 100 - 9 pi; the four sides
/// and the volume are untouched, so the cube has 8 faces.
#[test]
#[ignore = "split_faces takes planes only: a cylinder tool answers SplitUnsupported::Surface(Cylinder)"]
fn a_cylinder_tool_splits_the_faces_it_crosses() {
    let body = cube();
    let tool = Surface::Cylinder(
        Cylinder::new(
            frame([5.0, 5.0, 0.0], [0.0, 0.0, 1.0]),
            Length::from_mm(3.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let all = all_faces(&body);
    let done = cut(&body, &all, &[Tool::Surface(&tool)]).unwrap();
    assert_eq!(done.body.faces().len(), 8);
    assert!((volume(&done.body) - 1000.0).abs() < 1e-6);
    let mut split = 0;
    for &f in &all {
        let a = piece_areas(&done, f);
        if a.len() == 2 {
            split += 1;
            same(&a, &[9.0 * PI, 100.0 - 9.0 * PI]);
        } else {
            same(&a, &[100.0]);
        }
    }
    assert_eq!(split, 2);
}
