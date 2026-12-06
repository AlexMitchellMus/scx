// Written for solidcorex. Apache-2.0.
//! `point_within_face_outline` (PF1478, the pin's `query::face::p1::point_within_face_outline`):
//! a point against a face's outer loop alone, on closed-form plates and a cylinder.

#![allow(clippy::unwrap_used, clippy::expect_used)]

use scx_bodyq::{face_contains, point_within_face_outline};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_testkit::bodies::made::{Hole, cylinder, plate};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The plate `[0, 10] x [0, 6] x [0, 2]` with a hole of radius 1 about `(5, 3)`, and its top.
fn holed() -> (Brep, FaceId) {
    let hole = Hole {
        centre: [5.0, 3.0],
        radius: 1.0,
    };
    let made = plate(
        &Frame::WORLD,
        [10.0, 6.0],
        mm(2.0),
        &[hole],
        &Document::default(),
    )
    .unwrap();
    (made.body, made.faces.end)
}

fn outline(b: &Brep, f: FaceId, p: [f64; 3], tol: f64) -> Option<Point3> {
    let p = Point3::new(p[0], p[1], p[2]);
    point_within_face_outline(b, f, p, mm(tol), &mut Budget::unlimited(), &Stop::new()).unwrap()
}

fn close(got: Option<Point3>, want: [f64; 3]) {
    let g = got.unwrap();
    let w = Point3::new(want[0], want[1], want[2]);
    assert!((g - w).length() <= 1e-9, "{g:?} vs {w:?}");
}

#[test]
fn a_point_over_the_hole_is_within_the_outline_but_not_on_the_face() {
    let (b, top) = holed();
    // over the hole's centre, 0.5 above the top: the foot is the plane's point
    close(outline(&b, top, [5.0, 3.0, 2.5], 1.0), [5.0, 3.0, 2.0]);
    let on = face_contains(
        &b,
        top,
        Point3::new(5.0, 3.0, 2.0),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(!on, "the hole is no part of the face");
    // on the face proper, and on its outer edge
    close(outline(&b, top, [1.0, 1.0, 2.0], 0.1), [1.0, 1.0, 2.0]);
    close(outline(&b, top, [10.0, 3.0, 2.0], 0.1), [10.0, 3.0, 2.0]);
}

#[test]
fn a_point_past_the_outer_edge_or_off_the_plane_is_not_within() {
    let (b, top) = holed();
    assert_eq!(outline(&b, top, [12.0, 3.0, 2.0], 1.0), None);
    assert_eq!(outline(&b, top, [5.0, -0.5, 2.0], 1.0), None);
    // 0.5 above the plane, beyond a tolerance of 0.1
    assert_eq!(outline(&b, top, [5.0, 3.0, 2.5], 0.1), None);
}

#[test]
fn a_face_with_no_outer_loop_is_read_against_all_its_loops() {
    let made = cylinder(&Frame::WORLD, mm(2.0), mm(5.0), &Document::default()).unwrap();
    let (b, wall) = (made.body, made.faces.wall);
    close(outline(&b, wall, [3.0, 0.0, 1.0], 1.5), [2.0, 0.0, 1.0]);
    // past the top rim: the foot on the cylinder is off the face
    assert_eq!(outline(&b, wall, [2.0, 0.0, 6.0], 1.5), None);
}

#[test]
fn a_tolerance_not_positive_is_refused() {
    let (b, top) = holed();
    for t in [0.0, -1.0, f64::NAN] {
        let r = point_within_face_outline(
            &b,
            top,
            Point3::new(1.0, 1.0, 2.0),
            mm(t),
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert!(r.is_err(), "{t}: {r:?}");
    }
}
