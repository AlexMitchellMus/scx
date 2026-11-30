// Written for solidcorex. Apache-2.0.
//! Which faces of a box a segment lies on (TP-src-c, 81 §54): ports of the pin's
//! `topology/face/curve_on.rs` rows. The truth is the box's own geometry: a segment lies
//! on a face exactly when it is on the face's plane and inside its trim.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_bodyq::{Lies, curve_lies_on_face};
use scx_brep::{Brep, Document, FaceId};
use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::block;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

/// A 10 by 20 by 30 box at the origin and its top face.
fn box_10_20_30() -> (Brep, FaceId) {
    let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let m = block(&frame, [mm(10.0), mm(20.0), mm(30.0)], &Document::default()).unwrap();
    (m.body, m.faces.top)
}

/// The verdicts of every face of the box for the segment `p` to `q`, tolerance 1e-6.
fn verdicts(p: [f64; 3], q: [f64; 3], tol: f64) -> Vec<Lies> {
    let (body, _) = box_10_20_30();
    let (p, q) = (Point3::new(p[0], p[1], p[2]), Point3::new(q[0], q[1], q[2]));
    let line = Curve::Line(Line::through(p, q).unwrap());
    let over = scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap();
    body.faces()
        .map(|f| {
            curve_lies_on_face(
                &body,
                f.id(),
                &line,
                over,
                mm(tol),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
        })
        .collect()
}

fn holding(p: [f64; 3], q: [f64; 3]) -> usize {
    verdicts(p, q, 1e-6)
        .iter()
        .filter(|v| matches!(v, Lies::Yes))
        .count()
}

#[test]
fn a_segment_across_a_face_lies_on_that_face_only() {
    // Across the top (z = 30), and across the x = 0 side.
    assert_eq!(holding([2.0, 3.0, 30.0], [8.0, 15.0, 30.0]), 1);
    assert_eq!(holding([0.0, 5.0, 10.0], [0.0, 15.0, 20.0]), 1);
}

#[test]
fn a_segment_off_the_surface_or_past_the_trim_lies_on_no_face() {
    for (what, p, q) in [
        ("inside the box", [2.0, 3.0, 29.0], [8.0, 15.0, 29.0]),
        ("above the box", [2.0, 3.0, 31.0], [8.0, 15.0, 31.0]),
        ("past the top's edge", [-5.0, 3.0, 30.0], [8.0, 15.0, 30.0]),
        ("tilted off the top", [2.0, 3.0, 29.0], [8.0, 15.0, 30.0]),
    ] {
        assert_eq!(holding(p, q), 0, "{what}");
    }
    // The stretch past the edge is outside the top's trim, not off its plane.
    let v = verdicts([-5.0, 3.0, 30.0], [8.0, 15.0, 30.0], 1e-6);
    assert!(v.iter().any(|v| matches!(v, Lies::OutsideTrim)), "{v:?}");
    // The segment 1 below the top is off that plane by 1 (a lower bound is all that is promised).
    let v = verdicts([2.0, 3.0, 29.0], [8.0, 15.0, 29.0], 1e-6);
    assert!(
        v.iter().any(
            |v| matches!(v, Lies::OffSurface { by } if by.mm() > 0.5 && by.mm() <= 1.0 + 1e-9)
        ),
        "{v:?}"
    );
}

#[test]
fn a_tolerance_that_is_negative_or_not_finite_is_refused() {
    let (body, face) = box_10_20_30();
    let line = Curve::Line(
        Line::through(Point3::new(2.0, 3.0, 30.0), Point3::new(8.0, 15.0, 30.0)).unwrap(),
    );
    let over = scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap();
    for tol in [-1e-6, f64::NAN, f64::INFINITY] {
        let r = curve_lies_on_face(
            &body,
            face,
            &line,
            over,
            Length::from_mm(tol),
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert!(r.is_err(), "{tol}: {r:?}");
    }
}
