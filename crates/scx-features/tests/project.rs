// Written for solidcorex. Apache-2.0.
//! `project_onto_face` (`PT41`) judged against closed forms: a line over a block's top is itself
//! cut where the face ends, a circle projected along the normal is its own circle, the rulings
//! of a cylinder are at the radius.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_brep::Document;
use scx_curve::Curve;
use scx_features::{ProjectCause, project_onto_face};
use scx_num::cert::Owed;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_testkit::bodies::made::{block, cylinder};

fn doc() -> Document {
    Document::default()
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn length(p: &scx_features::OnFace) -> f64 {
    let (a, b) = (p.interval.min(), p.interval.max());
    match &p.curve {
        Curve::Line(l) => l.point(b).distance(l.point(a)),
        Curve::Circle(c) => c.radius().mm() * (b - a),
        other => panic!("{other:?}"),
    }
}

fn cube() -> scx_brep::Brep {
    block(
        &Frame::WORLD,
        [10.0, 10.0, 10.0].map(Length::from_mm),
        &doc(),
    )
    .unwrap()
    .body
}

#[test]
fn a_line_over_the_top_is_cut_where_the_face_ends() {
    // The sketch plane z = 20, the line from x = -5 to x = 5 at y = 5, projected down onto the
    // top (z = 10, x and y in 0 to 10): the part with x in 0 to 5 lands on it.
    let sketch = frame([0.0, 0.0, 20.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let segs = [Segment::line(Point2::new(-5.0, 5.0), Point2::new(5.0, 5.0))];
    let r = project_onto_face(
        &cube(),
        Point3::new(5.0, 5.0, 10.0),
        &sketch,
        &segs,
        Vec3::new(0.0, 0.0, -1.0),
        doc().resolution(),
    )
    .unwrap();
    assert_eq!(r.pieces.len(), 1);
    assert!(
        (length(&r.pieces[0]) - 5.0).abs() < 1e-9,
        "{}",
        length(&r.pieces[0])
    );
    assert_eq!(r.basis.and_then(|b| b.owed()), Some(Owed::ProjectionTrim));
    let Curve::Line(l) = &r.pieces[0].curve else {
        panic!("a line")
    };
    let (p, q) = (
        l.point(r.pieces[0].interval.min()),
        l.point(r.pieces[0].interval.max()),
    );
    assert!((p.z - 10.0).abs() < 1e-9 && (q.z - 10.0).abs() < 1e-9);
    assert!(
        p.x.min(q.x).abs() < 1e-9 && (p.x.max(q.x) - 5.0).abs() < 1e-9,
        "{p:?} {q:?}"
    );
}

#[test]
fn a_line_that_misses_the_face_is_empty_and_the_rest_are_named() {
    let sketch = frame([0.0, 0.0, 20.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let off = [Segment::line(
        Point2::new(20.0, 5.0),
        Point2::new(30.0, 5.0),
    )];
    let down = Vec3::new(0.0, 0.0, -1.0);
    let at = Point3::new(5.0, 5.0, 10.0);
    let r = doc().resolution();
    assert_eq!(
        project_onto_face(&cube(), at, &sketch, &off, down, r).unwrap_err(),
        ProjectCause::Empty
    );
    let on = [Segment::line(Point2::new(1.0, 5.0), Point2::new(2.0, 5.0))];
    assert_eq!(
        project_onto_face(&cube(), at, &sketch, &on, Vec3::new(0.0, 0.0, 0.0), r).unwrap_err(),
        ProjectCause::Input
    );
    assert_eq!(
        project_onto_face(&cube(), at, &sketch, &[], down, r).unwrap_err(),
        ProjectCause::Input
    );
    assert_eq!(
        project_onto_face(&cube(), Point3::new(50.0, 5.0, 10.0), &sketch, &on, down, r)
            .unwrap_err(),
        ProjectCause::NoFace
    );
    let ell = [Segment::ellipse(
        Point2::new(5.0, 5.0),
        Vec2x(2.0),
        0.5,
        [Point2::new(7.0, 5.0), Point2::new(5.0, 6.0)],
        Sense::Forward,
    )];
    assert_eq!(
        project_onto_face(&cube(), at, &sketch, &ell, down, r).unwrap_err(),
        ProjectCause::Segment
    );
}

#[allow(non_snake_case)]
fn Vec2x(x: f64) -> scx_num::vector2d::Vec2 {
    scx_num::vector2d::Vec2::new(x, 0.0)
}

#[test]
fn a_circle_projected_along_the_normal_is_itself() {
    let sketch = frame([0.0, 0.0, 20.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let segs = [Segment::circle(Point2::new(5.0, 5.0), 3.0, Sense::Forward)];
    let r = project_onto_face(
        &cube(),
        Point3::new(5.0, 5.0, 10.0),
        &sketch,
        &segs,
        Vec3::new(0.0, 0.0, -1.0),
        doc().resolution(),
    )
    .unwrap();
    let total: f64 = r.pieces.iter().map(length).sum();
    assert!(
        (total - core::f64::consts::TAU * 3.0).abs() < 1e-9,
        "{total}"
    );
    // Half of it hangs off the face: a circle of radius 3 about (9, 5) leaves the top at x = 10.
    let segs = [Segment::circle(Point2::new(9.0, 5.0), 3.0, Sense::Forward)];
    let r = project_onto_face(
        &cube(),
        Point3::new(5.0, 5.0, 10.0),
        &sketch,
        &segs,
        Vec3::new(0.0, 0.0, -1.0),
        doc().resolution(),
    )
    .unwrap();
    // The chord x = 10 cuts the circle at an angle t with cos t = 1/3: the arc inside is 2 pi - 2 acos(1/3)... of radius 3.
    let want = 3.0 * (core::f64::consts::TAU - 2.0 * (1.0f64 / 3.0).acos());
    let total: f64 = r.pieces.iter().map(length).sum();
    assert!((total - want).abs() < 1e-8, "{total} vs {want}");
}

#[test]
fn a_line_parallel_to_a_cylinder_s_axis_lands_on_its_rulings() {
    // Radius 3, height 7 about the Z axis. The line x = 10, y = 1, z in -2 to 5, projected along -X:
    // it lands on the rulings at x = +-sqrt(8), cut to z in 0 to 5 (off the seam at angle 0).
    let can = cylinder(
        &Frame::WORLD,
        Length::from_mm(3.0),
        Length::from_mm(7.0),
        &doc(),
    )
    .unwrap()
    .body;
    let sketch = frame([10.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    // The sketch plane is x = 10 with x' = Y and y' = Z.
    let segs = [Segment::line(Point2::new(1.0, -2.0), Point2::new(1.0, 5.0))];
    let r = project_onto_face(
        &can,
        Point3::new(0.0, 3.0, 3.0),
        &sketch,
        &segs,
        Vec3::new(-1.0, 0.0, 0.0),
        doc().resolution(),
    )
    .unwrap();
    for p in &r.pieces {
        assert!((length(p) - 5.0).abs() < 1e-8, "{}", length(p));
        let Curve::Line(l) = &p.curve else {
            panic!("a line")
        };
        for t in [p.interval.min(), p.interval.max()] {
            let q = l.point(t);
            assert!(
                ((q.x * q.x + q.y * q.y).sqrt() - 3.0).abs() < 1e-9
                    && q.z > -1e-9
                    && q.z < 5.0 + 1e-9,
                "{q:?}"
            );
        }
    }
    assert_eq!(r.pieces.len(), 2, "a ruling each side");
}
