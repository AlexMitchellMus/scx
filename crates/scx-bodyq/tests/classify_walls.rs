// Written for solidcorex. Apache-2.0.
//! `classify_point` against closed forms on a block and on round walls (TP-bodyq-a, ports of
//! the pin's `points_classify_exactly_against_the_body` and `classify_point_grazing_ray`):
//! a point is inside a block or a cylinder exactly when it is nearer than the wall, on the
//! wall within coincidence of it, and outside beyond. Judged by the distance to the axis or
//! the face plane, never by what the pin answered.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_bodyq::{PointClass, classify_point};
use scx_brep::{Brep, Document, Entity, RegionId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

/// The default resolution's coincidence distance.
const C: f64 = 1e-5;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn class(body: &Brep, p: Point3) -> PointClass {
    classify_point(body, p, &mut Budget::unlimited(), &Stop::new())
        .unwrap_or_else(|e| panic!("{p:?}: {e}"))
}

fn solid(body: &Brep) -> RegionId {
    body.regions().find(|r| r.is_solid()).unwrap().id()
}

fn world() -> Frame {
    Frame::WORLD
}

#[test]
fn a_block_reads_a_point_by_its_distance_to_each_face() {
    let m = block(
        &world(),
        [mm(10.0), mm(20.0), mm(30.0)],
        &Document::default(),
    )
    .unwrap();
    let (body, s) = (&m.body, solid(&m.body));
    let out = PointClass::In(RegionId::OUTSIDE);
    let at = |x: f64, y: f64, z: f64| class(body, Point3::new(x, y, z));
    assert_eq!(at(5.0, 10.0, 15.0), PointClass::In(s));
    assert_eq!(at(5.0, 10.0, 31.0), out);
    // a hundred coincidences either side of the top plane
    assert_eq!(at(5.0, 10.0, 30.0 + 10.0 * C), out);
    assert_eq!(at(5.0, 10.0, 30.0 - 10.0 * C), PointClass::In(s));
    // on a face, an edge and a corner, each within coincidence: the lowest dimension names it
    assert_eq!(
        at(5.0, 10.0, 30.0),
        PointClass::On(Entity::Face(m.faces.top))
    );
    assert_eq!(
        at(5.0, 10.0, 30.0 + 0.4 * C),
        PointClass::On(Entity::Face(m.faces.top))
    );
    assert_eq!(
        at(5.0, 10.0, 30.0 - 0.4 * C),
        PointClass::On(Entity::Face(m.faces.top))
    );
    assert!(matches!(
        at(10.0, 10.0, 30.0),
        PointClass::On(Entity::Edge(_))
    ));
    assert!(matches!(
        at(10.0, 20.0, 30.0),
        PointClass::On(Entity::Vertex(_))
    ));
    assert!(matches!(
        at(0.0, 0.0, 0.0),
        PointClass::On(Entity::Vertex(_))
    ));
    // beside an edge: outside past it along either face, inside within both
    assert_eq!(at(10.0 + 10.0 * C, 10.0, 30.0 - 10.0 * C), out);
    assert_eq!(
        at(10.0 - 10.0 * C, 10.0, 30.0 - 10.0 * C),
        PointClass::In(s)
    );
    assert_eq!(at(10.0 + 10.0 * C, 10.0, 30.0 + 10.0 * C), out);
    // a point that is not in the box at all
    assert_eq!(at(-1e6, 3.0, -2.0), out);
}

/// A cylinder about the z axis of `frame`, its seam on the frame's x axis.
fn wall(frame: &Frame, r: f64, h: f64) -> (Brep, scx_testkit::bodies::made::CylinderFaces) {
    let m = cylinder(frame, mm(r), mm(h), &Document::default()).unwrap();
    (m.body, m.faces)
}

/// The point at `angle` radians about the frame's axis, `radial` from it, at height `z`.
fn round(frame: &Frame, angle: f64, radial: f64, z: f64) -> Point3 {
    let (x, y) = (*frame.x(), frame.z().cross(*frame.x()));
    frame.origin()
        + x * (radial * fmath::cos(angle))
        + y * (radial * fmath::sin(angle))
        + *frame.z() * z
}

#[test]
fn a_cylinders_wall_reads_a_point_by_its_distance_to_the_axis() {
    // The pin's R30.475 outline: seams at 0 and at 0.6131 rad, and a frame turned off every
    // axis, so the table of rays meets the wall at every angle, shallow ones included.
    let r = 30.475;
    let frames = [
        Frame::new(Point3::new(-8.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
        Frame::new(
            Point3::new(-8.0, 0.0, 0.0),
            Vec3::Z,
            Vec3::new(fmath::cos(0.613_1), fmath::sin(0.613_1), 0.0),
        )
        .unwrap(),
        Frame::new(
            Point3::new(3.1, -2.7, 1.9),
            Vec3::new(0.3, -0.5, 0.81),
            Vec3::new(1.0, 0.2, 0.0),
        )
        .unwrap(),
    ];
    for frame in &frames {
        let (body, faces) = wall(frame, r, 45.0);
        let s = solid(&body);
        let mut checked = 0;
        // every half degree a full turn in 720 steps, so the seam and its neighbours, the
        // top of the circle and every quadrant are all met
        for step in 0..720 {
            let angle = f64::from(step) * 0.5_f64.to_radians();
            for z in [1.03, 10.0, 44.0] {
                for (radial, want) in [
                    (r - 0.075, PointClass::In(s)),
                    (r + 0.075, PointClass::In(RegionId::OUTSIDE)),
                ] {
                    let p = round(frame, angle, radial, z);
                    assert_eq!(class(&body, p), want, "{angle} rad, radial {radial}, z {z}");
                    checked += 1;
                }
                // on the wall itself, within coincidence
                // (on the seam, the edge is the lowest dimension that holds it)
                let p = round(frame, angle, r + 0.4 * C, z);
                match class(&body, p) {
                    PointClass::On(Entity::Edge(_)) if step == 0 => {}
                    got => assert_eq!(
                        got,
                        PointClass::On(Entity::Face(faces.wall)),
                        "{angle} rad, z {z}"
                    ),
                }
            }
        }
        assert_eq!(checked, 4320);
    }
}

#[test]
fn a_cylinders_axis_and_ends_read_by_their_closed_forms() {
    let (body, faces) = wall(&world(), 5.0, 10.0);
    let s = solid(&body);
    let at = |x: f64, y: f64, z: f64| class(&body, Point3::new(x, y, z));
    let d = std::f64::consts::FRAC_1_SQRT_2;
    let diag = |radial: f64| at(radial * d, radial * d, 5.0);
    assert_eq!(
        diag(5.0 + 0.4 * C),
        PointClass::On(Entity::Face(faces.wall))
    );
    assert_eq!(
        diag(5.0 - 0.4 * C),
        PointClass::On(Entity::Face(faces.wall))
    );
    assert_eq!(diag(5.0 - 5e-3), PointClass::In(s));
    assert_eq!(diag(5.0 + 1e-4), PointClass::In(RegionId::OUTSIDE));
    assert_eq!(at(0.0, 0.0, 10.0), PointClass::On(Entity::Face(faces.top)));
    assert_eq!(
        at(0.0, 0.0, 0.0),
        PointClass::On(Entity::Face(faces.bottom))
    );
    assert_eq!(at(0.0, 0.0, 5.0), PointClass::In(s));
    assert_eq!(at(0.0, 0.0, 10.0 + 1e-4), PointClass::In(RegionId::OUTSIDE));
    // the seam meets the top circle at a vertex; the circle itself is an edge
    assert!(matches!(
        at(5.0, 0.0, 10.0),
        PointClass::On(Entity::Vertex(_))
    ));
    assert!(matches!(
        at(-5.0, 0.0, 10.0),
        PointClass::On(Entity::Edge(_))
    ));
}

#[test]
fn a_cylinders_inside_reads_inside_at_any_seam() {
    // The pin's `points_just_inside_a_cylinder_wall_are_inside_at_any_seam`: R10, 20 high, the
    // seam turned to each of 8 angles, 720 points 0.03 inside the wall at mid height.
    for seam in [0.0_f64, 10.0, 20.0, 35.13, 45.0, 60.0, 90.0, 130.0] {
        let a = seam.to_radians();
        let frame = Frame::new(
            Point3::ORIGIN,
            Vec3::Z,
            Vec3::new(fmath::cos(a), fmath::sin(a), 0.0),
        )
        .unwrap();
        let (body, _) = wall(&frame, 10.0, 20.0);
        let s = solid(&body);
        let mut off = Vec::new();
        for i in 0..720 {
            let t = (f64::from(i) * 0.5).to_radians();
            let p = Point3::new(9.97 * fmath::cos(t), 9.97 * fmath::sin(t), 10.0);
            if class(&body, p) != PointClass::In(s) {
                off.push(f64::from(i) * 0.5);
            }
        }
        assert!(off.is_empty(), "seam {seam} deg: not inside at {off:?}");
    }
}
