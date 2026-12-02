// Written for solidcorex. Apache-2.0.
//! A curve projected onto a body (row `IN4`, the pin's `project_curve_onto_brep` and its
//! `create_curves_by_trimming`): runs judged against the closed form of where the image
//! enters and leaves each face. The pin's own tests (`null_and_zero_inputs`,
//! `each_missing_argument_names_its_cause`) check arguments the types here cannot leave out;
//! its third (`an_owned_conic_without_nurb_projects_the_nurb_of_its_owner`) is about a NURBS
//! copy scx does not keep.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::f64::consts::PI;

use scx_bodyq::{BodyqError, BodyqUnsupported, OnFace, project_curve_onto_body};
use scx_brep::{Brep, Document, FaceId};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_testkit::bodies::made::{Hole, cylinder, plate};

/// The runs' ends are within this of the closed form: the bisection stops within
/// coincidence, and a point within it of an edge is `Near`, on the face.
const TOL: f64 = 1e-5;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn project(
    body: &Brep,
    faces: Option<&[FaceId]>,
    c: &Curve,
    e: (f64, f64),
    along: UnitVec3,
) -> Result<Vec<OnFace>, BodyqError> {
    project_curve_onto_body(
        body,
        faces,
        c,
        Extent1d::new(e.0, e.1).unwrap(),
        along,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

fn on(runs: &[OnFace], face: FaceId) -> Vec<&OnFace> {
    runs.iter().filter(|r| r.face == face).collect()
}

fn ends(r: &OnFace) -> (Point3, Point3) {
    (r.curve.point(r.extent.min()), r.curve.point(r.extent.max()))
}

fn near(a: Point3, b: Point3) -> bool {
    a.distance(b) <= TOL
}

/// A line over a plate with a hole lands on each cap in two runs, the hole between them, and
/// on no wall: the direction runs along every wall.
#[test]
fn a_line_over_a_holed_plate_lands_in_two_runs_on_each_cap() {
    let holes = [Hole {
        centre: [5.0, 5.0],
        radius: 2.0,
    }];
    let m = plate(
        &Frame::WORLD,
        [10.0, 10.0],
        mm(2.0),
        &holes,
        &Document::default(),
    )
    .unwrap();
    let line = Curve::Line(Line::new(Point3::new(-5.0, 5.0, 20.0), Vec3::X).unwrap());
    let runs = project(&m.body, None, &line, (0.0, 20.0), -UnitVec3::Z).unwrap();
    assert_eq!(runs.len(), 4, "{runs:?}");
    for (face, z) in [(m.faces.start, 0.0), (m.faces.end, 2.0)] {
        let here = on(&runs, face);
        assert_eq!(here.len(), 2);
        for (r, (x0, x1)) in here.iter().zip([(0.0, 3.0), (7.0, 10.0)]) {
            let (a, b) = ends(r);
            assert!(near(a, Point3::new(x0, 5.0, z)), "{a:?}");
            assert!(near(b, Point3::new(x1, 5.0, z)), "{b:?}");
            let from = r.from.unwrap();
            assert!((from.min() - (x0 + 5.0)).abs() <= TOL);
            assert!((from.max() - (x1 + 5.0)).abs() <= TOL);
            assert_eq!(
                r.basis,
                Basis::Sampled {
                    owed: Owed::ProjectTrim
                }
            );
        }
    }
}

/// A circle wider than the plate lands in four arcs on each cap, each between the angles at
/// which it crosses the plate's sides: `|6 cos t| <= 5` and `|6 sin t| <= 5`.
#[test]
fn a_circle_wider_than_the_plate_lands_in_four_arcs() {
    let m = plate(
        &Frame::WORLD,
        [10.0, 10.0],
        mm(2.0),
        &[],
        &Document::default(),
    )
    .unwrap();
    let frame = Frame::new(Point3::new(5.0, 5.0, 7.0), Vec3::Z, Vec3::X).unwrap();
    let circle = Curve::Circle(Circle::new(frame, mm(6.0), Sense::Forward).unwrap());
    let runs = project(
        &m.body,
        Some(&[m.faces.end]),
        &circle,
        (0.0, 2.0 * PI),
        -UnitVec3::Z,
    )
    .unwrap();
    assert_eq!(runs.len(), 4, "{runs:?}");
    let (lo, hi) = (
        scx_num::fmath::acos(5.0 / 6.0),
        scx_num::fmath::asin(5.0 / 6.0),
    );
    for (k, r) in runs.iter().enumerate() {
        assert_eq!(r.face, m.faces.end);
        let q = PI / 2.0 * k as f64;
        let from = r.from.unwrap();
        // The bisection is in the image's parameter; on a radius-6 circle `TOL` of length is
        // `TOL / 6` of angle.
        assert!((from.min() - (q + lo)).abs() <= TOL, "{k}: {from:?}");
        assert!((from.max() - (q + hi)).abs() <= TOL, "{k}: {from:?}");
        let (a, b) = ends(r);
        assert!((a.z - 2.0).abs() <= TOL && (b.z - 2.0).abs() <= TOL);
    }
}

/// A circle inside the cap lands whole; `faces` keeps the other cap out.
#[test]
fn a_circle_inside_the_cap_lands_whole_on_the_faces_asked_for() {
    let m = plate(
        &Frame::WORLD,
        [10.0, 10.0],
        mm(2.0),
        &[],
        &Document::default(),
    )
    .unwrap();
    let frame = Frame::new(Point3::new(5.0, 5.0, 7.0), Vec3::Z, Vec3::X).unwrap();
    let circle = Curve::Circle(Circle::new(frame, mm(4.0), Sense::Forward).unwrap());
    let both = project(&m.body, None, &circle, (0.0, 2.0 * PI), -UnitVec3::Z).unwrap();
    assert_eq!(both.len(), 2);
    let one = project(
        &m.body,
        Some(&[m.faces.start, m.faces.start]),
        &circle,
        (0.0, 2.0 * PI),
        -UnitVec3::Z,
    )
    .unwrap();
    assert_eq!(one.len(), 1);
    assert_eq!(one[0].face, m.faces.start);
    let from = one[0].from.unwrap();
    assert!(from.min().abs() <= TOL && (from.max() - 2.0 * PI).abs() <= TOL);
}

/// A line beside the plate misses it: nothing lands (the pin's `NoProjectedCurves`).
#[test]
fn a_line_beside_the_plate_lands_nowhere() {
    let m = plate(
        &Frame::WORLD,
        [10.0, 10.0],
        mm(2.0),
        &[],
        &Document::default(),
    )
    .unwrap();
    let line = Curve::Line(Line::new(Point3::new(-5.0, 15.0, 20.0), Vec3::X).unwrap());
    let runs = project(&m.body, None, &line, (0.0, 20.0), -UnitVec3::Z).unwrap();
    assert!(runs.is_empty(), "{runs:?}");
}

/// A line along a cylinder's axis, projected across it, lands on the wall in two rulings cut
/// to the wall's height, at `x = ±sqrt(r² - y²)`.
#[test]
fn a_line_along_a_cylinder_lands_in_two_rulings_cut_to_its_height() {
    let m = cylinder(&Frame::WORLD, mm(3.0), mm(4.0), &Document::default()).unwrap();
    let line = Curve::Line(Line::new(Point3::new(10.0, 1.0, -3.0), Vec3::Z).unwrap());
    let runs = project(&m.body, None, &line, (0.0, 10.0), -UnitVec3::X).unwrap();
    let wall = on(&runs, m.faces.wall);
    assert_eq!(runs.len(), 2, "{runs:?}");
    assert_eq!(wall.len(), 2);
    let x = 8.0f64.sqrt();
    let mut xs: Vec<f64> = wall
        .iter()
        .map(|r| {
            let (a, b) = ends(r);
            let (a, b) = if a.z < b.z { (a, b) } else { (b, a) };
            assert!(
                (a.z).abs() <= TOL && (b.z - 4.0).abs() <= TOL,
                "{a:?} {b:?}"
            );
            assert!((a.y - 1.0).abs() <= TOL && (a.x - b.x).abs() <= TOL);
            a.x
        })
        .collect();
    xs.sort_by(f64::total_cmp);
    assert!(
        (xs[0] + x).abs() <= TOL && (xs[1] - x).abs() <= TOL,
        "{xs:?}"
    );
}

/// A circle onto a cylinder's wall has no closed form: the face is named and the fitter
/// owed.
#[test]
fn a_circle_onto_a_wall_needs_the_fitter() {
    let m = cylinder(&Frame::WORLD, mm(3.0), mm(4.0), &Document::default()).unwrap();
    let frame = Frame::new(Point3::new(10.0, 0.0, 2.0), Vec3::X, Vec3::Y).unwrap();
    let circle = Curve::Circle(Circle::new(frame, mm(1.0), Sense::Forward).unwrap());
    let e = project(&m.body, None, &circle, (0.0, 2.0 * PI), -UnitVec3::X).unwrap_err();
    assert!(matches!(
        e,
        BodyqError::Unsupported(BodyqUnsupported::NeedsFitter { face, .. }) if face == m.faces.wall
    ));
}
