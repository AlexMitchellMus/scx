// Written for solidcorex. Apache-2.0.
//! `revolved` and `extruded`, the public home of swept-quadric recognition: the quadrics a
//! line or a circle sweeps, the typed refusals. The STEP reader's swept-surface tests and the
//! SolidCraft record build's placed-revolution tests cover every kind and normal.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Surface, SweptCurve, SweptError, extruded, revolved};

fn swept(curve: Curve) -> SweptCurve {
    SweptCurve {
        curve,
        mid: None,
        ends: None,
    }
}

fn line(a: Point3, b: Point3) -> SweptCurve {
    swept(Curve::Line(Line::through(a, b).unwrap()))
}

fn turn(g: &SweptCurve, axis: Vec3) -> Result<Surface, SweptError> {
    revolved(
        g,
        Point3::ORIGIN,
        axis,
        Length::from_mm(1e-9),
        None,
        &[],
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map(|(s, d)| {
        assert!(d.is_some_and(|d| d.mm() == 0.0), "{d:?}");
        s
    })
}

#[test]
fn a_line_or_circle_turns_into_its_quadric() {
    let up = line(Point3::new(2.0, 0.0, 0.0), Point3::new(2.0, 0.0, 3.0));
    assert!(matches!(turn(&up, Vec3::Z), Ok(Surface::Cylinder(_))));
    let flat = line(Point3::new(1.0, 0.0, 1.0), Point3::new(3.0, 0.0, 1.0));
    assert!(matches!(turn(&flat, Vec3::Z), Ok(Surface::Plane(_))));
    let slant = line(Point3::new(1.0, 0.0, 0.0), Point3::new(2.0, 0.0, 2.0));
    assert!(matches!(turn(&slant, Vec3::Z), Ok(Surface::Cone(_))));
    let xz = |c: Point3| Frame::new(c, -Vec3::Y, Vec3::X).unwrap();
    let circle = |c: Point3, r: f64| {
        swept(Curve::Circle(
            Circle::new(xz(c), Length::from_mm(r), Sense::Forward).unwrap(),
        ))
    };
    let ball = circle(Point3::new(0.0, 0.0, 1.0), 1.5);
    assert!(matches!(turn(&ball, Vec3::Z), Ok(Surface::Sphere(_))));
    let ring = circle(Point3::new(4.0, 0.0, 0.0), 1.0);
    assert!(matches!(turn(&ring, Vec3::Z), Ok(Surface::Torus(_))));
    let tube = extruded(
        &ring,
        Vec3::new(0.0, 5.0, 0.0),
        Length::from_mm(1e-9),
        None,
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    assert!(matches!(tube, Ok((Surface::Cylinder(_), _))));
}

/// No quadric and no box is `Unbounded` (the caller keeps its own form); an axis or vector of
/// no direction is `Placement`.
#[test]
fn a_sweep_that_is_no_quadric_without_a_box_is_unbounded() {
    let skew = line(Point3::new(2.0, -1.0, 0.0), Point3::new(2.0, 1.0, 3.0));
    assert_eq!(turn(&skew, Vec3::Z), Err(SweptError::Unbounded));
    let up = line(Point3::new(2.0, 0.0, 0.0), Point3::new(2.0, 0.0, 3.0));
    assert_eq!(turn(&up, Vec3::ZERO), Err(SweptError::Placement));
    let e = extruded(
        &up,
        Vec3::new(f64::NAN, 0.0, 1.0),
        Length::from_mm(1e-9),
        None,
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    assert_eq!(e, Err(SweptError::Placement));
    assert_eq!(SweptError::Unbounded.name(), "swept_unbounded");
}
