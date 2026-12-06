// Written for solidcorex. Apache-2.0.
//! The loose types take any value and are made from plain numbers (docs/07 §11, PF1589).

use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_profile::{Bezier, Loop2, ProfileError, Region2, Seg2, SketchPlane};

#[test]
fn loose_data_keeps_any_value() {
    let arc = Seg2::Arc {
        centre: Point2::new(f64::NAN, 0.0),
        radius: -1.0,
        start: f64::INFINITY,
        sweep: 7.0,
    };
    let lp = Loop2 { segs: vec![arc] };
    let region = Region2::new(lp.clone(), vec![Loop2::default(), lp.clone()]);
    assert_eq!(region.loops().count(), 3);
    assert!(matches!(
        region.outer.segs.first(),
        Some(Seg2::Arc { radius, sweep, .. }) if *radius == -1.0 && *sweep == 7.0
    ));
    let plane = SketchPlane::new(
        Point3::new(1.0, 2.0, 3.0),
        Vec3::new(2.0, 0.0, 0.0),
        Vec3::new(1.0, 1.0, f64::NAN),
    );
    assert_eq!(plane.x, Vec3::new(2.0, 0.0, 0.0));
    assert!(plane.y.z.is_nan());
    assert_eq!(plane.origin, Point3::new(1.0, 2.0, 3.0));
}

#[test]
fn only_the_bezier_degree_is_checked() {
    let pts: Vec<Point2> = (0..12).map(|i| Point2::new(f64::from(i), 0.0)).collect();
    for n in 1..=9 {
        let b = Bezier::new(pts.get(..=n).unwrap_or(&[])).unwrap_or_else(|e| panic!("{e}"));
        assert_eq!(b.degree(), n);
        assert_eq!(b.controls(), pts.get(..=n).unwrap_or(&[]));
    }
    assert_eq!(
        Bezier::new(pts.get(..1).unwrap_or(&[])),
        Err(ProfileError::BezierDegree { degree: 0 })
    );
    assert_eq!(
        Bezier::new(pts.get(..11).unwrap_or(&[])),
        Err(ProfileError::BezierDegree { degree: 10 })
    );
}

#[test]
fn the_named_planes_are_the_pins() {
    // cad_values::Plane::{XY, XZ, YZ}
    assert_eq!(SketchPlane::XY.x, Vec3::X);
    assert_eq!(SketchPlane::XY.y, Vec3::Y);
    assert_eq!(SketchPlane::XZ.y, Vec3::new(0.0, 0.0, -1.0));
    assert_eq!(SketchPlane::YZ.x, Vec3::Y);
    assert_eq!(SketchPlane::YZ.y, Vec3::Z);
    for p in [SketchPlane::XY, SketchPlane::XZ, SketchPlane::YZ] {
        assert_eq!(p.origin, Point3::ORIGIN);
    }
}

#[test]
fn loop_constructors_follow_the_pin() {
    let c = Point2::new(1.0, -2.0);
    let circle = Loop2::circle(c, 3.0);
    assert_eq!(circle, Loop2::circle_from(c, 3.0, 0.0));
    assert_eq!(
        Loop2::circle_from(c, 3.0, 0.5).segs,
        vec![Seg2::Arc {
            centre: c,
            radius: 3.0,
            start: 0.5,
            sweep: core::f64::consts::TAU
        }]
    );
    let pts = [
        Point2::new(0.0, 0.0),
        Point2::new(2.0, 0.0),
        Point2::new(2.0, 1.0),
    ];
    let tri = Loop2::polygon(&pts);
    assert_eq!(
        tri.segs,
        vec![
            Seg2::Line {
                a: pts[0],
                b: pts[1]
            },
            Seg2::Line {
                a: pts[1],
                b: pts[2]
            },
            Seg2::Line {
                a: pts[2],
                b: pts[0]
            },
        ]
    );
    assert!(Loop2::polygon(&[]).segs.is_empty());
    assert_eq!(
        Loop2::polygon(&pts[..1]).segs,
        vec![Seg2::Line {
            a: pts[0],
            b: pts[0]
        }]
    );
    // Loose: a radius of any sign is kept as given.
    assert_eq!(
        Loop2::circle(c, -1.0).segs,
        vec![Seg2::Arc {
            centre: c,
            radius: -1.0,
            start: 0.0,
            sweep: core::f64::consts::TAU
        }]
    );
}
