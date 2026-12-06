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
