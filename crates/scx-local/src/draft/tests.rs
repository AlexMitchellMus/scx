// Written for solidcorex. Apache-2.0.
//! The enclosed carriers of a drafted face's corner.

use super::*;
use scx_surface::{Cone, Cylinder, Sphere};

fn frame(origin: Point3) -> Frame {
    Frame::new(origin, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap()
}

fn holds(x: Ivl, want: f64) -> bool {
    x.lo <= want && want <= x.hi
}

/// A cone's or cylinder's carrier is its axial form enclosed: the axis by its sense, the
/// radius at the origin, and the half angle's tangent strictly inside the slope's
/// widening; a sphere has none.
#[test]
fn a_rounds_carrier_is_its_axial_form_enclosed() {
    let o = Point3::new(1.0, 2.0, 3.0);
    let cone = Surface::Cone(
        Cone::new(
            frame(o),
            Length::from_mm(2.0),
            core::f64::consts::FRAC_PI_6,
            Sense::Reversed,
        )
        .unwrap(),
    );
    let Some(Carrier::Round(q)) = Carrier::of(&cone) else {
        panic!("cone")
    };
    let tan = fmath::tan(core::f64::consts::FRAC_PI_6);
    assert!(q.t.lo < tan && tan < q.t.hi, "{:?}", q.t);
    assert!(
        holds(q.axis.z, -1.0) && holds(q.axis.x, 0.0),
        "{:?}",
        q.axis
    );
    assert!(holds(q.origin.x, 1.0) && holds(q.origin.z, 3.0) && holds(q.r, 2.0));
    // at height 1 along the reversed axis the radius is 2 + tan 30
    assert!(holds(q.rho(Ivl::from(1.0)), 2.0 + tan));
    let tube =
        Surface::Cylinder(Cylinder::new(frame(o), Length::from_mm(5.0), Sense::Forward).unwrap());
    let Some(Carrier::Round(c)) = Carrier::of(&tube) else {
        panic!("cylinder")
    };
    assert_eq!(c.t, Ivl::from(0.0));
    assert!(holds(c.axis.z, 1.0) && holds(c.r, 5.0));
    let ball =
        Surface::Sphere(Sphere::new(frame(o), Length::from_mm(1.0), Sense::Forward).unwrap());
    assert!(Carrier::of(&ball).is_none());
    let form = Implicit::of(&ball).unwrap().axial().unwrap();
    assert!(Round::of(&form).is_none());
}
