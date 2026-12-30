// Written for solidcorex. Apache-2.0.
//! #2385. The outer lip of an eccentric torus groove touches the bore at d = 5 mm.
//! Check the cut on both sides of that contact and at the contact itself.
#![allow(clippy::unwrap_used, clippy::float_arithmetic)]

use scx_boolean::{BooleanOp::Subtract, boolean};
use scx_brep::{
    Document,
    op::{PlainCx, Scratch},
};
use scx_check::{Scope, check};
use scx_make::{cylinder, torus};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::{
    budget::{Budget, Stop},
    frame::Frame,
    units::Length,
    vector3d::{Point3, Vec3},
};

/// Independent horizontal sections. Let D(R,r) be the overlap area of two disks at distance d
/// and A(r) = D(18,r) - D(9,r). At depth 2 sin(t) the tool takes A(12+s) - A(12-s), s = 2 cos(t).
/// Subtract the integral of s times that area over [0, pi/2] from 8 pi (18² - 9²). The values
/// below use tanh-sinh quadrature split at changes of disk containment, at 36 and 60 digits.
#[test]
fn groove_volume_at_and_beside_bore_contact() {
    let doc = Document::default();
    let mm = Length::from_mm;
    let frame = |d, z| Frame::new(Point3::new(d, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    let stock = |r, z, h| {
        cylinder(&frame(0.0, z), mm(r), mm(h), &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    };
    let ring = boolean(
        &stock(18.0, 0.0, 8.0),
        &stock(9.0, -1.0, 10.0),
        Subtract,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    for (d, expected) in [
        (4.999, 5754.604825901802),
        (5.000, 5754.652945954030),
        (5.001, 5754.701020733501),
    ] {
        let tool = torus(
            &frame(d, 8.0),
            mm(12.0),
            mm(2.0),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let cut = boolean(&ring, &tool, Subtract, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let report = check(&cut, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        assert!(
            report.is_clean(),
            "d={d}: {:?} {:?}",
            report.list,
            report.undecided
        );
        for rel in [1e-10, 1e-9] {
            let spec = MassSpec::new(RelAccuracy::new(rel).unwrap());
            let m = mass(
                &cut,
                &spec,
                &mut Scratch::new(),
                &mut Budget::new(5_000_000),
                &Stop::new(),
            )
            .unwrap();
            let delta = (m.volume - expected).abs();
            let error = m.error.volume;
            assert!(
                delta <= error && error <= rel * m.volume,
                "d={d}, rel={rel:e}: {delta:e} mm³, stated {error:e}"
            );
        }
    }
}
