// Written for solidcorex. Apache-2.0.
//! A cone turned and turned back (issue #953): its frame's axes are unit and square within
//! roundings only. A closed form that takes the axes as an exact rotation errs by the
//! distance of the field's zero times those roundings times the base's area. The enclosure
//! then misses the volume where a tiny cube far off moves the field's zero away.

#![allow(missing_docs, clippy::pedantic, clippy::unwrap_used)]

use core::f64::consts::PI;

use scx_brep::{Brep, Document};
use scx_mass::{Settle, enclose_volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

const RADIUS: f64 = 1024.0;
const HEIGHT: f64 = 0.5;

/// The cone, turned by 72 degrees and back `turns` times.
fn cone(turns: usize, doc: &Document) -> Brep {
    let mm = Length::from_mm;
    let made = made::cone(&Frame::WORLD, [mm(RADIUS), mm(0.0)], mm(HEIGHT), doc).unwrap();
    let mut d = made.body.into_draft();
    let angle = 72.0_f64.to_radians();
    for _ in 0..turns {
        for angle in [angle, -angle] {
            let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), angle).unwrap();
            d.transform(&turn, doc).unwrap();
        }
    }
    d.finish(doc).map_err(|u| u.cause).unwrap().0
}

/// `cone` with a cube of `2^-13` far from it, whose volume, `2^-39`, is nothing here.
fn with_a_far_cube(cone: Brep, doc: &Document) -> Brep {
    let at = Point3::new(-204_800.0, -204_800.0, -512_000.0);
    let frame = Frame::from_axes(at, Vec3::X, Vec3::Z).unwrap();
    let side = Length::from_mm(1.0 / 8192.0);
    let cube = made::block(&frame, [side; 3], doc).unwrap();
    let mut d = cone.into_draft();
    d.append(&cube.body).unwrap();
    d.finish(doc).map_err(|u| u.cause).unwrap().0
}

/// The enclosure holds the volume, `pi r^2 h / 3` within 1e-7 after the turns, beside the far
/// cube and alone, and is as narrow as asked.
#[test]
fn a_cone_turned_and_turned_back_keeps_its_volume_beside_a_far_cube() {
    let doc = Document::default();
    let truth = PI * RADIUS * RADIUS * HEIGHT / 3.0;
    for turns in [0, 1, 4] {
        let alone = cone(turns, &doc);
        let beside = with_a_far_cube(cone(turns, &doc), &doc);
        for (body, width) in [(&alone, 1e-6), (&beside, 1e-5)] {
            let v = enclose_volume(body, width, &mut Budget::unlimited(), &Stop::new()).unwrap();
            assert_eq!(v.settle, Settle::Reached, "{turns} turns, width {width:e}");
            assert!(
                v.lo <= truth + 1e-7 && v.hi >= truth - 1e-7,
                "{turns} turns: [{}, {}] against {truth}",
                v.lo,
                v.hi
            );
        }
    }
}
