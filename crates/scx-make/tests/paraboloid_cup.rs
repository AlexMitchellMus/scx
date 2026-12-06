// Written for solidcorex. Apache-2.0.
//! brep-bench tangent/ball-in-a-paraboloid-cup (rows `BB3`, PF1551): the paraboloid `z = r^2 / 10`
//! up to `z = 5`, turned from its exact cubic section, united with the ball of radius 5 on
//! `(0, 0, 5)`, whose curvature at its south pole is the paraboloid's at its tip.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

fn cup() -> Brep {
    let doc = Document::default();
    let (k, top) = (10.0, 5.0);
    let a = f64::sqrt(k * top);
    let p = Point2::new;
    let region = Region::new(
        vec![
            Segment::cubic(
                p(0.0, 0.0),
                p(a / 3.0, 0.0),
                p(2.0 * a / 3.0, top / 3.0),
                p(a, top),
            ),
            Segment::line(p(a, top), p(0.0, top)),
            Segment::line(p(0.0, top), p(0.0, 0.0)),
        ],
        Vec::new(),
        doc.resolution(),
    )
    .unwrap();
    let xz = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    scx_make::revolve(
        &region,
        &xz,
        scx_make::Turn::Full,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

fn ball() -> Brep {
    let doc = Document::default();
    let at = Frame::new(Point3::new(0.0, 0.0, 5.0), Vec3::Z, Vec3::X).unwrap();
    scx_make::sphere(&at, Length::from_mm(5.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

#[test]
fn a_ball_osculating_a_paraboloid_cup_at_its_tip_is_united() {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(&cup(), &ball(), BooleanOp::Union, &mut cx)
        .unwrap_or_else(|e| panic!("{e:?}"))
        .body;
    // The wall, the top less the ball's equator disk, the ball's upper half.
    assert_eq!(body.faces().len(), 3);
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
    let m = mass(
        &body,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    // cup 125 pi, ball 500 pi / 3, less its lower half inside the cup
    let v = 125.0 * PI + 250.0 * PI / 3.0;
    assert!(
        (m.volume - v).abs() <= 1e-9 * v,
        "volume {} want {v}",
        m.volume
    );
}
