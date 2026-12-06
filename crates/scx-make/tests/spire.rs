// Written for solidcorex. Apache-2.0.
//! brep-bench loft/square-spire-on-four-guides (row BB3): a square spire whose four ridges
//! are one cubic Bezier and its mirrors, coming to a point. Each wall is `x = g(z)` (or
//! `y = g(z)`, negated) between its two ridges, so the spire is the common of the profile
//! `|x| <= g(z)` extruded along y and the same profile extruded along x: two cubic
//! extrusions crossing along the four ridges and meeting at the apex. Closed forms: the
//! volume `int 4 g^2 dz = 329832/35` and the area `11988/5` (the ridge seen along y is a
//! Pythagorean-hodograph cubic).
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::Span;
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

/// The profile `|x| <= g(z)` drawn in `plane` (its x across, its y up), extruded 40 along
/// the plane's normal.
fn wall_pair(plane: &Frame) -> Brep {
    let c = [[9.0, 0.0], [15.0, 8.0], [12.0, 19.0], [0.0, 24.0]];
    let side = |s: f64| c.map(|p| Point2::new(s * p[0], p[1]));
    let (r, l) = (side(1.0), side(-1.0));
    let doc = Document::default();
    let region = Region::new(
        vec![
            Segment::line(l[0], r[0]),
            Segment::cubic(r[0], r[1], r[2], r[3]),
            Segment::cubic(l[3], l[2], l[1], l[0]),
        ],
        Vec::new(),
        doc.resolution(),
    )
    .unwrap();
    scx_make::extrude(
        &region,
        plane,
        Span::new(Length::from_mm(0.0), Length::from_mm(40.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

#[test]
fn a_square_spire_is_the_common_of_two_cubic_extrusions() {
    let along_y = wall_pair(&Frame::new(Point3::new(0.0, 20.0, 0.0), -Vec3::Y, Vec3::X).unwrap());
    let along_x = wall_pair(&Frame::new(Point3::new(-20.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap());
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let spire = boolean(&along_y, &along_x, BooleanOp::Intersect, &mut cx)
        .unwrap_or_else(|e| panic!("common: {e:?}"))
        .body;
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
    let m = mass(
        &spire,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let (v, a) = (329_832.0 / 35.0, 11_988.0 / 5.0);
    assert!(
        (m.volume - v).abs() <= 1e-9 * v,
        "volume {} against {v}",
        m.volume
    );
    assert!(
        (m.area - a).abs() <= 1e-7 * a,
        "area {} against {a}",
        m.area
    );
    assert_eq!(spire.faces().count(), 5, "the floor and four walls");
}
