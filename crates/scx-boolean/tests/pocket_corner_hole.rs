// Written for solidcorex. Apache-2.0.
//! A hexagonal pocket through a block, and a hole along the block that ends exactly at the
//! pocket's corner, joined with the hexagon again (PF2237; the pin's
//! `pocket_with_hole_at_its_corner::filling_a_pocket_whose_corner_a_hole_reaches_joins`).
//! The hole's end disc lies in the plane through the pocket's corner, and the corner runs
//! along the disc's diameter: one edge of the disc's two halves and the pocket's two walls.
//! The join takes the walls away and leaves that diameter as the edge between the halves.
//! The result is the block less the hole: 100.29 x 32 x 10 less pi 1.25^2 (50.145 - R).

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{Region, Segment, Span, cylinder, extrude};

/// The hexagon's circumradius, and its corners' height off the x axis (R sqrt(3) / 2).
const R: f64 = 6.3685;
const H: f64 = 5.515_282_784_001_197;

fn prism(corners: &[[f64; 2]], doc: Document) -> Brep {
    let segs = corners
        .iter()
        .zip(corners.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1])))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
    extrude(&region, &Frame::WORLD, span, &doc).unwrap().body
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
fn filling_a_pocket_whose_corner_a_hole_reaches_joins() {
    let doc = Document::default();
    let mut px = PlainCx::new();
    let cx = &mut px.cx(&doc);
    let block = prism(
        &[
            [-50.145, -16.0],
            [50.145, -16.0],
            [50.145, 16.0],
            [-50.145, 16.0],
        ],
        doc,
    );
    let hexagon = prism(
        &[
            [R, 0.0],
            [R / 2.0, H],
            [-R / 2.0, H],
            [-R, 0.0],
            [-R / 2.0, -H],
            [R / 2.0, -H],
        ],
        doc,
    );
    let hole = cylinder(
        &Frame::new(
            Point3::new(50.145, 0.0, 5.0),
            Vec3::new(-1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap(),
        Length::from_mm(1.25),
        Length::from_mm(50.145 - R),
        &doc,
    )
    .unwrap()
    .body;
    let pocketed = boolean(&block, &hexagon, BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let target = boolean(&pocketed, &hole, BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    for (a, b, what) in [
        (&target, &hexagon, "target first"),
        (&hexagon, &target, "hexagon first"),
    ] {
        let body = boolean(a, b, BooleanOp::Union, cx)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .body;
        scx_check::contract(&body, cx, Contacts::Refused)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let found = scx_check::check(&body, cx, scx_check::Scope::Full).unwrap();
        assert!(found.list.is_empty(), "{what}: {:?}", found.list);
        assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 1, "{what}");
        let want = 100.29 * 32.0 * 10.0 - PI * 1.25 * 1.25 * (50.145 - R);
        let got = volume(&body);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "{what}: volume {got} vs {want}"
        );
    }
}
