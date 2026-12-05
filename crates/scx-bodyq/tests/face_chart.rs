// Written for solidcorex. Apache-2.0.
//! A face's chart read for an application (research 88 ops slice 15; the pin's ops
//! `face_surface` forwarders `opposed`, `chart_parameters` and `rectangular_trim`): a block's
//! opposite supports oppose and a face never opposes itself; a block face's trim runs along
//! its whole parameter box and a smaller box is not run along; a cap's circle trim is no
//! rectangle; a point on a cylinder's wall has its parameters on the turn (of arc length) nearest the hint,
//! and a point off it none.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::f64::consts::TAU;

/// The wall's period in u: its arc length round (the pin's uv).
const TURN: f64 = TAU * 5.0;

use crate::along_common::doc;
use scx_bodyq::{chart_parameters, face_surface, rectangular_trim, supports_opposed};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::Surface;
use scx_testkit::bodies::made::{block, cylinder};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

#[test]
fn opposite_supports_oppose_and_a_face_never_opposes_itself() {
    let m = block(&Frame::WORLD, [mm(2.0), mm(3.0), mm(4.0)], &doc()).unwrap();
    let (b, f) = (&m.body, &m.faces);
    let z = |id| {
        let Surface::Plane(p) = face_surface(b, id).unwrap().surface() else {
            panic!()
        };
        scx_num::vector3d::Vec3::from(p.frame().z())
    };
    for id in [f.bottom, f.top, f.sides[0]] {
        assert_eq!(supports_opposed(b, id, id).unwrap(), Some(false));
    }
    let truth = z(f.top).dot(z(f.bottom)) < 0.0;
    assert_eq!(supports_opposed(b, f.top, f.bottom).unwrap(), Some(truth));
    assert_eq!(supports_opposed(b, f.bottom, f.top).unwrap(), Some(truth));
}

#[test]
fn a_block_face_trim_runs_along_its_box_and_a_circle_does_not() {
    let m = block(&Frame::WORLD, [mm(2.0), mm(3.0), mm(4.0)], &doc()).unwrap();
    for id in [m.faces.top, m.faces.bottom, m.faces.sides[1]] {
        let d = face_surface(&m.body, id).unwrap().domain();
        assert!(rectangular_trim(&m.body, id, d), "{id:?}");
        let (lo, hi) = (d.min(), d.max());
        let inner = Extent2d::from_corners(lo, Point2::new(hi.x - 0.5, hi.y)).unwrap();
        assert!(!rectangular_trim(&m.body, id, inner));
    }
    let c = cylinder(&Frame::WORLD, mm(5.0), mm(12.0), &doc()).unwrap();
    let d = face_surface(&c.body, c.faces.top).unwrap().domain();
    assert!(!rectangular_trim(&c.body, c.faces.top, d));
}

#[test]
fn a_wall_point_has_its_parameters_on_the_turn_nearest_the_hint() {
    let c = cylinder(&Frame::WORLD, mm(5.0), mm(12.0), &doc()).unwrap();
    let (b, wall) = (&c.body, c.faces.wall);
    let s = face_surface(b, wall).unwrap();
    let uv = Point2::new(0.3, 5.0);
    let p = s.point(uv).unwrap();
    let mut budget = Budget::unlimited();
    let stop = Stop::new();
    let at = chart_parameters(b, wall, p, None, 1e-9, &mut budget, &stop)
        .unwrap()
        .unwrap();
    assert!(s.point(at).unwrap().distance(p) < 1e-9);
    for k in [-1.0, 1.0, 2.0] {
        let near = Point2::new(uv.x + k * TURN + 0.1, uv.y);
        let at = chart_parameters(b, wall, p, Some(near), 1e-9, &mut budget, &stop)
            .unwrap()
            .unwrap();
        assert!((at.x - (uv.x + k * TURN)).abs() < 1e-9, "{at:?}");
        assert!((at.y - uv.y).abs() < 1e-9);
    }
    let off = Point3::new(6.0 * fmath::cos(0.3), 6.0 * fmath::sin(0.3), 5.0);
    assert_eq!(
        chart_parameters(b, wall, off, None, 1e-6, &mut budget, &stop).unwrap(),
        None
    );
}
