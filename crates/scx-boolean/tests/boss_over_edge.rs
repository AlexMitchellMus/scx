// Written for solidcorex. Apache-2.0.
//! A boss over a block's edge by the contact tolerance (PF612, the pin's #22787): the boss
//! r 2.4, 4.8 high, its seam 0.6131 rad off +X, stands on the top of a 60 x 40 x 25 block
//! with its axis at x = 27.6 + `over`, so its foot circle passes the +X side's plane by
//! `over`. The one contact rule (`scx_num::tol::within_contact_tol`) reads an overhang of
//! exactly the tolerance (1e-5) as a touch: the foot touches the side at one vertex and no
//! face lies under the overhang. Past the tolerance the union is the exact sliver: the
//! boss's underside past the side is a face of its own.
#![allow(clippy::unwrap_used)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made::{block, cylinder};

fn turned(o: [f64; 3], turn: f64) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0),
    )
    .unwrap()
}

fn union_over(over: f64) -> Brep {
    let doc = Document::default();
    let b = block(
        &turned([-30.0, -20.0, 0.0], 0.0),
        [60.0, 40.0, 25.0].map(Length::from_mm),
        &doc,
    )
    .unwrap()
    .body;
    let c = cylinder(
        &turned([27.6 + over, 0.0, 25.0], 0.6131),
        Length::from_mm(2.4),
        Length::from_mm(4.8),
        &doc,
    )
    .unwrap()
    .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&b, &c, BooleanOp::Union, &mut cx).unwrap().body
}

/// The faces on a plane facing down at the block's top (z = 25): the boss's underside past
/// the side.
fn undersides(body: &Brep) -> usize {
    body.faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => {
                let n = p.frame().z().as_vec();
                n.z < -0.5 && (p.frame().origin().z - 25.0).abs() < 1e-9
            }
            _ => false,
        })
        .count()
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
#[ignore = "Open (PF1179): at exactly the tolerance the foot's hit reads one ulp past it, and the \
            boolean's coincidence sites read it sharply"]
fn a_boss_over_the_edge_by_the_contact_tolerance_touches_it() {
    let body = union_over(1e-5);
    assert_eq!(undersides(&body), 0);
    assert_eq!(body.faces().count(), 8);
    let want = 60.0 * 40.0 * 25.0 + PI * 2.4 * 2.4 * 4.8;
    assert!((volume(&body) - want).abs() <= 1e-6, "{}", volume(&body));
}

#[test]
fn a_boss_over_the_edge_past_the_contact_tolerance_keeps_its_sliver() {
    let body = union_over(1.001e-5);
    assert_eq!(undersides(&body), 1);
    assert_eq!(body.faces().count(), 9);
}

#[test]
fn every_overhang_within_the_contact_tolerance_touches() {
    for over in [1e-6, 5e-6, 9.9e-6, 9.999_999e-6] {
        let body = union_over(over);
        assert_eq!(undersides(&body), 0, "over {over:e}");
        assert_eq!(body.faces().count(), 8, "over {over:e}");
    }
}
