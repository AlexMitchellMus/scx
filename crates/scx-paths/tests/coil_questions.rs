// Written for solidcorex. Apache-2.0.
//! Row PF11509: what is asked of every edge of a finished body is not read along a coil's walls.
//! A round groove of one turn at pitch 120 in a rod: which way the creases of the cut turn and
//! how smooth its edges are cost ten times what the cut did, the coil's sweep being read by
//! interval jets on each piece between its screw's stations.
#![allow(clippy::unwrap_used)]

use scx_bodyq::{BodyqError, JoinTolerances, crease_turns, join};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::{Helix, sweep_helix};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

#[test]
fn the_edges_of_a_coil_cut_cost_nothing_to_ask_about() {
    let (doc, mut own) = (Document::default(), PlainCx::new());
    let cx = &mut own.cx(&doc);
    let mm = Length::from_mm;
    let rod = scx_make::cylinder(&Frame::WORLD, mm(10.0), mm(40.0), cx).unwrap();
    let ring = vec![Segment::circle(
        Point2::new(10.0, 0.0),
        0.25,
        Sense::Forward,
    )];
    let section = Region::new(ring, Vec::new(), doc.resolution()).unwrap();
    let plane = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let helix = Helix {
        pitch: 120.0,
        turns: 1.0,
        law: &[],
    };
    let coil = sweep_helix(&section, &plane, Point3::ORIGIN, Vec3::Z, &helix, cx).unwrap();
    let cut = boolean(&rod.body, &coil.body, BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let within = JoinTolerances {
        gap: mm(1e-3),
        angle: 0.0087,
        curvature: 1e-3,
    };
    let (mut budget, stop, mut walls) = (Budget::unlimited(), Stop::new(), 0);
    for e in cut.edges() {
        let sweep = |f| matches!(cut.face(f).unwrap().surface(), Surface::Procedural(_));
        if !e.fins().any(|fin| sweep(fin.face)) {
            continue;
        }
        walls += 1;
        let turns = crease_turns(&cut, e.id(), within.angle, &mut budget, &stop);
        assert!(
            matches!(turns, Err(BodyqError::Unsupported(_))),
            "{turns:?}"
        );
        let smooth = join(&cut, e.id(), &within, &mut budget, &stop);
        assert!(
            matches!(smooth, Err(BodyqError::Unsupported(_))),
            "{smooth:?}"
        );
    }
    assert!(walls >= 2, "{walls}");
    assert_eq!(budget.used(), 0);
}
