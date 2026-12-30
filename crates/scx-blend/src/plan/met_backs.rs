// Written for solidcorex. Apache-2.0.
//! Which two pieces of a round are one roll-on off a face and back ([`super::Planned::backs`]), read
//! on a disc of radius 50 and height 40, its rims rounded 6, with a pipe of radius 12 through (35, 0,
//! 20) along y and the disc's seam 45 degrees round it.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::{BlendAsk, Size};

fn rounds(edges: Vec<EdgeId>, r: f64) -> [BlendAsk; 1] {
    [BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    }]
}

fn cylinder(at: Point3, z: Vec3, x: Vec3, r: f64, h: f64) -> Brep {
    let (mut cx, doc) = (PlainCx::new(), Document::default());
    let f = Frame::new(at, z, x).unwrap();
    scx_make::cylinder(&f, Length::from_mm(r), Length::from_mm(h), &mut cx.cx(&doc))
        .unwrap()
        .body
}

/// The body and the edges between the two cylinders' sides.
fn piped() -> (Brep, Vec<EdgeId>) {
    let (mut cx, doc) = (PlainCx::new(), Document::default());
    let disc = cylinder(
        Point3::ORIGIN,
        Vec3::Z,
        Vec3::new(1.0, 1.0, 0.0),
        50.0,
        40.0,
    );
    let rims: Vec<EdgeId> = (disc.edges())
        .filter(|e| {
            let mut on = e.fins().map(|f| f.face);
            on.next() != on.next()
        })
        .map(scx_brep::Edge::id)
        .collect();
    let disc = crate::blend(&disc, &rounds(rims, 6.0), &mut cx.cx(&doc))
        .unwrap()
        .done
        .body;
    let from = Point3::new(35.0, 0.0, 20.0);
    let pipe = cylinder(from, Vec3::Y, Vec3::X, 12.0, 90.0);
    let body = boolean(&disc, &pipe, BooleanOp::Union, &mut cx.cx(&doc))
        .unwrap()
        .body;
    let foot = (body.edges())
        .filter(|e| {
            let on: Vec<_> = e.fins().map(|f| f.face).collect();
            let side = |f| matches!(body.face(f).unwrap().surface(), Surface::Cylinder(_));
            on.first() != on.last() && on.into_iter().all(side)
        })
        .map(scx_brep::Edge::id)
        .collect();
    (body, foot)
}

/// The pieces are found whatever order they are stored in, each asked for once, and a refusal to pay
/// ends it.
#[test]
fn pieces_meet_in_any_order() {
    let (body, foot) = piped();
    let asks = rounds(foot, 2.1);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let tol = body.resolution().approx();
    let mut plan = crate::plan::plan(&body, &asks, tol, &mut budget, &stop).unwrap();
    let [chain] = plan.chains.as_mut_slice() else {
        panic!("one chain");
    };
    let n = chain.seams.len();
    let read = |chain: &super::Planned, units: usize| {
        let mut left = units;
        chain.backs(&body, &mut || {
            left = left.checked_sub(1).ok_or(())?;
            Ok::<(), ()>(())
        })
    };
    // over each rim once
    let as_stored = read(chain, n).unwrap();
    assert_eq!(as_stored.len(), 2, "{as_stored:?}");
    assert_ne!(as_stored[0].boundary, as_stored[1].boundary);
    assert!(read(chain, n - 1).is_err());
    let named = |mut all: Vec<super::Back>| {
        for b in &mut all {
            b.edges.sort_unstable();
        }
        all.sort_unstable_by_key(|b| b.boundary);
        all
    };
    let want = named(as_stored);
    for _ in 0..n {
        chain.seams.rotate_left(1);
        assert_eq!(named(read(chain, n).unwrap()), want);
        chain.seams.reverse();
        assert_eq!(named(read(chain, n).unwrap()), want);
        chain.seams.reverse();
    }
}
