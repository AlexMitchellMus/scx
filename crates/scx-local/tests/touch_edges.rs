// Written for solidcorex. Apache-2.0.
//! `split_touching_edge` and `join_touching_edges` judged by closed forms, on two blocks that
//! share the line `x = y = 1` as an edge of four faces:
//!
//! - the split gives each block its own edge and corners and keeps the volume; the join puts the
//!   one edge back;
//! - where one side's edge was cut since, the join shares each piece;
//! - two pockets touching along a line come apart across the space;
//! - an edge of two faces is left, and edges on two lines do not join.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use common::{doc, mm, with_cx};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_local::{
    FanRefusal, LocalError, LocalRefusal, TouchSide, join_touching_edges, split_touching_edge,
};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};

fn block(lo: [f64; 3], size: [f64; 3]) -> Brep {
    let at = Frame::new(
        Point3::new(lo[0], lo[1], lo[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_make::block(&at, size.map(mm), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

/// Two unit blocks that share the line `x = y = 1`.
fn blocks() -> Brep {
    let (a, b) = (block([0.0; 3], [1.0; 3]), block([1.0, 1.0, 0.0], [1.0; 3]));
    op(&a, &b, BooleanOp::Union)
}

/// The edges on the line `x = y = 1`.
fn on_line(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                [interval.min(), interval.max()].iter().all(|&t| {
                    (curve.point(t) - Point3::new(1.0, 1.0, curve.point(t).z)).length() < 1e-9
                })
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The faces, edges and vertices of `b`.
fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

fn vol(b: &Brep) -> f64 {
    let rel = RelAccuracy::new(1e-12).unwrap();
    let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
    volume(b, rel, &mut Scratch::new(), budget, &stop)
        .unwrap()
        .value
}

fn clean(b: &Brep) {
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(found.is_clean(), "{found:?}");
    assert_eq!(found.class, Class::Solid);
}

#[test]
fn a_line_two_blocks_share_splits_into_one_for_each_and_joins_again() {
    let body = blocks();
    assert_eq!(counts(&body), [12, 23, 14]);
    let line = on_line(&body);
    assert_eq!(line.len(), 1);
    let split = with_cx(|cx| split_touching_edge(&body, line[0], TouchSide::Material, cx))
        .unwrap()
        .unwrap();
    assert_eq!((split.edges.len(), split.made.len()), (2, 2));
    let apart = &split.done.body;
    assert_eq!(counts(apart), [12, 24, 16]);
    assert!(apart.edges().all(|e| e.fins().len() == 2));
    assert!((vol(apart) - 2.0).abs() < 1e-12);
    let back = with_cx(|cx| join_touching_edges(apart, &split.edges, cx))
        .unwrap()
        .unwrap()
        .body;
    assert_eq!(counts(&back), counts(&body));
    assert_eq!(back.edge(line[0]).unwrap().fins().len(), 4);
    clean(&back);
    assert!((vol(&back) - 2.0).abs() < 1e-12);
}

#[test]
fn a_side_cut_since_is_shared_piece_by_piece() {
    let body = blocks();
    let split =
        with_cx(|cx| split_touching_edge(&body, on_line(&body)[0], TouchSide::Material, cx))
            .unwrap()
            .unwrap();
    let apart = &split.done.body;
    let EdgeShape::Curve { interval, .. } = apart.edge(split.edges[1]).unwrap().shape() else {
        panic!("a line");
    };
    let mut draft = apart.edit();
    let t = interval.min() + 0.25 * (interval.max() - interval.min());
    draft.split_edge_at(split.edges[1], &[t]).unwrap();
    let cut = draft.finish(&doc()).unwrap().0;
    let back = with_cx(|cx| join_touching_edges(&cut, &on_line(&cut), cx))
        .unwrap()
        .unwrap()
        .body;
    let line = on_line(&back);
    assert_eq!(line.len(), 2);
    assert!(
        line.iter()
            .all(|&e| back.edge(e).unwrap().fins().len() == 4)
    );
    assert_eq!(counts(&back), [12, 24, 15]);
    clean(&back);
}

#[test]
fn two_pockets_come_apart_across_the_space() {
    // the blocks sunk from the top of a plate, so the line is where the pockets touch
    let plate = block([-1.0, -1.0, -1.0], [4.0, 4.0, 2.0]);
    let body = op(&plate, &blocks(), BooleanOp::Subtract);
    let line = on_line(&body);
    assert_eq!(body.edge(line[0]).unwrap().fins().len(), 4);
    let split = with_cx(|cx| split_touching_edge(&body, line[0], TouchSide::Void, cx))
        .unwrap()
        .unwrap();
    let apart = &split.done.body;
    assert!(apart.edges().all(|e| e.fins().len() == 2));
    assert!((vol(apart) - vol(&body)).abs() < 1e-10);
    let back = with_cx(|cx| join_touching_edges(apart, &split.edges, cx))
        .unwrap()
        .unwrap()
        .body;
    assert_eq!(counts(&back), counts(&body));
    clean(&back);
}

#[test]
fn what_is_no_touch_is_left() {
    let body = block([0.0; 3], [1.0; 3]);
    let two: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).take(2).collect();
    let split = with_cx(|cx| split_touching_edge(&body, two[0], TouchSide::Material, cx)).unwrap();
    assert!(split.is_none());
    assert_eq!(
        with_cx(|cx| join_touching_edges(&body, &two, cx)).unwrap_err(),
        LocalError::Refused(LocalRefusal::Fans(FanRefusal::Curves))
    );
    assert!(
        with_cx(|cx| join_touching_edges(&body, &two[..1], cx))
            .unwrap()
            .is_none()
    );
}
