// Written for solidcorex. Apache-2.0.
//! `remove_round_junction` and `remove_crossing_pair` (the pin's `solidcore-ops` `trim.rs`
//! `remove_round_junction` and `remove_feature_with_crossing_patches`): the pin's preconditions
//! refused by name, and the deletion's result with no patch rims (the neighbours grow in place,
//! so the face count is the body's less the faces taken).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use common::{class, doc, mm, plain, with_cx};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, FaceId};
use scx_check::Class;
use scx_local::{
    DeleteRefusal, LocalError, LocalRefusal, remove_crossing_pair, remove_round_junction,
};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().len(), b.edges().len(), b.vertices().len()]
}

fn refusal(r: Result<scx_brep::op::Done<scx_local::Deleted>, LocalError>) -> DeleteRefusal {
    match r {
        Err(LocalError::Refused(LocalRefusal::Delete(d))) => d,
        Err(e) => panic!("{e:?}"),
        Ok(_) => panic!("built"),
    }
}

/// The 20 x 14 x 10 box with its four vertical edges rounded by 2, and its four round faces.
fn rounded_box() -> (Brep, Vec<FaceId>) {
    let (l, h, r) = (20.0, 14.0, 2.0);
    let p = Point2::new;
    let ccw = Sense::Forward;
    let outline = vec![
        Segment::line(p(r, 0.0), p(l - r, 0.0)),
        Segment::arc(p(l - r, r), p(l - r, 0.0), p(l, r), ccw),
        Segment::line(p(l, r), p(l, h - r)),
        Segment::arc(p(l - r, h - r), p(l, h - r), p(l - r, h), ccw),
        Segment::line(p(l - r, h), p(r, h)),
        Segment::arc(p(r, h - r), p(r, h), p(0.0, h - r), ccw),
        Segment::line(p(0.0, h - r), p(0.0, r)),
        Segment::arc(p(r, r), p(0.0, r), p(r, 0.0), ccw),
    ];
    let region = Region::new(outline, vec![], doc().resolution()).unwrap();
    let m = scx_make::extrude(
        &region,
        &plain(),
        Span::new(mm(0.0), mm(10.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let rounds: Vec<FaceId> = m.faces.walls[0]
        .iter()
        .copied()
        .skip(1)
        .step_by(2)
        .collect();
    assert_eq!(rounds.len(), 4);
    (m.body, rounds)
}

#[test]
fn a_round_junction_removed_leaves_its_neighbours_meeting_with_no_rims() {
    // One round's single loop: its two walls run on to their corner. The faces are the box's
    // ten less the round (no patch face, no rim between a patch and a wall), the round's four
    // edges become the one corner edge, and the volume gains the corner's (4 - pi) r^2 h.
    let (b, rounds) = rounded_box();
    assert_eq!(counts(&b), [10, 24, 16]);
    let done = with_cx(|cx| remove_round_junction(&b, &rounds[..1], cx)).unwrap();
    assert_eq!(counts(&done.body), [9, 21, 14]);
    assert_eq!(class(&done.body), Class::Solid);
    close(vol(&done.body), 2680.0 + 30.0 * core::f64::consts::PI);
}

#[test]
fn a_crossing_pair_removed_closes_both_rims_at_once() {
    // The pin's #20656 bevel between a ball and a plate: the cone's two rims close by the
    // plate's top and the ball meeting on one circle. Four faces (plate bottom, side, top and
    // the ball), no rims; the volume is the plate and the ball's cap above it.
    let (b, cone) = common::beveled_ball_on_plate(None);
    let done = with_cx(|cx| remove_crossing_pair(&b, &[cone], cx)).unwrap();
    assert_eq!(done.body.faces().count(), 4);
    assert_eq!(class(&done.body), Class::Solid);
    close(vol(&done.body), 464.0 * core::f64::consts::PI / 3.0);
}

#[test]
fn the_pins_preconditions_are_refused_by_name() {
    let (b, rounds) = rounded_box();
    // Two rounds on opposite corners are not one group: the pin's feature, grown from the
    // first face, falls short of the selection.
    let apart = [rounds[0], rounds[2]];
    let least_off = rounds[0].max(rounds[2]);
    assert_eq!(
        refusal(with_cx(|cx| remove_round_junction(&b, &apart, cx))),
        DeleteRefusal::Disconnected { face: least_off }
    );
    // A round junction has one loop, a crossing pair two.
    assert_eq!(
        refusal(with_cx(|cx| remove_crossing_pair(&b, &rounds[..1], cx))),
        DeleteRefusal::LoopCount { want: 2, got: 1 }
    );
    let (ball, cone) = common::beveled_ball_on_plate(None);
    assert_eq!(
        refusal(with_cx(|cx| remove_round_junction(&ball, &[cone], cx))),
        DeleteRefusal::LoopCount { want: 1, got: 2 }
    );
    assert_eq!(
        refusal(with_cx(|cx| remove_round_junction(
            &b,
            &[rounds[0], rounds[0]],
            cx
        ))),
        DeleteRefusal::RepeatedFace { face: rounds[0] }
    );
    assert!(matches!(
        with_cx(|cx| remove_round_junction(&b, &[], cx)),
        Err(LocalError::Refused(LocalRefusal::NoFaces))
    ));
}
