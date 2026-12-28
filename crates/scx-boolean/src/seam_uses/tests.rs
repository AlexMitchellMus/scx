// Written for solidcorex. Apache-2.0.
//! What [`SeamUses`] costs and when it ends (PF9413, review 1355I).
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_brep::{Brep, Document, EdgeShape, Face, UseGeom};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_testkit::bodies::made;

use super::*;

/// The pieces the long rim is cut into.
const RIM: u32 = 200;

/// A rod whose lower rim is cut into [`RIM`] pieces, the wall's loop turned so that the two uses of
/// its seam and the whole rim come before them: the walk that stops at the second match would be
/// short, and the one that proves there is no third is not.
fn rod() -> Brep {
    let doc = Document::default();
    let mm = Length::from_mm;
    let body = made::cylinder(&Frame::WORLD, mm(5.0), mm(4.0), &doc);
    let body = body.unwrap().body;
    let wall = wall(&body).id();
    let rim = |e: scx_brep::Edge<'_>| {
        let on = |v| body.vertex(v).is_some_and(|v| v.point().z.abs() < 1e-9);
        let low = e.ends().into_iter().all(on);
        (low && e.fins().any(|f| f.face == wall)).then_some(e.id())
    };
    let mut rest = body.edges().find_map(rim).unwrap();
    let Some(EdgeShape::Curve { interval, .. }) = body.edge(rest).map(|e| e.shape().clone()) else {
        panic!("the rim is a circle");
    };
    let mut d = body.edit();
    let mut pieces = vec![rest];
    for i in 1..RIM {
        let t = interval.min() + interval.length() * f64::from(i) / f64::from(RIM);
        rest = d.split_edge(rest, t).unwrap().1;
        pieces.push(rest);
    }
    let uses = &mut d.face_mut(wall).unwrap().loops.first_mut().unwrap().uses;
    let n = uses.len();
    let long = |i: usize| uses.get(i % n).is_some_and(|u| pieces.contains(&u.edge));
    let start = (0..n).find(|&i| long(i + 1) && !long(i)).unwrap();
    // `start` is the last use before the long run: the loop is begun after that run's end.
    let end = (start + 1..start + 1 + n).find(|&i| !long(i)).unwrap() % n;
    uses.rotate_left(end);
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

fn wall(body: &Brep) -> Face<'_> {
    let round = |f: &Face<'_>| matches!(f.surface(), Surface::Cylinder(_));
    body.faces().find(round).unwrap()
}

/// The wall's edge used twice, and one of its rim's.
fn edges(body: &Brep) -> [EdgeId; 2] {
    let of = |n: usize| {
        let fins = |e: &scx_brep::Edge<'_>| e.fins().filter(|f| f.face == wall(body).id()).count();
        body.edges().find(|e| fins(e) == n).unwrap().id()
    };
    [of(2), of(1)]
}

#[test]
fn a_walls_uses_are_walked_once_and_paid_for() {
    let body = rod();
    let ops = Operands { a: &body, b: &body };
    let [seam, rim] = edges(&body);
    let face = wall(&body);
    let uses = face.uses().count() as u64;
    assert_eq!(uses, u64::from(RIM) + 3);
    // The seam's uses come first.
    let late = face.uses().skip(3).any(|u| u.record().edge == seam);
    assert!(!late);

    let stop = Stop::new();
    let mut budget = Budget::new(uses);
    let mut seams = SeamUses::new(ops);
    // An edge of two faces is told by its fins alone.
    assert_eq!(seams.wall(Side::A, rim, &mut budget, &stop), Ok(None));
    assert_eq!(budget.used(), 0);
    for _ in 0..5 {
        let got = seams.wall(Side::A, seam, &mut budget, &stop);
        assert_eq!((got, budget.used()), (Ok(Some(face.id())), uses));
    }
    // The other operand's face is its own.
    let mut more = Budget::new(uses);
    let got = seams.wall(Side::B, seam, &mut more, &stop);
    assert_eq!((got, more.used()), (Ok(Some(face.id())), uses));
}

#[test]
fn a_walk_cut_short_is_no_answer_and_is_not_kept() {
    let body = rod();
    let ops = Operands { a: &body, b: &body };
    let [seam, _] = edges(&body);
    let face = wall(&body);
    let uses = face.uses().count() as u64;
    let (stop, mut seams) = (Stop::new(), SeamUses::new(ops));
    // Both uses of the seam are met long before a grant one short of the walk runs out.
    let short = seams.wall(Side::A, seam, &mut Budget::new(uses - 1), &stop);
    assert_eq!(short, Err(BooleanError::Exhausted { limit: uses - 1 }));
    let set = Stop::new();
    set.set();
    let stopped = seams.wall(Side::A, seam, &mut Budget::unlimited(), &set);
    assert_eq!(stopped, Err(BooleanError::Cancelled));
    let mut whole = Budget::new(uses);
    let got = seams.wall(Side::A, seam, &mut whole, &stop);
    assert_eq!((got, whole.used()), (Ok(Some(face.id())), uses));

    // Stopped on the way: at the tenth use, with nine paid for.
    let (stop, mut paid) = (Stop::new(), Budget::unlimited());
    let on_the_way = face.uses().enumerate().map(|(i, u)| {
        if i == 9 {
            stop.set();
        }
        u
    });
    let got = by_edge(on_the_way, &mut paid, &stop).map(|_| ());
    assert_eq!((got, paid.used()), (Err(BooleanError::Cancelled), 9));
}

/// A face of another kind, a ball here, is turned down before any of its uses is read.
#[test]
fn another_kind_of_face_is_not_walked() {
    let doc = Document::default();
    let mm = Length::from_mm;
    let ball = made::sphere(&Frame::WORLD, mm(5.0), &doc).unwrap().body;
    let ops = Operands { a: &ball, b: &ball };
    let seam = ball.edges().find(|e| {
        let faces: Vec<_> = e.uses().map(|u| u.face().id()).collect();
        let on = e.uses().all(|u| matches!(u.geom(), UseGeom::Pcurve { .. }));
        on && faces.len() == 2 && faces.first() == faces.last()
    });
    let mut none = Budget::new(0);
    let got = SeamUses::new(ops).wall(Side::A, seam.unwrap().id(), &mut none, &Stop::new());
    assert_eq!(got, Ok(None));
}
