// Written for solidcorex. Apache-2.0.
//! The reading of a body's nets for one edit and the way back ([`NetsRead`], issue #1252) by themselves: which
//! net a new face goes on, and what both readings cost.
#![allow(clippy::unwrap_used, clippy::panic)]

use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_local::{LocalError, NetsRead};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let mut p = PlainCx::new();
    f(&mut p.cx(&d))
}

fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let [x, y, z] = lo;
    let f = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    let [a, b, c] = hi;
    let size = [a - x, b - y, c - z].map(Length::from_mm);
    run(|cx| scx_make::block(&f, size, cx)).unwrap().body
}

fn united(a: &Brep, b: &Brep) -> Brep {
    run(|cx| boolean(a, b, BooleanOp::Union, cx)).unwrap().body
}

/// The flat face at the height `z` whose box is centred at `x`.
fn top(b: &Brep, x: f64, z: f64) -> FaceId {
    let here = |f: &scx_brep::Face<'_>| {
        let over = f.bounding_box().unwrap();
        let mid = over.mid();
        (mid.x - x).abs() < 1e-3 && (over.min().z - z).abs().max((over.max().z - z).abs()) < 1e-3
    };
    b.faces().find(here).unwrap().id()
}

/// `b` with `f` on a net with `knots` inner knots each way.
fn dense(b: &Brep, f: FaceId, knots: u32) -> Brep {
    let mut draft = scx_bodyq::nurbs_twin_of(b, &[f]).unwrap().body.edit();
    let face = draft.face_mut(f).unwrap();
    let Surface::Nurbs(net) = &face.surface else {
        panic!("no net");
    };
    let mut net = (**net).clone();
    for axis in [ParamAxis::U, ParamAxis::V] {
        let over = net.knot_vector(axis).domain();
        for k in 1..=knots {
            let at = over.min() + over.length() * f64::from(k) / f64::from(knots + 1);
            net = net.insert_knot(axis, at, 1).unwrap();
        }
    }
    face.surface = Surface::Nurbs(Arc::new(net));
    draft.finish(&Document::default()).unwrap().0
}

fn points(b: &Brep, f: FaceId) -> usize {
    match b.face(f).unwrap().surface() {
        Surface::Nurbs(net) => net.points().points().len(),
        _ => 0,
    }
}

/// Two posts of one height, their tops nets of 9 and of 16 points, and a third made half way between them: its
/// top is a new face as near the one net as the other, and goes on the net of the post that lies first, in
/// whichever order the posts were made.
#[test]
fn a_new_face_as_near_two_nets_goes_on_the_first_by_place() {
    let plate = block([-20., -5., 0.], [20., 5., 4.]);
    let (left, right) = (
        block([-15., -2., 4.], [-11., 2., 9.]),
        block([11., -2., 4.], [15., 2., 9.]),
    );
    let between = block([-2., -2., 3.], [2., 2., 9.]);
    for (first, second) in [(&left, &right), (&right, &left)] {
        let b = united(&united(&plate, first), second);
        let b = dense(&b, top(&b, -13., 9.), 1);
        let b = dense(&b, top(&b, 13., 9.), 2);
        run(|cx| {
            let mut budget = cx.budget();
            let nets = NetsRead::of(&b, &mut budget, cx).unwrap().unwrap();
            let made = boolean(&nets.body, &between, BooleanOp::Union, cx).unwrap();
            let made = nets.back(made, &mut budget, cx).unwrap().unwrap().body;
            let of = [-13., 0., 13.].map(|x| points(&made, top(&made, x, 9.)));
            // The first net, continued across to the new top by one row of 3.
            assert_eq!(of, [9, 12, 16]);
        });
    }
}

/// The reading of a net, and the way back to it, are paid for by its points, asked for before they are read: the
/// grant that suffices is the work counted, one unit less is spent, and a stop ends both.
#[test]
fn nets_are_paid_for_by_their_points() {
    let b = block([0., 0., 0.], [10., 10., 10.]);
    let f = top(&b, 5., 10.);
    let work = |knots: u32| {
        let b = dense(&b, f, knots);
        let (doc, settings) = (Document::default(), Settings::new());
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut all = Budget::unlimited();
        let nets = NetsRead::of(&b, &mut all, cx).unwrap().unwrap();
        let read = all.used();
        assert!(NetsRead::of(&b, &mut Budget::new(read), cx).is_ok());
        let short = NetsRead::of(&b, &mut Budget::new(read - 1), cx).unwrap_err();
        assert_eq!(short.kind(), ErrorKind::Exhausted);

        let tool = block([-1., -1., 9.], [3., 3., 11.]);
        let made = boolean(&nets.body, &tool, BooleanOp::Subtract, cx).unwrap();
        let mut all = Budget::unlimited();
        assert!(nets.back(made.clone(), &mut all, cx).unwrap().is_some());
        let back = all.used();
        assert!(nets.back(made.clone(), &mut Budget::new(back), cx).is_ok());
        let short = nets.back(made.clone(), &mut Budget::new(back - 1), cx);
        assert_eq!(short.unwrap_err().kind(), ErrorKind::Exhausted);

        stop.set();
        let stopped = NetsRead::of(&b, &mut Budget::unlimited(), cx);
        assert!(matches!(stopped, Err(LocalError::Stopped)));
        let stopped = nets.back(made, &mut Budget::unlimited(), cx);
        assert!(matches!(stopped, Err(LocalError::Stopped)));
        (read, back)
    };
    // 9 points and 1,024.
    let (few, many) = (work(1), work(30));
    assert!(many.0 - few.0 >= 1015, "read: {few:?} {many:?}");
    assert!(many.1 - few.1 >= 1015, "back: {few:?} {many:?}");
}
