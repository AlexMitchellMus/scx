// Written for solidcorex. Apache-2.0.
//! What a touch placed by the surfaces costs, and that a spent budget and a stop are its error.
#![allow(clippy::unwrap_used)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

use super::*;
use crate::BooleanOp;
use crate::contact::on_the_face;

/// The radius of both holes.
const R: f64 = 1.2;

/// A rod out through the wall of the post, its axis at the height `z`.
fn rod(z: f64) -> Brep {
    let frame = Frame::new(Point3::new(0.0, 8.0, z), Vec3::Y, Vec3::X).unwrap();
    let [r, long] = [R, 30.0].map(Length::from_mm);
    let made = made::cylinder(&frame, r, long, &Document::default());
    made.unwrap().body
}

/// A post of radius 20 with a hole cut under `Sample`.
fn holed() -> Brep {
    let doc = Document::default();
    let [r, high] = [20.0, 40.0].map(Length::from_mm);
    let post = made::cylinder(&Frame::WORLD, r, high, &doc).unwrap().body;
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let cut = crate::boolean(&post, &rod(10.0), BooleanOp::Subtract, cx);
    cut.unwrap().body
}

/// [`placed`] for the rim of the hole in `post` against the wall of `tool`, asked `along` the rim from
/// the place nearest to the touch of two holes one over the other.
fn ask(
    post: &Brep,
    tool: &Brep,
    along: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Placed>, BooleanError> {
    let ops = Operands { a: post, b: tool };
    let touch = Point3::new(0.0, 20.0, 10.0 + R);
    let near = |curve: &Curve| {
        let free = &mut Budget::unlimited();
        let foot = curve.invert_within(touch, None, free, &Stop::new());
        let foot = foot.unwrap();
        (foot.foot().distance, foot.foot().at)
    };
    let rims = post.edges().filter_map(|e| match e.shape() {
        EdgeShape::Curve { curve, .. } if matches!(curve, Curve::Nurbs(_)) => Some((e, curve)),
        _ => None,
    });
    let (rim, curve) = rims
        .min_by(|a, b| near(a.1).0.total_cmp(&near(b.1).0))
        .unwrap();
    let round = |s: &Surface| matches!(s, Surface::Cylinder(_));
    let wall = tool.faces().find(|f| round(f.surface())).unwrap();
    let pairs: Vec<_> = post.faces().map(|f| (f.id(), wall.id())).collect();
    let touched = Touched::of(ops, &pairs);
    let t = near(curve).1 + along;
    let by = (ops, Side::A, &touched);
    placed(by, rim, wall, (curve, t), 2e-5, budget, stop)
}

/// The touch is the one place of the two holes and the post, from a start beside it too. Every grant
/// short of what it takes ends the call as exhausted, and none is read as a touch that stays where it was;
/// a stop ends it as stopped.
#[test]
fn a_touch_is_paid_for_and_stopped() {
    let (post, tool) = (holed(), rod(10.0 + 2.0 * R));
    let mut all = Budget::unlimited();
    let got = ask(&post, &tool, 0.0, &mut all, &Stop::new());
    let at = got.unwrap().unwrap().at;
    let touch = Point3::new(0.0, 20.0, 10.0 + R);
    assert!(at.distance(touch) < 1e-12, "{at:?}");
    for limit in 0..all.used() {
        let got = ask(&post, &tool, 0.0, &mut Budget::new(limit), &Stop::new());
        assert!(
            matches!(got, Err(BooleanError::Exhausted { .. })),
            "{limit} of {}: {got:?}",
            all.used()
        );
    }
    let exact = &mut Budget::new(all.used());
    let got = ask(&post, &tool, 0.0, exact, &Stop::new());
    assert_eq!(got.unwrap().map(|x| x.at), Some(at));
    let stop = Stop::new();
    stop.set();
    let got = ask(&post, &tool, 0.0, &mut Budget::unlimited(), &stop);
    assert!(matches!(got, Err(BooleanError::Cancelled)), "{got:?}");
}

/// A body no wall of which was read yet costs the same as one read before.
#[test]
fn a_cold_body_costs_what_a_warm_one_does() {
    let (post, tool) = (holed(), rod(10.0 + 2.0 * R));
    let used = || {
        let mut all = Budget::unlimited();
        let got = ask(&post, &tool, 0.0, &mut all, &Stop::new());
        assert!(got.unwrap().is_some());
        all.used()
    };
    assert_eq!(used(), used());
}

/// Two walls that cross where the rim is asked are put off by their normals: no closed form is read.
#[test]
fn walls_that_cross_are_put_off_by_their_normals() {
    let (post, across) = (holed(), rod(10.0 + R));
    let mut spent = Budget::unlimited();
    let got = ask(&post, &across, 0.0, &mut spent, &Stop::new());
    assert_eq!(got.unwrap(), None);
    assert!(spent.used() <= 4, "{}", spent.used());
}

/// The foot on a line stored as a net is searched on the call's budget. A search cut short is no answer.
#[test]
fn a_search_cut_short_is_the_call_s_error() {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0, 4.0]);
    let bent = [
        [0.0, 0.0],
        [1.0, 2.0],
        [2.0, -1.0],
        [3.0, 2.0],
        [4.0, -1.0],
        [5.0, 0.0],
    ];
    let points = bent.map(|[x, y]| [x, y, 0.0]).to_vec();
    let line = NurbsCurve::new(knots.unwrap(), points, None).unwrap();
    let (line, from) = (Curve::Nurbs(Arc::new(line)), Point3::new(2.3, 0.4, 1.0));
    let mut all = Budget::unlimited();
    let foot = nearest(&line, from, &mut all, &Stop::new()).unwrap();
    assert!(foot.is_some() && all.used() > 2, "{foot:?} {}", all.used());
    for limit in 0..all.used() {
        let got = nearest(&line, from, &mut Budget::new(limit), &Stop::new());
        assert!(
            matches!(got, Err(BooleanError::Exhausted { .. })),
            "{limit}: {got:?}"
        );
    }
    let stop = Stop::new();
    stop.set();
    let got = nearest(&line, from, &mut Budget::unlimited(), &stop);
    assert!(matches!(got, Err(BooleanError::Cancelled)), "{got:?}");
}

/// The boundary of the touched face is read once more for a touch the surfaces place: a unit an edge, paid
/// before the first is read.
#[test]
fn the_boundary_beside_a_touch_is_paid_for_by_its_edges() {
    let post = holed();
    let ed = post.edges().next().unwrap();
    let at = Placed {
        at: Point3::new(0.0, 0.0, 5.0),
        uv: Point2::new(0.0, 0.0),
        foot: EdgeFoot {
            t: 0.0,
            point: Point3::new(0.0, 0.0, 5.0),
            distance: 0.0,
            owed: None,
        },
    };
    for n in [8_u32, 1024] {
        let corner = |i: u32| {
            let a = core::f64::consts::TAU * f64::from(i % n) / f64::from(n);
            Point2::new(50.0 * scx_num::fmath::cos(a), 50.0 * scx_num::fmath::sin(a))
        };
        let doc = Document::default();
        let sides = (0..n).map(|i| Segment::line(corner(i), corner(i + 1)));
        let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(5.0));
        let tool = made::extrude(&region, &Frame::WORLD, span, &doc).unwrap();
        let tool = tool.body;
        let top = tool.faces().max_by_key(|f| f.uses().count()).unwrap();
        let ops = Operands { a: &post, b: &tool };
        let touched = Touched::of_side(ops, Side::B, &[top.id()]);
        let ask = |budget: &mut Budget, stop: &Stop| {
            let on = (Side::A, ed);
            on_the_face(ops, &touched, on, top, at, (None, 1e-5), budget, stop)
        };
        let mut all = Budget::unlimited();
        assert!(ask(&mut all, &Stop::new()).is_ok());
        let edges = u64::from(n);
        assert!(
            (edges..=2 * edges).contains(&all.used()),
            "{n}: {}",
            all.used()
        );
        let short = ask(&mut Budget::new(edges - 1), &Stop::new());
        assert!(
            matches!(short, Err(BooleanError::Exhausted { .. })),
            "{short:?}"
        );
        let stop = Stop::new();
        stop.set();
        let ended = ask(&mut Budget::unlimited(), &stop);
        assert!(matches!(ended, Err(BooleanError::Cancelled)), "{ended:?}");
    }
}
