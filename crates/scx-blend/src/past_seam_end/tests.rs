// Written for solidcorex. Apache-2.0.
//! The screen of a foot past a seam's line on sections of any shape, and what the read of a finished
//! chamfer is paid for.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Vec2;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

use super::*;
use crate::{BlendAsk, BlendOptions, Chamfer};

const ZONE: f64 = 1e-5;

/// A seam along y through the origin, its wall on the side of `into`, one long up to y = 0.
fn seam(into: Vec3) -> Seam {
    // any edge and face: the line alone is read
    let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let any = made::block(&at, [Length::from_mm(1.0); 3], &Document::default());
    let any = any.unwrap().body;
    Seam {
        edge: any.edges().next().unwrap().id(),
        onto: any.faces().next().unwrap().id(),
        line: Line::new(Point3::new(0.0, -1.0, 0.0), Vec3::Y).unwrap(),
        into,
        length: 1.0,
        fin: Sense::Forward,
        seed: Point2::ORIGIN,
    }
}

/// A section in x and z at y = 1, just past the seam's end, and its length from `a` to `b`.
fn on(section: &dyn Fn(f64) -> [f64; 2], t: f64) -> Point3 {
    let [x, z] = section(t);
    Point3::new(x, 1.0, z)
}

fn length(section: &dyn Fn(f64) -> [f64; 2], [a, b]: [f64; 2]) -> f64 {
    const N: u32 = 20_000;
    let at = |i: u32| on(section, a + (b - a) * f64::from(i) / f64::from(N));
    (0..N).map(|i| at(i).distance(at(i + 1))).sum()
}

/// The wall (0.01 t, 0.2 t^2), smooth onto z = 0 at t = 0, turns by less than a quarter: its foot at
/// t = 1 is 0.01 past the seam's line and 0.2 from the foot on the flat. A share of 2e-4 of the chord is
/// 5.6e-5 off, which no multiple of the 0.01 says.
#[test]
fn a_foot_just_past_the_line_may_be_far_from_the_next_faces_foot() {
    let wall = |t: f64| [0.01 * t, 0.2 * t * t];
    let [from, foot] = [-1e-4, 1.0].map(|t| on(&wall, t));
    let along = length(&wall, [-1e-4, 1.0]);
    let left = seam(-Vec3::X)
        .left(from, foot, Vec3::Y, along, ZONE)
        .unwrap();
    let run = length(&wall, [0.0, 1.0]);
    let other = Point3::new(run, 1.0, 0.0);
    let share = 2e-4;
    assert!(share * foot.distance(other) > 5e-5);
    assert!(share * 2.0 * left > share * foot.distance(other), "{left}");
}

/// On an ellipse of 10 by 1 and on a cubic, wherever the edge stands before the seam and the foot past
/// it: the seam is between them, and what is left is no less than the wall's own length from it on.
#[test]
fn the_length_left_past_a_seam_is_bounded_on_any_section() {
    let long = |t: f64| [10.0 * fmath::sin(t), 1.0 - fmath::cos(t)];
    let tall = |t: f64| [fmath::sin(t), 10.0 * (1.0 - fmath::cos(t))];
    let cubic = |t: f64| [t, 3.0 * t * t * t - t * t];
    let walls: [&dyn Fn(f64) -> [f64; 2]; 3] = [&long, &tall, &cubic];
    for (n, wall) in walls.into_iter().enumerate() {
        for a in [-1.5, -0.7, -0.1, -1e-3] {
            for b in [1e-3, 0.1, 0.7, 1.5] {
                let [from, foot] = [a, b].map(|t| on(wall, t));
                let left = seam(-Vec3::X).left(from, foot, Vec3::Y, length(wall, [a, b]), ZONE);
                let run = length(wall, [0.0, b]);
                assert!(
                    left.is_some_and(|l| l >= run),
                    "{n} {a} {b}: {left:?} {run}"
                );
            }
        }
    }
}

/// A foot that goes the other way round a hole's wall is behind the seam's line too, and has not come
/// over it.
#[test]
fn a_foot_that_goes_round_the_other_way_has_not_passed() {
    let hole = |t: f64| [-5.0 * fmath::sin(t), 5.0 * (1.0 - fmath::cos(t))];
    for [a, b] in [[2.4, 3.6], [2.8, 4.6], [1.6, 3.3]] {
        let [from, foot] = [a, b].map(|t| on(&hole, t));
        let seam = seam(-Vec3::X);
        assert!(seam.behind(from) > 0.0 && seam.behind(foot) < 0.0);
        let left = seam.left(from, foot, Vec3::Y, length(&hole, [a, b]), ZONE);
        assert_eq!(left, None, "{a} {b}");
    }
}

/// What the top of [`part`] falls away as from x = 45 on: a round of 15, the parabola of the same drop,
/// or a quarter of an ellipse 15 wide and 8 high.
#[derive(Debug, Clone, Copy)]
enum Fall {
    Round,
    Parabola,
    Ellipse,
}

/// A block of 60 by 60 by 20 whose top falls away smoothly from x = 45 on, as nets, cut by an upright
/// wall 45 degrees to that side. The wall's rim on the fall stops at x = 45 + `eps`, at an end wall 150
/// degrees round from it. `hand` is the side of the wall the part is on.
fn part(fall: Fall, hand: f64, eps: f64) -> Brep {
    let doc = Document::default();
    let p = Point2::new;
    let low = if matches!(fall, Fall::Ellipse) {
        12.0
    } else {
        5.0
    };
    let (foot, top) = (p(60.0, low), p(45.0, 20.0));
    let wall = match fall {
        Fall::Round => Segment::arc(p(45.0, 5.0), foot, top, Sense::Forward),
        Fall::Parabola => Segment::Cubic {
            start: foot,
            c1: p(55.0, 15.0),
            c2: p(50.0, 20.0),
            end: top,
        },
        Fall::Ellipse => Segment::Ellipse {
            centre: p(45.0, low),
            major: Vec2::new(15.0, 0.0),
            ratio: 8.0 / 15.0,
            start: foot,
            end: top,
            sense: Sense::Forward,
        },
    };
    let sides = vec![
        Segment::line(p(0.0, 0.0), p(60.0, 0.0)),
        Segment::line(p(60.0, 0.0), foot),
        wall,
        Segment::line(top, p(0.0, 20.0)),
        Segment::line(p(0.0, 20.0), p(0.0, 0.0)),
    ];
    // the profile's x and y are the part's x and z
    let at = Frame::new(Point3::new(0.0, 60.0, 0.0), -Vec3::Y, Vec3::X).unwrap();
    let block = pulled(sides, &at, 60.0);
    let h = 0.5_f64.sqrt();
    let at = |run: f64, across: f64| {
        p(
            45.0 + eps - h * run - hand * h * across,
            30.0 + h * run - hand * h * across,
        )
    };
    let mut ring = [
        at(-10.0, 0.0),
        at(0.0, 0.0),
        at(28.0 * fmath::sin(core::f64::consts::FRAC_PI_3), 14.0),
        at(-10.0, 28.0),
    ];
    if hand > 0.0 {
        ring.reverse();
    }
    let ring = (0..4).map(|i| Segment::line(ring[i], ring[(i + 1) % 4]));
    let up = Frame::new(Point3::new(0.0, 0.0, -1.0), Vec3::Z, Vec3::X).unwrap();
    let kept = pulled(ring.collect(), &up, 22.0);
    let drawn = boolean(
        &block,
        &kept,
        BooleanOp::Intersect,
        &mut PlainCx::new().cx(&doc),
    );
    let drawn = drawn.unwrap().body;
    scx_bodyq::nurbs_twin(&drawn, &[]).unwrap().body
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn pulled(sides: Vec<Segment>, at: &Frame, by: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let mm = Length::from_mm;
    let span = scx_make::Span::new(mm(0.0), mm(by));
    scx_make::extrude(&region, at, span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The edge of `body` through the middle of which `near` holds.
fn edge(body: &Brep, near: impl Fn(Point3) -> bool) -> EdgeId {
    let mut found = body.edges().filter(|e| match e.shape() {
        EdgeShape::Curve { curve, interval } => near(curve.point(interval.mid())),
        EdgeShape::Collapsed => false,
    });
    let e = found.next().unwrap().id();
    assert!(found.next().is_none());
    e
}

/// The rim of the skew wall on the falling one.
fn rim(body: &Brep, eps: f64) -> EdgeId {
    let along = 0.1..6.9;
    edge(body, |q| {
        (q.x + q.y - 75.0 - eps).abs() < 1e-3 && along.contains(&(q.x - 45.0 - eps)) && q.z > 5.1
    })
}

fn chamfered(body: &Brep, eps: f64, size: f64, cx: &mut Cx<'_>) -> Result<Blended, InsertError> {
    let ask = BlendAsk {
        edges: vec![rim(body, eps)],
        size: crate::Size::Chamfer(Chamfer::Equal(Length::from_mm(size))),
        section: Section::Chord,
    };
    crate::blend_with(body, &[ask], &BlendOptions::default(), cx)
}

/// `body` with `e` cut in `n` pieces.
fn cut_up(body: &Brep, e: EdgeId, n: u32) -> Brep {
    let mut draft = body.edit();
    let EdgeShape::Curve { interval, .. } = body.edge(e).unwrap().shape() else {
        panic!("a collapsed edge");
    };
    let at: Vec<f64> = (1..n)
        .map(|i| interval.evaluate(f64::from(i) / f64::from(n)))
        .collect();
    draft.split_edge_at(e, &at).unwrap();
    draft.finish(&Document::default()).unwrap().0
}

/// A wall whose smooth edge is in 40 or 160 pieces: each is a seam of it, and four times
/// the pieces cost some four times the work, not sixteen.
#[test]
fn a_walls_split_seams_are_each_read_once() {
    let whole = part(Fall::Round, 1.0, 0.5);
    let e = edge(&whole, |q| {
        (q.x - 45.0).abs() < 1e-6 && (q.z - 20.0).abs() < 1e-6
    });
    let read = |n: u32| {
        let body = cut_up(&whole, e, n);
        let wall = body.edge(e).unwrap().fins().next().unwrap().face;
        let mut budget = Budget::new(u64::MAX);
        let found = seams(&body, wall, &mut budget, &Stop::new()).unwrap();
        let straight = found
            .iter()
            .filter(|s| s.line.direction().dot(Vec3::Y).abs() > 0.999);
        assert_eq!(straight.count(), n as usize);
        let used = budget.used();
        let short = seams(&body, wall, &mut Budget::new(used - 1), &Stop::new());
        assert!(matches!(short, Err(InsertError::Exhausted(_))));
        used
    };
    let [few, many] = [40, 160].map(read);
    assert!(many <= 5 * few && many >= 3 * few, "{few} {many}");
}

/// The read of a finished chamfer, at every grant short of its work and with the stop set: it ends by
/// name, whichever read the grant or the stop falls in.
#[test]
fn a_chamfers_read_ends_with_its_grant_and_its_stop() {
    let doc = Document::default();
    let body = part(Fall::Round, 1.0, 0.5);
    let made = chamfered(&body, 0.5, 1.0, &mut PlainCx::new().cx(&doc)).unwrap();
    let mut full = Budget::new(u64::MAX);
    each_face(&body, &made, &mut full, &Stop::new()).unwrap();
    let used = full.used();
    assert!(used > 100, "{used}");
    for grant in (0..used).step_by(7).chain([used - 1]) {
        let mut budget = Budget::new(grant);
        let got = each_face(&body, &made, &mut budget, &Stop::new());
        assert!(matches!(got, Err(InsertError::Exhausted(_))), "{grant}");
    }
    let stop = Stop::new();
    stop.set();
    let mut budget = Budget::new(u64::MAX);
    let got = each_face(&body, &made, &mut budget, &stop);
    assert!(matches!(got, Err(InsertError::Stopped)));
    assert_eq!(budget.used(), 0);
}

/// A chamfer's face whose end is in 400 pieces: none runs along a foot, and each is paid for on the
/// way past it.
#[test]
fn the_edges_along_no_foot_are_paid_for() {
    let doc = Document::default();
    let body = part(Fall::Round, 1.0, 0.5);
    let mut made = chamfered(&body, 0.5, 1.0, &mut PlainCx::new().cx(&doc)).unwrap();
    let (face, edge) = (made.made[0].face, made.made[0].edge);
    let read = |made: &Blended, grant: u64| {
        let face = made.done.body.face(face).unwrap();
        let Surface::Procedural(p) = face.surface() else {
            panic!("no blend");
        };
        let Definition::Blend(b) = p.definition() else {
            panic!("no blend");
        };
        let sheet = Sheet {
            face,
            net: b.base(),
            flip: b.flip(),
        };
        let mut budget = Budget::new(grant);
        let got = sheet.runs_on(&body, edge, &mut budget, &Stop::new());
        let end = sheet.face.loops().flat_map(scx_brep::Loop::uses).find(|u| {
            let EdgeShape::Curve { interval, .. } = u.edge().shape() else {
                return false;
            };
            (0..2).all(|k| sheet.read((*u, interval.mid()), k).1 < 0.9)
        });
        (got, budget.used(), end.unwrap().edge().id())
    };
    let (got, whole, end) = read(&made, u64::MAX);
    got.unwrap();
    made.done.body = cut_up(&made.done.body, end, 400);
    let (got, cut, _) = read(&made, u64::MAX);
    got.unwrap();
    assert_eq!(cut, whole + 399);
    let (got, ..) = read(&made, cut - 1);
    assert!(matches!(got, Err(InsertError::Exhausted(_))));
}

/// The chamfer runs on past the fall's side, its sections started on the flat there and its feet over
/// the seam. The parabola at 2.0 is not among them: it takes 1.4e-2 mm3 too
/// much, as before the row (88, PF11737). The truths are integrated apart from the kernel, the foot
/// walked along the walls as they are.
#[test]
fn a_chamfer_runs_on_past_the_side_of_round_and_parabola_and_ellipse() {
    let doc = Document::default();
    let truths = [
        (Fall::Round, 0.5, &[5.330_617, 22.584_715][..]),
        (Fall::Parabola, 0.3, &[5.404_648]),
        (Fall::Ellipse, 0.5, &[5.307_498, 22.446_325]),
    ];
    let mut off = Vec::new();
    for (fall, eps, truths) in truths {
        let body = part(fall, 1.0, eps);
        for (size, &truth) in [1.0, 2.0].into_iter().zip(truths) {
            let made = chamfered(&body, eps, size, &mut PlainCx::new().cx(&doc));
            let removed = made.map(|m| volume(&body) - volume(&m.done.body));
            if !removed.as_ref().is_ok_and(|r| (r - truth).abs() < 5e-5) {
                off.push(format!("{fall:?} {size}: {removed:?}, not {truth}"));
            }
        }
    }
    assert!(off.is_empty(), "{off:#?}");
}
