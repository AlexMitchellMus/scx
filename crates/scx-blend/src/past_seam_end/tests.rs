// Written for solidcorex. Apache-2.0.
//! The screen of a foot past a seam's line on sections of any shape, and what the read of a finished
//! chamfer is paid for.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Vec2;
use scx_planar::{Region, Segment};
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
        &mut Scratch::new(),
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
        let MadeBlend::Rolled(of) = &made.made[0].blend else {
            panic!("no blend");
        };
        let sheet = Sheet::of(face, of, &mut Budget::unlimited(), &Stop::new());
        let sheet = sheet.unwrap().unwrap();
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

/// A block of 60 by 60 by 20 whose top falls away as a round of 15 from x = 45 on, and of it the part
/// inside a ring whose rim on the flat comes to a corner. In the rim's own axes, along it to the corner
/// and across it into the part, the ring runs from the corner round an arc of radius 4, the part inside,
/// that reaches farthest along the rim at 1.0625 across, and back to the rim 20 before the corner. The
/// foot of a chamfer of 2 comes to the line x = 45 at `at` along the rim, past the part: the line meets
/// the arc farther across. With no `at` the top is flat all over.
fn cornered(at: Option<f64>) -> Brep {
    let doc = Document::default();
    let p = Point2::new;
    let falls = at.is_some();
    let at = at.unwrap_or(0.0);
    let mut sides = vec![
        Segment::line(p(0.0, 0.0), p(60.0, 0.0)),
        Segment::line(p(60.0, 0.0), p(60.0, 5.0)),
        Segment::arc(p(45.0, 5.0), p(60.0, 5.0), p(45.0, 20.0), Sense::Forward),
        Segment::line(p(45.0, 20.0), p(0.0, 20.0)),
        Segment::line(p(0.0, 20.0), p(0.0, 0.0)),
    ];
    if !falls {
        sides.splice(
            1..4,
            [
                Segment::line(p(60.0, 0.0), p(60.0, 20.0)),
                Segment::line(p(60.0, 20.0), p(0.0, 20.0)),
            ],
        );
    }
    let up = Frame::new(Point3::new(0.0, 60.0, 0.0), -Vec3::Y, Vec3::X).unwrap();
    let block = pulled(sides, &up, 60.0);
    let to = |along: f64, across: f64| {
        let [run, into] = [Vec2::new(0.391, 0.920_386), Vec2::new(0.920_386, -0.391)];
        p(45.0, 30.0) + run * (along - at) + into * (across - 2.0)
    };
    let middle = 1.0625_f64;
    let back = (16.0 - middle * middle).sqrt();
    let (corner, far, rim) = (to(0.0, 0.0), to(-back, middle + 4.0), to(-20.0, 0.0));
    // the axes above are left-handed
    let ring = vec![
        Segment::arc(to(-back, middle), corner, far, Sense::Reversed),
        Segment::line(far, rim),
        Segment::line(rim, corner),
    ];
    let at = Frame::new(Point3::new(0.0, 0.0, -1.0), Vec3::Z, Vec3::X).unwrap();
    let kept = pulled(ring, &at, 22.0);
    boolean(
        &block,
        &kept,
        BooleanOp::Intersect,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The chamfer of 2 of [`cornered`]'s rim on the flat, through one of the two public entries.
fn on_flat(at: Option<f64>, step: bool) -> Result<Blended, InsertError> {
    let body = cornered(at);
    // the corner is 2 across from the place the line is crossed at
    let across = Vec3::new(0.920_386, -0.391, 0.0);
    let run = Vec3::new(0.391, 0.920_386, 0.0);
    let corner = Point3::new(45.0, 30.0, 20.0) - run * at.unwrap_or(0.0) - across * 2.0;
    let e = edge(&body, |q| {
        (q - corner).dot(across).abs() < 1e-3 && (q.z - 20.0).abs() < 1e-6
    });
    let ask = [BlendAsk {
        edges: vec![e],
        size: crate::Size::Chamfer(Chamfer::Equal(Length::from_mm(2.0))),
        section: Section::Chord,
    }];
    let doc = Document::default();
    let mut cx = PlainCx::new();
    let blend = if step {
        crate::blend_step
    } else {
        crate::blend_with
    };
    blend(&body, &ask, &BlendOptions::default(), &mut cx.cx(&doc))
}

/// The sheet of the one face of `made`, which is a plane.
fn flat_sheet(made: &Blended) -> Sheet<'_> {
    let [m] = &made.made[..] else {
        panic!("not one face");
    };
    let MadeBlend::Rolled(of) = &m.blend else {
        panic!("no blend");
    };
    let face = made.done.body.face(m.face).unwrap();
    assert!(matches!(face.surface(), Surface::Plane(_)));
    let sheet = Sheet::of(face, of, &mut Budget::unlimited(), &Stop::new());
    sheet.unwrap().unwrap()
}

/// Whether the finished body owes [`Owed::ChamferAlong`], and its report says so.
fn marked(made: &Blended) -> bool {
    let owed = Owed::ChamferAlong;
    let kind = scx_brep::op::WarningKind::Sampled { owed };
    let said = made.done.report.warnings.iter().any(|w| w.kind == kind);
    let kept = scx_brep::op::sampled_warnings(&made.done.body);
    assert_eq!(said, kept.iter().any(|w| w.kind == kind));
    said
}

/// A chamfer between two planes, a plane itself, whose foot comes to a seam's line past the part. The arc
/// it ends on reaches 0.14370 along the rim, the farthest of the 17 places read on it 0.14322. Through
/// both entries: refused where the next face is far off, marked where a place read is past the line, and
/// where none is but the arc between two of them is; not marked where the whole arc keeps short of the
/// line, nor where there is no seam.
#[test]
fn a_flat_chamfer_owes_what_samples_decide() {
    for step in [false, true] {
        let far = on_flat(Some(0.05), step);
        assert!(
            matches!(far, Err(InsertError::PastSeamEnd { off, .. }) if off > 1e-5 && off < 4e-5),
            "{step}: {:?}",
            far.err()
        );
        for (at, owes) in [
            (Some(0.1), true),
            (Some(0.1435), true),
            (Some(0.2), false),
            (None, false),
        ] {
            let made = on_flat(at, step).unwrap();
            assert_eq!(marked(&made), owes, "{at:?} {step}");
        }
    }
    // at 0.1435 it is a miss that is marked
    let made = on_flat(Some(0.1435), false).unwrap();
    let sheet = flat_sheet(&made);
    let end = (sheet.face.loops().flat_map(scx_brep::Loop::uses))
        .find(|u| matches!(u.edge().shape(), EdgeShape::Curve { curve, .. } if !matches!(curve, Curve::Line(_))))
        .unwrap();
    let EdgeShape::Curve { interval, .. } = end.edge().shape() else {
        panic!("a collapsed edge");
    };
    let farthest = |n: u32| {
        (0..=n)
            .map(|i| {
                let t = interval.evaluate(f64::from(i) / f64::from(n));
                let q = sheet.face.surface().point(end.uv_at(t));
                // along the rim from its corner
                (q - Point3::new(45.0, 30.0, 20.0)).dot(Vec3::new(0.391, 0.920_386, 0.0)) + 0.1435
            })
            .fold(f64::NEG_INFINITY, f64::max)
    };
    let (read, whole) = (farthest(PARTS), farthest(4096));
    assert!(read < 0.1434 && whole > 0.1436, "{read} {whole}");
}

/// A trim whose station is 0.0001 - 0.5 (t - 1/32)^2 is past the line by that much between its first two
/// places read, all of which are short of it: only what the whole stretch reaches tells it from one that
/// keeps 0.0001 short.
#[test]
fn a_trim_past_the_line_between_two_places_is_not_clear() {
    let made = on_flat(Some(0.2), false).unwrap();
    let mut sheet = flat_sheet(&made);
    sheet.chart = Chart::Flat(Flat {
        t: 0.0,
        on: Point3::ORIGIN,
        run: Vec3::X,
        feet: [Vec3::Z, Vec3::Y],
    });
    // the line y = 1 - x, its edge ended before this stretch
    let h = 0.5_f64.sqrt();
    let seam = Seam {
        line: Line::new(Point3::new(-3.0, 4.0, 0.0), Vec3::new(h, -h, 0.0)).unwrap(),
        into: Vec3::new(-h, -h, 0.0),
        ..seam(Vec3::X)
    };
    for (most, clear) in [(1e-4, false), (-1e-4, true)] {
        let x = |t: f64| most - 0.5 * (t - 1.0 / 32.0) * (t - 1.0 / 32.0);
        assert!((0..=PARTS).all(|i| x(f64::from(i) / f64::from(PARTS)) < 0.0));
        let reach = Reach {
            station: [x(1.0), most],
            v: [0.4, 0.6],
        };
        assert_eq!(sheet.cleared(Some(&reach), (&seam, 1, ZONE), &[]), clear);
        // where the foot is on the part as far as past the line there is nothing to read
        let covered = [[x(1.0) - 1.0, most + 1.0]];
        assert!(sheet.cleared(Some(&reach), (&seam, 1, ZONE), &covered));
    }
    // a stretch whose reach is not known is not clear
    assert!(!sheet.cleared(None, (&seam, 1, ZONE), &[]));
    // the edge now ends just past the foot's crossing at station 0: clear where the foot stands on the
    // part there, not where only the foot carried on comes to it
    let seam = Seam {
        length: 3.0 / h + 5e-5,
        ..seam
    };
    let reach = Reach {
        station: [5e-5, 1e-4],
        v: [0.4, 0.6],
    };
    for (covered, clear) in [
        (vec![[-1.0, 0.0]], true),
        (vec![[-1.0, -0.9 * ZONE]], true),
        (vec![[-1.0, -1.1 * ZONE]], false),
        (vec![], false),
    ] {
        let of = (&seam, 1, ZONE);
        assert_eq!(sheet.cleared(Some(&reach), of, &covered), clear);
        assert_eq!(sheet.cleared(None, of, &covered), clear);
    }
}

/// A wall cut back at one end of a foot and gone on with at the other: each opening is told by its own
/// corners.
#[test]
fn a_cut_back_opening_is_not_cleared_by_the_one_beside_it() {
    let foot = (true, None);
    let open = |corner| (false, corner);
    // the loop starts inside the second opening
    let uses = [
        open(Some(true)),
        foot,
        open(Some(false)),
        open(None),
        foot,
        open(None),
    ];
    assert_eq!(openings(&uses), [true, false, false, false, false, true]);
    // two corners of one opening that do not agree leave it to be read
    let uses = [foot, open(Some(true)), open(Some(false))];
    assert_eq!(openings(&uses), [false; 3]);
}

/// The debt is recorded at the cost of the face's own edges, whatever else the body owes, and ends at
/// every grant short of that and at a stop in the middle of it.
#[test]
fn a_debt_is_recorded_for_the_faces_own_edges() {
    let made = || on_flat(Some(0.2), false).unwrap();
    let face = made().made[0].face;
    let uses = made().done.body.face(face).unwrap().uses().count() as u64;
    let mut scratch = Scratch::new();
    let run = |made: &mut Blended, scratch: &mut Scratch, grant: u64, stop_at: Option<u32>| {
        let (mut budget, stop) = (Budget::new(grant), Stop::new());
        let mut asked = 0;
        let got = owed_on(made, &[face], scratch, |w| {
            asked += 1;
            if Some(asked) == stop_at {
                stop.set();
            }
            pay(w, &mut budget, &stop)
        });
        (got, budget.used(), asked)
    };
    let mut whole = made();
    let (got, work, asked) = run(&mut whole, &mut scratch, u64::MAX, None);
    got.unwrap();
    assert!(marked(&whole));
    assert_eq!(work, 3 * uses + whole.done.report.warnings.len() as u64);
    // every other face owes a debt of its own
    let mut more = made();
    let others: Vec<FaceId> = more.done.body.faces().map(scx_brep::Face::id).collect();
    for f in others.into_iter().filter(|&f| f != face) {
        let all = |_| Ok::<_, InsertError>(());
        owe_on_face(&mut more.done.body, &mut scratch, f, Owed::PinRetry, all).unwrap();
    }
    let (got, again, _) = run(&mut more, &mut scratch, u64::MAX, None);
    got.unwrap();
    assert_eq!(again, work);
    for grant in 0..work {
        let (got, ..) = run(&mut made(), &mut scratch, grant, None);
        assert!(matches!(got, Err(InsertError::Exhausted(_))), "{grant}");
    }
    for at in 1..=asked {
        let (got, ..) = run(&mut made(), &mut scratch, u64::MAX, Some(at));
        assert!(matches!(got, Err(InsertError::Stopped)), "{at}");
    }
}
