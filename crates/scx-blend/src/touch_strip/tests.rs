// Written for solidcorex. Apache-2.0.
//! What reads as the point a shelf's side closes to, and what only looks like it.

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId};
use scx_curve::Curve;
use scx_make::{SewEdge, SewFace, SewSurface, sew};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

use crate::plan::{BlendAsk, Character, character};

/// A block under a floor `z = 0` for `x < 0` and, over `0 <= x <= 1`, two roofs that meet along
/// `y = 0` in the floor carried on: `z = y^2` for `y > 0`, `z = y^2 - turn y (1/2 - x)` for `y < 0`.
/// Two sides at `x = 0` stand between the floor and the roofs, both of no height at the origin. The
/// roofs run smoothly into each other at the middle of the line, `x = 1/2`, whatever `turn` is; at
/// the origin the second rises from the floor by `turn / 2`, and only with `turn` 0 are the three
/// tangent there. (Polynomial, and linear in `x` to be a ruled face.) All of it `w` times as wide in
/// `y`: the second roof then rises by `turn / 2w`, and both bend `1 / w^2` as much.
/// And all of it moved `aside` along `x`, which turns nothing.
fn roofs(aside: f64, w: f64, turn: f64) -> Brep {
    let p = |x: f64, y: f64, z: f64| Point3::new(x + aside, w * y, z);
    let line = |a, b| SewEdge::Line { a, b };
    // the roofs' ends at `x`, out from the line: `z = t^2 + s t` over `y = t` or `-t`
    let rib = |x: f64, y: f64| {
        let s = if y < 0.0 { turn * (0.5 - x) } else { 0.0 };
        SewEdge::Chain {
            degree: 2,
            ctrl: vec![p(x, 0.0, 0.0), p(x, 0.5 * y, 0.5 * s), p(x, y, 1.0 + s)].into(),
        }
    };
    let flat = |edges: Vec<SewEdge>| SewFace {
        loops: vec![edges],
        surface: SewSurface::Plane,
        probe: None,
    };
    let o = p(0.0, 0.0, 0.0);
    let far = p(1.0, 0.0, 0.0);
    let top = |x: f64, y: f64| rib(x, y).ends().unwrap().1;
    let roof = |y: f64| {
        let [a, b] = [rib(0.0, y), rib(1.0, y)];
        let mut edges = vec![
            line(o, far),
            b.clone(),
            line(top(1.0, y), top(0.0, y)),
            a.reversed(),
        ];
        if y < 0.0 {
            edges = edges.iter().rev().map(SewEdge::reversed).collect();
        }
        let (q, slope) = (p(0.5, 0.5 * y, 0.25), Vec3::new(0.0, -y / w, 1.0));
        SewFace {
            loops: vec![edges],
            surface: SewSurface::Ruled { a, b },
            probe: Some((q, slope)),
        }
    };
    let (sw, se) = (p(-1.0, -1.0, 0.0), p(0.0, -1.0, 0.0));
    let (nw, ne) = (p(-1.0, 1.0, 0.0), p(0.0, 1.0, 0.0));
    let foot = |x: f64, y: f64| p(x, y, -1.0);
    let faces = [
        flat(vec![
            line(sw, se),
            line(se, o),
            line(o, ne),
            line(ne, nw),
            line(nw, sw),
        ]),
        flat(vec![rib(0.0, 1.0), line(top(0.0, 1.0), ne), line(ne, o)]),
        flat(vec![
            line(o, se),
            line(se, top(0.0, -1.0)),
            rib(0.0, -1.0).reversed(),
        ]),
        roof(1.0),
        roof(-1.0),
        flat(vec![
            line(foot(-1.0, -1.0), foot(-1.0, 1.0)),
            line(foot(-1.0, 1.0), foot(1.0, 1.0)),
            line(foot(1.0, 1.0), foot(1.0, -1.0)),
            line(foot(1.0, -1.0), foot(-1.0, -1.0)),
        ]),
        flat(vec![
            line(foot(-1.0, -1.0), sw),
            line(sw, nw),
            line(nw, foot(-1.0, 1.0)),
            line(foot(-1.0, 1.0), foot(-1.0, -1.0)),
        ]),
        flat(vec![
            line(foot(1.0, -1.0), foot(1.0, 1.0)),
            line(foot(1.0, 1.0), top(1.0, 1.0)),
            rib(1.0, 1.0).reversed(),
            rib(1.0, -1.0),
            line(top(1.0, -1.0), foot(1.0, -1.0)),
        ]),
        flat(vec![
            line(foot(1.0, 1.0), foot(-1.0, 1.0)),
            line(foot(-1.0, 1.0), nw),
            line(nw, ne),
            line(ne, top(0.0, 1.0)),
            line(top(0.0, 1.0), top(1.0, 1.0)),
            line(top(1.0, 1.0), foot(1.0, 1.0)),
        ]),
        flat(vec![
            line(foot(-1.0, -1.0), foot(1.0, -1.0)),
            line(foot(1.0, -1.0), top(1.0, -1.0)),
            line(top(1.0, -1.0), top(0.0, -1.0)),
            line(top(0.0, -1.0), se),
            line(se, sw),
            line(sw, foot(-1.0, -1.0)),
        ]),
    ];
    let doc = Document::default();
    sew(&faces, Length::from_mm(1e-6 * w), &PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The edge between two points.
fn between(b: &Brep, ends: [Point3; 2]) -> EdgeId {
    let at = |p: Point3, q: Point3| (p - q).length() < 1e-9;
    let [p, q] = ends;
    b.edges()
        .find(|e| {
            let (s, t) = (e.start().point(), e.end().point());
            (at(s, p) && at(t, q)) || (at(s, q) && at(t, p))
        })
        .unwrap()
        .id()
}

/// Two roofs that run into each other at the middle of their line and stand up off the floor at
/// its end leave the second rim no cusp there, however the edges read at their middles, and however
/// tight the roofs bend: a hundredth as wide, a rise of 5.7 degrees is within what the normal of so
/// tight a roof may turn over the distance its foot may be off (review 1363L), and is a corner.
///
/// Nor does a recorded accuracy make one of it: it says where the edge is, not how it runs (review
/// 1365A). Nor how far off it stands: the rounding the edges are read with grows with their
/// coordinates, here to more than the corners turn (review 1366S).
#[test]
fn a_rim_that_leaves_its_upright_at_an_angle_is_no_cusp() {
    let doc = Document::default();
    let near = [
        (1.0, 0.5, false),
        (1.0, 1e-3, false),
        (1.0, 2e-5, false),
        (1.0, 0.0, true),
        (0.01, 0.006, false),
        (0.01, 0.002, false),
        (0.01, 1.6e-4, false),
        (0.01, 8e-5, false),
        (0.01, 0.0, true),
    ]
    .map(|(w, turn, wanted)| (0.0, w, turn, wanted));
    let moved = [0.0, 1e5, 1e6, 1e7, 1e8].into_iter().flat_map(|aside| {
        [(1.0, 2e-6), (0.01, 2e-6), (1.0, 0.0), (0.01, 0.0)]
            .map(|(w, turn)| (aside, w, turn, turn == 0.0))
    });
    for (aside, w, turn, wanted) in near.into_iter().chain(moved) {
        let at = |x: f64, y: f64, z: f64| Point3::new(x + aside, y, z);
        let o = at(0.0, 0.0, 0.0);
        let plain = roofs(aside, w, turn);
        let second = between(&plain, [o, at(0.0, -w, 1.0 + 0.5 * turn)]);
        for recorded in [None, Some(1e-6), Some(9e-6)] {
            let mut d = plain.edit();
            d.edge_mut(second).unwrap().accuracy = recorded.map(|r| {
                std::sync::Arc::new(Recorded {
                    acc: Accuracy::new(Length::from_mm(r)).unwrap(),
                    basis: Basis::Measured,
                })
            });
            let b = d.finish(&doc).unwrap().0;
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let touch = between(&b, [o, at(1.0, 0.0, 0.0)]);
            assert_eq!(
                character(&b, touch, 0.1, &mut budget, &stop),
                Ok(Character::Smooth),
                "{aside} {w} {turn}: at its middle"
            );
            for rim in [between(&b, [o, at(0.0, w, 1.0)]), second] {
                let ask = BlendAsk {
                    edges: vec![rim],
                    size: crate::Size::Radius(Length::from_mm(0.1)),
                    section: Section::Circle,
                };
                let found = super::lines(&b, &[ask], &mut budget, &stop).unwrap();
                assert_eq!(
                    !found.is_empty(),
                    wanted,
                    "{aside} {w} {turn} {recorded:?}: {found:?}"
                );
            }
        }
    }
}

/// The asks of one rim of `roofs(0, 1, 0)`, and the body.
fn touching() -> (Brep, Vec<BlendAsk>) {
    let b = roofs(0.0, 1.0, 0.0);
    let rim = between(&b, [Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 1.0, 1.0)]);
    let ask = BlendAsk {
        edges: vec![rim],
        size: crate::Size::Radius(Length::from_mm(0.1)),
        section: Section::Circle,
    };
    (b, vec![ask])
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

/// The sewing of `opened` as it was opened, under `limit` units: the body, or the error, and the units
/// used.
fn sewn(
    opened: &super::Opened,
    limit: u64,
    stop: &Stop,
) -> (Result<Brep, crate::InsertError>, u64) {
    let mut budget = Budget::new(limit);
    let mut on = super::Sewing::of(&opened.body, &mut budget, stop);
    for s in &opened.strips {
        match s.sewn(&mut on) {
            Ok(()) => {}
            Err(super::Unsewn::Cut(e)) => return (Err(e), budget.used()),
            Err(super::Unsewn::Refused) => return (Err(s.refused.clone()), budget.used()),
        }
    }
    let body = on.d.finish(&Document::default()).unwrap().0;
    (Ok(body), budget.used())
}

/// A line opened and sewn with no blend between is the body it was. Each walk is paid for before it is
/// made: a grant one short ends in the sewing's last, and a stop ends it at the first.
#[test]
fn an_opened_line_sews_up_to_the_body_it_was() {
    let (b, asks) = touching();
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = plain.cx(&doc);
    let stop = Stop::new();
    let lines = super::lines(&b, &asks, &mut Budget::unlimited(), &stop).unwrap();
    let mut budget = Budget::unlimited();
    let opened = super::open(&b, &lines, &mut budget, &cx).unwrap();
    let work = budget.used();
    assert_ne!(counts(&opened.body), counts(&b));
    for limit in [0, work / 2, work - 1] {
        let got = super::open(&b, &lines, &mut Budget::new(limit), &cx);
        assert!(
            matches!(got, Err(crate::InsertError::Exhausted(_))),
            "{limit} of {work}"
        );
    }
    let (out, work) = sewn(&opened, u64::MAX, &stop);
    assert_eq!(counts(&out.unwrap()), counts(&b));
    assert!(sewn(&opened, work, &stop).0.is_ok());
    for limit in [0, work / 2, work - 1] {
        let (got, used) = sewn(&opened, limit, &stop);
        assert!(
            matches!(got, Err(crate::InsertError::Exhausted(_))) && used > limit,
            "{limit} of {work}"
        );
    }
    stop.set();
    let (got, used) = sewn(&opened, u64::MAX, &stop);
    assert!(matches!(got, Err(crate::InsertError::Stopped)) && used == 0);
}

/// Many asked edges, none on a touch line: the walk over their ends is charged and polled, and
/// costs one unit for every 64.
#[test]
fn a_dense_miss_is_paid_for() {
    const SIDES: u32 = 200;
    let doc = Document::default();
    let at = |k: u32| {
        let a = std::f64::consts::TAU * f64::from(k % SIDES) / f64::from(SIDES);
        scx_num::vector2d::Point2::new(50.0 * scx_num::fmath::cos(a), 50.0 * scx_num::fmath::sin(a))
    };
    let sides = (0..SIDES)
        .map(|k| scx_planar::Segment::line(at(k), at(k + 1)))
        .collect();
    let region = scx_planar::Region::new(sides, vec![], doc.resolution()).unwrap();
    let frame = scx_num::frame::Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let over = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
    let mut plain = PlainCx::new();
    let made = scx_make::extrude(&region, &frame, over, &mut plain.cx(&doc)).unwrap();
    let asks = [BlendAsk {
        edges: made.body.edges().map(scx_brep::Edge::id).collect(),
        size: crate::Size::Radius(Length::from_mm(0.1)),
        section: Section::Circle,
    }];
    let run = |limit: u64, stop: &Stop| {
        let mut budget = Budget::new(limit);
        let got = super::lines(&made.body, &asks, &mut budget, stop);
        (got.map(|l| l.len()), budget.used())
    };
    let stop = Stop::new();
    let units = 2 * 3 * u64::from(SIDES) / 64;
    assert_eq!(run(u64::MAX, &stop), (Ok(0), units));
    assert!(matches!(
        run(units - 1, &stop).0,
        Err(crate::InsertError::Exhausted(_))
    ));
    stop.set();
    assert!(matches!(
        run(u64::MAX, &stop).0,
        Err(crate::InsertError::Stopped)
    ));
}

/// Whether `curve`'s points at `s` and `t` are one end, `None` where that is refused, under `limit`
/// units; and the units used.
fn one(
    curve: &Curve,
    [s, t]: [f64; 2],
    limit: u64,
    stop: &Stop,
) -> (Result<Option<bool>, crate::InsertError>, u64) {
    let (b, _) = touching();
    let strip = super::Strip {
        curve: curve.clone(),
        layers: Vec::new(),
        split: Vec::new(),
        pairs: Vec::new(),
        refused: crate::InsertError::Full,
    };
    let mut budget = Budget::new(limit);
    let got = match strip.one(&mut super::Sewing::of(&b, &mut budget, stop), s, t) {
        Ok(one) => Ok(Some(one)),
        Err(super::Unsewn::Refused) => Ok(None),
        Err(super::Unsewn::Cut(e)) => Err(e),
    };
    (got, budget.used())
}

/// Two ends are one by the line between them, not by how near they are: a circle all but closed has
/// its ends at one point and all of itself between them. Exactly the resolution stays.
#[test]
fn ends_are_one_only_with_nothing_between_them() {
    let stop = Stop::new();
    let one = |curve: Curve, s: f64, t: f64| one(&curve, [s, t], u64::MAX, &stop).0.unwrap();
    let frame = scx_num::frame::Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let round = Curve::Circle(
        scx_curve::Circle::new(frame, Length::from_mm(5.0), scx_num::frame::Sense::Forward)
            .unwrap(),
    );
    let turn = std::f64::consts::TAU;
    assert_eq!(one(round.clone(), 0.0, turn - 1e-7), Some(false));
    assert_eq!(one(round.clone(), 0.0, 1e-7), Some(true));
    // 5 across: 2e-6 of an angle is the resolution
    assert_eq!(one(round.clone(), 0.0, 1.9e-6), Some(true));
    assert_eq!(one(round.clone(), 0.0, 2.1e-6), Some(false));
    assert_eq!(one(round, 1.0, 1.0), Some(true));
}

/// A line of 16,384 spans: ends apart are told by their points alone, near ones with no more than a
/// few spans between them by those, and near ones with many are refused with none read. What is read
/// is paid for first, and the stop asked.
#[test]
fn a_dense_line_is_not_read_through() {
    const SPANS: u32 = 16_384;
    let dense = |long: f64| {
        let at = |i: u32| f64::from(i) / f64::from(SPANS);
        let mut knots = vec![0.0];
        knots.extend((0..=SPANS).map(at));
        knots.push(1.0);
        let points = (0..=SPANS).map(|i| [long * at(i), 0.0, 0.0]).collect();
        let knots = scx_nurbs::KnotVector::new(1, knots).unwrap();
        Curve::Nurbs(std::sync::Arc::new(
            scx_nurbs::NurbsCurve::new(knots, points, None).unwrap(),
        ))
    };
    let stop = Stop::new();
    let long = dense(1.0);
    assert_eq!(one(&long, [0.0, 1.0], 1, &stop), (Ok(Some(false)), 1));
    assert_eq!(
        one(&long, [0.5, 0.5 + 9e-6], 65, &stop),
        (Ok(Some(true)), 65)
    );
    assert!(matches!(
        one(&long, [0.5, 0.5 + 9e-6], 64, &stop).0,
        Err(crate::InsertError::Exhausted(_))
    ));
    // all of it thinner than the resolution
    assert_eq!(one(&dense(5e-6), [0.0, 1.0], 1, &stop), (Ok(None), 1));
    stop.set();
    for t in [1.0, 0.5 + 9e-6] {
        let got = one(&long, [0.5, t], u64::MAX, &stop);
        assert!(matches!(got, (Err(crate::InsertError::Stopped), 0)), "{t}");
    }
}

/// An end cut short of its vertex raises what the vertex records, though it stays that vertex's; one
/// whose distance is not bounded refuses the strip. An end nothing moved is not asked.
#[test]
fn a_moved_end_is_covered_or_the_strip_is_refused() {
    const CUT: f64 = 1e-3;
    let (b, _) = touching();
    let stop = Stop::new();
    let far = Point3::new(1.0, 0.0, 0.0);
    let line = between(&b, [Point3::new(0.0, 0.0, 0.0), far]);
    let edge = b.edge(line).unwrap();
    let scx_brep::EdgeShape::Curve { interval, .. } = edge.shape() else {
        panic!("a line")
    };
    let whole = *interval;
    let (cut, v) = if edge.end().point() == far {
        (
            [whole.min(), whole.max() - CUT * whole.length()],
            edge.end().id(),
        )
    } else {
        (
            [whole.min() + CUT * whole.length(), whole.max()],
            edge.start().id(),
        )
    };
    let cut = scx_num::extent1d::Extent1d::new(cut[0], cut[1]).unwrap();
    // what the vertex records after, where it stands `aside`; `None` where that is refused
    let run = |over: scx_num::extent1d::Extent1d, aside: f64| {
        let mut budget = Budget::unlimited();
        let mut on = super::Sewing::of(&b, &mut budget, &stop);
        on.d.vertex_mut(v).unwrap().point = Point3::new(aside, 0.0, 0.0);
        let done = on.narrow(line, over).and_then(|()| on.cover());
        match done {
            Ok(()) => {
                Some((on.d.vertex(v).unwrap().accuracy()).map_or(0.0, |r| r.acc.length().mm()))
            }
            Err(super::Unsewn::Refused) => None,
            Err(super::Unsewn::Cut(e)) => panic!("{e:?}"),
        }
    };
    let had = b
        .vertex(v)
        .unwrap()
        .accuracy()
        .map_or(0.0, |r| r.acc.length().mm());
    assert!(had < CUT);
    let raised = run(cut, 1.0).unwrap();
    assert!((raised - CUT).abs() < 1e-9, "{raised}");
    assert_eq!(run(cut, 1e200), None);
    assert_eq!(run(whole, 1e200), Some(had));
}
