// Written for solidcorex. Apache-2.0.
//! Chamfers by sides (two distances, a distance and an angle) where a rim runs into a post's
//! foot (row `PF889`, the pin's #24756): built in two turns, the convex edges first, whatever
//! the sizes, as chamfers of one distance are (row `PF36`).
//!
//! The slot of #24691: a bar 10 high with half round ends of radius `R = 10` about `(±25, 0)`,
//! and a post of the same radius on its right end, to `z = 20`. The top's rims `y = ±10` run
//! tangentially into the post's foot, the half circle of radius 10 about `(25, 0)` at `z = 10`,
//! so at `(25, ±10, 10)` the top closes to a cusp between a convex edge and the concave foot.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_4, PI};

use scx_blend::{
    BlendAsk, BlendOptions, Blended, Chamfer, InsertError, SetBack, SetbackWhy, Size, blend_with,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, sampled_warnings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};
use scx_testkit::relations::{self as rel, Map};

const R: f64 = 10.0;

/// The volume at `1` along the top and `1` on the other faces, hand derived (#24691's case).
const EQUAL: f64 = 16_230.653_924_441;

/// The two rims, the left arc, then the foot: their middles.
const MIDDLES: [Point3; 4] = [
    Point3::new(0.0, R, R),
    Point3::new(-35.0, 0.0, R),
    Point3::new(0.0, -R, R),
    Point3::new(15.0, 0.0, R),
];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn extrude(segs: Vec<Segment>, z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(z0), mm(z1)), &doc)
        .unwrap()
        .body
}

/// `f` in a context of its own.
fn within<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn union(a: &Brep, b: &Brep) -> Brep {
    within(|cx| boolean(a, b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The slot and its post, the post's outline `post`: a bar with a half round left end, joined
/// with the post standing on the ground, whose outer half is the slot's right end.
fn slot_with(post: Vec<Segment>) -> Brep {
    let q = Point2::new;
    let bar = extrude(
        vec![
            Segment::line(q(-25.0, -R), q(25.0, -R)),
            Segment::line(q(25.0, -R), q(25.0, R)),
            Segment::line(q(25.0, R), q(-25.0, R)),
            Segment::arc(q(-25.0, 0.0), q(-25.0, R), q(-25.0, -R), Sense::Forward),
        ],
        0.0,
        R,
    );
    union(&bar, &extrude(post, 0.0, 2.0 * R))
}

/// The slot and its post, the post's seam down its far side from top to bottom.
fn slot_and_post() -> Brep {
    slot_with(vec![Segment::circle(
        Point2::new(25.0, 0.0),
        R,
        Sense::Forward,
    )])
}

/// The edge with its middle at `at`.
fn edge_at(body: &Brep, at: Point3) -> EdgeId {
    let off = |e: scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => (curve.point(interval.mid()) - at).length(),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    let e = body.edges().find(|e| off(*e) < 1e-6);
    e.unwrap_or_else(|| panic!("no edge at {at:?}")).id()
}

/// The slot's top: the face a rim and the foot both bound.
fn top(body: &Brep, map: &Map) -> FaceId {
    let faces = |p: Point3| -> Vec<FaceId> {
        let e = edge_at(body, map.point(p));
        body.edge(e).unwrap().fins().map(|f| f.face).collect()
    };
    let foot = faces(MIDDLES[3]);
    let rim = faces(MIDDLES[0]);
    *rim.iter().find(|f| foot.contains(f)).unwrap()
}

/// One ask of the edges at `middles`, `size` given the top.
fn ask(body: &Brep, map: &Map, middles: &[Point3], size: impl Fn(FaceId) -> Chamfer) -> BlendAsk {
    BlendAsk {
        edges: middles
            .iter()
            .map(|&p| edge_at(body, map.point(p)))
            .collect(),
        size: Size::Chamfer(size(top(body, map))),
        section: Section::Chord,
    }
}

/// `d` along the top, `h` on the other face.
fn sides(d: f64, h: f64) -> impl Fn(FaceId) -> Chamfer {
    move |along| Chamfer::Distances {
        first: mm(d),
        second: mm(h),
        along,
    }
}

fn run(body: &Brep, asks: &[BlendAsk], opts: &BlendOptions) -> Result<Blended, InsertError> {
    within(|cx| blend_with(body, asks, opts, cx))
}

fn mass(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// A solid under the contract with nothing Sampled, of the expected counts and volume.
fn judge(name: &str, body: &Brep, v: f64) {
    within(|cx| {
        let report = scx_check::check(body, cx, Scope::Import).unwrap();
        assert_eq!(report.class, Class::Solid, "{name}: {report:?}");
        scx_check::contract(body, cx, Contacts::Refused).unwrap();
    });
    assert!(sampled_warnings(body).is_empty(), "{name}");
    let counts = (
        body.faces().count(),
        body.edges().count(),
        body.vertices().count(),
    );
    assert_eq!(counts, (11, 25, 16), "{name}");
    let got = mass(body);
    assert!((got - v).abs() < 1e-9 * v, "{name}: {got}, {v}");
}

/// `f` integrated over `[a, b]` by Simpson's rule.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    let n = 2000;
    let h = (b - a) / f64::from(n);
    let inner: f64 = (1..n)
        .map(|i| f64::from(2 + 2 * (i % 2)) * f(a + h * f64::from(i)))
        .sum();
    h / 3.0 * (f(a) + inner + f(b))
}

/// The volume with `d` along the top and `h` on the other faces, from the shape alone: the
/// rims' and left arc's bevels off the slot, each a plane or a cone, run on to the post (the
/// convex edges first), then the foot's cone filled in above what they leave.
fn truth(d: f64, h: f64) -> f64 {
    // the rims' bevels beyond the post's axis, where the post covers them: half a disc's width
    // at each y is sqrt(R² - y²), with y = R sin t
    let covered = simpson(
        |t| {
            let (s, c) = (fmath::sin(t), fmath::cos(t));
            h * (R * s - (R - d)) / d * R * R * c * c
        },
        fmath::asin((R - d) / R),
        0.5 * PI,
    );
    // the slot without the post's disc, 50 long between the axes: the rims' prisms go, and the
    // half turn of the same triangle about the left axis (Pappus)
    let slot = 50.0 * 2.0 * R * R + 0.5 * PI * R * R * R
        - 50.0 * d * h
        - PI * (R - d / 3.0) * 0.5 * d * h
        - (0.5 * PI * R * R * R - 2.0 * covered);
    // the foot's cone over the half disc towards the slot, above the bevels: at height `u` over
    // the top, the half ring from R to s, less its two parts past the bevel's planes |y| = Y
    let foot = simpson(
        |u| {
            let s = R + d * (1.0 - u / h);
            let y = R - d * (u + h) / h;
            let cap =
                |r: f64| 0.5 * (r * r * fmath::acos(y / r) - y * (r * r - y * y).max(0.0).sqrt());
            0.5 * PI * (s * s - R * R) - 2.0 * (cap(s) - cap(R))
        },
        0.0,
        h,
    );
    2.0 * PI * R * R * R + slot + foot
}

/// The pin's `chamfers_by_sides_turn_over_where_a_rim_runs_into_a_post_foot` (#24756): the
/// right-angle wedges make 1/1 and 1 at 45 degrees the chamfer of 1.
#[test]
fn sides_that_match_an_equal_chamfer_are_that_chamfer() {
    assert!((truth(1.0, 1.0) - EQUAL).abs() < 1e-9 * EQUAL);
    let (body, at) = (slot_and_post(), Map::IDENTITY);
    let angle = |along| Chamfer::DistanceAngle {
        distance: mm(1.0),
        angle: FRAC_PI_4,
        along,
    };
    let asks = [
        (
            "equal",
            ask(&body, &at, &MIDDLES, |_| Chamfer::Equal(mm(1.0))),
        ),
        ("distances", ask(&body, &at, &MIDDLES, sides(1.0, 1.0))),
        ("angle", ask(&body, &at, &MIDDLES, angle)),
    ];
    for (name, ask) in asks {
        let out = run(&body, &[ask], &BlendOptions::default()).unwrap();
        judge(name, &out.done.body, EQUAL);
        assert_eq!(out.made.len(), 4, "{name}");
        assert!(out.made.iter().all(|m| m.ask() == 0), "{name}");
    }
}

/// Unequal distances on both sides of equal, and just off it: the closed form, each a distance
/// and an angle too, and one step is the convex edges chamfered first and the foot after.
#[test]
fn unequal_sides_keep_their_first_face_through_the_turns() {
    let (body, at) = (slot_and_post(), Map::IDENTITY);
    let opts = BlendOptions::default();
    for (d, h) in [
        (1.0, 0.5),
        (0.5, 1.0),
        (2.0, 1.0),
        (1.0, 2.0),
        (1.0, 0.999),
        (0.999, 1.0),
    ] {
        let name = format!("{d} / {h}");
        let v = truth(d, h);
        let one = run(&body, &[ask(&body, &at, &MIDDLES, sides(d, h))], &opts).unwrap();
        judge(&name, &one.done.body, v);
        let first = ask(&body, &at, &MIDDLES[..3], sides(d, h));
        let first = run(&body, &[first], &opts).unwrap().done.body;
        // the top is what the foot and the first turn's top keep in common, by its id
        let foot = BlendAsk {
            edges: vec![edge_at(&first, MIDDLES[3])],
            size: Size::Chamfer(sides(d, h)(top(&body, &at))),
            section: Section::Chord,
        };
        let hand = run(&first, &[foot], &opts).unwrap().done.body;
        assert_eq!(
            scx_record::encode(&one.done.body).unwrap(),
            scx_record::encode(&hand).unwrap(),
            "{name}"
        );
        let angle = |along| Chamfer::DistanceAngle {
            distance: mm(d),
            angle: fmath::atan2(h, d),
            along,
        };
        let angled = run(&body, &[ask(&body, &at, &MIDDLES, angle)], &opts).unwrap();
        judge(&format!("{name} by angle"), &angled.done.body, v);
    }
    // the sides are told apart
    assert!((truth(1.0, 0.5) - truth(0.5, 1.0)).abs() > 1e-5 * EQUAL);
}

/// Every order of the edges, one ask or one each, on the part as it is, mirrored and turned.
#[test]
fn the_order_asked_and_the_place_change_nothing() {
    let part = slot_and_post();
    let (d, h) = (1.0, 0.5);
    let v = truth(d, h);
    for m in [Map::IDENTITY, rel::mirrored(), rel::turned()] {
        let body = rel::moved(&part, &m).unwrap();
        let mut back = MIDDLES;
        back.reverse();
        for (k, middles) in [MIDDLES, back].iter().enumerate() {
            let name = format!("{} {k}", m.name);
            let whole = [ask(&body, &m, middles, sides(d, h))];
            let each = middles.map(|p| ask(&body, &m, &[p], sides(d, h)));
            for asks in [&whole[..], &each[..]] {
                let out = run(&body, asks, &BlendOptions::default()).unwrap();
                judge(&name, &out.done.body, v);
                assert_eq!(out.made.len(), 4, "{name}");
                // the rims' chain names its first ask, and the foot, built second, its own
                for f in &out.made {
                    let foot = f.edge() == edge_at(&body, m.point(MIDDLES[3]));
                    let at = |p| middles.iter().position(|&q| q == p).unwrap();
                    let first = MIDDLES[..3].iter().map(|&p| at(p)).min().unwrap();
                    let own = if foot { at(MIDDLES[3]) } else { first };
                    assert_eq!(f.ask(), if asks.len() == 1 { 0 } else { own }, "{name}");
                }
            }
        }
    }
}

/// Sizes of each edge's own, with the first distance named on the other face for the foot: the
/// post's wall, so the same solid.
#[test]
fn the_first_face_may_be_the_wall() {
    let (body, at) = (slot_and_post(), Map::IDENTITY);
    let (d, h) = (1.0, 0.5);
    let rims = ask(&body, &at, &MIDDLES[..3], sides(d, h));
    let foot = edge_at(&body, MIDDLES[3]);
    let on = top(&body, &at);
    let wall = body.edge(foot).unwrap().fins().map(|f| f.face);
    let wall = wall.into_iter().find(|f| *f != on).unwrap();
    let foot = BlendAsk {
        edges: vec![foot],
        size: Size::Chamfer(sides(h, d)(wall)),
        section: Section::Chord,
    };
    let out = run(&body, &[rims, foot], &BlendOptions::default()).unwrap();
    judge("wall", &out.done.body, truth(d, h));
}

/// A first distance on a face that is not the edge's is refused by name, in the second turn too.
#[test]
fn a_first_face_the_foot_does_not_bound_is_refused() {
    let (body, at) = (slot_and_post(), Map::IDENTITY);
    let rims = ask(&body, &at, &MIDDLES[..3], sides(1.0, 1.0));
    let left = edge_at(&body, MIDDLES[1]);
    let on = top(&body, &at);
    let other = body.edge(left).unwrap().fins().map(|f| f.face);
    let other = other.into_iter().find(|f| *f != on).unwrap();
    let foot = BlendAsk {
        edges: vec![edge_at(&body, MIDDLES[3])],
        size: Size::Chamfer(sides(1.0, 1.0)(other)),
        section: Section::Chord,
    };
    let err = run(&body, &[rims, foot], &BlendOptions::default()).unwrap_err();
    assert!(format!("{err:?}").contains("NotAlong"), "{err:?}");
}

/// What the turns do not take (a round or a setback asked with the chamfers) is refused at the
/// cusp, never built as a Mixed corner: that corner's concave bevel is not cut by the convex
/// one, so its volume was wrong.
#[test]
fn chamfers_asked_with_a_round_or_a_setback_are_refused_at_the_cusp() {
    let (body, at) = (slot_and_post(), Map::IDENTITY);
    for size in [sides(1.0, 1.0)(top(&body, &at)), Chamfer::Equal(mm(1.0))] {
        let chamfers = ask(&body, &at, &MIDDLES, |_| size);
        let round = BlendAsk {
            edges: vec![edge_at(&body, Point3::new(15.0, 0.0, 2.0 * R))],
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        };
        let rim = chamfers.edges[0];
        let setback = BlendOptions {
            setbacks: vec![SetBack {
                edge: rim,
                vertex: None,
                distance: mm(2.0),
            }],
            ..BlendOptions::default()
        };
        for (asks, opts) in [
            (vec![chamfers.clone(), round], BlendOptions::default()),
            (vec![chamfers], setback),
        ] {
            let err = run(&body, &asks, &opts).unwrap_err();
            assert!(matches!(err, InsertError::RailsCross { .. }), "{err:?}");
        }
    }
}

/// Where a turn is refused (here the post's seam comes down to the cusp, a fourth edge there),
/// its refusal is the answer: the chamfers are not built together instead, which is the wrong
/// solid (`bug:turned-over-chamfers-at-a-seam-built-together`). It is the first turn that is
/// refused: the rims and the arc alone are refused the same way (row PF915).
#[test]
fn a_refused_turn_is_refused() {
    let (q, c) = (Point2::new, Point2::new(25.0, 0.0));
    let body = slot_with(vec![
        Segment::arc(c, q(25.0, -R), q(25.0, R), Sense::Forward),
        Segment::arc(c, q(25.0, R), q(25.0, -R), Sense::Forward),
    ]);
    let at = Map::IDENTITY;
    for size in [sides(1.0, 1.0)(top(&body, &at)), Chamfer::Equal(mm(1.0))] {
        for middles in [&MIDDLES[..], &MIDDLES[..3]] {
            let asks = [ask(&body, &at, middles, |_| size)];
            let err = run(&body, &asks, &BlendOptions::default()).unwrap_err();
            assert!(
                matches!(
                    err,
                    InsertError::ViaSetback {
                        why: SetbackWhy::Crowded,
                        ..
                    }
                ),
                "{err:?}"
            );
        }
    }
}
