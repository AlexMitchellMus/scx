// Written for solidcorex. Apache-2.0.
//! A post on a floor beside the corner of two walls, and the walls' upright inside edge blended until
//! the fill runs into the post (row `PF10803`): the post keeps its place and the fill stops at it.
//!
//! The room's floor is z = 0 for x, y in 0..30, its walls 10 high and 4 thick at x < 0 and y < 0; the
//! edge blended is x = y = 0. The posts are square, so what the fill adds is read off its plan. A
//! chamfer of 4 fills x + y < 4; a round of 8 fills what lies outside the disc r 8 about (8, 8).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{
    BlendAsk, BlendOptions, Blended, Chamfer, InsertError, KeepError, Size, blend, blend_step,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

use crate::keep_features::spandrel;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The box from `o` to `p`.
fn block(o: [f64; 3], p: [f64; 3]) -> Brep {
    let at = Point3::new(o[0], o[1], o[2]);
    let frame = Frame::new(at, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let size = [0, 1, 2].map(|i| mm(p[i] - o[i]));
    made::block(&frame, size, &Document::default())
        .unwrap()
        .body
}

fn joined(parts: &[Brep]) -> Brep {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let mut all = parts[0].clone();
    for p in &parts[1..] {
        all = boolean(&all, p, BooleanOp::Union, &mut plain.cx(&doc))
            .unwrap()
            .body;
    }
    all
}

/// The room with `posts` on its floor.
fn room(posts: &[Brep]) -> Brep {
    let mut parts = vec![
        block([-4.0, -4.0, -4.0], [30.0, 30.0, 0.0]),
        block([-4.0, -4.0, -4.0], [0.0, 30.0, 10.0]),
        block([-4.0, -4.0, -4.0], [30.0, 0.0, 10.0]),
    ];
    parts.extend_from_slice(posts);
    joined(&parts)
}

/// The room alone.
const ROOM: f64 = 34.0 * 34.0 * 14.0 - 30.0 * 30.0 * 10.0;

/// The edge whose middle is `q`.
fn pick(b: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    let there = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => (curve.point(interval.mid()) - q).length() < 1e-6,
        EdgeShape::Collapsed => false,
    };
    b.edges().find(there).expect("an edge there").id()
}

/// The edge through `q` blended: one sound solid.
fn blended(b: &Brep, q: [f64; 3], size: f64, section: Section) -> Result<Blended, InsertError> {
    edge_blended(b, pick(b, q), size, section)
}

fn edge_blended(b: &Brep, e: EdgeId, size: f64, section: Section) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let size = match section {
        Section::Chord => Size::Chamfer(Chamfer::Equal(mm(size))),
        _ => Size::Radius(mm(size)),
    };
    let ask = BlendAsk {
        edges: vec![e],
        size,
        section,
    };
    let out = blend(b, &[ask], &mut PlainCx::new().cx(&doc))?;
    let report = scx_check::check(&out.done.body, &mut PlainCx::new().cx(&doc), Scope::Full);
    let report = report.unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    Ok(out)
}

fn assert_volume(b: &Brep, want: f64) {
    let v = volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!(
        (v - want).abs() <= 1e-9 * want,
        "volume {v}, expected {want}"
    );
}

const CORNER: [f64; 3] = [0.0, 0.0, 5.0];

/// A post over 1..5 x 1..5: the chamfer's fill meets it in the triangle 1 < x, 1 < y, x + y < 4.
#[test]
fn a_chamfered_corner_stops_at_a_post() {
    for top in [14.0, 10.0, 3.0] {
        let b = room(&[block([1.0, 1.0, -1.0], [5.0, 5.0, top])]);
        let out = blended(&b, CORNER, 4.0, Section::Chord).unwrap().done.body;
        assert_volume(&out, ROOM + 16.0 * top + 8.0 * 10.0 - 2.0 * top.min(10.0));
    }
}

/// The round's fill over the same post: over y > 1 it runs from x = 1 to 8 - sqrt 15, up to
/// y = 8 - sqrt(64 - (8 - x)^2).
fn round_in_post() -> f64 {
    let part = |u: f64| u / 2.0 * (64.0 - u * u).sqrt() + 32.0 * fmath::asin(u / 8.0);
    let near = 15.0_f64.sqrt();
    7.0 * (7.0 - near) - (part(7.0) - part(near))
}

/// And what became of the post's foot: the two sides the fill runs over are cut back to where it ends,
/// the other two stay, and the corner between the first two is gone.
#[test]
fn a_rounded_corner_stops_at_a_post() {
    for top in [14.0, 3.0] {
        let b = room(&[block([1.0, 1.0, -1.0], [5.0, 5.0, top])]);
        let done = blended(&b, CORNER, 8.0, Section::Circle).unwrap().done;
        let want = ROOM + 16.0 * top + 10.0 * spandrel(8.0) - top.min(10.0) * round_in_post();
        assert_volume(&done.body, want);
        let end = 8.0 - 15.0_f64.sqrt();
        for (foot, length) in [
            ([3.0, 1.0, 0.0], 5.0 - end),
            ([1.0, 3.0, 0.0], 5.0 - end),
            ([5.0, 3.0, 0.0], 4.0),
            ([3.0, 5.0, 0.0], 4.0),
        ] {
            let [now] = done.changes.edges.kept(pick(&b, foot))[..] else {
                panic!("the post's side at {foot:?} is in one piece");
            };
            let [p, q] =
                (done.body.edge(now).unwrap().ends()).map(|v| done.body.vertex(v).unwrap().point());
            assert!(
                ((p - q).length() - length).abs() < 1e-9,
                "{foot:?}: {p:?} to {q:?}"
            );
        }
        let corner = b.edge(pick(&b, [3.0, 1.0, 0.0])).unwrap().ends();
        let corner = corner
            .into_iter()
            .find(|&v| (b.vertex(v).unwrap().point() - Point3::new(1.0, 1.0, 0.0)).length() < 1e-9);
        assert!(done.changes.vertices.kept(corner.unwrap()).is_empty());
    }
}

/// A post whose foot lies whole in the fill comes out on top of it, and none of its foot is left.
#[test]
fn a_post_whole_in_the_fill_stands_out_of_its_top() {
    let b = room(&[block([1.0, 1.0, -1.0], [2.0, 2.0, 14.0])]);
    let done = blended(&b, CORNER, 8.0, Section::Circle).unwrap().done;
    assert_volume(&done.body, ROOM + 10.0 * spandrel(8.0) + 4.0);
    for foot in [
        [1.5, 1.0, 0.0],
        [1.0, 1.5, 0.0],
        [2.0, 1.5, 0.0],
        [1.5, 2.0, 0.0],
    ] {
        assert_eq!(done.changes.edges.kept(pick(&b, foot)), []);
    }
}

/// A post wider at its top: its foot, 3..5, stands clear of the fill, its cap, 1..5 between 4 and 6
/// high, does not. The fill goes on below the cap and above it.
#[test]
fn the_fill_stops_at_a_cap_high_on_the_post() {
    let b = room(&[
        block([3.0, 3.0, -1.0], [5.0, 5.0, 5.0]),
        block([1.0, 1.0, 4.0], [5.0, 5.0, 6.0]),
    ]);
    let out = blended(&b, CORNER, 4.0, Section::Chord).unwrap().done.body;
    assert_volume(&out, ROOM + 4.0 * 4.0 + 16.0 * 2.0 + 8.0 * 10.0 - 2.0 * 2.0);
}

/// A floor that falls by a quarter along x: the edge does not stand square to it.
#[test]
fn the_floor_may_lean() {
    let outline = [
        [-4.0, -20.0],
        [30.0, -20.0],
        [30.0, -7.5],
        [0.0, 0.0],
        [-4.0, 0.0],
    ];
    let points = outline.map(|[x, z]| Point2::new(x, z));
    let sides = (0..5)
        .map(|i| Segment::line(points[i], points[(i + 1) % 5]))
        .collect();
    let doc = Document::default();
    let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
    // x along x, y up, so z along -y
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let span = Span::new(mm(-30.0), mm(4.0));
    let floor = made::extrude(&region, &frame.unwrap(), span, &doc)
        .unwrap()
        .body;
    let b = joined(&[
        floor,
        block([-4.0, -4.0, -20.0], [0.0, 30.0, 10.0]),
        block([-4.0, -4.0, -20.0], [30.0, 0.0, 10.0]),
        block([1.0, 1.0, -5.0], [5.0, 5.0, 14.0]),
    ]);
    let out = blended(&b, CORNER, 4.0, Section::Chord).unwrap().done.body;
    // the plan's areas by the depth at their middles, 10 + x / 4
    let over = |area: f64, x: f64| area * (10.0 + x / 4.0);
    let walls = 34.0 * 34.0 * 30.0 - 30.0 * 30.0 * (10.0 + 15.0 / 4.0);
    let post = 16.0 * (14.0 + 3.0 / 4.0);
    assert_volume(
        &out,
        walls + post + over(8.0, 4.0 / 3.0) - over(2.0, 5.0 / 3.0),
    );
}

/// A square post, its right section 5 by 4, that leans by `slope` along x from its foot at `x`, 1 < y < 5: its
/// near side stands at x + slope z.
fn leaning(x: f64, slope: f64) -> (Brep, f64) {
    let corners = [[0.0, 0.0], [5.0, 0.0], [5.0, 4.0], [0.0, 4.0]].map(|[x, y]| Point2::new(x, y));
    let sides = (0..4)
        .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
        .collect();
    let doc = Document::default();
    let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::new(x, 1.0, 0.0),
        Vec3::new(slope, 0.0, 1.0),
        Vec3::new(1.0, 0.0, -slope),
    );
    let span = Span::new(mm(-2.5), mm(14.0));
    let post = made::extrude(&region, &frame.unwrap(), span, &doc)
        .unwrap()
        .body;
    // the floor cuts it at `slope` times the way across it
    (post, 20.0 * (14.0 - 2.5 * slope))
}

/// Leaning away, its foot in the fill, and leaning in, its foot clear of it and its side in the fill
/// from 2 up: at each height the fill meets it in half the square of 3 less its near side's place.
#[test]
fn a_leaning_post_keeps_its_sides() {
    for (x, slope, met) in [
        (1.0, 0.15, (8.0 - 0.125) / (6.0 * 0.15)),
        (3.5, -0.25, 512.0 * 0.0625 / 6.0),
    ] {
        let (post, volume) = leaning(x, slope);
        let out = blended(&room(&[post]), CORNER, 4.0, Section::Chord).unwrap();
        assert_volume(&out.done.body, ROOM + volume + 80.0 - met);
    }
}

/// The two posts of a fill, x + y < 4: the first whole in it, the second out of it at one corner alone.
const TWO: [[[f64; 3]; 2]; 2] = [
    [[1.0, 1.0, -1.0], [1.5, 1.5, 14.0]],
    [[2.2, 0.5, -1.0], [3.0, 1.2, 14.0]],
];

fn two_posts() -> Brep {
    room(&TWO.map(|[o, p]| block(o, p)))
}

/// Two posts in one fill, the one whole in it: each keeps its own faces and edges, told by where they lie, and
/// is not named by the other's.
#[test]
fn two_posts_keep_their_places() {
    let b = two_posts();
    let done = blended(&b, CORNER, 4.0, Section::Chord).unwrap().done;
    let (one, two) = (0.25, 0.56);
    assert_volume(
        &done.body,
        ROOM + 14.0 * (one + two) + 80.0 - 10.0 * (one + two - 0.02),
    );
    let ends =
        |b: &Brep, e: EdgeId| (b.edge(e).unwrap().ends()).map(|v| b.vertex(v).unwrap().point());
    let of = |p: Point3| [p.x, p.y, p.z];
    for (which, [o, p]) in TWO.into_iter().enumerate() {
        let on = |q: Point3| (0..3).all(|i| of(q)[i] > o[i] - 1e-9 && of(q)[i] < p[i] + 1e-9);
        let (mut feet, mut others) = (Vec::new(), 0);
        for e in b.edges().map(scx_brep::Edge::id) {
            let was = ends(&b, e);
            if !was.into_iter().all(on) {
                continue;
            }
            let run = was[1] - was[0];
            let now = done.changes.edges.kept(e);
            for &n in &now {
                for q in ends(&done.body, n) {
                    let t = (q - was[0]).dot(run) / run.dot(run);
                    let off = (was[0] + run * t - q).length();
                    assert!(
                        (-1e-9..=1.0 + 1e-9).contains(&t) && off < 1e-9,
                        "{which}: {q:?}"
                    );
                }
            }
            let long: f64 = (now.iter())
                .map(|&n| ends(&done.body, n))
                .map(|[q, r]| (r - q).length())
                .sum();
            if was.iter().all(|q| q.z.abs() < 1e-9) {
                feet.push(long);
                continue;
            }
            // its top is whole, its uprights stand out of the fill's from 10, or all the way
            others += 1;
            assert_eq!(now.len(), 1, "{which}: {was:?}");
            let foot = if was[0].z < was[1].z { was[0] } else { was[1] };
            let want = if run.z.abs() < 1e-9 {
                run.length()
            } else if foot.x + foot.y < 4.0 {
                4.0
            } else {
                14.0
            };
            assert!((long - want).abs() < 1e-9, "{which}: {was:?} {long}");
        }
        assert_eq!((feet.len(), others), (4, 8), "{which}");
        feet.sort_by(f64::total_cmp);
        let want = [[0.0; 4], [0.0, 0.0, 0.2, 0.2]][which];
        assert!(
            feet.iter().zip(want).all(|(a, b)| (a - b).abs() < 1e-9),
            "{which}: {feet:?}"
        );
        // its four sides and its top, each still in its own place
        let mut sides = 0;
        for f in b.faces() {
            let rim: Vec<[Point3; 2]> = f.uses().map(|u| ends(&b, u.edge().id())).collect();
            if !rim.iter().flatten().all(|&q| on(q)) {
                continue;
            }
            sides += 1;
            let corners: Vec<[f64; 3]> = rim.iter().flatten().map(|&q| of(q)).collect();
            let now = done.changes.faces.kept(f.id());
            assert_eq!(now.len(), 1, "{which}: {corners:?}");
            for u in done.body.face(now[0]).unwrap().uses() {
                let q = of(u.start().point());
                for i in 0..3 {
                    let at = corners.iter().map(|c| c[i]);
                    let (low, high) = (
                        at.clone().fold(f64::MAX, f64::min),
                        at.fold(f64::MIN, f64::max),
                    );
                    assert!(q[i] > low - 1e-9 && q[i] < high + 1e-9, "{which}: {q:?}");
                }
            }
        }
        assert_eq!(sides, 5, "{which}");
    }
}

/// `asks` on `b` with `limit` units, and what the operation spent, its failed step's work with it.
fn granted(b: &Brep, asks: &[BlendAsk], limit: u64) -> (Result<Blended, InsertError>, u64) {
    let doc = Document::default();
    let mut plain = PlainCx::with_budget(limit);
    let mut cx = plain.cx(&doc);
    let made = blend_step(b, asks, &BlendOptions::default(), &mut cx);
    let work = cx.scratch.charged() + cx.scratch.unreported();
    (made, work)
}

fn corner_filled(b: &Brep) -> BlendAsk {
    BlendAsk {
        edges: vec![pick(b, CORNER)],
        size: Size::Chamfer(Chamfer::Equal(mm(4.0))),
        section: Section::Chord,
    }
}

/// The two unions and all before them are on one budget: one unit less than they take ends in the second
/// union, the last step, and is said as a spent budget. Its work goes no further past the grant than a step's
/// single charge.
#[test]
fn a_grant_may_end_in_the_second_union() {
    let b = two_posts();
    let asks = [corner_filled(&b)];
    let (made, spent) = granted(&b, &asks, u64::MAX);
    let whole = made.unwrap().done.report.work;
    assert_eq!(whole, spent);
    let (made, spent) = granted(&b, &asks, whole);
    assert_eq!(made.unwrap().done.report.work, whole);
    assert_eq!(spent, whole);
    let (made, spent) = granted(&b, &asks, whole - 1);
    let e = made.unwrap_err();
    let InsertError::Exhausted(x) = e else {
        panic!("{e:?}");
    };
    assert_eq!(x.limit, whole - 1);
    assert!(
        spent >= whole && spent < whole + whole / 8,
        "{spent} of {whole}"
    );
}

/// Twenty posts clear of the fill cost their reading, once each and no more, and a grant that ends in it says so.
#[test]
fn many_posts_clear_of_the_fill_are_read_on_the_budget() {
    let work = |n: u32| {
        let posts: Vec<Brep> = (0..n)
            .map(|i| {
                let (x, y) = (6.0 + 4.0 * f64::from(i % 5), 6.0 + 4.0 * f64::from(i / 5));
                block([x, y, -1.0], [x + 2.0, y + 2.0, 3.0])
            })
            .collect();
        let b = room(&posts);
        let asks = [corner_filled(&b)];
        let (made, spent) = granted(&b, &asks, u64::MAX);
        let done = made.unwrap().done;
        assert_eq!(done.report.work, spent);
        assert_volume(&done.body, ROOM + 80.0 + 12.0 * f64::from(n));
        (b, asks, spent)
    };
    let (none, ten) = (work(0).2, work(10).2);
    let (b, asks, twenty) = work(20);
    println!("work with 0, 10 and 20 posts: {none} {ten} {twenty}");
    assert!(ten > none);
    // in step with the posts: none walks the others
    assert!(twenty - none <= 2 * (ten - none) + (ten - none) / 4);
    let (made, spent) = granted(&b, &asks, (twenty - none) / 2);
    let e = made.unwrap_err();
    assert_eq!(e.kind(), scx_num::error::ErrorKind::Exhausted, "{e:?}");
    assert!(spent <= twenty, "{spent}");
}

/// The corner filled and a convex edge of the floor rounded in one call. Clear of the round the post stands as it
/// is; where it stands on the round's band too, it goes on down to the round, as beside that edge alone.
#[test]
fn a_convex_edge_beside_the_post_may_be_rounded_too() {
    // the round takes 2 - sqrt(4 - u^2) off at u past 28: over the post's last 1 that stays
    let under = 4.0 * (2.0 - (3.0_f64.sqrt() / 2.0 + 2.0 * fmath::asin(0.5)));
    for (end, under) in [(5.0, 0.0), (29.0, under)] {
        let b = room(&[block([1.0, 1.0, -1.0], [end, 5.0, 14.0])]);
        let made = granted(
            &b,
            &[corner_filled(&b), rounded([30.0, 15.0, 0.0], &b)],
            u64::MAX,
        )
        .0;
        let post = 14.0 * 4.0 * (end - 1.0);
        let round = 30.0 * spandrel(2.0) - under;
        assert_volume(&made.unwrap().done.body, ROOM + post + 80.0 - 20.0 - round);
    }
}

fn rounded(q: [f64; 3], b: &Brep) -> BlendAsk {
    BlendAsk {
        edges: vec![pick(b, q)],
        size: Size::Radius(mm(2.0)),
        section: Section::Circle,
    }
}

/// A round that takes away and whose box meets the post's is not told clear of it, though this one is: the
/// floor's corner is cut off along x + y = 34. Refused naming that round; without the round it is built.
#[test]
fn a_round_not_told_clear_of_the_post_is_refused_by_name() {
    let corners = [[4.0, 30.0], [30.0, 4.0], [31.0, 31.0]].map(|[x, y]| Point2::new(x, y));
    let sides = (0..3)
        .map(|i| Segment::line(corners[i], corners[(i + 1) % 3]))
        .collect();
    let doc = Document::default();
    let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let cut = made::extrude(&region, &frame.unwrap(), Span::new(mm(-5.0), mm(5.0)), &doc);
    let whole = room(&[block([1.0, 1.0, -1.0], [5.0, 5.0, 14.0])]);
    let b = boolean(
        &whole,
        &cut.unwrap().body,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let round = rounded([17.0, 17.0, 0.0], &b);
    let e = granted(&b, &[corner_filled(&b), round], u64::MAX).0;
    let e = e.unwrap_err();
    assert!(
        matches!(
            &e,
            InsertError::Kept {
                cause: KeepError::OtherRound { .. },
                ..
            }
        ),
        "{e:?}"
    );
    let alone = granted(&b, &[corner_filled(&b)], u64::MAX).0.unwrap();
    let off = 26.0 * 26.0 / 2.0 * 4.0;
    assert_volume(&alone.done.body, ROOM + 224.0 + 80.0 - 20.0 - off);
}

/// A post a thousandth clear of the fill and one a thousandth into it: the body differs by that sliver
/// alone, and every edge of the post's foot is told in both.
#[test]
fn a_post_just_clear_and_one_just_met() {
    for near in [2.001, 1.999] {
        let b = room(&[block([near, near, -1.0], [6.0, 6.0, 14.0])]);
        let done = blended(&b, CORNER, 4.0, Section::Chord).unwrap().done;
        let side = (4.0 - 2.0 * near).max(0.0);
        let met = side * side / 2.0;
        let post = (6.0 - near) * (6.0 - near) * 14.0;
        assert_volume(&done.body, ROOM + post + 80.0 - 10.0 * met);
        let middle = f64::midpoint(near, 6.0);
        for foot in [[middle, near], [near, middle], [middle, 6.0], [6.0, middle]] {
            let was = pick(&b, [foot[0], foot[1], 0.0]);
            assert_eq!(done.changes.edges.kept(was).len(), 1, "{near} {foot:?}");
            for f in b.edge(was).unwrap().fins() {
                assert_eq!(done.changes.faces.kept(f.face).len(), 1, "{near} {foot:?}");
            }
        }
    }
}

/// A post whose edge just touches the fill, and one that stands against a wall: the right body or none.
#[test]
fn a_post_that_touches_is_no_wrong_body() {
    let b = room(&[block([2.0, 2.0, -1.0], [6.0, 6.0, 14.0])]);
    match blended(&b, CORNER, 4.0, Section::Chord) {
        Ok(out) => assert_volume(&out.done.body, ROOM + 16.0 * 14.0 + 80.0),
        Err(e) => println!("touching the fill: {e:?}"),
    }
    let b = room(&[block([-1.0, 1.0, -1.0], [2.0, 3.0, 14.0])]);
    match blended(&b, CORNER, 4.0, Section::Chord) {
        // it stands on the wall too, above 10
        Ok(out) => assert_volume(&out.done.body, ROOM + 4.0 * 14.0 + 2.0 * 4.0 + 80.0 - 35.0),
        Err(e) => println!("against a wall: {e:?}"),
    }
}

/// The part turned about a skew axis and far from the origin.
#[test]
fn the_part_may_stand_anywhere() {
    let b = room(&[block([1.0, 1.0, -1.0], [5.0, 5.0, 14.0])]);
    let e = pick(&b, CORNER);
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let far = Affine::translation(Vec3::new(3000.0, -2000.0, 1000.0));
    for by in [turn, far] {
        let doc = Document::default();
        let mut draft = b.clone().into_draft();
        draft.transform(&by, &doc).unwrap();
        let moved = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let out = edge_blended(&moved, e, 8.0, Section::Circle)
            .unwrap()
            .done
            .body;
        let want = ROOM + 16.0 * 14.0 + 10.0 * spandrel(8.0) - 10.0 * round_in_post();
        assert_volume(&out, want);
    }
}

/// A bore in the post, blind or on through the floor, under a fill that goes on over the post: it stays
/// open up through the fill.
#[test]
fn a_bored_post_keeps_its_bore_open() {
    for floor in [2.0, -5.0] {
        let whole = room(&[block([1.0, 1.0, -1.0], [5.0, 5.0, 6.0])]);
        let bore = block([1.2, 1.2, floor], [1.6, 1.6, 7.0]);
        let doc = Document::default();
        let cut = boolean(
            &whole,
            &bore,
            BooleanOp::Subtract,
            &mut PlainCx::new().cx(&doc),
        );
        let out = blended(&cut.unwrap().body, CORNER, 4.0, Section::Chord).unwrap();
        // the block's underside is at -4
        let open = 0.16 * (10.0 - f64::max(floor, -4.0));
        assert_volume(&out.done.body, ROOM + 16.0 * 6.0 + 80.0 - 2.0 * 6.0 - open);
    }
}
