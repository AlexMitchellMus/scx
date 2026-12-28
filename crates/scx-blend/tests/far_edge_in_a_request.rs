// Written for solidcorex. Apache-2.0.
//! Row `PF7336` (Brett D123): a round wider than its face keeps that face's far edge no matter
//! what else is picked, in which order, or in how many pieces an edge is split. It is given up
//! only where the far edge is itself picked away. Every volume is a closed form.
//!
//! A round of radius 5 on the edge of a face 3 wide, the other face `t` deep: the ball is tangent
//! to the deep face at depth `sqrt(21)` and passes through the far edge. A point `s` along the
//! deep face from the picked edge loses [`kept`]`(s)` of the 3 mm. Rolled past, the ball is
//! tangent to the narrow face's plane too, and `x` across the narrow face loses [`rolled`]`(x)`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendAsk, BlendOptions, EdgeOverflow, InsertError, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, NotHonoured, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Entity};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_surface::blend::Section;

use crate::sc::{block, edge_at, extrude_xy, mm, polygon, rel, vol};

const R: f64 = 5.0;
const WIDE: f64 = 3.0;

fn with_proofs<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The depth along the deep face the kept ball is tangent at: `sqrt(5^2 - 2^2)`.
fn foot() -> f64 {
    21.0_f64.sqrt()
}

/// What the kept round takes of the narrow face's 3 mm, `s` along the deep face.
fn kept(s: f64) -> f64 {
    if s >= foot() {
        return 0.0;
    }
    let u = foot() - s;
    R - (R * R - u * u).sqrt()
}

/// The kept round's depth along the deep face, `x` across the narrow one.
fn kept_depth(x: f64) -> f64 {
    foot() - (R * R - (x - R) * (x - R)).sqrt()
}

/// The rolled round's, 5 at the picked edge.
fn rolled_depth(x: f64) -> f64 {
    R - (R * R - (x - R) * (x - R)).sqrt()
}

/// The midpoint rule after `x = w^2`, which takes the square root at `x = 0` away.
fn area(f: impl Fn(f64) -> f64, to: f64) -> f64 {
    let n = 200_000_u32;
    let dw = to.sqrt() / f64::from(n);
    (0..n)
        .map(|i| {
            let w = (f64::from(i) + 0.5) * dw;
            2.0 * w * f(w * w) * dw
        })
        .sum()
}

/// The section one kept round takes, 3.8393 mm2.
fn section() -> f64 {
    area(kept_depth, WIDE)
}

fn round(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

fn run(
    body: &Brep,
    asks: &[BlendAsk],
    overflow: EdgeOverflow,
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let opts = BlendOptions {
        edge_overflow: overflow,
        ..BlendOptions::default()
    };
    with_proofs(proofs, |cx| blend_with(body, asks, &opts, cx)).map(|b| b.done.body)
}

/// `asks` on `body`, in the order given and reversed, both modes: a clean solid that lost `want`.
fn takes(what: &str, body: &Brep, asks: &[BlendAsk], want: f64) {
    takes_within(what, body, asks, want, 1e-7);
}

/// [`takes`] to `within`, relative.
fn takes_within(what: &str, body: &Brep, asks: &[BlendAsk], want: f64, within: f64) {
    let turned: Vec<BlendAsk> = asks.iter().rev().cloned().collect();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for asks in [asks, &turned] {
            let out = run(body, asks, EdgeOverflow::KeepEdges, proofs)
                .unwrap_or_else(|e| panic!("{what} {proofs:?}: {e}"));
            let report = with_proofs(proofs, |cx| {
                scx_check::check(&out, cx, scx_check::Scope::Full).unwrap()
            });
            assert!(
                report.is_clean() && report.class == scx_check::Class::Solid,
                "{what} {proofs:?}: {report:?}"
            );
            let took = vol(body) - vol(&out);
            assert!(
                rel(took, want) < within,
                "{what} {proofs:?}: {took} vs {want}"
            );
        }
    }
}

/// Both long top edges of a 60 x 40 x 25 block rounded 30, wider than the 25 of either side (the
/// block of SolidCraft's test that such a pair is refused, as it is where they roll past): each
/// ball touches the top `sqrt(30^2 - 5^2)` in and passes through its side's floor edge, and the two
/// meet in a ridge over the middle.
#[test]
fn two_kept_rounds_that_overlap_on_the_top_meet_in_a_ridge() {
    let b = block([0.0; 3], [60.0, 40.0, 25.0]);
    let asks = [[30.0, 0.0, 25.0], [30.0, 40.0, 25.0]].map(|q| round(vec![edge_at(&b, q)], 30.0));
    let c = 875.0_f64.sqrt();
    let under = |u: f64| 0.5 * (u * (900.0 - u * u).sqrt() + 900.0 * fmath::asin(u / 30.0));
    let half = under(c) - under(c - 20.0) - 5.0 * 20.0;
    let want = 60.0 * 40.0 * 25.0 - 60.0 * 2.0 * half;
    takes("two overlapping rounds", &b, &asks, want);
}

/// A bar 3 wide, `high` high and 20 long, the picked edges along y.
fn bar(high: f64) -> Brep {
    block([0.0, 0.0, 0.0], [WIDE, 20.0, high])
}

#[test]
fn the_closed_forms_are_the_picture_s() {
    // the circle's own integral, u from -5 to -2
    let under = |u: f64| 0.5 * (u * (25.0 - u * u).sqrt() + 25.0 * fmath::asin(u / 5.0));
    let circle = under(-2.0) - under(-5.0);
    let past = area(rolled_depth, WIDE);
    assert!((section() - (3.0 * foot() - circle)).abs() < 1e-9);
    assert!((past - (15.0 - circle)).abs() < 1e-9);
    assert!((section() - 3.839_309).abs() < 1e-6 && (past - 5.091_582).abs() < 1e-6);
    assert!((past - section() - 3.0 * (5.0 - foot())).abs() < 1e-9);
}

/// A second pick far away changes nothing, in one ask or two, wide itself or not.
#[test]
fn a_remote_pick_leaves_the_far_edge() {
    let b = bar(40.0);
    let top = edge_at(&b, [0.0, 10.0, 40.0]);
    let low = edge_at(&b, [WIDE, 10.0, 0.0]);
    let one = section() * 20.0;
    takes("alone", &b, &[round(vec![top], R)], one);
    takes(
        "both wide",
        &b,
        &[round(vec![top], R), round(vec![low], R)],
        2.0 * one,
    );
    takes("one ask", &b, &[round(vec![low, top], R)], 2.0 * one);
    let small = (1.0 - core::f64::consts::FRAC_PI_4) * 20.0;
    takes(
        "one small",
        &b,
        &[round(vec![top], R), round(vec![low], 1.0)],
        one + small,
    );
}

/// Rolling past, asked for, still cuts the far edge away.
#[test]
fn rolling_past_is_as_asked() {
    let b = bar(40.0);
    let picks = [[0.0, 10.0, 40.0], [WIDE, 10.0, 0.0]].map(|q| edge_at(&b, q));
    let out = run(
        &b,
        &[round(picks.to_vec(), R)],
        EdgeOverflow::RollPast,
        Proofs::Sample,
    )
    .unwrap();
    let want = 2.0 * 20.0 * area(rolled_depth, WIDE);
    let took = vol(&b) - vol(&out);
    assert!(rel(took, want) < 1e-7, "{took} vs {want}");
}

/// The two rounds of the bar's left face, from apart to overlapping (they touch at
/// `2 sqrt(21) = 9.165` high): both far edges stay, and what both take goes once.
#[test]
fn two_rounds_meeting_on_the_face_they_share_keep_both_far_edges() {
    for high in [12.0, 9.2, 9.17, 9.16, 9.0, 7.0, 6.0] {
        let b = bar(high);
        let top = edge_at(&b, [0.0, 10.0, high]);
        let low = edge_at(&b, [0.0, 10.0, 0.0]);
        let want = 20.0 * area(|x| high.min(2.0 * kept_depth(x)), WIDE);
        takes(
            &format!("{high} high"),
            &b,
            &[round(vec![top], R), round(vec![low], R)],
            want,
        );
    }
}

/// The far edge picked too: its own round takes it away, so neither can be kept and both roll
/// past, as before.
#[test]
fn a_far_edge_picked_itself_is_given_up() {
    let b = bar(40.0);
    let [left, right] = [0.0, WIDE].map(|x| edge_at(&b, [x, 10.0, 40.0]));
    let want = 20.0 * area(|x| rolled_depth(x).max(rolled_depth(WIDE - x)), WIDE);
    takes(
        "both top edges",
        &b,
        &[round(vec![left], R), round(vec![right], R)],
        want,
    );
}

/// Two rounds of a 3 mm plate's top meeting at an outside corner: each keeps the bottom edge,
/// and the corner loses what either takes.
#[test]
fn an_outside_corner_keeps_both_far_edges() {
    let b = block([0.0, 0.0, 0.0], [40.0, 40.0, WIDE]);
    let front = edge_at(&b, [20.0, 0.0, WIDE]);
    let left = edge_at(&b, [0.0, 20.0, WIDE]);
    // the less of the two over the corner square is `kept` of the farther side
    let shared = area(|s| 2.0 * s * kept(s), foot());
    let want = 80.0 * section() - shared;
    takes(
        "outside corner",
        &b,
        &[round(vec![front], R), round(vec![left], R)],
        want,
    );
}

/// An L-shaped plate 3 thick, its inside corner at (20, 20).
fn inside_corner() -> Brep {
    let outline = [
        [0.0, 0.0],
        [40.0, 0.0],
        [40.0, 20.0],
        [20.0, 20.0],
        [20.0, 40.0],
        [0.0, 40.0],
    ];
    extrude_xy(polygon(&outline), Vec::new(), 0.0, WIDE)
}

/// The two rounds beside it, 20 long each, and past the corner what both take.
fn inside_corner_takes() -> f64 {
    40.0 * section() + area(|s| 2.0 * s * kept(s), foot())
}

/// At an inside corner the rounds run on to their mitre: past the corner goes what both take.
#[test]
fn an_inside_corner_keeps_both_far_edges() {
    let b = inside_corner();
    let asks = [[30.0, 20.0, WIDE], [20.0, 30.0, WIDE]].map(|p| round(vec![edge_at(&b, p)], R));
    takes("inside corner", &b, &asks, inside_corner_takes());
}

/// `e` cut at its middle.
fn split(b: &Brep, e: EdgeId) -> Brep {
    let edge = b.edge(e).unwrap();
    let EdgeShape::Curve { interval, .. } = edge.shape() else {
        panic!("no curve")
    };
    let t = 0.5 * (interval.min() + interval.max());
    with_proofs(Proofs::Sample, |cx| scx_local::split_edge(b, e, t, cx))
        .unwrap()
        .done
        .body
}

/// The picked edge or the far one split by a vertex where nothing else ends is the same edge.
#[test]
fn a_split_edge_is_one_edge() {
    let whole = bar(40.0);
    let far = split(&whole, edge_at(&whole, [WIDE, 10.0, 40.0]));
    let picked = split(&whole, edge_at(&whole, [0.0, 10.0, 40.0]));
    let one = section() * 20.0;
    let at = |b: &Brep, q: [f64; 3]| edge_at(b, q);
    takes(
        "far split, alone",
        &far,
        &[round(vec![at(&far, [0.0, 10.0, 40.0])], R)],
        one,
    );
    takes(
        "far split, a remote pick",
        &far,
        &[
            round(vec![at(&far, [0.0, 10.0, 40.0])], R),
            round(vec![at(&far, [WIDE, 10.0, 0.0])], R),
        ],
        2.0 * one,
    );
    let halves = vec![
        at(&picked, [0.0, 5.0, 40.0]),
        at(&picked, [0.0, 15.0, 40.0]),
    ];
    assert_ne!(halves[0], halves[1]);
    takes("picked split", &picked, &[round(halves.clone(), R)], one);
    takes(
        "picked split, a remote pick",
        &picked,
        &[
            round(halves, R),
            round(vec![at(&picked, [WIDE, 10.0, 0.0])], R),
        ],
        2.0 * one,
    );
}

/// The faces at `points` (each on one face) stored as nets.
fn nets(b: &Brep, picks: &[([f64; 3], [f64; 3])]) -> Brep {
    let mut out = b.clone();
    for &(p, q) in picks {
        let faces = |at| -> Vec<_> {
            out.edge(edge_at(&out, at))
                .unwrap()
                .fins()
                .map(|f| f.face)
                .collect()
        };
        let (a, c) = (faces(p), faces(q));
        let f = a.into_iter().find(|f| c.contains(f)).unwrap();
        out = crate::plan::as_nurbs(&out, f);
    }
    out
}

/// A face stored as a net keeps its far edge as the plane does: the narrow face, the deep one or
/// both, alone and with a remote pick.
#[test]
fn a_face_stored_as_a_net_keeps_its_far_edge() {
    let b = bar(40.0);
    let (top, far) = ([0.0, 10.0, 40.0], [WIDE, 10.0, 40.0]);
    let (narrow, deep) = ((top, far), (top, [0.0, 10.0, 0.0]));
    let small = (1.0 - core::f64::consts::FRAC_PI_4) * 20.0;
    for (what, faces) in [
        ("narrow", vec![narrow]),
        ("deep", vec![deep]),
        ("both", vec![narrow, deep]),
    ] {
        let net = nets(&b, &faces);
        let pick = round(vec![edge_at(&net, top)], R);
        let low = round(vec![edge_at(&net, [WIDE, 10.0, 0.0])], 1.0);
        takes(
            &format!("{what} alone"),
            &net,
            std::slice::from_ref(&pick),
            20.0 * section(),
        );
        takes(
            &format!("{what}, a remote pick"),
            &net,
            &[pick, low],
            20.0 * section() + small,
        );
    }
}

/// The inside corner's walls stored as nets: the mitre past the corner is the planes' own.
#[test]
fn an_inside_corner_of_nets_is_mitred() {
    let b = inside_corner();
    let (px, py) = ([30.0, 20.0, WIDE], [20.0, 30.0, WIDE]);
    let net = nets(&b, &[(px, [30.0, 20.0, 0.0]), (py, [20.0, 30.0, 0.0])]);
    let asks = [px, py].map(|p| round(vec![edge_at(&net, p)], R));
    takes("inside corner, nets", &net, &asks, inside_corner_takes());
}

/// Closed rims: a disc 3 thick, both its rims far apart in a stack with a post, the top rim
/// rounded 5 with a remote edge picked. By Pappus' integral about the axis.
#[test]
fn a_closed_rim_keeps_its_far_rim_beside_a_remote_pick() {
    let post = block([-5.0, -5.0, -30.0], [10.0, 10.0, 30.0]);
    let disc = crate::sc::cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 20.0, WIDE);
    let b = crate::sc::union(&disc, &post);
    let rim = round(vec![edge_at(&b, [0.0, 20.0, WIDE])], R);
    let low = round(vec![edge_at(&b, [5.0, 0.0, -30.0])], 1.0);
    // a ring of the disc's top at depth `s` in from the rim loses `kept(s)`
    let ring = core::f64::consts::TAU * area(|s| (20.0 - s) * kept(s), foot());
    let small = (1.0 - core::f64::consts::FRAC_PI_4) * 10.0;
    takes("rim alone", &b, std::slice::from_ref(&rim), ring);
    takes("rim, a remote pick", &b, &[rim, low], ring + small);
}

/// What a round of radius `r` that keeps the far edge of a face 3 wide takes of it, `s` along the
/// deep face; at 3 and under it fits and takes its own section.
fn takes_at(s: f64, r: f64) -> f64 {
    let u = if r > WIDE {
        (r * r - (r - WIDE) * (r - WIDE)).sqrt()
    } else {
        r
    } - s;
    if u <= 0.0 {
        0.0
    } else {
        r - (r * r - u * u).max(0.0).sqrt()
    }
}

/// The volume rounds of the top edges along x = 0 (`tops[0]`) and y = 0 (`tops[1]`) and of the
/// upright at the origin (`up`) take of a plate `side` square and 3 thick, each cut alone (0:
/// not picked): at each point the most any of them takes.
fn corner_takes(tops: [f64; 2], up: f64, side: f64) -> f64 {
    let n = 4000_u32;
    let of = |s: f64, r: f64| if r > 0.0 { takes_at(s, r) } else { 0.0 };
    // graded towards the corner: s = side t^2
    let at: Vec<(f64, f64)> = (0..n)
        .map(|i| {
            let t = (f64::from(i) + 0.5) / f64::from(n);
            (side * t * t, 2.0 * side * t / f64::from(n))
        })
        .collect();
    let mut sum = 0.0;
    for &(x, wx) in &at {
        for &(y, wy) in &at {
            let gone = x < up && y < up && fmath::hypot(x - up, y - up) > up;
            let h = if gone {
                WIDE
            } else {
                of(x, tops[0]).max(of(y, tops[1]))
            };
            sum += h * wx * wy;
        }
    }
    sum
}

/// Rounds meeting at a plate's corners, uprights and tops, of equal and unequal sizes: each top
/// round keeps the bottom edge, and the corner is the single rounds' intersection.
#[test]
fn a_plate_s_corners_are_the_single_rounds_intersected() {
    let b = block([0.0, 0.0, 0.0], [40.0, 40.0, WIDE]);
    let front = edge_at(&b, [20.0, 0.0, WIDE]);
    let left = edge_at(&b, [0.0, 20.0, WIDE]);
    let up = edge_at(&b, [0.0, 0.0, 1.5]);
    let tops = [[20.0, 0.0], [40.0, 20.0], [20.0, 40.0], [0.0, 20.0]]
        .map(|[x, y]| edge_at(&b, [x, y, WIDE]))
        .to_vec();
    let ups =
        [[0.0, 0.0], [40.0, 0.0], [40.0, 40.0], [0.0, 40.0]].map(|[x, y]| edge_at(&b, [x, y, 1.5]));
    let every: Vec<EdgeId> = tops.iter().chain(&ups).copied().collect();
    let two = |r: f64, t: f64| vec![round(vec![left], r), round(vec![front], t)];
    let with_up = |r: f64| vec![round(vec![left, front], R), round(vec![up], r)];
    for (what, asks, want) in [
        (
            "two tops and the upright",
            with_up(5.0),
            corner_takes([R, R], 5.0, 40.0),
        ),
        (
            "the upright smaller",
            with_up(2.0),
            corner_takes([R, R], 2.0, 40.0),
        ),
        (
            "one top and the upright",
            vec![round(vec![front, up], R)],
            corner_takes([0.0, R], R, 40.0),
        ),
        (
            "four tops",
            vec![round(tops, R)],
            4.0 * corner_takes([R, R], 0.0, 20.0),
        ),
        (
            "every edge but the bottom's",
            vec![round(every, R)],
            4.0 * corner_takes([R, R], R, 20.0),
        ),
        (
            "tops of 4 and 5",
            two(4.0, R),
            corner_takes([4.0, R], 0.0, 40.0),
        ),
        (
            "tops of 2 and 5",
            two(2.0, R),
            corner_takes([2.0, R], 0.0, 40.0),
        ),
    ] {
        // the midpoint rule's own error, at the upright's cut: 2e-6 of what is taken
        takes_within(what, &b, &asks, want, 2e-5);
    }
}

/// SolidCraft's block, 40 x 30 x 20, two opposite uprights rounded 40. Each ball touches the 40
/// wide face `sqrt(40^2 - 10^2)` = 38.73 along and passes through the far edge of the 30 wide
/// one; the two regions are apart. Rolled past, both far edges go.
#[test]
fn two_uprights_wider_than_one_face_keep_its_far_edges() {
    let b = block([0.0, 0.0, 0.0], [40.0, 30.0, 20.0]);
    let picks = [[40.0, 0.0, 10.0], [0.0, 30.0, 10.0]].map(|q| edge_at(&b, q));
    let r = 40.0_f64;
    let foot = (r * r - 100.0).sqrt();
    // across the 30 wide face the round is `foot - sqrt(r^2 - (r - y)^2)` deep
    let one = 20.0 * area(|y| foot - (r * r - (r - y) * (r - y)).sqrt(), 30.0);
    let asks = picks.map(|e| round(vec![e], r));
    takes("alone", &b, &asks[..1], one);
    takes("both", &b, &asks, 2.0 * one);
}

/// The picks a blend of `picks` rounded `r` names as rolled past, and the volume left.
fn named(b: &Brep, picks: &[EdgeId], r: f64, overflow: EdgeOverflow) -> (Vec<EdgeId>, f64) {
    let opts = BlendOptions {
        edge_overflow: overflow,
        ..BlendOptions::default()
    };
    let asks = [round(picks.to_vec(), r)];
    let done = with_proofs(Proofs::Sample, |cx| blend_with(b, &asks, &opts, cx))
        .unwrap()
        .done;
    (rolled_past(&done.report.warnings), vol(&done.body))
}

/// The picks `warnings` name as rolled past.
fn rolled_past(warnings: &[scx_brep::op::Warning]) -> Vec<EdgeId> {
    let mut out: Vec<EdgeId> = warnings
        .iter()
        .filter_map(|w| match (w.entity, &w.kind) {
            (
                Entity::Edge(e),
                WarningKind::PickNotHonoured {
                    why: NotHonoured::EdgeRolledPast,
                },
            ) => Some(e),
            _ => None,
        })
        .collect();
    out.sort_unstable();
    out
}

/// The same block's uprights rounded 50 (a question from SolidCraft): no ball keeps a far edge,
/// even for one alone (its contact would lie `sqrt(50^2 - 10^2)` = 48.99 along a face 30 wide, or
/// `sqrt(50^2 - 20^2)` = 45.83 along one 40 wide). The rounds are built rolled past, under either
/// setting the lens the two leave, and asked to keep the edges each pick is named, alone as well.
#[test]
fn where_no_ball_keeps_the_far_edge_the_pick_is_named() {
    let b = block([0.0, 0.0, 0.0], [40.0, 30.0, 20.0]);
    let [p, q] = [[40.0, 0.0, 10.0], [0.0, 30.0, 10.0]].map(|at| edge_at(&b, at));
    // the two circles, of centres (-10, 50) and (50, -20), leave between them
    let lens = {
        let n = 1_000_000_u32;
        let dx = 40.0 / f64::from(n);
        let high = |x: f64, c: f64| (2500.0 - (x - c) * (x - c)).max(0.0).sqrt();
        20.0 * dx
            * (0..n)
                .map(|i| {
                    let x = (f64::from(i) + 0.5) * dx;
                    ((high(x, 50.0) - 20.0).min(30.0) - (50.0 - high(x, -10.0)).max(0.0)).max(0.0)
                })
                .sum::<f64>()
    };
    let mut both = vec![p, q];
    both.sort_unstable();
    for picks in [[p, q], [q, p]] {
        let (named_picks, left) = named(&b, &picks, 50.0, EdgeOverflow::KeepEdges);
        assert!(rel(left, lens) < 1e-6, "{left} vs {lens}");
        assert_eq!(named_picks, both);
        let (none, left) = named(&b, &picks, 50.0, EdgeOverflow::RollPast);
        assert!(rel(left, lens) < 1e-6, "{left} vs {lens}");
        assert!(
            none.is_empty(),
            "asked to roll past, nothing is unhonoured: {none:?}"
        );
    }
    for e in [p, q] {
        assert_eq!(named(&b, &[e], 50.0, EdgeOverflow::KeepEdges).0, vec![e]);
    }
    // kept at 40, and picked away by its own round: nothing to name
    assert!(
        named(&b, &[p, q], 40.0, EdgeOverflow::KeepEdges)
            .0
            .is_empty()
    );
    let bar = bar(40.0);
    let tops = [0.0, WIDE].map(|x| edge_at(&bar, [x, 10.0, 40.0]));
    assert!(named(&bar, &tops, R, EdgeOverflow::KeepEdges).0.is_empty());
}

/// A tangent chain still rolls past its faces' far edges (the row's second slice), and says so: a
/// tube's outer rim in two half circles, rounded 3 on its wall of 2, each half named.
#[test]
fn a_chain_that_rolls_past_is_named() {
    use scx_num::frame::{Frame, Sense};
    use scx_num::vector2d::Point2;
    use scx_testkit::bodies::made::{self, Region, Segment, Span};
    let doc = Document::default();
    let o = Point2::new(0.0, 0.0);
    let (x, y) = (Point2::new(10.0, 0.0), Point2::new(-10.0, 0.0));
    let outer = vec![
        Segment::arc(o, x, y, Sense::Forward),
        Segment::arc(o, y, x, Sense::Forward),
    ];
    let hole = vec![Segment::circle(o, 8.0, Sense::Forward)];
    let region = Region::new(outer, vec![hole], doc.resolution()).unwrap();
    let b = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(20.0)), &doc)
        .unwrap()
        .body;
    let mut picks = [10.0, -10.0].map(|y| edge_at(&b, [0.0, y, 20.0]));
    picks.sort_unstable();
    assert_ne!(picks[0], picks[1]);
    let (warned, left) = named(&b, &picks, 3.0, EdgeOverflow::KeepEdges);
    let (none, past) = named(&b, &picks, 3.0, EdgeOverflow::RollPast);
    assert!(rel(left, past) < 1e-9, "{left} vs {past}");
    assert_eq!(warned, picks);
    assert!(none.is_empty());
}

/// `asks` in every order, for a clean solid that lost `want` each time.
fn takes_in_every_order(what: &str, body: &Brep, asks: &[BlendAsk; 3], want: f64, within: f64) {
    let [a, b, c] = asks;
    for asks in [[a, b, c], [b, c, a], [c, a, b]] {
        // each and its reverse: all six
        takes_within(what, body, &asks.map(Clone::clone), want, within);
    }
}

/// The volume taken over the box `x` by `y` where a point loses `f`, by the midpoint rule on `n` steps each
/// way, graded towards both ends of either side, where the takes begin.
fn over(x: [f64; 2], y: [f64; 2], n: u32, f: impl Fn(f64, f64) -> f64) -> f64 {
    let graded = |[lo, hi]: [f64; 2]| -> Vec<(f64, f64)> {
        (0..n)
            .map(|i| {
                let t = (f64::from(i) + 0.5) / f64::from(n);
                let at = t * t * (3.0 - 2.0 * t);
                (
                    lo + (hi - lo) * at,
                    (hi - lo) * 6.0 * t * (1.0 - t) / f64::from(n),
                )
            })
            .collect()
    };
    let (xs, ys) = (graded(x), graded(y));
    xs.iter()
        .map(|&(x, wx)| ys.iter().map(|&(y, wy)| f(x, y) * wx * wy).sum::<f64>())
        .sum()
}

/// Two tops of unequal radii and the upright between them, in all six orders: the crease of the single
/// rounds, whichever is cut first and whichever is blended on what the others left.
#[test]
fn unequal_tops_and_their_upright_in_every_order() {
    let b = block([0.0, 0.0, 0.0], [40.0, 40.0, WIDE]);
    let front = edge_at(&b, [20.0, 0.0, WIDE]);
    let left = edge_at(&b, [0.0, 20.0, WIDE]);
    let up = edge_at(&b, [0.0, 0.0, 1.5]);
    for (of_left, of_front, of_up) in [(4.0, 5.0, 2.0), (4.0, 5.0, 4.5), (3.5, 6.0, 5.0)] {
        takes_in_every_order(
            &format!("tops {of_left} and {of_front}, upright {of_up}"),
            &b,
            &[
                round(vec![left], of_left),
                round(vec![front], of_front),
                round(vec![up], of_up),
            ],
            corner_takes([of_left, of_front], of_up, 40.0),
            2e-5,
        );
    }
}

/// A third pick, small enough to stay on its faces, blended on what two kept rounds left: beside one of
/// them at an outside corner, and beside one that is mitred with the other at an inside corner.
#[test]
fn a_third_pick_is_blended_on_what_the_kept_rounds_left() {
    let b = block([0.0, 0.0, 0.0], [40.0, 40.0, WIDE]);
    let top = |x: f64, y: f64| edge_at(&b, [x, y, WIDE]);
    let want = over([0.0, 40.0], [0.0, 40.0], 3000, |x, y| {
        takes_at(y, R)
            .max(takes_at(40.0 - x, R))
            .max(takes_at(x, 2.0))
    });
    takes_in_every_order(
        "a small round beside two kept ones",
        &b,
        &[
            round(vec![top(20.0, 0.0)], R),
            round(vec![top(40.0, 20.0)], R),
            round(vec![top(0.0, 20.0)], 2.0),
        ],
        want,
        2e-5,
    );
    let b = inside_corner();
    let top = |x: f64, y: f64| edge_at(&b, [x, y, WIDE]);
    let more = over([0.0, 2.0], [0.0, 20.0], 3000, |x, y| {
        (takes_at(x, 2.0) - kept(y)).max(0.0)
    });
    takes_in_every_order(
        "a small round at the end of a mitred one",
        &b,
        &[
            round(vec![top(30.0, 20.0)], R),
            round(vec![top(20.0, 30.0)], R),
            round(vec![top(40.0, 10.0)], 2.0),
        ],
        inside_corner_takes() + more,
        2e-5,
    );
}

/// The inside corner with a slot through the plate across it, 1 wide, its middle on `x + y = 34.5`: past it
/// a tongue stands where the two rounds, carried on, would still reach.
#[test]
fn an_inside_corner_leaves_a_tongue_beyond_a_slot() {
    let outline = [
        [0.0, 0.0],
        [40.0, 0.0],
        [40.0, 20.0],
        [20.0, 20.0],
        [20.0, 40.0],
        [0.0, 40.0],
    ];
    let h = 0.5 / 2.0_f64.sqrt();
    let slot = [
        [14.7 - h, 19.8 - h],
        [19.8 - h, 14.7 - h],
        [19.8 + h, 14.7 + h],
        [14.7 + h, 19.8 + h],
    ];
    let b = extrude_xy(polygon(&outline), vec![polygon(&slot)], 0.0, WIDE);
    let asks = [[30.0, 20.0, WIDE], [20.0, 30.0, WIDE]].map(|p| round(vec![edge_at(&b, p)], R));
    // in from the corner both ways: `s + t` up to the slot's near side
    let near = 40.0 - 34.5 - 2.0 * h;
    let corner = area(|s| 2.0 * kept(s) * s.min((near - s).max(0.0)), foot());
    takes_within("a slot across", &b, &asks, 40.0 * section() + corner, 1e-6);
}

/// The same corner with a square hole near it and a post in the hole, a solid of its own: the mitre goes
/// round the hole, and the post stays whole.
#[test]
fn an_inside_corner_leaves_a_post_in_a_hole_beside_it() {
    let square = |lo: f64, hi: f64| polygon(&[[lo, lo], [hi, lo], [hi, hi], [lo, hi]]);
    let outline = [
        [0.0, 0.0],
        [40.0, 0.0],
        [40.0, 20.0],
        [20.0, 20.0],
        [20.0, 40.0],
        [0.0, 40.0],
    ];
    let plate = extrude_xy(polygon(&outline), vec![square(16.0, 19.0)], 0.0, WIDE);
    let post = extrude_xy(square(17.0, 18.0), Vec::new(), 0.0, WIDE);
    let b = with_proofs(Proofs::Prove, |cx| {
        scx_boolean::boolean(&plate, &post, scx_boolean::BooleanOp::Union, cx)
    })
    .unwrap()
    .body;
    assert_eq!(b.lumps().count(), 2);
    let asks = [[30.0, 20.0, WIDE], [20.0, 30.0, WIDE]].map(|p| round(vec![edge_at(&b, p)], R));
    let hole = area(|w| 2.0 * w * kept(1.0 + w), 3.0);
    takes_within(
        "a post in a hole",
        &b,
        &asks,
        inside_corner_takes() - hole,
        1e-6,
    );
}

/// A corner asked by name gives the edge up at that corner alone: the two rounds that meet at the inside
/// corner roll past, both named, whether a swept turn or the ball's corner is asked there, and the
/// one across the plate keeps its edge.
#[test]
fn a_corner_asked_by_name_gives_up_the_edges_that_meet_there_alone() {
    let b = inside_corner();
    let [one, other, across] =
        [[30.0, 20.0], [20.0, 30.0], [20.0, 0.0]].map(|[x, y]| edge_at(&b, [x, y, WIDE]));
    let corner = b
        .vertices()
        .find(|v| (v.point() - scx_num::vector3d::Point3::new(20.0, 20.0, WIDE)).length() < 1e-9)
        .unwrap()
        .id();
    let swept = |edge: EdgeId| scx_blend::EdgeTurn {
        edge,
        vertex: Some(corner),
        turn: scx_blend::TurnChoice::Swept,
        group: 0,
    };
    let turned = BlendOptions {
        edge_turns: vec![swept(one), swept(other)],
        ..BlendOptions::default()
    };
    let balled = BlendOptions {
        corner_at: vec![scx_blend::CornerAt {
            vertex: corner,
            corner: scx_blend::CornerChoice::RollingBall,
        }],
        ..BlendOptions::default()
    };
    // the rolled rounds, as deep as the plate is thick at most, and what both take past the corner
    let deep = |s: f64| rolled_depth(s).min(WIDE);
    let rolled = 40.0 * area(deep, R) + area(|s| 2.0 * s * deep(s), R);
    let mut both = vec![one, other];
    both.sort_unstable();
    for (what, opts) in [("a swept turn", turned), ("the ball's corner", balled)] {
        for picks in [[one, other, across], [across, other, one]] {
            let done = with_proofs(Proofs::Sample, |cx| {
                blend_with(&b, &[round(picks.to_vec(), R)], &opts, cx)
            })
            .unwrap_or_else(|e| panic!("{what}: {e}"))
            .done;
            let took = vol(&b) - vol(&done.body);
            let want = rolled + 40.0 * section();
            assert!(rel(took, want) < 1e-6, "{what}: {took} vs {want}");
            assert_eq!(rolled_past(&done.report.warnings), both, "{what}");
        }
    }
}
