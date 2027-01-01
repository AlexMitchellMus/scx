// Written for solidcorex. Apache-2.0.
//! A Boolean and a split on a body of two solids that touch and share nothing, as two boxes
//! stitched flush against each other are (row `PF13836`). Each solid is worked on by itself: a cut
//! and an intersection leave the pieces touching, a union joins the solids the tool reaches over an
//! area, and a split divides each.
//!
//! All sizes are plain: a 50 x 30 x 12 block at the origin (18000, 4920) and beside it, from
//! x = 50, a 20 x 12 x 12 block (2880, 1248). Volumes and areas are derived by hand at each test.
#![allow(clippy::unwrap_used, clippy::panic)]

use std::f64::consts::PI;

use scx_bodyq::nurbs_twin;
use scx_boolean::{
    BooleanError, BooleanOp, BooleanUnsupported, NoItems, Tool, boolean, boolean_proved, split,
};
use scx_brep::op::{Cx, Done, NoTrace, PlainCx, Proofs, Removal, Removed, Scratch, Settings};
use scx_brep::{Brep, Document, Entity, FaceSide, Origin, RegionId, compound};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_stitch::{Want, stitch};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::{Kind, generate, made};
use scx_testkit::relations::explode;

const OPS: [BooleanOp; 3] = [BooleanOp::Subtract, BooleanOp::Union, BooleanOp::Intersect];

fn blk(o: [f64; 3], size: [f64; 3]) -> Brep {
    let f = Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap();
    made::block(&f, size.map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

/// A cylinder of radius `r` along +x from `o`.
fn rod(o: [f64; 3], r: f64, h: f64) -> Brep {
    let f = Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::X, Vec3::Y).unwrap();
    let (r, h) = (Length::from_mm(r), Length::from_mm(h));
    made::cylinder(&f, r, h, &Document::default()).unwrap().body
}

fn both(a: &Brep, b: &Brep) -> Brep {
    compound(&[a, b], &Document::default()).unwrap().0
}

fn pair_with(o: [f64; 3], size: [f64; 3]) -> Brep {
    both(&blk([0.0; 3], [50.0, 30.0, 12.0]), &blk(o, size))
}

fn pair() -> Brep {
    pair_with([50.0, 0.0, 0.0], [20.0, 12.0, 12.0])
}

fn moved(body: &Brep, map: &Affine) -> Brep {
    let doc = Document::default();
    let mut d = body.edit();
    d.transform(map, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

fn run(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    settings: &Settings,
    stop: &Stop,
) -> Result<Done<NoItems>, BooleanError> {
    let doc = Document::default();
    let mut scratch = Scratch::new();
    boolean(
        a,
        b,
        op,
        &mut Cx::new(&doc, settings, &mut scratch, stop, &NoTrace),
    )
}

/// The volume and the area.
fn sizes(body: &Brep) -> [f64; 2] {
    let (acc, stop) = (RelAccuracy::new(1e-9).unwrap(), Stop::new());
    let (s, b) = (&mut Scratch::new(), &mut Budget::unlimited());
    [
        scx_mass::volume(body, acc, s, b, &stop).unwrap().value,
        scx_mass::area(body, acc, s, b, &stop).unwrap().value,
    ]
}

fn solids(body: &Brep) -> Vec<RegionId> {
    let solid = body.regions().filter(|r| r.is_solid());
    solid.map(scx_brep::Region::id).collect()
}

/// The body has `count` solids of `want` volume and area together, each without a finding.
fn holds(body: &Brep, count: usize, want: [f64; 2], what: &str) {
    let doc = Document::default();
    let found = solids(body);
    assert_eq!(found.len(), count, "{what}: solids");
    for (got, want) in sizes(body).into_iter().zip(want) {
        assert!((got - want).abs() <= 1e-7 * want, "{what}: {got} vs {want}");
    }
    for r in found {
        let one = body.part(&[r], &doc).unwrap().0;
        let full =
            scx_check::check(&one, &mut PlainCx::new().cx(&doc), scx_check::Scope::Full).unwrap();
        assert!(
            full.list.is_empty() && full.undecided.is_empty(),
            "{what}: {full:?}"
        );
    }
}

/// What a cut, a union, an intersection and the tool less the body should hold: solids, volume, area.
type Wanted = [Option<(usize, [f64; 2])>; 4];

/// The three operations and the cut the other way round, in both proof modes, as they are, as
/// splines and turned.
fn all_ways(body: &Brep, tool: &Brep, want: Wanted, what: &str) {
    let turn =
        Affine::rotation(Point3::new(3.0, -2.0, 5.0), Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let net = |b: &Brep| nurbs_twin(b, &[]).unwrap().body;
    let forms = [
        ("as it is", body.clone(), tool.clone()),
        ("turned", moved(body, &turn), moved(tool, &turn)),
        ("splines", net(body), net(tool)),
        ("spline tool", body.clone(), net(tool)),
    ];
    let [cut, union, common, rest] = want;
    for (form, body, tool) in &forms {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let settings = Settings::new().with_proofs(proofs);
            let asked = [
                (body, tool, BooleanOp::Subtract, cut),
                (body, tool, BooleanOp::Union, union),
                (tool, body, BooleanOp::Union, union),
                (body, tool, BooleanOp::Intersect, common),
                (tool, body, BooleanOp::Intersect, common),
                (tool, body, BooleanOp::Subtract, rest),
            ];
            for (i, (a, b, op, want)) in asked.into_iter().enumerate() {
                let what = format!("{what}, {form}, {proofs:?}, {i} {op:?}");
                let done = run(a, b, op, &settings, &Stop::new())
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                match want {
                    Some((count, want)) => holds(&done.body, count, want, &what),
                    None => assert_eq!(done.body.faces().len(), 0, "{what}"),
                }
                named(a, b, &done, &what);
            }
        }
    }
}

/// Each face of the result is one of `a`'s under its own id, or names the faces it came from.
fn named(a: &Brep, b: &Brep, done: &Done<NoItems>, what: &str) {
    for f in done.body.faces().map(scx_brep::Face::id) {
        if a.face(f).is_some() {
            continue;
        }
        let origins = done.changes.faces.origins(f).unwrap();
        for o in origins {
            let held = match *o {
                Origin::Face(x) => a.face(x).is_some(),
                Origin::Operand(k, Entity::Face(x)) => k.raw() == 1 && b.face(x).is_some(),
                _ => false,
            };
            assert!(held, "{what}: {f} from {o:?}");
        }
    }
    for &f in &done.changes.faces.removed {
        assert!(done.body.face(f).is_none() && a.face(f).is_some(), "{what}");
    }
}

/// A 10 x 4 x 30 bar through both, 5 in each. Of each block it takes 5 x 4 x 12 = 240: 20 + 20 of
/// the top and the underside and 48 of the wall, for two sides of 60 and a back of 48, 80 more.
/// Joined, the wall of 144 is gone from both sides, and the bar stands 13 above and 5 below with a
/// girth of 28: 6168 - 288 + 504. What is left of the bar is 10 x 4 x 13 and 10 x 4 x 5.
#[test]
fn a_bar_through_the_wall() {
    let tool = blk([45.0, 4.0, -5.0], [10.0, 4.0, 30.0]);
    let want = [
        Some((2, [20400.0, 6328.0])),
        Some((1, [21600.0, 6384.0])),
        Some((2, [480.0, 512.0])),
        Some((2, [720.0, 664.0])),
    ];
    all_ways(&pair(), &tool, want, "bar");
}

/// The same bar where the second block covers the whole side: 20 x 30 x 12 (7200, 2400), a wall
/// of 360.
#[test]
fn a_bar_through_a_wall_both_cover() {
    let body = pair_with([50.0, 0.0, 0.0], [20.0, 30.0, 12.0]);
    let tool = blk([45.0, 4.0, -5.0], [10.0, 4.0, 30.0]);
    let want = [
        Some((2, [24720.0, 7480.0])),
        Some((1, [25920.0, 7104.0])),
        Some((2, [480.0, 512.0])),
        Some((2, [720.0, 664.0])),
    ];
    all_ways(&body, &tool, want, "whole side");
}

/// A rod of radius 3 along x from -5 to 75, through both lengthwise: 9 pi of each of four ends,
/// 6 pi a length of 70 inside. Its two ends outside are 5 long.
#[test]
fn a_rod_through_both() {
    let tool = rod([-5.0, 6.0, 6.0], 3.0, 80.0);
    let want = [
        Some((2, [20880.0 - 630.0 * PI, 6168.0 + 384.0 * PI])),
        Some((1, [20880.0 + 90.0 * PI, 5880.0 + 60.0 * PI])),
        Some((2, [630.0 * PI, 456.0 * PI])),
        Some((2, [90.0 * PI, 2.0 * (18.0 + 30.0) * PI])),
    ];
    all_ways(&pair(), &tool, want, "rod");
}

/// A blind hole of radius 3 from the far side of the second block, 15 into the first: 35 long, its
/// floor of 9 pi for its mouth in the first block's wall, two mouths in the second.
#[test]
fn a_blind_hole_through_the_wall() {
    let tool = rod([35.0, 6.0, 6.0], 3.0, 40.0);
    let want = [
        Some((2, [20880.0 - 315.0 * PI, 6168.0 + 192.0 * PI])),
        Some((1, [20880.0 + 45.0 * PI, 5880.0 + 30.0 * PI])),
        Some((2, [315.0 * PI, (36.0 + 210.0) * PI])),
        Some((1, [45.0 * PI, 48.0 * PI])),
    ];
    all_ways(&pair(), &tool, want, "blind hole");
}

/// A 10 x 6 x 20 bar that stands in the second block alone, flush with the wall. It lies on the
/// first block over 6 x 12, so a union joins all three.
#[test]
fn a_bar_flush_with_the_wall() {
    let tool = blk([50.0, 2.0, -4.0], [10.0, 6.0, 20.0]);
    let want = [
        Some((2, [20160.0, 6288.0])),
        Some((1, [21360.0, 6136.0])),
        Some((1, [720.0, 504.0])),
        Some((2, [480.0, 2.0 * 120.0 + 256.0])),
    ];
    all_ways(&pair(), &tool, want, "flush bar");
}

/// A 10 x 8 x 12 block in the corner the two make, which only touches them: 8 x 12 on the first
/// and 10 x 12 on the second.
#[test]
fn a_block_that_only_touches_both() {
    let tool = blk([50.0, 12.0, 0.0], [10.0, 8.0, 12.0]);
    let want = [
        Some((2, [20880.0, 6168.0])),
        Some((1, [21840.0, 6040.0])),
        None,
        Some((1, [960.0, 592.0])),
    ];
    all_ways(&pair(), &tool, want, "touching block");
}

/// A 40 x 5 x 5 bar that lies on the first block over 20 x 5 and touches the second along its edge
/// alone: the second stays as it is, with the wall.
#[test]
fn a_union_leaves_a_solid_it_does_not_reach() {
    let tool = blk([30.0, 12.0, 12.0], [40.0, 5.0, 5.0]);
    for (a, b) in [(&pair(), &tool), (&tool, &pair())] {
        let done = run(a, b, BooleanOp::Union, &Settings::new(), &Stop::new()).unwrap();
        holds(&done.body, 2, [21880.0, 6818.0], "one reached");
        named(a, b, &done, "one reached");
    }
}

/// A tool of two 5 mm cubes on either side of the body that reaches neither block: all four stand in
/// the union, and the others leave the body or nothing.
#[test]
fn a_tool_that_reaches_neither() {
    let tool = both(
        &blk([60.0, 20.0, 0.0], [5.0, 5.0, 5.0]),
        &blk([-10.0, -10.0, 0.0], [5.0, 5.0, 5.0]),
    );
    let want = [
        Some((2, [20880.0, 6168.0])),
        Some((4, [21130.0, 6468.0])),
        None,
        Some((2, [250.0, 300.0])),
    ];
    all_ways(&pair(), &tool, want, "beside");
}

/// The second block meets the first along an edge only, and a 10 x 10 x 20 bar takes 5 x 5 x 12 of
/// each there.
#[test]
fn solids_that_touch_along_an_edge() {
    let body = pair_with([50.0, 30.0, 0.0], [20.0, 12.0, 12.0]);
    let tool = blk([45.0, 25.0, -4.0], [10.0, 10.0, 20.0]);
    let want = [
        Some((2, [20280.0, 6068.0])),
        Some((1, [22280.0, 6588.0])),
        Some((2, [600.0, 2.0 * 290.0])),
        None,
    ];
    for (op, want) in OPS.into_iter().zip(want) {
        let done = run(&body, &tool, op, &Settings::new(), &Stop::new()).unwrap();
        let (count, want) = want.unwrap();
        holds(&done.body, count, want, "edge");
    }
}

/// The second block meets the first at a corner only, and a 10 mm cube about it takes 5 x 5 x 5 of
/// each.
#[test]
fn solids_that_touch_at_a_corner() {
    let body = pair_with([50.0, 30.0, 12.0], [20.0, 12.0, 12.0]);
    let tool = blk([45.0, 25.0, 7.0], [10.0, 10.0, 10.0]);
    let want = [
        (2, [20630.0, 6168.0]),
        (1, [21630.0, 6468.0]),
        (2, [250.0, 300.0]),
    ];
    for (op, (count, want)) in OPS.into_iter().zip(want) {
        let done = run(&body, &tool, op, &Settings::new(), &Stop::new()).unwrap();
        holds(&done.body, count, want, "corner");
    }
}

/// Both operands of two touching solids: the body and its copy moved by (5, 2, 3). They share
/// 45 x 28 x 9, 5 x 10 x 9 and 15 x 10 x 9: 13140.
#[test]
fn both_operands_of_touching_solids() {
    let a = pair();
    let b = both(
        &blk([5.0, 2.0, 3.0], [50.0, 30.0, 12.0]),
        &blk([55.0, 2.0, 3.0], [20.0, 12.0, 12.0]),
    );
    for (op, want) in OPS.into_iter().zip([7740.0, 28620.0, 13140.0]) {
        let done = run(&a, &b, op, &Settings::new(), &Stop::new()).unwrap();
        let [v, _] = sizes(&done.body);
        assert!((v - want).abs() < 1e-7 * want, "{op:?}: {v} vs {want}");
        named(&a, &b, &done, "both");
        if op == BooleanOp::Union {
            assert_eq!(solids(&done.body).len(), 1);
        }
    }
}

/// A plane across the wall, and one along the wall itself: each solid is divided by itself, and the
/// regions named are the result's.
#[test]
fn a_split_across_the_wall() {
    let (doc, body) = (Document::default(), pair());
    let plane = |o: [f64; 3], z: Vec3, x: Vec3| {
        let f = Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap();
        Surface::Plane(Plane::new(f))
    };
    let volume = |b: &Brep, r: &[RegionId]| -> f64 {
        r.iter()
            .map(|&r| sizes(&b.part(&[r], &doc).unwrap().0)[0])
            .sum()
    };
    let asked = [
        (plane([0.0, 6.0, 0.0], Vec3::Y, Vec3::X), 2, 15840.0, 5040.0),
        (plane([0.0, 0.0, 4.0], Vec3::Z, Vec3::X), 2, 13920.0, 6960.0),
        (
            plane([50.0, 0.0, 0.0], Vec3::X, Vec3::Y),
            1,
            2880.0,
            18000.0,
        ),
    ];
    for (by, count, front, back) in asked {
        for body in [&body, &nurbs_twin(&body, &[]).unwrap().body] {
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let sides = split(body, &Tool::Surface(&by), &mut cx).unwrap();
            let made = &sides.done.body;
            assert_eq!([sides.front.len(), sides.back.len()], [count; 2]);
            assert_eq!(solids(made).len(), 2 * count);
            for (r, want) in [(&sides.front, front), (&sides.back, back)] {
                let got = volume(made, r);
                assert!((got - want).abs() < 1e-7 * want, "{got} vs {want}");
            }
        }
    }
}

/// What either operand records as left out is in the result once, as of an operand of one solid.
#[test]
fn a_record_of_what_was_left_out_is_carried_once() {
    let doc = Document::default();
    let noted = |b: &Brep, area: f64| {
        let mut d = b.edit();
        d.note_removed(Removed {
            how: Removal::Collapsed,
            area,
            bound: area * 1e-6,
            owed: None,
        });
        d.finish(&doc).unwrap().0
    };
    let body = noted(&pair(), 1e-3);
    let tool = noted(&blk([45.0, 4.0, -5.0], [10.0, 4.0, 30.0]), 2e-3);
    for (a, b) in [(&body, &tool), (&tool, &body)] {
        for op in OPS {
            let done = run(a, b, op, &Settings::new(), &Stop::new()).unwrap();
            let mut areas: Vec<f64> = done.body.removed().iter().map(|r| r.area).collect();
            areas.sort_by(f64::total_cmp);
            assert_eq!(areas, [1e-3, 2e-3], "{op:?}");
        }
    }
}

/// The proved call gives the same body.
#[test]
fn the_proved_call_goes_the_same_way() {
    let doc = Document::default();
    let tool = blk([45.0, 4.0, -5.0], [10.0, 4.0, 30.0]);
    let (done, _) = boolean_proved(
        &pair(),
        &tool,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    holds(&done.body, 2, [20400.0, 6328.0], "proved");
}

/// A stop and a budget that runs out come out as themselves, the budget's with the caller's limit.
#[test]
fn a_stop_and_a_short_budget_come_out_as_themselves() {
    let (body, tool) = (pair(), blk([45.0, 4.0, -5.0], [10.0, 4.0, 30.0]));
    for op in OPS {
        let done = run(&body, &tool, op, &Settings::new(), &Stop::new()).unwrap();
        let work = done.report.work;
        for limit in [0, 1, work / 4, work / 2, work - 1] {
            let settings = Settings::new().with_budget(limit);
            let got = run(&body, &tool, op, &settings, &Stop::new());
            assert!(
                matches!(got, Err(BooleanError::Exhausted { limit: l }) if l == limit),
                "{op:?} {limit} of {work}: {got:?}"
            );
        }
        let stop = Stop::new();
        stop.set();
        let got = run(&body, &tool, op, &Settings::new(), &stop);
        assert!(matches!(got, Err(BooleanError::Cancelled)), "{got:?}");
    }
}

/// The two blocks given as their faces alone, stitched into one body as a user gets it: nothing of
/// one is shared with the other, and the bar goes through.
#[test]
fn two_blocks_stitched_from_their_faces() {
    let doc = Document::default();
    let faces: Vec<Brep> = [
        blk([0.0; 3], [50.0, 30.0, 12.0]),
        blk([50.0, 0.0, 0.0], [20.0, 12.0, 12.0]),
    ]
    .iter()
    .flat_map(|b| explode(b).unwrap())
    .collect();
    let faces: Vec<&Brep> = faces.iter().collect();
    let body = stitch(&faces, Want::Solid, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .done
        .body;
    assert_eq!([body.faces().len(), body.vertices().len()], [12, 16]);
    let tool = blk([45.0, 4.0, -5.0], [10.0, 4.0, 30.0]);
    let want = [
        (2, [20400.0, 6328.0]),
        (1, [21600.0, 6384.0]),
        (2, [480.0, 512.0]),
    ];
    for (op, (count, want)) in OPS.into_iter().zip(want) {
        let done = run(&body, &tool, op, &Settings::new(), &Stop::new()).unwrap();
        holds(&done.body, count, want, "stitched");
    }
}

/// Two 6 x 6 sheets on each other: a block takes 2 x 2 out of the corner of each, and an
/// intersection keeps those. A union is refused by name.
#[test]
fn two_sheets_on_each_other() {
    let doc = Document::default();
    let mut d = generate(Kind::QuadSheet, 0, 1).unwrap().draft;
    d.transform(&Affine::uniform_scaling(Point3::ORIGIN, 6.0).unwrap(), &doc)
        .unwrap();
    let one = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let body = both(&one, &one);
    let tool = blk([4.0, 4.0, -1.0], [5.0, 5.0, 2.0]);
    let area = |b: &Brep| {
        let acc = RelAccuracy::new(1e-9).unwrap();
        let (s, b2) = (&mut Scratch::new(), &mut Budget::unlimited());
        scx_mass::area(b, acc, s, b2, &Stop::new()).unwrap().value
    };
    for (op, want) in [(BooleanOp::Subtract, 64.0), (BooleanOp::Intersect, 8.0)] {
        let done = run(&body, &tool, op, &Settings::new(), &Stop::new()).unwrap();
        assert_eq!(done.body.faces().len(), 2);
        let got = area(&done.body);
        assert!((got - want).abs() < 1e-7, "{op:?}: {got}");
    }
    let got = run(
        &body,
        &tool,
        BooleanOp::Union,
        &Settings::new(),
        &Stop::new(),
    );
    assert!(
        matches!(
            got,
            Err(BooleanError::Unsupported(
                BooleanUnsupported::TouchingPieces { .. }
            ))
        ),
        "{got:?}"
    );
}

/// A cube that stands on the floor of a hollow is not taken out of it: a bar through both their
/// touching faces is refused by name, with a face of each.
#[test]
fn a_solid_in_a_hollow_is_refused_by_name() {
    let doc = Document::default();
    let outer = blk([0.0; 3], [30.0, 30.0, 30.0]);
    let hollow = blk([10.0; 3], [10.0, 10.0, 10.0]);
    let settings = Settings::new();
    let made = run(
        &outer,
        &hollow,
        BooleanOp::Subtract,
        &settings,
        &Stop::new(),
    )
    .unwrap();
    let void = (made
        .body
        .regions()
        .find(|r| !r.is_solid() && !r.is_outside()))
    .unwrap()
    .id();
    let mut d = made.body.edit();
    let cube = blk([13.0, 13.0, 10.0], [4.0, 4.0, 4.0]);
    let map = d.append(&cube).unwrap();
    for s in cube.shells().filter(|s| s.region().is_outside()) {
        d.shell_mut(map.shell(s.id()).unwrap()).unwrap().region = void;
    }
    let body = d.finish(&doc).unwrap().0;
    let tool = blk([14.0, 14.0, 5.0], [2.0, 2.0, 7.0]);
    let got = run(&body, &tool, BooleanOp::Subtract, &settings, &Stop::new());
    let Err(BooleanError::Unsupported(BooleanUnsupported::TouchingPieces { operand, faces })) = got
    else {
        panic!("{got:?}");
    };
    assert_eq!(operand.raw(), 0);
    let solid = |f| {
        let f = body.face(f).unwrap();
        let sides = [FaceSide::Front, FaceSide::Back].map(|s| f.shell(s).region());
        sides.into_iter().find(|r| r.is_solid()).unwrap().id()
    };
    assert_ne!(solid(faces[0]), solid(faces[1]));
}
