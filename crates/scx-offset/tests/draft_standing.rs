// Written for solidcorex. Apache-2.0.
//! Drafts under a boss on a rounded top (the pin's #25136 and #25360; rows `PF111`, `PF116`),
//! and of a block whose four top edges are rounded and mitred. The sides are drafted 3 degrees
//! about the bottom, leaning in, under rounds r 2.
//!
//! **Truth.** The body is the one drafted first, rounded after, the boss (r 2.4, 4.8 high)
//! joined on where it stood. The boss is above the top's plane and the rest below it, so the
//! volumes add: `pi 2.4^2 4.8` and
//!
//! - the block 60 x 40 x 25 with `t = tan 3 degrees`: `60 40 25 - 100 t 25^2 + 4 t^2 25^3 / 3`
//!   less the rounds. Each, between faces 93 degrees apart inside, has tangent length
//!   `L = 2 tan(43.5 degrees)` and takes off the kite `2 L` less the sector `2^2 (87 degrees) / 2`,
//!   an area 0.758985368 with its centroid 0.398728596 in from the edge; they meet mitred on
//!   the corners' diagonal planes, so (Pappus) the four take off the area times
//!   `4 (a + b) - 8 0.398728596`, `a = 30 - 25 t`, `b = 20 - 25 t`.
//! - the cylinder r 20 x 60: `tests/draft_rounded_rim.rs`'s closed form.
//!
//! Every result checks as `Class::Solid`.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::expect_used
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size as AskSize, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Done, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId, Origin};
use scx_check::{Class, Scope};
use scx_local::Drafted;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_offset::{BlendWhy, OffsetError, OffsetUnsupported, draft_faces};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};

const THREE: f64 = PI / 60.0;
/// The drafted and rounded block and cylinder (module docs).
const BLOCK: f64 = 56_640.313_421_391_32;
const CYLINDER: f64 = 64_086.644_031_166_45;
const BOSS: f64 = PI * 2.4 * 2.4 * 4.8;
/// Where an app may start its circles, radians from +x.
const APP_SEAM: f64 = 0.6131;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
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

fn block_at(at: [f64; 3], size: [f64; 3]) -> Brep {
    let f = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
    with_cx(|cx| scx_make::block(&f, size.map(mm), cx))
        .unwrap()
        .body
}

/// The cylinder about z from `at`, its seam at `seam`.
fn post(at: [f64; 3], r: f64, h: f64, seam: f64) -> Brep {
    let x = Vec3::new(cos(seam), sin(seam), 0.0);
    let f = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, x).unwrap();
    with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(h), cx))
        .unwrap()
        .body
}

fn join(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, op, cx)).unwrap().body
}

/// `b` with every edge on `z = h` rounded 2.
fn rounded(b: &Brep, h: f64) -> Brep {
    let edges = b
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => [interval.min(), interval.mid()]
                .iter()
                .all(|&t| (curve.point(t).z - h).abs() < 1e-9),
            EdgeShape::Collapsed => false,
        })
        .map(|e| e.id())
        .collect();
    let ask = BlendAsk {
        edges,
        size: AskSize::Radius(mm(2.0)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx)).unwrap().done.body
}

/// The faces reaching z = 0 that are not on it.
fn sides(b: &Brep) -> Vec<FaceId> {
    b.faces()
        .filter(|f| {
            f.bounding_box().unwrap().min().z.abs() < 1e-3
                && !matches!(f.surface(), Surface::Plane(p) if p.frame().z().z.abs() > 0.5)
        })
        .map(|f| f.id())
        .collect()
}

fn drafted(b: &Brep, faces: &[FaceId], angle: f64) -> Result<Done<Drafted>, OffsetError> {
    let floor = Plane::new(Frame::WORLD);
    with_cx(|cx| draft_faces(b, faces, &floor, UnitVec3::Z, angle, cx))
}

fn assert_solid(what: &str, b: &Brep, want: f64) {
    let got = vol(b);
    assert!((got / want - 1.0).abs() < 1e-12, "{what}: {got} {want}");
    let class = with_cx(|cx| scx_check::check(b, cx, Scope::Import))
        .unwrap()
        .class;
    assert_eq!(class, Class::Solid, "{what}");
}

fn rounded_block() -> Brep {
    rounded(&block_at([-30.0, -20.0, 0.0], [60.0, 40.0, 25.0]), 25.0)
}

/// The rounded part, its drafted volume, its height and its seam, with a boss at `at`.
fn under_boss(part: &str, at: [f64; 2]) -> (Brep, f64) {
    let (b, want, h, seam) = match part {
        "block" => (rounded_block(), BLOCK, 25.0, 0.0),
        "cylinder" => (
            rounded(&post([0.0; 3], 20.0, 60.0, 0.0), 60.0),
            CYLINDER,
            60.0,
            0.0,
        ),
        _ => (
            rounded(&post([0.0; 3], 20.0, 60.0, APP_SEAM), 60.0),
            CYLINDER,
            60.0,
            APP_SEAM,
        ),
    };
    let boss = post([at[0], at[1], h], 2.4, 4.8, seam);
    (join(&b, &boss, BooleanOp::Union), want + BOSS)
}

fn assert_stays(cases: &[(&str, [f64; 2])]) {
    for &(part, at) in cases {
        let what = format!("{part} {at:?}");
        let (b, want) = under_boss(part, at);
        let faces = sides(&b);
        let d = drafted(&b, &faces, THREE).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        assert_solid(&what, &d.body, want);
        // The boss's wall is the body's own, kept or made from itself; no operand is named.
        for (_, origins) in &d.changes.faces.created {
            assert!(
                !origins.iter().any(|o| matches!(o, Origin::Operand(..))),
                "{what}: {origins:?}"
            );
        }
        let wall = |b: &Brep| -> FaceId {
            b.faces()
                .find(|f| {
                    matches!(f.surface(), Surface::Cylinder(c)
                        if (c.radius().mm() - 2.4).abs() < 1e-12)
                })
                .unwrap()
                .id()
        };
        let (old, new) = (wall(&b), wall(&d.body));
        assert!(
            old == new
                || d.changes
                    .faces
                    .origins(new)
                    .is_some_and(|o| o.contains(Origin::Face(old))),
            "{what}"
        );
    }
}

/// #24990: the boss stands across the round's contact line, its underside over the round. At
/// rho 17.6 on the cylinder the drafted top (contact circle rho 14.96) ends short of the boss
/// (from rho 15.2), which stays where it stood: two pieces.
#[test]
fn a_boss_on_a_rounded_top_edge_stays_on_the_top_while_the_sides_under_it_draft() {
    assert_stays(&[
        ("block", [26.0, 0.0]),
        ("block", [27.0, 0.0]),
        ("block", [27.6, 0.0]),
        ("cylinder", [17.0, 0.0]),
        ("cylinder", [17.6, 0.0]),
        ("cylinder", [0.0, 17.0]),
        ("app cylinder", [17.0, 0.0]),
    ]);
}

/// #25310: the boss is clear of the round before the draft and across it after (the contact
/// line moves from x 28 to 26.79 on the block, from rho 18 to 14.96 on the cylinder).
#[test]
fn a_boss_the_round_reaches_only_once_the_sides_lean_in_stays_on_the_top() {
    assert_stays(&[
        ("block", [25.0, 0.0]),
        ("cylinder", [15.0, 0.0]),
        ("cylinder", [14.0, 0.0]),
        ("app cylinder", [15.0, 0.0]),
        ("app cylinder", [14.0, 0.0]),
    ]);
}

/// The round never reaches the boss.
#[test]
fn a_boss_the_round_never_reaches_stays_on_the_top() {
    assert_stays(&[
        ("block", [0.0, 0.0]),
        ("cylinder", [5.0, 0.0]),
        ("app cylinder", [5.0, 0.0]),
    ]);
}

/// The mitred rounds follow with no boss: all four sides drafted, and one side alone, whose
/// truth is the block drafted first and rounded after by the operations apart.
#[test]
fn a_blocks_mitred_rounds_follow_its_drafted_sides() {
    let b = rounded_block();
    let all = sides(&b);
    assert_eq!(all.len(), 4);
    assert_solid("four", &drafted(&b, &all, THREE).unwrap().body, BLOCK);
    let sharp = block_at([-30.0, -20.0, 0.0], [60.0, 40.0, 25.0]);
    let floor = Plane::new(Frame::WORLD);
    for angle in [THREE, -THREE] {
        for (one, same) in sides(&b).into_iter().zip(sides(&sharp)) {
            assert_eq!(
                b.face(one).unwrap().surface(),
                sharp.face(same).unwrap().surface()
            );
            let first = with_cx(|cx| {
                scx_local::draft_faces(&sharp, &[same], &floor, UnitVec3::Z, angle, cx)
            })
            .unwrap()
            .body;
            let want = vol(&rounded(&first, 25.0));
            let got = drafted(&b, &[one], angle).unwrap().body;
            assert_solid("one", &got, want);
            assert_eq!(got.faces().count(), 10);
        }
    }
}

/// What reaches over the round and is not separate from the drafted side: a bracket from the
/// top, past the round and down to the floor beyond the side. It cannot come off and the round
/// is not read as one under it, so the draft is refused naming the round, where extending the
/// old round built a solid that is not the part.
#[test]
fn what_stands_over_a_round_and_is_not_apart_is_refused_naming_the_round() {
    let b = rounded(&post([0.0; 3], 20.0, 60.0, 0.0), 60.0);
    let arm = block_at([15.0, -2.0, 60.0], [15.0, 4.0, 5.0]);
    let leg = block_at([25.0, -2.0, 30.0], [5.0, 4.0, 30.0]);
    let bracket = join(&arm, &leg, BooleanOp::Union);
    let body = join(&b, &bracket, BooleanOp::Union);
    let side = body
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 20.0).abs() < 1e-9)
        })
        .unwrap()
        .id();
    let Err(OffsetError::Unsupported(OffsetUnsupported::Blend { face, why })) =
        drafted(&body, &[side], THREE)
    else {
        panic!("not refused as a blend");
    };
    assert_eq!(why, BlendWhy::Standing);
    assert!(matches!(
        body.face(face).unwrap().surface(),
        Surface::Torus(_)
    ));
}
