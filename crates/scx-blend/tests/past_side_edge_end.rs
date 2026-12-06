// Written for solidcorex. Apache-2.0.
//! A round or chamfer ending at a block or a boss joined across its edge, whose rail on the
//! side passes the side edge's far end (the pin's #17590 and #22188, `tangent_rollover.rs`,
//! row PF1596).
//!
//! The box x in [-40, 40], y in [-20, 20], z in [0, 30], with a block x in [-5, 5],
//! y in [-24, -16], z in [28, 40] (or a boss of radius 5.5 about (0, -19) from z = 28 to 40)
//! joined across its edge y = -20, z = 30. The block meets the side y = -20 along the line E,
//! x = -5, from the top down to W at z = 28, where the block's bottom face starts. Past a
//! size of 2 the round's rail on the side, z = 30 - r, meets E's line below W, at R, under
//! the block: the round ends on the block's side continued below its bottom, with a cap
//! edge from R to W on the side.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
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

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

/// The straight edge of `b` passing through `p`, between its ends.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let q = Point3::new(p[0], p[1], p[2]);
    let mut best = (f64::INFINITY, None);
    for e in b.edges() {
        if let EdgeShape::Curve {
            curve: scx_curve::Curve::Line(l),
            interval,
        } = e.shape()
        {
            let (a, c) = (l.point(interval.min()), l.point(interval.max()));
            let d = c - a;
            let t = ((q - a).dot(d) / d.dot(d)).clamp(0.0, 1.0);
            let off = (a + d * t - q).length();
            if off < best.0 {
                best = (off, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}: {}", best.0);
    best.1.unwrap()
}

/// The box `[at, at + size]`.
fn cube(at: [f64; 3], size: [f64; 3]) -> Brep {
    let frame = Frame::new(
        Point3::new(at[0], at[1], at[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    with_cx(|cx| scx_make::block(&frame, size.map(mm), cx))
        .unwrap()
        .body
}

/// The pin's `box_and_block`.
fn box_and_block() -> Brep {
    let b = cube([-40.0, -20.0, 0.0], [80.0, 40.0, 30.0]);
    let block = cube([-5.0, -24.0, 28.0], [10.0, 8.0, 12.0]);
    with_cx(|cx| boolean(&b, &block, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The pin's `box_and_boss`: the boss of radius 5.5 about (0, -19) from z = 28 to 40.
fn box_and_boss() -> Brep {
    let b = cube([-40.0, -20.0, 0.0], [80.0, 40.0, 30.0]);
    let at = Frame::new(
        Point3::new(0.0, -19.0, 28.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let boss = with_cx(|cx| scx_make::cylinder(&at, mm(5.5), mm(12.0), cx))
        .unwrap()
        .body;
    with_cx(|cx| boolean(&b, &boss, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// What the round `r` on [`box_and_boss`]'s edge takes, from x = -40 to the boss's wall (the
/// pin's `boss_edge_round_removed`): its section at angle `phi` from the top,
/// y = -20 + r - r sin phi, is r - r cos phi high and ends at x = -sqrt(5.5^2 - (y + 19)^2).
/// Simpson's rule in `phi`.
fn boss_edge_round_removed(r: f64) -> f64 {
    let f = |phi: f64| {
        let y = -20.0 + r - r * fmath::sin(phi);
        let end = -(5.5_f64 * 5.5 - (y + 19.0) * (y + 19.0)).sqrt();
        r * (1.0 - fmath::cos(phi)) * (end + 40.0) * r * fmath::cos(phi)
    };
    let n = 2000;
    let h = PI / 2.0 / f64::from(n);
    let mut sum = f(0.0) + f(PI / 2.0);
    for i in 1..n {
        sum += f64::from(if i % 2 == 1 { 4 } else { 2 }) * f(f64::from(i) * h);
    }
    sum * h / 3.0
}

/// Blends `b`'s edge y = -20, z = 30 on `side` of the block with `size` and `section`, and
/// holds the result to a sound solid `removed` smaller, within `within`.
fn holds(case: &str, b: &Brep, side: f64, size: Size, section: Section, removed: f64, within: f64) {
    let before = vol(b);
    let e = edge_at(b, [30.0 * side, -20.0, 30.0]);
    let ask = BlendAsk {
        edges: vec![e],
        size,
        section,
    };
    let got = with_cx(|cx| blend(b, &[ask], cx))
        .unwrap_or_else(|err| panic!("{case}: {err:?}"))
        .done
        .body;
    assert_eq!(class(&got), Class::Solid, "{case}");
    let taken = before - vol(&got);
    assert!(
        (taken - removed).abs() <= within,
        "{case}: took {taken}, not {removed}"
    );
}

/// #17590 with a block (the pin's
/// `a_round_ending_at_a_block_across_its_edge_ends_on_the_block_s_side_below_its_bottom`): up
/// to r = 3.5 (the top rail on the block's side, which ends at y = -16) the round takes its
/// section r^2 (1 - pi/4) along the 35 from x = -40 (or to x = 40), on either side.
#[test]
fn a_round_ending_at_a_block_across_its_edge_ends_below_its_bottom() {
    let b = box_and_block();
    for r in [2.5, 3.0, 3.5] {
        for side in [-1.0, 1.0] {
            let case = format!("round {r} on side {side}");
            let removed = 35.0 * r * r * (1.0 - PI / 4.0);
            holds(
                &case,
                &b,
                side,
                Size::Radius(mm(r)),
                Section::Circle,
                removed,
                1e-8,
            );
        }
    }
}

/// The face of `b`'s edge `e` square to z (the top).
fn top_of(b: &Brep, e: EdgeId) -> scx_brep::FaceId {
    let edge = b.edge(e).unwrap();
    edge.fins()
        .map(|f| f.face)
        .find(|&f| match b.face(f).unwrap().surface() {
            scx_surface::Surface::Plane(p) => p.frame().z().z.abs() > 1.0 - 1e-12,
            _ => false,
        })
        .unwrap()
}

/// #22188 (the pin's
/// `a_chamfer_ending_at_a_block_across_its_edge_ends_on_the_block_s_side_below_its_bottom`):
/// chamfers past the side edge's end, equal 2.5, 2.5 at 45 degrees to the top, and 1.5 back
/// on the top with 3 down the side, each take the prism of their two setbacks along the 35.
#[test]
fn a_chamfer_ending_at_a_block_across_its_edge_ends_below_its_bottom() {
    let b = box_and_block();
    for side in [-1.0, 1.0] {
        let e = edge_at(&b, [30.0 * side, -20.0, 30.0]);
        let top = top_of(&b, e);
        for (what, chamfer, (d_top, d_side)) in [
            ("equal 2.5", Chamfer::Equal(mm(2.5)), (2.5, 2.5)),
            (
                "2.5 at 45 degrees",
                Chamfer::DistanceAngle {
                    distance: mm(2.5),
                    angle: PI / 4.0,
                    along: top,
                },
                (2.5, 2.5),
            ),
            (
                "1.5 and 3",
                Chamfer::Distances {
                    first: mm(1.5),
                    second: mm(3.0),
                    along: top,
                },
                (1.5, 3.0),
            ),
        ] {
            let case = format!("chamfer {what} on side {side}");
            let removed = 35.0 * d_top * d_side / 2.0;
            holds(
                &case,
                &b,
                side,
                Size::Chamfer(chamfer),
                Section::Chord,
                removed,
                1e-8,
            );
        }
    }
}

/// #17590 (the pin's
/// `a_round_ending_at_a_boss_across_its_edge_ends_on_the_boss_s_wall_below_its_bottom`): the
/// round left of the boss, from r = 2 (the rail ends at W itself) to 6, ends on the boss's wall
/// continued below its bottom and takes [`boss_edge_round_removed`] (Simpson's rule, to 1e-9).
#[test]
fn a_round_ending_at_a_boss_across_its_edge_ends_below_its_bottom() {
    let b = box_and_boss();
    for r in [2.0, 2.05, 3.0, 4.0, 5.0, 6.0] {
        let case = format!("round {r}");
        holds(
            &case,
            &b,
            -1.0,
            Size::Radius(mm(r)),
            Section::Circle,
            boss_edge_round_removed(r),
            1e-7,
        );
    }
}
