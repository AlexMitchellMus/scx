// Written for solidcorex. Apache-2.0.
//! Shapes the pin builds from a892a8b7ea on and this kernel built before, held to their closed
//! forms: solidcore #41788, #41456 (Booleans), #41881 (a moved face) and #42261 (a shell).

#![allow(clippy::unwrap_used)]

use core::f64::consts::PI;
use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::BooleanOp;
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_make::{Span, extrude};
use scx_num::fmath;
use scx_num::vector3d::Point3;
use scx_offset::{Join, offset_faces, shell};
use scx_surface::blend::Section;

use crate::repin_c34::{frame, holds, mm, on_edge, op, region, rod, slab, up};

/// The part of a disc of radius `r` past a chord `d` from its centre.
fn cap(r: f64, d: f64) -> f64 {
    r * r * fmath::acos((d / r).min(1.0)) - d * (r * r - d * d).max(0.0).sqrt()
}

/// `b` with its edge along the points where `on` holds blended.
fn blended(b: &Brep, on: impl Fn(Point3) -> bool, size: Size, section: Section) -> Brep {
    let edges: Vec<EdgeId> = b
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|&e| on_edge(b, e, &on))
        .collect();
    assert_eq!(edges.len(), 1);
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    let doc = Document::default();
    blend(b, &[ask], &mut PlainCx::new().cx(&doc))
        .unwrap()
        .done
        .body
}

/// #41788: a tube 10 to 20 wide and 30 tall and a box 15 high whose side stands a hair inside the
/// bore, or touches it. What they share is the outer circle's segment less the bore's.
#[test]
fn a_box_side_a_hair_inside_a_bore_is_cut_joined_and_met() {
    let ring = op(
        &rod(&up([0.0; 3]), 20.0, 30.0),
        &rod(&up([0.0, 0.0, -1.0]), 10.0, 32.0),
        BooleanOp::Subtract,
    );
    let all = PI * 300.0 * 30.0;
    for inside in [0.0, 1e-9, 1.7e-7, 1e-5] {
        let side = 10.0 - inside;
        let bar = slab([side, -25.0, 5.0], [30.0, 50.0, 15.0]);
        let shared = (cap(20.0, side) - cap(10.0, side)) * 15.0;
        for (o, faces, want) in [
            (BooleanOp::Intersect, 4, shared),
            (BooleanOp::Subtract, 8, all - shared),
            (BooleanOp::Union, 11, all + 22_500.0 - shared),
        ] {
            let made = op(&ring, &bar, o);
            holds(&format!("{o:?} {inside} inside"), &made, faces, want, 2e-5);
        }
    }
}

/// #41456: a block 60 x 80 x 30 whose lower edge is rounded 8, and a bar across that edge, 14
/// high and chamfered 8 along its own lower edge, its bottom flush with the block's or a hair
/// above. The bar adds its end 2 past the block, and under the round of height `h(x)` a strip of
/// section `12 h + h^2 / 2`; raised by `z` it adds that of `h - z`.
#[test]
fn a_chamfered_bar_joins_across_a_rounded_edge_flush_or_a_hair_off() {
    let block = blended(
        &slab([0.0; 3], [60.0, 80.0, 30.0]),
        |p| p.x.abs() < 1e-9 && p.z.abs() < 1e-9,
        Size::Radius(mm(8.0)),
        Section::Circle,
    );
    // the integrals of h and of h^2 over the round's 8
    let under = 64.0 * (1.0 - PI / 4.0);
    let squared = 512.0 * (5.0 / 3.0) - 256.0 * PI;
    for z in [0.0, 1e-9, 1e-7, 1e-5] {
        let bar = blended(
            &slab([-2.0, 20.0, z], [32.0, 20.0, 14.0]),
            |p| (p.y - 20.0).abs() < 1e-9 && (p.z - z).abs() < 1e-9,
            Size::Chamfer(Chamfer::Equal(mm(8.0))),
            Section::Chord,
        );
        let end = 2.0 * (20.0 * 14.0 - 32.0);
        let strip = 12.0 * under + 0.5 * squared - z * (12.0 * 8.0 + under);
        let want = 60.0 * 80.0 * 30.0 - 80.0 * under + end + strip;
        let faces = if z > 1e-6 { 14 } else { 13 };
        let made = op(&block, &bar, BooleanOp::Union);
        holds(&format!("{z} up"), &made, faces, want, 1e-4);
    }
}

/// #41881: an angle, foot 60 x 40 x 10 and wall 10 x 40 up to 50, cut upright and at a slant from
/// the wall's lower front corner on. The foot's top or bottom moves by itself over its own area.
#[test]
fn a_foot_cut_at_a_slant_through_the_walls_corner_moves_up_and_down() {
    let plan = [[10.0, -5.0], [60.0, -5.0], [60.0, 20.0], [10.0, 0.0]];
    let doc = Document::default();
    let cutter = extrude(
        &region(&plan),
        &up([0.0, 0.0, -1.0]),
        Span::new(mm(0.0), mm(80.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let angle = op(
        &slab([0.0; 3], [60.0, 40.0, 10.0]),
        &slab([0.0, 0.0, 10.0], [10.0, 40.0, 40.0]),
        BooleanOp::Union,
    );
    let part = op(&angle, &cutter, BooleanOp::Subtract);
    for (level, area) in [(10.0, 1_500.0), (0.0, 1_900.0)] {
        let flat = |f: FaceId| {
            part.edges()
                .filter(|e| e.fins().any(|x| x.face == f))
                .all(|e| on_edge(&part, e.id(), |p| (p.z - level).abs() < 1e-9))
        };
        let picked: Vec<FaceId> = part
            .faces()
            .map(scx_brep::Face::id)
            .filter(|&f| flat(f))
            .collect();
        assert_eq!(picked.len(), 1, "{level}");
        for by in [-1.0, -0.1, 1.0] {
            let asks: Vec<_> = picked.iter().map(|&f| (f, mm(by))).collect();
            let made = offset_faces(&part, &asks, Join::Extend, &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body;
            let name = format!("level {level} by {by}");
            holds(&name, &made, 9, 35_000.0 + area * by, 1e-6);
        }
    }
}

/// #42261: a block 60 x 40 x 20 cut down to 8 over its half past x = 30, and a boss of radius 5
/// and height 12 on the upper half's top that stands over the step's edge, shelled 1 without an
/// opening. The boss's cavity, radius 4, opens into the block's through the top, only as far as
/// the step's inner wall at x = 29.
#[test]
fn a_boss_over_a_steps_edge_is_hollowed_into_the_block() {
    let step = op(
        &slab([0.0; 3], [60.0, 40.0, 20.0]),
        &slab([30.0, -1.0, 8.0], [31.0, 42.0, 13.0]),
        BooleanOp::Subtract,
    );
    let block = 30.0 * 40.0 * 20.0 + 30.0 * 40.0 * 8.0;
    let hollow = 28.0 * 38.0 * 18.0 + 30.0 * 38.0 * 6.0;
    for (x, passage) in [
        (27.0, PI * 16.0 - cap(4.0, 2.0)),
        (30.0, cap(4.0, 1.0)),
        (33.0, 0.0),
    ] {
        let boss = rod(
            &frame([x, 20.0, 20.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            5.0,
            12.0,
        );
        let part = op(&step, &boss, BooleanOp::Union);
        let doc = Document::default();
        let made = shell(
            &part,
            &[],
            mm(-1.0),
            Join::Extend,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let cavity = hollow + PI * 16.0 * 10.0 + 2.0 * passage;
        let want = block + PI * 25.0 * 12.0 - cavity;
        holds(&format!("boss at {x}"), &made, 22, want, 1e-5);
    }
}
