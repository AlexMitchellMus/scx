// Written for solidcorex. Apache-2.0.
//! The pin's SolidCraft #25576 (`a_cut_sphere_s_rim_rounded_past_a_notch_beside_its_seam_builds_as_turned_elsewhere`):
//! a sphere `r 2` cut flat at `z = 1.2` (its rim a circle `r 1.6`), a notch `r 0.19` from
//! `z = -0.4` up through the rim, its axis at `1.6 (cos a, sin a)`, its circle from `0.6131` rad
//! as SolidCraft makes it; then every edge of the flat (the rim's pieces and the notch's edge)
//! rounded `0.22`. Before the notch the body is one of revolution about z, so where the notch
//! lies along the rim cannot change the result: turned by `t` about z, the part is the first
//! one turned by `t`.
//!
//! The pin failed beside the sphere's seam meridian ("failure to calculate intersection of
//! fillet surface with side face", status 1001) and built it by a second pass that turns the
//! sphere's seam off the chain, kept only where the result checks as sound as its input
//! (`pass_turning_seams_sound`, `side_face_across_seam`, `sphere_seam_turns_off_chain`). scx
//! has no such second pass and needs none: it builds the case beside the seam and turned away
//! from it alike, each at the pin's volume `29.823861188`, and takes a cut after it.
//!
//! It refused every turn once (`CornerSolve` `Apart`, gap 0.399, PF1889): the notch round's
//! rails, radius 0.41 and run on past each end of the notch's arc, reach more than a turn, and
//! the crossing past the arc's far end was read a turn early, so that end ran on round the
//! notch and met the rim round at the wrong place (`closed::every_lap`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, PlainCx};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

/// The pin's volume of the rounded part, at every turn.
const PIN: f64 = 29.823_861_188;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

fn frame(o: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

fn block(lo: [f64; 3], size: [f64; 3]) -> Brep {
    with_cx(|cx| scx_make::block(&frame(lo, [1.0, 0.0, 0.0]), size.map(mm), cx))
        .unwrap()
        .body
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The part with its notch turned `turn` degrees about z from the issue's place.
fn part(turn: f64) -> Brep {
    let t = turn.to_radians();
    let (c, s) = (fmath::cos(t), fmath::sin(t));
    let at = |[x, y]: [f64; 2]| [c * x - s * y, s * x + c * y];
    let axis = at([1.588_729_631_161_595, 0.189_573_624_402_610_83]);
    let sphere = with_cx(|cx| scx_make::sphere(&frame([0.0; 3], [1.0, 0.0, 0.0]), mm(2.0), cx))
        .unwrap()
        .body;
    let flat = cut(&sphere, &block([-3.0, -3.0, 1.2], [6.0, 6.0, 2.0]));
    // the notch's circle from 0.6131 rad about +z, as SolidCraft's cylinder starts it
    let (cs, ss) = (fmath::cos(0.6131), fmath::sin(0.6131));
    let notch = with_cx(|cx| {
        scx_make::cylinder(
            &frame([axis[0], axis[1], -0.4], [cs, ss, 0.0]),
            mm(0.19),
            mm(1.6),
            cx,
        )
    })
    .unwrap()
    .body;
    cut(&flat, &notch)
}

/// Every edge of the flat face at z = 1.2: the rim's pieces and the notch's edge.
fn flat_edges(b: &Brep) -> Vec<EdgeId> {
    let flat = b
        .faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => (p.frame().origin().z - 1.2).abs() < 1e-9,
            _ => false,
        })
        .unwrap();
    let mut out: Vec<EdgeId> = flat.uses().map(|u| u.record().edge).collect();
    out.sort_unstable();
    out.dedup();
    out
}

fn rounded(b: &Brep) -> Result<Brep, String> {
    let ask = BlendAsk {
        edges: flat_edges(b),
        size: Size::Radius(mm(0.22)),
        section: Section::Circle,
    };
    with_cx(|cx| blend_with(b, &[ask], &BlendOptions::default(), cx))
        .map(|d| d.done.body)
        .map_err(|e| format!("{e:?}"))
}

fn solid(b: &Brep) {
    let class = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap().class);
    assert_eq!(class, Class::Solid);
}

#[test]
fn a_cut_spheres_rim_rounded_past_a_notch_beside_its_seam_builds_as_turned_elsewhere() {
    let mut volumes = Vec::new();
    let mut failed = Vec::new();
    for turn in [20.0, 45.0, 0.0] {
        let b = match rounded(&part(turn)) {
            Ok(b) => b,
            Err(e) => {
                failed.push(format!("turned {turn}: {e}"));
                continue;
            }
        };
        solid(&b);
        let v = vol(&b);
        assert!((v - PIN).abs() < 1e-6, "turned {turn}: {v}");
        volumes.push(v);
        // beside the seam the body takes the next operation as any other: a unit cube from
        // its middle (wholly inside it) takes off exactly 1
        if turn == 0.0 {
            let less = cut(&b, &block([-0.5; 3], [1.0; 3]));
            solid(&less);
            let w = vol(&less);
            assert!((w - (v - 1.0)).abs() < 1e-6, "{w}");
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
    for v in &volumes {
        assert!((v - volumes[0]).abs() < 1e-9 * volumes[0], "{volumes:?}");
    }
}
