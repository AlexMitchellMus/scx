// Written for solidcorex. Apache-2.0.
//! The pin's #26203: blends on a split disc's straight edges run past the rim chamfers.
//!
//! A disc of radius 25 and height 10 has its top rim chamfered 1 and, with `both`, its bottom
//! rim too, and is cut along its diameter in the plane y = 0, the half with y >= 0 kept. Each
//! straight edge where the cut face meets the cylinder ends on the rim chamfers' cones, 1 wide.
//! A chamfer or round on it wider than the cones runs past their edges onto the top and bottom
//! faces, and is cut off by the cones' surfaces continued (the pin's `end_sections_fit`
//! `rail_at_end_surface` and `cuts_as_continued`). Narrower, it ends on the cones. What each
//! takes off is the pin test's closed form, slice by slice through the cones.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_bodyq::closest_to_point;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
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

/// The edge of `b` nearest `p`.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let edges: Vec<EdgeId> = b.edges().map(scx_brep::Edge::id).collect();
    let at = Point3::new(p[0], p[1], p[2]);
    let near = closest_to_point(b, &[], &edges, at, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .unwrap();
    assert!(near.distance.mm() < 1e-6, "{p:?}: {near:?}");
    match near.member {
        scx_brep::Entity::Edge(e) => e,
        other => panic!("{p:?}: {other:?}"),
    }
}

fn blended(b: &Brep, e: EdgeId, size: Size, section: Section) -> Result<Brep, String> {
    let ask = BlendAsk {
        edges: vec![e],
        size,
        section,
    };
    with_cx(|cx| blend(b, &[ask], cx))
        .map(|d| d.done.body)
        .map_err(|e| format!("{e:?}"))
}

fn frame(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The disc with its top rim (and, with `both`, its bottom rim) chamfered 1, cut to y >= 0.
fn split_disc_rim_chamfered(both: bool) -> Brep {
    let r = 25.0;
    let mut b = with_cx(|cx| scx_make::cylinder(&frame([0.0; 3]), mm(r), mm(10.0), cx))
        .unwrap()
        .body;
    let mut rims = vec![[0.0, r, 10.0]];
    if both {
        rims.push([0.0, r, 0.0]);
    }
    for rim in rims {
        let e = edge_at(&b, rim);
        b = blended(
            &b,
            e,
            Size::Chamfer(Chamfer::Equal(mm(1.0))),
            Section::Chord,
        )
        .unwrap();
    }
    let behind = with_cx(|cx| {
        scx_make::block(
            &frame([-50.0, -50.0, -5.0]),
            [mm(100.0), mm(50.0), mm(20.0)],
            cx,
        )
    })
    .unwrap()
    .body;
    with_cx(|cx| boolean(&b, &behind, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// #26203 (`a_split_disc_edge_blend_runs_past_the_rim_cones_at_its_ends`): a chamfer or round
/// on either straight edge, at x = -25 and at x = 25, takes off the pin test's closed form to
/// 1e-8 mm^3 and leaves one solid. The round rolls on the plane and the cylinder at the edge:
/// the spine at `d` from both, the rails its feet, the arc about it. The chamfer's feet are the
/// straight distance `d` from the edge on each face (row `PF2094`, the pin's #25592, whose
/// test's closed forms moved with it): `(25 - d, 0)` on the plane and the chord `d` round the
/// cylinder, a turn of `2 asin(d / 50)`; it cuts the chord between them.
#[test]
fn a_split_disc_edge_blend_runs_past_the_rim_cones_at_its_ends() {
    let mut failed = Vec::new();
    for x in [-25.0, 25.0] {
        for (both, chamfer, d, removed) in [
            (false, true, 0.4, 0.732_605_918_7),
            (true, true, 0.4, 0.663_104_063_5),
            (false, true, 0.5, 1.149_630_105_2),
            (false, true, 2.0, 19.412_855_411_6),
            (true, true, 2.0, 18.574_922_451_9),
            (true, false, 0.4, 0.288_027_579_4),
            (false, false, 0.5, 0.504_564_681_1),
            (false, false, 2.0, 9.243_631_012_4),
            (true, false, 2.0, 8.690_545_619_9),
        ] {
            let kind = if chamfer { "chamfer" } else { "round" };
            let at = format!("{kind} {d} on x = {x} (both rims {both})");
            let b = split_disc_rim_chamfered(both);
            let before = vol(&b);
            let e = edge_at(&b, [x, 0.0, 4.5]);
            let (size, section) = if chamfer {
                (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord)
            } else {
                (Size::Radius(mm(d)), Section::Circle)
            };
            let got = match blended(&b, e, size, section) {
                Ok(got) => got,
                Err(e) => {
                    failed.push(format!("{at}: {e}"));
                    continue;
                }
            };
            let class = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap().class);
            let took = before - vol(&got);
            if class != Class::Solid || (took - removed).abs() >= 1e-8 {
                failed.push(format!("{at}: {class:?}, took off {took}, not {removed}"));
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}
