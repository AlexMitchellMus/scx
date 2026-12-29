// Written for solidcorex. Apache-2.0.
//! Thin rings of turned walls keep their side when moved (#2463).
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_make::{cone, cylinder};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A frame on the z axis at height `z`, its x axis turned by `seam`.
fn seamed(z: f64, axis: Vec3, seam: f64) -> Frame {
    let (sin, cos) = fmath::sin_cos(seam);
    Frame::new(Point3::new(0.0, 0.0, z), axis, Vec3::new(cos, sin, 0.0)).unwrap()
}

/// Rings with no flat face to tell their side by: two cones base to base less a cylinder, and a
/// ring as wide as the resolution, whose floor is taken out. Both keep their side at any seams
/// and any place, and turned inside out they are refused.
#[test]
fn a_ring_without_a_floor_keeps_its_side() {
    let doc = Document::default();
    let settings = Settings::new()
        .with_budget(1 << 32)
        .with_proofs(Proofs::Sample);
    let km = Point3::new(1e6, -2e6, 5e5);
    let x = Vec3::new(0.6, 0.8, 0.0);
    let y = Vec3::new(-0.224, 0.168, 0.96);
    let z = Vec3::new(0.768, -0.576, 0.28);
    let away = Point3::new(1e5, -2e5, 5e4);
    let far = Affine::translation(away.to_vec());
    let turn = Affine::from_axes(x, y, z, Point3::ORIGIN);
    let both = Affine::from_axes(x, y, z, away);
    for seams in [[0.0, 0.0], [0.6131, 0.6131], [0.0, 0.6131]] {
        for (floor, g) in [(false, 2e-5), (false, 1e-3), (true, 1e-5)] {
            let (r, h) = (30000.0, 40000.0);
            if floor && seams[0] != seams[1] {
                // the cut of this one is refused by name
                continue;
            }
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let mut half = |axis| {
                let at = seamed(0.0, axis, seams[0]);
                cone(&at, [mm(r), mm(0.0)], mm(h), &mut cx).unwrap().body
            };
            let mut whole = half(Vec3::Z);
            let (mut from, mut long) = (-0.25 * h, 1.5 * h);
            if !floor {
                let down = half(-Vec3::Z);
                whole = boolean(&whole, &down, BooleanOp::Union, &mut cx)
                    .unwrap()
                    .body;
                (from, long) = (-1.5 * h, 3.0 * h);
            }
            let at = seamed(from, Vec3::Z, seams[1]);
            let tool = cylinder(&at, mm(r - g), mm(long), &mut cx).unwrap().body;
            let ring = boolean(&whole, &tool, BooleanOp::Subtract, &mut cx)
                .unwrap()
                .body;
            assert!(
                !ring
                    .faces()
                    .any(|f| matches!(f.surface(), scx_surface::Surface::Plane(_)))
            );
            let kilometres = Affine::translation(km.to_vec());
            for a in [&far, &turn, &both, &kilometres] {
                let case = format!("{g}, seams {seams:?}, {a:?}");
                let mut draft = ring.edit();
                draft.transform(a, &doc).unwrap();
                let copy = draft.finish(&doc);
                let copy = copy.unwrap_or_else(|e| panic!("{case}: {}", e.cause)).0;
                let mut turned = copy.edit();
                for f in copy.faces() {
                    turned.face_mut(f.id()).unwrap().sides.swap(0, 1);
                }
                assert!(turned.finish_checking_all(&doc).is_err(), "{case}");
            }
        }
    }
}
