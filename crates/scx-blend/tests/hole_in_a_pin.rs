// Written for solidcorex. Apache-2.0.
//! A pin of radius 3 standing out of a plate's side, a hole of radius 1 drilled down through it
//! 1.5 off its axis, and the hole's upper opening rounded (row PF11322, #100). The opening is one
//! closed edge, and the wall between the hole and the pin's side is 0.5 thick at its thinnest.
//! With the pin's seam at its side, in the strip the round covers, solidcore 0.66.0 refused the
//! radii 0.1, 0.15 and 0.18 and built 0.08 and 0.2; with the pin turned by a quarter it built all
//! five, two of them here with its volumes to its four digits. The seam is no feature: both give
//! the same body.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::Scope;
use scx_make::{block, cylinder};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

/// The plate and the pin with the hole through it, the pin's seam on the side `seam` of its axis.
fn holed_pin(seam: Vec3, doc: Document) -> Brep {
    let mm = Length::from_mm;
    let plate = block(
        &Frame::WORLD,
        [40.0, 40.0, 10.0].map(mm),
        &mut PlainCx::new().cx(&doc),
    );
    let along = Frame::new(Point3::new(20.0, 0.0, 5.0), -Vec3::Y, seam).unwrap();
    let pin = cylinder(&along, mm(3.0), mm(20.0), &mut PlainCx::new().cx(&doc));
    let down = Frame::new(Point3::new(21.5, -10.0, -5.0), Vec3::Z, Vec3::X).unwrap();
    let drill = cylinder(&down, mm(1.0), mm(20.0), &mut PlainCx::new().cx(&doc));
    let joined = boolean(
        &plate.unwrap().body,
        &pin.unwrap().body,
        BooleanOp::Union,
        &mut PlainCx::new().cx(&doc),
    );
    let holed = boolean(
        &joined.unwrap().body,
        &drill.unwrap().body,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    );
    holed.unwrap().body
}

#[test]
fn a_hole_s_opening_on_a_pin_rounds_wherever_the_pin_s_seam_is() {
    let doc = Document::default();
    for (turn, seam) in [(0, Vec3::X), (90, Vec3::Z)] {
        let holed = holed_pin(seam, doc);
        let opening: Vec<_> = holed
            .edges()
            .filter(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    let q = curve.point(interval.mid());
                    q.z > 5.0 && (fmath::hypot(q.x - 21.5, q.y + 10.0) - 1.0).abs() < 1e-6
                }
                EdgeShape::Collapsed => false,
            })
            .map(scx_brep::Edge::id)
            .collect();
        assert_eq!(opening.len(), 1, "seam at {turn}: one closed edge");
        let round = |r: f64| {
            let ask = BlendAsk {
                edges: opening.clone(),
                size: Size::Radius(Length::from_mm(r)),
                section: Section::Circle,
            };
            blend(&holed, &[ask], &mut PlainCx::new().cx(&doc))
        };
        for (r, want) in [(0.1, 16_549.545_376), (0.2, 16_549.372_541)] {
            let name = format!("seam at {turn}, r {r}");
            let made = round(r).unwrap_or_else(|e| panic!("{name}: {e}")).done.body;
            let found = scx_check::check(&made, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
            assert!(found.is_clean(), "{name}: {found:?}");
            assert_eq!(made.faces().len(), holed.faces().len() + 1, "{name}");
            let tight = scx_mass::RelAccuracy::new(5e-11).unwrap();
            let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
            let v = scx_mass::volume(&made, tight, &mut scratch, &mut budget, &Stop::new());
            let v = v.unwrap().value;
            assert!((v - want).abs() < 2e-6, "{name}: {v} for {want}");
        }
        // the thin wall has no room for this ball
        let refused = round(0.25).err().map(|e| e.name());
        assert_eq!(refused, Some("trace_ball_folds"), "seam at {turn}");
    }
}
