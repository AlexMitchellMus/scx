// Written for solidcorex. Apache-2.0.
//! A round across a ring's end cap whose rail ends past the cap, on either side of the ring's
//! seam (PF894). The end face's cut is traced over its box grown to the rail ends' feet: a foot
//! past the seam was read a whole turn away, so the box was over a turn, and the round refused.
//!
//! The ring is the pin's case 20531: the profile (0, 100) (-4, 104) (40, 104) (40, 100) turned
//! about the x axis by 10 degrees, rounded by 2 where its cone end meets a cap. The volume is
//! the case's own: Pappus less the round's integral over its spine, to 1e-5.

#![allow(clippy::unwrap_used, clippy::panic, clippy::disallowed_methods)]

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::Turn;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

/// The ring from angle `from` to `to` about the world z axis, its seam at angle 0.
fn ring(from: f64, to: f64) -> Brep {
    let at = [(100.0, 0.0), (104.0, -4.0), (104.0, 40.0), (100.0, 40.0)];
    let at = at.map(|(rho, z)| Point2::new(rho, z));
    let [a, b, c, d] = at;
    let sides = [(a, b), (b, c), (c, d), (d, a)];
    let doc = Document::default();
    let region = Region::new(
        sides.map(|(p, q)| Segment::line(p, q)).to_vec(),
        Vec::new(),
        doc.resolution(),
    )
    .unwrap();
    let on = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let turn = Turn::Partial { from, to };
    scx_make::revolve(&region, &on, turn, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The edge where the cone meets the cap at `angle`.
fn cone_edge(b: &Brep, angle: f64) -> EdgeId {
    let p = Point3::new(102.0 * angle.cos(), 102.0 * angle.sin(), -2.0);
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - p).length() < 1e-6
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap_or_else(|| panic!("no edge at {p:?}"))
        .id()
}

/// The volume and the import check's class of the ring rounded at the cap at `cap`.
fn rounded(b: &Brep, cap: f64) -> (f64, Class) {
    let ask = BlendAsk {
        edges: vec![cone_edge(b, cap)],
        size: Size::Radius(Length::from_mm(2.0)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = blend(b, &[ask], &mut cx).unwrap_or_else(|e| panic!("{e:?}"));
    let body = done.done.body;
    let class = scx_check::check(&body, &mut cx, Scope::Import)
        .unwrap()
        .class;
    let v = volume(
        &body,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    (v.value, class)
}

#[test]
fn a_rings_cone_end_rounds_alike_wherever_its_seam_is() {
    let turn = 10f64.to_radians();
    // The cap rounded on the seam, within the rail end's overhang (under 2 in 104) of it on
    // either side, and clear of it; the ring on either side of the cap.
    for (from, to, cap) in [
        (0.0, turn, 0.0),
        (-turn, 0.0, 0.0),
        (0.01, 0.01 + turn, 0.01),
        (-0.01, turn - 0.01, -0.01),
        (2.0, 2.0 + turn, 2.0),
    ] {
        let (got, class) = rounded(&ring(from, to), cap);
        assert_eq!(class, Class::Solid, "{from}");
        assert!((got - 2_986.973_989_285).abs() < 1e-5, "{from}: {got}");
    }
}
