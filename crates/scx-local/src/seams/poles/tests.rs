// Written for solidcorex. Apache-2.0.
//! A half ball's cap placed about its rim's axis (the pin's `clear_sphere_poles`).

use super::*;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::{NoTrace, PlainCx, Scratch, Settings};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

/// The ball r 10 at the origin, its poles at +-z, less x < 0; and its flat face, the disc
/// x = 0, whose rim runs through both poles.
fn half_ball(doc: Document) -> (Brep, FaceId) {
    let ball = scx_make::sphere(&Frame::WORLD, mm(10.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let left = scx_make::block(
        &Frame::new(Point3::new(-11.0, -11.0, -11.0), Vec3::Z, Vec3::X).unwrap(),
        [11.0, 22.0, 22.0].map(mm),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let settings = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let b = boolean(&ball, &left, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let flat = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Plane(_)))
        .unwrap()
        .id();
    (b, flat)
}

/// The flat face given the plane `x = at`.
fn placed(doc: Document, at: f64) -> Option<(Brep, Changes, FaceId)> {
    let (b, flat) = half_ball(doc);
    let Surface::Plane(own) = b.face(flat).unwrap().surface() else {
        unreachable!()
    };
    let f = own.frame();
    let plane =
        Plane::new(Frame::new(Point3::new(at, 0.0, 0.0), f.z().as_vec(), f.x().as_vec()).unwrap());
    let settings = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let replaced = BTreeSet::from([flat]);
    clear(&b, &[(flat, Surface::Plane(plane))], &replaced, &cx).map(|(b, c)| (b, c, flat))
}

/// The flat face moved off the poles: the cap is placed about +x, its rim a parallel, the
/// old seam and poles out and one seam and one pole in; the body is the same solid.
#[test]
fn a_cap_whose_pole_a_moved_plane_leaves_is_placed_about_its_rims_axis() {
    let doc = Document::default();
    let (b, _, flat) = placed(doc, -0.5).expect("placed");
    let cap = b.faces().find(|f| f.id() != flat).unwrap();
    let Surface::Sphere(s) = cap.surface() else {
        panic!("{:?}", cap.surface());
    };
    assert!((s.frame().z().as_vec() - Vec3::X).length() < 1e-15);
    assert_eq!(s.sense(), Sense::Forward);
    let collapsed = b
        .edges()
        .filter(|e| matches!(e.geometry().shape, EdgeShape::Collapsed))
        .count();
    assert_eq!(collapsed, 1);
    let settings = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let class = scx_check::check(&b, &mut cx, Scope::Import).unwrap().class;
    assert_eq!(class, Class::Solid);
    let v = volume(
        &b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let want = 2000.0 * core::f64::consts::PI / 3.0;
    assert!((v - want).abs() <= 1e-9 * want, "{v} vs {want}");
}

/// The flat face given its own plane keeps both poles: nothing is placed.
#[test]
fn a_plane_that_keeps_the_poles_leaves_the_cap_as_it_is() {
    assert!(placed(Document::default(), 0.0).is_none());
}
