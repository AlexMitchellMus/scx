// Written for solidcorex. Apache-2.0.
//! A cylinder wall moved in past two tiny notches beside a plug (the pin's #26099, row
//! PF1446): a cylinder r 20 on z 2.9..14.1, a pocket r 3.04 about (0, 20) cut 8.4 up from its
//! base, and a plug r 3.04 about (0, 19.4) joined back there, leave a notch each side at
//! x = ±3.03, all of it outside r 19.930921 (where the pocket's and the plug's circles
//! cross). The move closes the notches on the way: their ceilings and pocket walls are taken
//! out first, the wall run down past each ceiling's corner where the plug's top meets it
//! (`scx_local`'s kept corner), and the wall moved on. Each result is held to its closed
//! form, the check and its face, edge and vertex counts.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces};
use scx_surface::Surface;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn cylinder(x: f64, y: f64, z: f64, r: f64, h: f64) -> Brep {
    let frame = Frame::new(
        Point3::new(x, y, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_make::cylinder(
        &frame,
        mm(r),
        mm(h),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn op(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, op, cx)).unwrap().body
}

/// The notched part and its wall (the face on the r 20 cylinder).
fn part() -> (Brep, FaceId) {
    let wall = cylinder(0.0, 0.0, 2.9, 20.0, 11.2);
    let pocket = cylinder(0.0, 20.0, 2.9, 3.04, 8.4);
    let plug = cylinder(0.0, 19.4, 2.9, 3.04, 8.4);
    let b = op(
        &op(&wall, &pocket, BooleanOp::Subtract),
        &plug,
        BooleanOp::Union,
    );
    let f = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 20.0).abs() < 1e-9))
        .expect("the wall")
        .id();
    (b, f)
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

fn moved_in(d: f64, want: f64) {
    let (b, wall) = part();
    let out = with_cx(|cx| offset_faces(&b, &[(wall, mm(-d))], Join::Extend, cx))
        .unwrap()
        .body;
    let v = vol(&out);
    assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
    let class = with_cx(|cx| scx_check::check(&out, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
    // The wall, top, base, the plug's wall and top: the notches' four faces gone. (The
    // pin's recorded part has its plug wall in two faces, so 6, 12 and 8 there.)
    assert_eq!(b.faces().count(), 9);
    assert_eq!(
        (
            out.faces().count(),
            out.edges().count(),
            out.vertices().count()
        ),
        (5, 9, 6)
    );
}

// V = 11.2 pi R^2 + 8.4 (pi 3.04^2 - lens(R, 3.04, 19.4)), lens the area two circles share
// (the case's analytic volume, solidcraft#26099).

#[test]
fn a_wall_moved_in_past_two_notches_closes_them() {
    moved_in(0.5, 13_500.294_114_485_769);
}

#[test]
fn a_wall_moved_in_just_past_two_notches_closes_them() {
    moved_in(0.08, 14_061.333_096_705_146);
}
