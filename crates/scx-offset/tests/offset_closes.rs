// Written for solidcorex. Apache-2.0.
//! A move that closes a face or carries a plane past its side, refused by name (row `PT16`,
//! research 88 "PT16 as built"; the pin's `FaceCloses`, #19904, and `PastSide`, #18564):
//! the face named and how far the move could go, each from its closed form.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, offset_faces, shell};
use scx_surface::Surface;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}
fn at(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}
fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new(),
        Scratch::new(),
        scx_num::budget::Stop::new(),
    );
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}
fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

/// The pin's countersunk block with the cone's wide rim at `base`: 40 x 30 x 16 from z = -3,
/// a through hole of radius 2, a well of radius 4 up to z = 1.5, and a cone from radius
/// `base` at z = 1.5 to radius 2 at z = 3.5. Below 4 a ring `4 - base` wide is left at
/// z = 1.5 between the well and the cone.
fn sunk(base: f64) -> Brep {
    let d = Document::default();
    let b = scx_make::block(
        &at([-20.0, -15.0, -3.0]),
        [40.0, 30.0, 16.0].map(mm),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    let hole = scx_make::cylinder(
        &at([0.0, 0.0, -5.0]),
        mm(2.0),
        mm(20.0),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    let well = scx_make::cylinder(
        &at([0.0, 0.0, -3.0]),
        mm(4.0),
        mm(4.5),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    let sink = scx_make::cone(
        &at([0.0, 0.0, 1.5]),
        [mm(base), mm(2.0)],
        mm(2.0),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    let b = op(&b, &hole, BooleanOp::Subtract);
    let b = op(&b, &well, BooleanOp::Subtract);
    op(&b, &sink, BooleanOp::Subtract)
}

fn the_cone(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| matches!(f.surface(), Surface::Cone(_)))
        .unwrap()
        .id()
}

/// The plane face at height `z`.
fn plane_at(b: &Brep, z: f64) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => (p.frame().origin().z - z).abs() < 1e-9,
            _ => false,
        })
        .unwrap()
        .id()
}

/// The cone's slant from radius 3.99 at z = 1.5 to radius 2 at z = 3.5, and the sine and
/// cosine of its half-angle.
fn ringed_cone() -> (f64, f64) {
    let side = (1.99_f64 * 1.99 + 4.0).sqrt();
    (1.99 / side, 2.0 / side)
}

#[test]
fn a_ringed_countersinks_cone_moved_in_closes_the_ring() {
    // The cone moved 2 into the hole meets the ring's plane at 3.99 + 2 / cos θ, past the
    // well: the ring's inner side runs out at 1 / cos θ of the move, so the ring 0.01 wide
    // closes at 0.01 cos θ.
    let b = sunk(3.99);
    let (cone, ring) = (the_cone(&b), plane_at(&b, 1.5));
    let (_, cos) = ringed_cone();
    let made = with_cx(|cx| offset_faces(&b, &[(cone, mm(-2.0))], Join::Extend, cx));
    let Err(OffsetError::FaceCloses {
        face,
        beside,
        largest,
    }) = made
    else {
        panic!("{made:?}");
    };
    assert_eq!(face, ring);
    assert!(beside.contains(&cone), "{beside:?}");
    let want = 0.01 * cos;
    assert!(
        (largest.mm() - want).abs() <= 1e-12,
        "{} != {want}",
        largest.mm()
    );
}

#[test]
fn a_ringed_countersinks_cone_moved_out_closes_itself() {
    // The cone moved 2 into the material: its side on the ring's plane runs out along it at
    // tan θ of the move and its side on the hole runs in at cot θ, so its slant `side` closes
    // at side sin θ cos θ, which is 2 sin θ.
    let b = sunk(3.99);
    let cone = the_cone(&b);
    let (sin, _) = ringed_cone();
    let made = with_cx(|cx| offset_faces(&b, &[(cone, mm(2.0))], Join::Extend, cx));
    let Err(OffsetError::FaceCloses { face, largest, .. }) = made else {
        panic!("{made:?}");
    };
    assert_eq!(face, cone);
    let want = 2.0 * sin;
    assert!(
        (largest.mm() - want).abs() <= 1e-12,
        "{} != {want}",
        largest.mm()
    );
}

#[test]
fn a_ringed_countersinks_cone_moved_within_the_ring_is_not_named() {
    // Within the ring's width nothing closes: the move builds.
    let b = sunk(3.99);
    let cone = the_cone(&b);
    let made = with_cx(|cx| offset_faces(&b, &[(cone, mm(-0.005))], Join::Extend, cx));
    assert!(made.is_ok(), "{made:?}");
}

/// A ball of radius 50 about the origin cut at z = 30, the cap above taken off.
fn cut_ball() -> Brep {
    let d = Document::default();
    let ball = scx_make::sphere(&at([0.0; 3]), mm(50.0), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body;
    let cut = scx_make::block(
        &at([-60.0, -60.0, 30.0]),
        [120.0, 120.0, 40.0].map(mm),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    op(&ball, &cut, BooleanOp::Subtract)
}

#[test]
fn a_cut_balls_cap_moved_past_the_sphere_names_how_far_it_could_go() {
    // The cap at z = 30 moved out 25 lands at z = 55, above the sphere's top at 50: no
    // extension of the sphere meets it. It could move 50 - 30.
    let b = cut_ball();
    let cap = plane_at(&b, 30.0);
    let sphere = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Sphere(_)))
        .unwrap()
        .id();
    let made = with_cx(|cx| offset_faces(&b, &[(cap, mm(25.0))], Join::Extend, cx));
    let Err(OffsetError::PastSide {
        face,
        side,
        largest,
    }) = made
    else {
        panic!("{made:?}");
    };
    assert_eq!((face, side), (cap, sphere));
    assert!((largest.mm() - 20.0).abs() <= 1e-12, "{}", largest.mm());
    // Within the sphere it builds.
    let made = with_cx(|cx| offset_faces(&b, &[(cap, mm(10.0))], Join::Extend, cx));
    assert!(made.is_ok(), "{made:?}");
}

#[test]
fn the_shell_keeps_its_own_routes() {
    // The shell reads the join's own change of topology for its fallbacks: the names are
    // given at `offset_faces` only, so a shell of the ringed countersink is not refused by
    // them.
    let b = sunk(3.99);
    let made = with_cx(|cx| shell(&b, &[], mm(-0.5), Join::Extend, cx));
    assert!(
        !matches!(
            made,
            Err(OffsetError::FaceCloses { .. } | OffsetError::PastSide { .. })
        ),
        "{made:?}"
    );
}
