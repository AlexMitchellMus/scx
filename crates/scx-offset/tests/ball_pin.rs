// Written for solidcorex. Apache-2.0.
//! A ball-ended pin halved along its axis, its dome moved out or its side moved in (the pin's
//! solidcore#3480 tests, `solidcore-ops` offset tests; the pin's `sphere_beside_cylinder`,
//! `offset_geometry_creation.rs`): the sphere and the cylinder lie on one axis line and were
//! tangent along their circle; moved apart they meet on two circles, one each side of it, and
//! the cut is on the sphere's side, where the cylinder runs on along its rulings past its edge.
//! Closed-form volume and area, the checker's `Solid`, and the counts kept.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_1_SQRT_2, PI};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::acos;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces};
use scx_surface::Surface;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn frame(o: [f64; 3], z: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn acc() -> RelAccuracy {
    RelAccuracy::new(1e-12).unwrap()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        acc(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn area_of(b: &Brep) -> f64 {
    area(
        b,
        acc(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

/// The pins: at the origin, the ball's poles on the cut or turned half a right angle
/// about x off it, and 2000 from the origin (the pin's `PINS`).
const PINS: [(bool, [f64; 3]); 3] = [
    (false, [0.0; 3]),
    (true, [0.0; 3]),
    (false, [2.0e3, -1.0e3, 3.0e3]),
];

/// A pin of radius 5 and height 10 standing on `base`, with a ball end of radius 5 at 10 above
/// it, halved along the plane y = base y (the far half kept); `turned`, the ball's poles turned
/// off the cut and off the circle where it meets the pin (the pin's `halved_ball_pin`).
fn halved_ball_pin(turned: bool, base: [f64; 3]) -> Brep {
    ball_pin(turned, base, 5.0)
}

/// [`halved_ball_pin`] with a ball of radius `rb`.
fn ball_pin(turned: bool, base: [f64; 3], rb: f64) -> Brep {
    let [x, y, z] = base;
    let d = Document::default();
    // half a right angle: sin = cos = 1 / sqrt 2
    let (s, c) = if turned {
        (FRAC_1_SQRT_2, FRAC_1_SQRT_2)
    } else {
        (0.0, 1.0)
    };
    let ball = scx_make::sphere(
        &frame([x, y, z + 10.0], [0.0, -s, c]),
        mm(rb),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    let cyl = scx_make::cylinder(
        &frame(base, [0.0, 0.0, 1.0]),
        mm(5.0),
        mm(10.0),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    let pin = op(&cyl, &ball, BooleanOp::Union);
    let half = scx_make::block(
        &frame([x - 6.0, y - 6.0, z - 1.0], [0.0, 0.0, 1.0]),
        [12.0, 6.0, 17.0].map(mm),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    op(&pin, &half, BooleanOp::Subtract)
}

/// The one face of `b` whose surface `pick` takes.
fn face(b: &Brep, pick: impl Fn(&Surface) -> bool) -> FaceId {
    let found: Vec<FaceId> = b
        .faces()
        .filter(|f| pick(f.surface()))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(found.len(), 1, "{found:?}");
    found[0]
}

/// How closely the integrators meet the closed forms: 1e-9 at the origin, 1e-8 2000 from it,
/// the coordinates' rounding being 1e-12 of the body's size there.
fn bound(base: [f64; 3]) -> f64 {
    if base == [0.0; 3] { 1e-9 } else { 1e-8 }
}

fn close(what: &str, got: f64, want: f64, rel: f64) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: {got} vs {want}"
    );
}

/// The halved pin `b` against its closed forms before a move; its counts.
fn check_pin(what: &str, b: &Brep, base: [f64; 3]) -> [usize; 3] {
    close(what, vol(b), 500.0 * PI / 3.0, bound(base));
    close(what, area_of(b), 100.0 * PI + 100.0, bound(base));
    counts(b)
}

/// `b` after a move: a sound solid with the counts `before`, the volume `v` and the area `a`.
fn check_moved(what: &str, b: &Brep, before: [usize; 3], (v, a): (f64, f64), base: [f64; 3]) {
    let class = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid, "{what}");
    assert_eq!(counts(b), before, "{what}: the faces, edges and vertices");
    close(what, vol(b), v, bound(base));
    close(what, area_of(b), a, bound(base));
}

/// solidcore#3480: the dome moved out 0.5 is the sphere of radius R = 5.5 about the ball's
/// centre; the pin's side, kept, runs on along its rulings up to where it meets it,
/// h = sqrt(R^2 - 25) = sqrt(5.25) above the old circle (the cut on the sphere's side: the
/// other circle, h below, would leave the side short and the ball wider than the pin under
/// it), and the cap above, of height c = R - h, is the dome. Halved:
/// V = (25 pi (10 + h) + pi c^2 (3 R - c) / 3) / 2;
/// A = 5 pi (10 + h) on the side + pi R c on the cap + 25 pi / 2 on the bottom + the flat face,
/// the rectangle 10 (10 + h) and the circle's segment above, R^2 acos(h / R) - 5 h.
/// The move keeps every face, edge and vertex.
#[test]
fn a_ball_ended_pins_dome_moves_out() {
    for (turned, base) in PINS {
        let what = format!("{base:?} turned {turned}");
        let b = halved_ball_pin(turned, base);
        let before = check_pin(&what, &b, base);
        let dome = face(&b, |s| matches!(s, Surface::Sphere(_)));
        let moved = with_cx(|cx| offset_faces(&b, &[(dome, mm(0.5))], Join::Extend, cx))
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .body;
        let (r, h) = (5.5_f64, 5.25_f64.sqrt());
        let c = r - h;
        let v = (25.0 * PI * (10.0 + h) + PI * c * c * (3.0 * r - c) / 3.0) / 2.0;
        let a = 5.0 * PI * (10.0 + h)
            + PI * r * c
            + 12.5 * PI
            + 10.0 * (10.0 + h)
            + r * r * acos(h / r)
            - 5.0 * h;
        check_moved(&what, &moved, before, (v, a), base);
    }
}

/// solidcore#3480, the other way round: the halved pin's side moved in 0.5, the ball kept. The
/// side, of radius 4.5 now, meets the ball on two circles k = sqrt(25 - 4.5^2) = sqrt(4.75)
/// either side of the old one; the cut is on the ball's side again, the side running on along
/// its rulings up to 10 + k, the ball's cap above it, of height c = 5 - k. Halved:
/// V = (20.25 pi (10 + k) + pi c^2 (15 - c) / 3) / 2;
/// A = 4.5 pi (10 + k) on the side + 5 pi c on the cap + 20.25 pi / 2 on the bottom + the
/// flat face, the rectangle 9 (10 + k) and the circle's segment above, 25 acos(k / 5) - 4.5 k.
/// The move keeps every face, edge and vertex.
#[test]
fn a_ball_ended_pins_side_moves_in_and_its_ball_follows() {
    for (turned, base) in PINS {
        let what = format!("{base:?} turned {turned}");
        let b = halved_ball_pin(turned, base);
        let before = check_pin(&what, &b, base);
        let side = face(&b, |s| matches!(s, Surface::Cylinder(_)));
        let moved = with_cx(|cx| offset_faces(&b, &[(side, mm(-0.5))], Join::Extend, cx))
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .body;
        let k = 4.75_f64.sqrt();
        let c = 5.0 - k;
        let v = (20.25 * PI * (10.0 + k) + PI * c * c * (15.0 - c) / 3.0) / 2.0;
        let a = 4.5 * PI * (10.0 + k)
            + 5.0 * PI * c
            + 10.125 * PI
            + 9.0 * (10.0 + k)
            + 25.0 * acos(k / 5.0)
            - 4.5 * k;
        check_moved(&what, &moved, before, (v, a), base);
    }
}

/// The pin's #3480 review (solidcore b5cd39e0a4, `reach::touching_before`): the cut is on the
/// sphere's side only where the ball was tangent to its pin along their circle exactly. A ball
/// a little wider than its pin (radius `rb` 5.0002, 5.01, 5.1 on a pin of 5) meets it on two
/// circles, and its face runs down from the upper to the lower one, below the centre, where the
/// pin's side ends; moved, the faces meet again on the lower of the two new circles (the pin
/// builds all six so, probed at 303f928276: the cylinder's face ends at z = 7.708 for 5.0002
/// with the dome moved out, 7.820 with the side moved in).
///
/// The dome moved out 0.5 is the sphere of radius R = rb + 0.5; the kept side meets it
/// h = sqrt(R^2 - 25) below the centre, and the dome is the cap above, of height c = R + h.
/// Halved: V = (25 pi (10 - h) + pi c^2 (3 R - c) / 3) / 2; A = 5 pi (10 - h) on the side, pi R c
/// on the cap, 25 pi / 2 on the bottom, and the flat face: the rectangle 10 (10 - h) and the
/// disc of radius R less its segment below the chord h below the centre,
/// pi R^2 - R^2 acos(h / R) + 5 h. The side moved in 0.5 is the cylinder of radius 4.5, which
/// meets the kept ball k = sqrt(rb^2 - 4.5^2) below the centre, the cap above of height
/// c = rb + k: the same forms with 4.5, rb and k. The move keeps every face, edge and vertex.
#[test]
fn a_ball_wider_than_its_pin_meets_it_below_its_centre() {
    let base = [0.0; 3];
    for rb in [5.0002, 5.01, 5.1] {
        let halved = |r: f64, big: f64, below: f64| {
            let c = big + below;
            let v = (PI * r * r * (10.0 - below) + PI * c * c * (3.0 * big - c) / 3.0) / 2.0;
            let a = PI * r * (10.0 - below)
                + PI * big * c
                + PI * r * r / 2.0
                + 2.0 * r * (10.0 - below)
                + PI * big * big
                - big * big * acos(below / big)
                + r * below;
            (v, a)
        };
        let what = format!("ball {rb} dome out");
        let b = ball_pin(false, base, rb);
        let before = counts(&b);
        let dome = face(&b, |s| matches!(s, Surface::Sphere(_)));
        let moved = with_cx(|cx| offset_faces(&b, &[(dome, mm(0.5))], Join::Extend, cx))
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .body;
        let big = rb + 0.5;
        check_moved(
            &what,
            &moved,
            before,
            halved(5.0, big, (big * big - 25.0).sqrt()),
            base,
        );

        let what = format!("ball {rb} side in");
        let b = ball_pin(false, base, rb);
        let side = face(&b, |s| matches!(s, Surface::Cylinder(_)));
        let moved = with_cx(|cx| offset_faces(&b, &[(side, mm(-0.5))], Join::Extend, cx))
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .body;
        check_moved(
            &what,
            &moved,
            before,
            halved(4.5, rb, (rb * rb - 20.25).sqrt()),
            base,
        );
    }
}
