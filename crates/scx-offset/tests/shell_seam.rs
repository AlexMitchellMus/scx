// Written for solidcorex. Apache-2.0.
//! The shell's seam step (research 80 `SE1b`, from the seam proposal researched by N3MI):
//! a drum drilled through its wall just short of its seam, whose hole's offset crosses the
//! seam, shelled closed and held to its closed-form volume; the outer wall keeps its seam.
//!
//! The case is the pin's #3353 drum (`issue_1453_shelled_cylinder_exact_edges.rs`), its
//! volume derived here in closed form (complete elliptic integrals by the AGM) where the
//! pin integrates it numerically.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_surface::Surface;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn doc() -> Document {
    Document::default()
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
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

/// The complete elliptic integrals `K(k)` and `E(k)` by the arithmetic-geometric mean
/// (Abramowitz and Stegun 17.6).
fn elliptic(k: f64) -> (f64, f64) {
    let (mut a, mut b, mut c) = (1.0_f64, (1.0 - k * k).sqrt(), k);
    let (mut sum, mut p) = (0.5 * c * c, 0.5);
    while c.abs() > 1e-17 {
        (a, b, c) = ((a + b) / 2.0, (a * b).sqrt(), (a - b) / 2.0);
        p *= 2.0;
        sum += p * c * c;
    }
    let big_k = PI / (2.0 * a);
    (big_k, big_k * (1.0 - sum))
}

/// The volume a drill of radius `r` takes from a drum of radius `big_r` (`r < big_r`), its
/// axis square to the drum's through the drum's axis, starting `d` from that axis:
/// `int (sqrt(R^2 - y^2) - d) dA` over the drill's disc, where
/// `int_{-r}^{r} 2 sqrt((r^2 - y^2)(R^2 - y^2)) dy = 4R/3 ((R^2 + r^2) E(k) - (R^2 - r^2) K(k))`
/// with `k = r / R`.
fn hole(big_r: f64, r: f64, d: f64) -> f64 {
    let (k, e) = elliptic(r / big_r);
    let lens = 4.0 * big_r / 3.0 * ((big_r * big_r + r * r) * e - (big_r * big_r - r * r) * k);
    lens - PI * r * r * d
}

/// The drum of radius 50 and height 120 about z, its seam at +x, drilled with a hole of
/// radius 3 from 30 out through the wall at height 60, the hole's rim stopping 1.7 degrees
/// short of the seam.
fn drum() -> Brep {
    let d = doc();
    let plain = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let drum = scx_make::cylinder(&plain, mm(50.0), mm(120.0), &mut PlainCx::new().cx(&d)).unwrap();
    let at = fmath::asin(3.0 / 50.0) + 1.7_f64.to_radians();
    let (c, s) = (fmath::cos(at), fmath::sin(at));
    let dir = Vec3::new(c, s, 0.0);
    let start = Point3::new(30.0 * c, 30.0 * s, 60.0);
    let frame = Frame::new(start, dir, Vec3::Z).unwrap();
    let drill = scx_make::cylinder(&frame, mm(3.0), mm(25.0), &mut PlainCx::new().cx(&d)).unwrap();
    with_cx(|cx| boolean(&drum.body, &drill.body, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The face on the cylinder of radius `r`.
fn wall(b: &Brep, r: f64) -> Surface {
    b.faces()
        .map(|f| f.surface().clone())
        .find(|s| matches!(s, Surface::Cylinder(c) if (c.radius().mm() - r).abs() < 1e-9))
        .unwrap()
}

#[test]
fn a_drum_drilled_short_of_its_seam_shells_closed() {
    let b = drum();
    let want = PI * 50.0 * 50.0 * 120.0
        - hole(50.0, 3.0, 30.0)
        - (PI * 48.0 * 48.0 * 116.0 - hole(48.0, 5.0, 28.0));
    let run = || {
        with_cx(|cx| shell(&b, &[], mm(-2.0), Join::Extend, cx))
            .unwrap()
            .body
    };
    let s = run();
    let v = vol(&s);
    assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
    assert_eq!(
        with_cx(|cx| scx_check::check(&s, cx, Scope::Import).unwrap().class),
        Class::Solid
    );
    // The outer drum and its hole, the cavity and its tube.
    assert_eq!(s.faces().count(), 10);
    // The outer wall is turned back: its seam is where the drum had it.
    assert_eq!(wall(&s, 50.0), wall(&b, 50.0));
    assert_eq!(
        scx_record::encode(&s).unwrap(),
        scx_record::encode(&run()).unwrap()
    );
}

/// The pin's case `shell/25115-shell-half-torus-notched-at-its-seam`: the upper half of a
/// torus (major radius 500, tube 0.5) with a vertical notch (a cylinder of radius 0.06 about
/// `(500.5 cos a, 500.5 sin a)`, up to 0.25) at its outer rim, shelled 0.05 inward with its
/// flat annulus open. The pin turns the torus band's seam clear of the notch first
/// (`shell_seams::placement_with`, `Clearance::TorusRims`); scx's shell needs no turn and
/// builds it with the notch on the seam (`a = 0`) and off it alike. Truth: the pin case's
/// analytic volume, `π² 500 (0.5² - 0.45²)` less the notch's overlap with the outer tube plus
/// its overlap with the cavity, enclosed in [234.40342077459, 234.40342080273] (the case's
/// tolerance, 2.5e-7, includes the enclosure).
#[test]
fn a_half_torus_notched_at_its_seam_shells_open() {
    let frame = |o: [f64; 3]| Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap();
    let torus = scx_make::torus(
        &frame([0.0; 3]),
        mm(500.0),
        mm(0.5),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let upper = scx_make::block(
        &frame([-600.0, -600.0, 0.0]),
        [mm(1200.0), mm(1200.0), mm(1.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let half = with_cx(|cx| boolean(&torus, &upper, BooleanOp::Intersect, cx))
        .unwrap()
        .body;
    for a in [0.0_f64, 1.0] {
        let notch = scx_make::cylinder(
            &frame([500.5 * fmath::cos(a), 500.5 * fmath::sin(a), -0.1]),
            mm(0.06),
            mm(0.35),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap()
        .body;
        let body = with_cx(|cx| boolean(&half, &notch, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
        let open: Vec<_> = body
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Plane(_)))
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(open.len(), 1, "a {a}");
        let done = with_cx(|cx| shell(&body, &open, mm(-0.05), Join::Extend, cx)).unwrap();
        let v = vol(&done.body);
        assert!(
            (v - 234.403_420_788_661_86).abs() <= 2.5e-7,
            "a {a}: volume {v}"
        );
        let class = with_cx(|cx| {
            scx_check::check(&done.body, cx, Scope::Import)
                .unwrap()
                .class
        });
        assert_eq!(class, Class::Solid, "a {a}");
    }
}
