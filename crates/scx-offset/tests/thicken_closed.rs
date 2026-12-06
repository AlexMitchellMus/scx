// Written for solidcorex. Apache-2.0.
//! The pin's `thicken_closed` (tangency-labs/solidcore #26164, SolidCraft#2693): a closed body
//! made a hollow two-shell solid of one wall thickness. scx has no separate entry: the
//! one-sided thicken is [`shell`] with no open face (positive: the wall outside the body,
//! negative: inside it), and the symmetric one is [`offset_sheet`] by half the thickness
//! followed by that shell, inward by the whole thickness. Ported from the pin's
//! `solidcore-ops` offset test `thicken_closed_*` (sphere, cube, torus; refusals): each result
//! is held to the closed-form volume and area of its two shells and the check (`Solid`).
//!
//! Not ported: the inside-out cube (an scx body has no inward-facing closed shell to start
//! from: the record reader orients a closed shell), and the pin's error names (`NoRoom`,
//! `Argument`): scx refuses by its own typed causes, asserted here as refusals. A wall
//! exactly as thick as the room inside (a ball or a cube, `-10`, symmetric `20`) is refused
//! as the pin refuses it (PF1439): scx names the wall's room, [`OffsetError::WallTooThin`].
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, offset_sheet, shell};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn world() -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn ball() -> Brep {
    scx_make::sphere(
        &world(),
        mm(10.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn cube() -> Brep {
    scx_make::block(
        &world(),
        [mm(20.0); 3],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn ring() -> Brep {
    scx_make::torus(
        &world(),
        mm(20.0),
        mm(4.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// The pin's `thicken_closed(body, t, symmetric)` in scx calls.
fn thicken_closed(b: &Brep, t: f64, symmetric: bool) -> Result<Brep, OffsetError> {
    with_cx(|cx| {
        if symmetric {
            let half = t.abs() / 2.0;
            let grown = offset_sheet(b, mm(half), Join::Extend, cx)?.body;
            shell(&grown, &[], mm(-t.abs()), Join::Extend, cx).map(|d| d.body)
        } else {
            shell(b, &[], mm(t), Join::Extend, cx).map(|d| d.body)
        }
    })
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

/// The pin's `check_hollow`: the volume and area of the two shells to 1e-9, and the check.
fn hollow(b: &Brep, want_v: f64, want_a: f64, label: &str) {
    let acc = RelAccuracy::new(1e-12).unwrap();
    let v = volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let a = area(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!(rel(v, want_v) < 1e-9, "{label}: V {v} vs {want_v}");
    assert!(rel(a, want_a) < 1e-9, "{label}: A {a} vs {want_a}");
    let class = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid, "{label}");
}

#[test]
fn a_ball_thickens_closed_out_in_and_both_ways() {
    let v = |r: f64| 4.0 / 3.0 * PI * r * r * r;
    let a = |r: f64| 4.0 * PI * r * r;
    for (t, sym, ro, ri, label) in [
        (2.0, false, 12.0, 10.0, "sphere +2"),
        (-2.0, false, 10.0, 8.0, "sphere -2"),
        (2.0, true, 11.0, 9.0, "sphere sym 2"),
    ] {
        let made = thicken_closed(&ball(), t, sym).unwrap_or_else(|e| panic!("{label}: {e:?}"));
        hollow(&made, v(ro) - v(ri), a(ro) + a(ri), label);
        assert_eq!(made.faces().count(), 2, "{label}");
    }
}

#[test]
fn a_cube_thickens_closed_out_in_and_both_ways() {
    for (t, sym, ao, ai, label) in [
        (2.0, false, 24.0, 20.0, "cube +2"),
        (-2.0, false, 20.0, 16.0, "cube -2"),
        (2.0, true, 22.0, 18.0, "cube sym 2"),
    ] {
        let made = thicken_closed(&cube(), t, sym).unwrap_or_else(|e| panic!("{label}: {e:?}"));
        hollow(
            &made,
            ao * ao * ao - ai * ai * ai,
            6.0 * (ao * ao + ai * ai),
            label,
        );
        assert_eq!(made.faces().count(), 12, "{label}");
        assert_eq!(made.edges().count(), 24, "{label}");
        assert_eq!(made.vertices().count(), 16, "{label}");
    }
}

#[test]
fn a_torus_thickens_closed_out_in_and_both_ways() {
    let v = |r: f64| 2.0 * PI * PI * 20.0 * r * r;
    let a = |r: f64| 4.0 * PI * PI * 20.0 * r;
    for (t, sym, ro, ri, label) in [
        (1.0, false, 5.0, 4.0, "torus +1"),
        (-1.0, false, 4.0, 3.0, "torus -1"),
        (2.0, true, 5.0, 3.0, "torus sym 2"),
    ] {
        let made = thicken_closed(&ring(), t, sym).unwrap_or_else(|e| panic!("{label}: {e:?}"));
        hollow(&made, v(ro) - v(ri), a(ro) + a(ri), label);
        assert_eq!(made.faces().count(), 2, "{label}");
    }
}

#[test]
fn a_closed_thicken_past_the_room_inside_is_refused() {
    for (t, sym) in [(-12.0, false), (24.0, true)] {
        assert!(
            thicken_closed(&ball(), t, sym).is_err(),
            "sphere t {t} sym {sym}"
        );
    }
    for (t, sym) in [(-12.0, false), (22.0, true)] {
        assert!(
            thicken_closed(&cube(), t, sym).is_err(),
            "cube t {t} sym {sym}"
        );
    }
    for (t, sym) in [(-4.0, false), (-5.0, false), (10.0, true)] {
        assert!(
            thicken_closed(&ring(), t, sym).is_err(),
            "torus t {t} sym {sym}"
        );
    }
}

/// PF1439: a wall exactly as thick as the room inside leaves a cavity of no volume; the pin's
/// room test shows no cavity there (`NoRoom`), and scx refuses it as the wall's room. The
/// torus's exact case is refused in both already (above).
#[test]
fn a_closed_thicken_of_exactly_the_room_inside_is_refused() {
    for (b, t, sym, label) in [
        (ball(), -10.0, false, "sphere -10"),
        (ball(), 20.0, true, "sphere sym 20"),
        (cube(), -10.0, false, "cube -10"),
        (cube(), 20.0, true, "cube sym 20"),
    ] {
        match thicken_closed(&b, t, sym) {
            Err(OffsetError::WallTooThin { asked, .. }) => {
                assert!(
                    (asked.mm() - t.abs()).abs() < 1e-12,
                    "{label}: asked {asked:?}"
                );
            }
            other => panic!("{label}: {:?}", other.map(|b| b.faces().count())),
        }
    }
}

#[test]
fn a_hollow_body_is_not_thickened_closed_again() {
    let once = thicken_closed(&cube(), -2.0, false).unwrap();
    assert!(thicken_closed(&once, 1.0, false).is_err());
}
