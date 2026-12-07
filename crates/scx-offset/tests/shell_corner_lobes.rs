// Written for solidcorex. Apache-2.0.
//! The pin's `box_with_corner_cylinder_lobes_shells_unfilleted_and_filleted` (#25686,
//! SolidCraft #14376): a 30 x 30 x 12 box with a cylinder lobe r 5, h 6 about each top corner
//! line, shelled inward with its top open. A lobe's wall is a 270 degree open arc with no
//! seam edge, and one of its rims (where it meets the box wall) sits on the cylinder's chart
//! seam; the inward offset of that wall reaches past the rim, across the chart seam. The pin
//! turns the chart seam of such an open-arc face into the gap it does not cover before the
//! shell (`shell_seams::placement_with`'s open-arc branch) and widens an open revolution (the
//! rounded lobe top's) to a whole turn. scx's shell needs neither: a face's edges cross its
//! surface's chart seam with no vertex, so the offset wall is written as it reaches.
//!
//! Truth: the unrounded symmetric box is held to its closed form (the pin's, derived below);
//! the rounded and asymmetric ones to the pin's bounds (a cavity larger than the box's own and
//! less than the whole body).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{asin, powi};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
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

/// The frame at `o` about +Z, its x axis (a cylinder's chart seam) along +X.
fn at(o: [f64; 3]) -> Frame {
    Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap()
}

/// The box `[-15, 15]^2 x [0, 12]` with a lobe r 5, h 6 about each of `centres`, its top
/// arcs rounded by `round` where asked.
fn lobed_box(centres: &[(f64, f64)], round: Option<f64>) -> Brep {
    let d = Document::default();
    let mut body = scx_make::block(
        &at([-15.0, -15.0, 0.0]),
        [30.0, 30.0, 12.0].map(mm),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    for &(x, y) in centres {
        let lobe = scx_make::cylinder(
            &at([x, y, 0.0]),
            mm(5.0),
            mm(6.0),
            &mut PlainCx::new().cx(&d),
        )
        .unwrap()
        .body;
        body = with_cx(|cx| boolean(&body, &lobe, BooleanOp::Union, cx))
            .unwrap()
            .body;
    }
    let Some(r) = round else {
        return body;
    };
    // The lobes' top arcs: the circles at z = 6.
    let edges = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve {
                curve: c @ Curve::Circle(_),
                interval,
            } => (c.point(interval.mid()).z - 6.0).abs() < 1e-9,
            _ => false,
        })
        .map(scx_brep::Edge::id)
        .collect::<Vec<_>>();
    assert_eq!(edges.len(), centres.len(), "one top arc per lobe");
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(&body, &[ask], cx)).unwrap().done.body
}

fn top(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(p)
                if (p.frame().origin().z - 12.0).abs() < 1e-9
                    && p.frame().z().as_vec().z.abs() > 0.5)
        })
        .unwrap()
        .id()
}

/// `b` shelled by `t` inward, open at its top, checked solid; its volume.
fn shelled(what: &str, b: &Brep, t: f64) -> f64 {
    let s = with_cx(|cx| shell(b, &[top(b)], mm(-t), Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
        .body;
    assert_eq!(
        with_cx(|cx| scx_check::check(&s, cx, Scope::Import).unwrap().class),
        Class::Solid,
        "{what}"
    );
    vol(&s)
}

const SYM: [(f64, f64); 4] = [(-15.0, 15.0), (15.0, 15.0), (15.0, -15.0), (-15.0, -15.0)];
const ASYM: [(f64, f64); 4] = [(-15.0, 15.0), (16.5, 15.0), (15.0, -15.0), (-15.0, -15.0)];

/// The cavity of the unrounded symmetric box shelled by `t` (open at its top), closed form.
/// The cavity is the box moved in by `t` and, from `t` to `6 - t`, four lobe sections: the
/// disc r `5 - t` about the corner less what lies inside the inner box (`x, y` past the
/// corner's lines moved in by `t`). With the corner at the origin and the inner box
/// `x >= t, y <= -t`, the section outside it is the disc less the quarter `x > t, y < -t`:
/// `pi r^2 - (pi r^2 / 4 - 2 (t sqrt(r^2 - t^2) + r^2 asin(t / r)) / 2 + t^2)`, the pin's
/// `0.75 pi r^2 + t sqrt(r^2 - t^2) + r^2 asin(t / r) - t^2`.
fn cavity(t: f64) -> f64 {
    let r = 5.0 - t;
    let lobe = 0.75 * PI * r * r + t * (r * r - t * t).sqrt() + r * r * asin(t / r) - t * t;
    (12.0 - t) * powi(30.0 - 2.0 * t, 2) + (6.0 - 2.0 * t) * 4.0 * lobe
}

/// The unrounded symmetric box: the body less [`cavity`]. Each lobe adds three quarters of
/// its disc to the box.
#[test]
fn a_box_with_corner_lobes_shells_to_its_closed_form() {
    for t in [1.0_f64, 2.0] {
        let b = lobed_box(&SYM, None);
        let outer = 30.0 * 30.0 * 12.0 + 3.0 * PI * 25.0 * 6.0;
        assert!((vol(&b) - outer).abs() <= 1e-9 * outer, "the body");
        let want = outer - cavity(t);
        let got = shelled(&format!("t {t}"), &b, t);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "t {t}: {got:.12} want {want:.12}"
        );
    }
}

/// The lobes' top arcs rounded by `r` no larger than the wall `t` (the pin's case is
/// `r = t = 2`): the round's offset collapses, and the round ends on the box's walls, which
/// it meets concave. The shell drops the round (`scx_offset` drop: a round no larger than the
/// wall erodes as the sharp edge does, a ball of radius `t` in the body being a union of balls
/// of radius `r` in it), so the cavity is the unrounded box's, [`cavity`], and the shell is the
/// rounded body less it. The pin builds all three (2 and 2 is its own case) to the same volume.
#[test]
fn corner_lobes_rounded_no_larger_than_the_wall_shell_to_the_sharp_cavity() {
    // The pin's shells of the same bodies (probed on the pin, `solidcore_ops::offset::shell`).
    for (r, t, pin) in [
        (2.0, 2.0, 5154.0786788656405),
        (1.5, 2.0, 5185.2947858331045),
        (1.0, 1.0, 2856.554835837267),
    ] {
        let what = format!("round {r} t {t}");
        let b = lobed_box(&SYM, Some(r));
        let want = vol(&b) - cavity(t);
        let got = shelled(&what, &b, t);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "{what}: {got:.12} want {want:.12}"
        );
        assert!(
            (pin - want).abs() <= 1e-6 * want,
            "{what}: the pin {pin:.12} want {want:.12}"
        );
    }
}

/// The rounded boxes with a round larger than the wall, and the asymmetric box (a lobe 1.5
/// past the box's corner), each within the wall the pin asks of it: the cavity holds more than
/// the box's own and less than the body.
#[test]
fn rounded_and_asymmetric_corner_lobes_shell() {
    for (what, centres, round, t) in [
        ("sym round 2.4 t 1", &SYM, Some(2.4), 1.0),
        ("sym round 2.5 t 1", &SYM, Some(2.5), 1.0),
        ("sym round 2.5 t 1.5", &SYM, Some(2.5), 1.5),
        ("asym t 1", &ASYM, None, 1.0),
    ] {
        let b = lobed_box(centres, round);
        let before = vol(&b);
        let got = shelled(what, &b, t);
        let least = (12.0 - t) * powi(30.0 - 2.0 * t, 2);
        assert!(
            got > 0.0 && got < before - least,
            "{what}: {got} (body {before}, box cavity {least})"
        );
    }
}

/// The pin's last case, the asymmetric box with its lobes' tops rounded 2.5, shelled 0.8, and
/// the symmetric box the same. A round 2.5 on a lobe r 5 is a torus of major radius 2.5 about
/// the lobe's axis; shelled by `t` its offset (minor radius `2.5 - t`) has its inner equator
/// at `t` from the axis, where the box walls' offsets (also `t` from the axis, the lobe being
/// about the box's corner) touch it: their sections cross themselves there, at the corner of
/// four of the torus's pieces (PF1938). Both build, to the pin's volumes (probed on the pin,
/// `solidcore_ops::offset::shell`), within the pin's bounds.
#[test]
fn corner_lobes_rounded_2_5_shell_0_8_through_the_crossing_sections() {
    for (what, centres, pin) in [
        ("asym round 2.5 t 0.8", &ASYM, 2301.808814091451),
        ("sym round 2.5 t 0.8", &SYM, 2278.8098861790327),
    ] {
        let b = lobed_box(centres, Some(2.5));
        let before = vol(&b);
        let got = shelled(what, &b, 0.8);
        let least = (12.0 - 0.8) * powi(30.0 - 1.6, 2);
        assert!(got > 0.0 && got < before - least, "{what}: {got}");
        assert!(
            (got - pin).abs() <= 1e-9 * pin,
            "{what}: {got:.12} the pin {pin:.12}"
        );
    }
}
