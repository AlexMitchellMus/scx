// Written for solidcorex. Apache-2.0.
//! A blend beside a closed face's seam (row LP1-NG1; the pin's `blend_seam_band` tests,
//! #24721 and #24940). The pin turned a cylinder's seam out of a chain's band when the
//! blend failed there; scx's cylinder carries the band across its seam, so the same
//! opening blends alike wherever the pin's seam lies outside the opening. The truth is the
//! twin: the same body with the seam turned to the opening's far side.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_make::{block, cylinder};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The plate 40 x 40 x 10, a pin r 3 along -Y from (20, 0, 5), its seam at `seam` degrees
/// from +X toward +Z about it, joined, and a vertical hole r 1 at (20 + dx, -10) cut.
fn cross_hole(seam: f64, dx: f64) -> Brep {
    let doc = Document::default();
    let plate = block(&Frame::WORLD, [mm(40.0), mm(40.0), mm(10.0)], &doc)
        .unwrap()
        .body;
    let (s, c) = fmath::sin_cos(seam.to_radians());
    let frame = Frame::new(
        Point3::new(20.0, 0.0, 5.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(c, 0.0, s),
    )
    .unwrap();
    let pin = cylinder(&frame, mm(3.0), mm(20.0), &doc).unwrap().body;
    let hole_frame = Frame::new(
        Point3::new(20.0 + dx, -10.0, -5.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let hole = cylinder(&hole_frame, mm(1.0), mm(20.0), &doc).unwrap().body;
    with_cx(|cx| {
        let joined = boolean(&plate, &pin, BooleanOp::Union, cx).unwrap().body;
        boolean(&joined, &hole, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    })
}

/// The edges of the stand-in's top opening: on the pin r 3 about (20, y, 5) and the hole
/// r 1 about (20 + dx, -10, z), above the pin's axis (sampled).
fn opening(b: &Brep, dx: f64) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=16).all(|i| {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 16.0;
                let p = curve.point(t);
                let on_pin = (fmath::hypot(p.x - 20.0, p.z - 5.0) - 3.0).abs() < 1e-5;
                let on_hole = (fmath::hypot(p.x - 20.0 - dx, p.y + 10.0) - 1.0).abs() < 1e-5;
                on_pin && on_hole && p.z > 5.0
            })
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `size` and `section` on every edge of the opening of `cross_hole(seam, dx)`; the
/// result checked a solid with no clashes; its volume and face count.
fn blend_opening(seam: f64, dx: f64, size: Size, section: Section) -> (f64, usize) {
    let b = cross_hole(seam, dx);
    let edges = opening(&b, dx);
    assert!(!edges.is_empty(), "seam {seam}: no opening");
    with_cx(|cx| {
        let asks = [BlendAsk {
            edges,
            size,
            section,
        }];
        let out = blend_with(&b, &asks, &BlendOptions::default(), cx)
            .unwrap_or_else(|e| panic!("seam {seam} dx {dx}: {e:?}"))
            .done
            .body;
        let report = scx_check::check(&out, cx, Scope::Import).unwrap();
        assert_eq!(report.class, Class::Solid, "seam {seam} dx {dx}");
        scx_check::contract(&out, cx, Contacts::Refused).unwrap();
        (vol(&out), out.faces().len())
    })
}

/// The seams (degrees) where the opening of a hole `dx` off the pin's axis meets the pin's
/// top, and the twin's seam: the middle of the far side.
fn opening_span(dx: f64) -> (f64, f64, f64) {
    let low = fmath::acos((dx + 1.0) / 3.0).to_degrees();
    let high = fmath::acos((dx - 1.0) / 3.0).to_degrees();
    (low, high, 0.5 * (low + high) - 180.0)
}

fn assert_twin(got: (f64, usize), twin: (f64, usize), what: &str) {
    assert_eq!(got.1, twin.1, "{what}: faces");
    let rel = (got.0 - twin.0).abs() / twin.0;
    assert!(
        rel < 1e-9,
        "{what}: volume {} against the twin's {}",
        got.0,
        twin.0
    );
}

/// The pin's `round_beside_the_seam_equals_twin`: the seam at 35.12 degrees, beside the
/// opening of a hole 0.5 off the axis, rounded r 0.6.
#[test]
fn round_beside_the_seam_equals_twin() {
    let (low, _, twin_seam) = opening_span(0.5);
    assert!(35.12 < low);
    let section = Section::Circle;
    let twin = blend_opening(twin_seam, 0.5, Size::Radius(mm(0.6)), section);
    let got = blend_opening(35.12, 0.5, Size::Radius(mm(0.6)), section);
    assert_twin(got, twin, "round r 0.6");
}

/// The pin's chamfer twin: the seam at 35.12 degrees, a hole 1 off the axis, chamfered 0.3.
#[test]
fn chamfer_beside_the_seam_equals_twin() {
    let (low, _, twin_seam) = opening_span(1.0);
    assert!(35.12 < low);
    let size = Size::Chamfer(Chamfer::Equal(mm(0.3)));
    let twin = blend_opening(twin_seam, 1.0, size.clone(), Section::Chord);
    let got = blend_opening(35.12, 1.0, size, Section::Chord);
    assert_twin(got, twin, "chamfer 0.3");
}

/// The pin's centred sweep: a hole on the pin's axis rounded r 0.5, the seam on either
/// side of the opening; every seam builds the body with the seam opposite (#24940: the
/// pin turned only on a failure, and scx never needs to).
#[test]
fn centred_sweep_equals_twin() {
    let (low, high, _) = opening_span(0.0);
    let twin = blend_opening(-90.0, 0.0, Size::Radius(mm(0.5)), Section::Circle);
    for seam in [56.0, 68.0, 112.0, 124.0] {
        assert!(seam < low || seam > high);
        let got = blend_opening(seam, 0.0, Size::Radius(mm(0.5)), Section::Circle);
        assert_twin(got, twin, &format!("seam {seam}"));
    }
}
