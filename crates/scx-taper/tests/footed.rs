// Written for solidcorex. Apache-2.0.
//! A tapered extrusion with a straight foot (KC-4, SolidCraft's `extrude_tapered_between`):
//! straight walls for the foot, then walls sloping to the end the taper gives over the
//! whole span.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::Document;
use scx_brep::op::{PlainCx, Scratch};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Corner, Region, Segment};
use scx_surface::Surface;
use scx_taper::{FootedError, Span, Taper, extrude_footed};

fn doc() -> Document {
    Document::default()
}

/// The square `[-a, a]^2`.
fn square(a: f64) -> Region {
    let p = [[-a, -a], [a, -a], [a, a], [-a, a]];
    let segs = (0..4)
        .map(|i| {
            let (s, e) = (p[i], p[(i + 1) % 4]);
            Segment::line(Point2::new(s[0], s[1]), Point2::new(e[0], e[1]))
        })
        .collect();
    Region::new(segs, Vec::new(), doc().resolution()).unwrap()
}

fn volume(b: &scx_brep::Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

fn frame() -> Frame {
    Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap()
}

fn span(a: f64, b: f64) -> Span {
    Span::new(Length::from_mm(a), Length::from_mm(b))
}

/// A square of side 10 tapered 5 degrees inward over 10, its first 2 straight: the prism
/// `100 x 2`, then the frustum from side 10 at the knee to the side the taper gives over the
/// whole 10, `10 - 20 tan 5deg`, over 8: `h / 3 (A0 + A1 + sqrt(A0 A1))`. The foot's walls are
/// planes square to the base, the slope's planes leaning; one start cap and one end cap.
#[test]
fn a_footed_square_taper_is_a_prism_under_a_frustum() {
    let angle = 5.0_f64.to_radians();
    let made = extrude_footed(
        &square(5.0),
        &frame(),
        span(0.0, 10.0),
        Taper::new(angle, Corner::Extend),
        Length::from_mm(2.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let side = 10.0 - 20.0 * fmath::tan(angle);
    let (a0, a1) = (100.0, side * side);
    let want = 200.0 + 8.0 / 3.0 * (a0 + a1 + 10.0 * side);
    let got = volume(&made.body);
    assert!((got - want).abs() <= 1e-9 * want, "{got} vs {want}");
    assert_eq!(made.faces.ends.len(), 1);
    assert_eq!(made.faces.walls[0].len(), 4);
    assert_eq!(made.body.faces().count(), 10);
    for [low, high] in &made.faces.walls[0] {
        assert_ne!(low, high);
        let Surface::Plane(p) = made.body.face(*low).unwrap().surface() else {
            panic!("foot wall");
        };
        assert!(p.frame().z().as_vec().dot(Vec3::Z).abs() < 1e-12);
        assert!(matches!(
            made.body.face(*high).unwrap().surface(),
            Surface::Plane(_)
        ));
    }
}

/// A foot at or past the span's end is refused by name.
#[test]
fn a_foot_reaching_the_end_is_refused() {
    let err = extrude_footed(
        &square(5.0),
        &frame(),
        span(0.0, 10.0),
        Taper::new(0.1, Corner::Extend),
        Length::from_mm(10.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap_err();
    assert!(matches!(err, FootedError::Foot { .. }), "{err:?}");
}
