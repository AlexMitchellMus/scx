// Written for solidcorex. Apache-2.0.
//! Rims whose blend closes to a point (row `BL31b`'s truth). A cylinder of radius 5 and
//! height 10 has its top rim blended as large as the top:
//!
//! - a round of radius 5: the ball's centre stands still on the axis at `(0, 0, 5)`, the
//!   round is the upper hemisphere and the top disc is gone; the volume is the cylinder
//!   below plus the half ball, `25 pi 5 + 250 pi / 3 = 625 pi / 3`, the area the wall, the
//!   floor and the half sphere, `50 pi + 25 pi + 50 pi = 125 pi`;
//! - an equal chamfer of 5: a cone from the wall at `z = 5` to the apex `(0, 0, 10)`, the
//!   volume `125 pi + 125 pi / 3 = 500 pi / 3`.
//!
//! - a pocket 50 by 30 with corners of radius 4, 10 deep in an 80 by 60 by 16 block, its
//!   floor rounded with radius 4: at each corner the ball stands still on the corner's axis
//!   and the round is a sphere's eighth, its floor rail the axis point, so the floor keeps
//!   sharp corners there. The block less the pocket, `76800 - 10 (1436 + 16 pi)`, gains
//!   the straight spandrels, `128 (16 - 4 pi)`, and the corners' solid of revolution, the
//!   cylinder `r 4, h 4` less the half ball, `64 pi - 128 pi / 3`: in all
//!   `64488 - 1952 pi / 3`.
//!
//! Each built body passes the check as a solid and repeats bit for bit.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_make::{Span, cylinder, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn can() -> Brep {
    cylinder(
        &Frame::WORLD,
        mm(5.0),
        mm(10.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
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

fn pt(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The block with the round-cornered pocket cut 10 deep into its top.
fn pocketed() -> Brep {
    let doc = Document::default();
    let block = Region::new(
        vec![
            Segment::line(pt(-40.0, -30.0), pt(40.0, -30.0)),
            Segment::line(pt(40.0, -30.0), pt(40.0, 30.0)),
            Segment::line(pt(40.0, 30.0), pt(-40.0, 30.0)),
            Segment::line(pt(-40.0, 30.0), pt(-40.0, -30.0)),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let fwd = Sense::Forward;
    let pocket = Region::new(
        vec![
            Segment::line(pt(-21.0, -15.0), pt(21.0, -15.0)),
            Segment::arc(pt(21.0, -11.0), pt(21.0, -15.0), pt(25.0, -11.0), fwd),
            Segment::line(pt(25.0, -11.0), pt(25.0, 11.0)),
            Segment::arc(pt(21.0, 11.0), pt(25.0, 11.0), pt(21.0, 15.0), fwd),
            Segment::line(pt(21.0, 15.0), pt(-21.0, 15.0)),
            Segment::arc(pt(-21.0, 11.0), pt(-21.0, 15.0), pt(-25.0, 11.0), fwd),
            Segment::line(pt(-25.0, 11.0), pt(-25.0, -11.0)),
            Segment::arc(pt(-21.0, -11.0), pt(-25.0, -11.0), pt(-21.0, -15.0), fwd),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let a = extrude(
        &block,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(16.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let b = extrude(
        &pocket,
        &Frame::WORLD,
        Span::new(mm(6.0), mm(17.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&a, &b, BooleanOp::Subtract, &mut cx).unwrap().body
}

/// The edges at height `z` blended, built twice: a solid that passes the contract, the
/// same record bytes both times.
fn built(body: &Brep, z: f64, size: &Size, section: Section) -> Brep {
    let rim = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()).z - z).abs() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    let asks = [BlendAsk {
        edges: rim,
        size: size.clone(),
        section,
    }];
    let run = || {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        blend_with(body, &asks, &BlendOptions::default(), &mut cx)
            .unwrap()
            .done
            .body
    };
    let (a, b) = (run(), run());
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&a, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(&a, &mut cx, Contacts::Refused).unwrap();
    assert_eq!(
        scx_record::encode(&a).unwrap(),
        scx_record::encode(&b).unwrap()
    );
    a
}

fn close(got: f64, want: f64) {
    assert!((got - want).abs() <= 1e-6 * want.abs(), "{got} != {want}");
}

#[test]
fn a_round_as_large_as_the_top_makes_a_dome() {
    let b = built(&can(), 10.0, &Size::Radius(mm(5.0)), Section::Circle);
    close(vol(&b), 625.0 * PI / 3.0);
    // the top disc is gone: wall, floor and the half sphere
    assert_eq!(b.faces().count(), 3);
    assert!(b.faces().any(|f| matches!(f.surface(), Surface::Sphere(_))));
}

#[test]
fn a_chamfer_as_large_as_the_top_makes_a_cone_to_its_apex() {
    let b = built(
        &can(),
        10.0,
        &Size::Chamfer(Chamfer::Equal(mm(5.0))),
        Section::Chord,
    );
    close(vol(&b), 500.0 * PI / 3.0);
    assert_eq!(b.faces().count(), 3);
    assert!(b.faces().any(|f| matches!(f.surface(), Surface::Cone(_))));
}

#[test]
fn a_round_short_of_the_top_is_still_a_torus() {
    // the pole path stays out of an ordinary rim: radius 2, the Pappus volume
    let r = 2.0;
    let area = r * r * (1.0 - PI / 4.0);
    let c = r * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
    let want = 250.0 * PI - area * 2.0 * PI * (5.0 - c);
    let b = built(&can(), 10.0, &Size::Radius(mm(r)), Section::Circle);
    close(vol(&b), want);
    assert_eq!(b.faces().count(), 4);
}

#[test]
fn a_pocket_floor_round_as_tight_as_its_corners_is_a_sphere_at_each() {
    let b = built(&pocketed(), 6.0, &Size::Radius(mm(4.0)), Section::Circle);
    close(vol(&b), 64488.0 - 1952.0 * PI / 3.0);
    let spheres = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
        .count();
    assert_eq!(spheres, 4);
}
