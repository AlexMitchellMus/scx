// Written for solidcorex. Apache-2.0.
//! The pin's kernel `placement` cases (TP-kernel-c, 81 §46) that a placed body answers,
//! judged against closed forms. A map is applied by `Draft::transform`; what is asked is
//! what the pin's tests ask of its placed bodies:
//!
//! - a box under a scale or shear keeps plane faces and its topology, and has the volume
//!   |det| x 1000;
//! - long boxes mirrored keep every straight edge a line, the volume, and the mirrored box;
//! - a mirrored cylinder keeps its two end circles as circles of the same radius, centred on
//!   the mirrored axis, and its volume pi r^2 h;
//! - a plate with a hole, mirrored, is a proved solid of the same volume;
//! - a cylinder (a wall with a seam used twice) under rigid motions keeps that seam, its
//!   counts, and its volume.
#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Contacts, contract};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::Axis;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made::{Hole, block, cylinder, plate};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn doc() -> Document {
    Document::default()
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

fn moved(b: &Brep, a: &Affine) -> Brep {
    let mut d = b.edit();
    d.transform(a, &doc()).unwrap();
    d.finish(&doc())
        .unwrap_or_else(|u| panic!("finish after the map: {}", u.cause))
        .0
}

fn proved(b: &Brep) -> bool {
    let d = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::default(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    contract(b, &mut cx, Contacts::Refused).is_ok()
}

fn counts(b: &Brep) -> (usize, usize, usize) {
    (b.faces().count(), b.edges().count(), b.vertices().count())
}

fn mirror_x() -> Affine {
    Affine::reflection(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap()
}

fn box_at(lo: [f64; 3], size: [f64; 3]) -> Brep {
    let f = Frame::new(
        Point3::new(lo[0], lo[1], lo[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    block(&f, size.map(mm), &doc()).unwrap().body
}

#[test]
fn a_box_under_a_scale_or_shear_keeps_its_planes_and_has_the_determinants_volume() {
    let source = box_at([0.0; 3], [10.0; 3]);
    let x = Vec3::new;
    for (a, want) in [
        // A stretch 2, 3, 0.5: determinant 3.
        (
            Affine::from_axes(
                x(2.0, 0.0, 0.0),
                x(0.0, 3.0, 0.0),
                x(0.0, 0.0, 0.5),
                Point3::ORIGIN,
            ),
            3000.0,
        ),
        // Z stretched by 1.0001, and moved: determinant 1.0001.
        (
            Affine::from_axes(
                x(1.0, 0.0, 0.0),
                x(0.0, 1.0, 0.0),
                x(0.0, 0.0, 1.0001),
                Point3::new(5.0, 0.0, 0.0),
            ),
            1000.1,
        ),
        // A shear (y gains half of x) with z doubled: determinant 2.
        (
            Affine::from_axes(
                x(1.0, 0.5, 0.0),
                x(0.0, 1.0, 0.0),
                x(0.0, 0.0, 2.0),
                Point3::ORIGIN,
            ),
            2000.0,
        ),
    ] {
        let m = moved(&source, &a);
        assert_eq!(counts(&m), counts(&source));
        assert!(m.faces().all(|f| matches!(f.surface(), Surface::Plane(_))));
        let got = vol(&m);
        assert!((got - want).abs() < 1e-6, "{got} vs {want}");
        assert!(proved(&m));
    }
    // A mirror with a stretch of 2: determinant -2, volume 2000.
    let a = Affine::from_axes(
        x(-2.0, 0.0, 0.0),
        x(0.0, 1.0, 0.0),
        x(0.0, 0.0, 1.0),
        Point3::ORIGIN,
    );
    let m = moved(&source, &a);
    assert!((vol(&m) - 2000.0).abs() < 1e-6 && proved(&m));
}

#[test]
fn long_boxes_mirrored_keep_their_lines_their_volume_and_their_box() {
    for (corner, size) in [
        ([100.0, 0.0, 0.0], [50.0, 500.0, 50.0]),
        ([100.0, 0.0, 0.0], [50.0, 900.0, 50.0]),
        ([3000.0, -450.0, 0.0], [50.0, 1100.0, 50.0]),
        ([100.0, 0.0, 0.0], [2000.0, 50.0, 50.0]),
        ([100.0, 0.0, 0.0], [50.0, 50.0, 2000.0]),
    ] {
        let body = box_at(corner, size);
        let m = moved(&body, &mirror_x());
        for e in m.edges() {
            assert!(
                matches!(
                    e.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Line(_),
                        ..
                    }
                ),
                "{corner:?} {size:?}: a straight edge is not a line"
            );
        }
        let want = size[0] * size[1] * size[2];
        let got = vol(&m);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "{corner:?}: {got} vs {want}"
        );
        // The mirrored box: x runs from -(corner x + size x) to -corner x; the body's box
        // holds it and is no more than a hair wider (it is an enclosure).
        let b = m.bounding_box().unwrap();
        let (lo, hi) = (b.min_at(Axis::X), b.max_at(Axis::X));
        let (want_lo, want_hi) = (-(corner[0] + size[0]), -corner[0]);
        assert!(lo <= want_lo + 1e-9 && hi >= want_hi - 1e-9, "{lo} {hi}");
        assert!(want_lo - lo < 1e-3 && hi - want_hi < 1e-3, "{lo} {hi}");
        assert!(proved(&m), "{corner:?} {size:?}");
    }
}

#[test]
fn a_mirrored_cylinder_keeps_its_end_circles_as_circles() {
    // A cylinder of radius 10 and height 100 on the axis x = 50; mirrored in x = 0 its axis
    // is x = -50. The ends stay circles of radius 10 centred on it, not NURBS circles.
    let f = Frame::new(
        Point3::new(50.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let body = cylinder(&f, mm(10.0), mm(100.0), &doc()).unwrap().body;
    let m = moved(&body, &mirror_x());
    let mut circles = 0;
    for e in m.edges() {
        match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            } => {}
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            } => {
                circles += 1;
                assert!(
                    (c.radius().mm() - 10.0).abs() < 1e-12,
                    "radius {}",
                    c.radius().mm()
                );
                let o = c.frame().origin();
                assert!(
                    (o.x + 50.0).abs() < 1e-12 && o.y.abs() < 1e-12,
                    "centre {o:?}"
                );
            }
            other => panic!("a curved edge of the mirrored cylinder is not a circle: {other:?}"),
        }
    }
    assert_eq!(circles, 2);
    let want = PI * 100.0 * 100.0;
    assert!((vol(&m) - want).abs() <= 1e-9 * want, "{}", vol(&m));
    assert!(proved(&m));
}

#[test]
fn a_mirrored_plate_with_a_hole_is_a_proved_solid_of_the_same_volume() {
    // A plate 30 x 40 x 20 with a through hole of radius 5 at (20, 20): the hole's wall
    // turns inside out under the mirror in x = 30. The volume is 24000 - 25 pi 20.
    let made = plate(
        &Frame::WORLD,
        [30.0, 40.0],
        mm(20.0),
        &[Hole {
            centre: [20.0, 20.0],
            radius: 5.0,
        }],
        &doc(),
    )
    .unwrap();
    let a = Affine::reflection(Point3::new(30.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let m = moved(&made.body, &a);
    let want = 24_000.0 - PI * 25.0 * 20.0;
    assert!((vol(&made.body) - want).abs() < 1e-6 * want);
    assert!((vol(&m) - want).abs() < 1e-6 * want, "{}", vol(&m));
    assert!(proved(&m));
}

#[test]
fn a_cylinder_with_a_seam_keeps_it_under_rigid_motions() {
    // The wall's loop uses the seam edge twice. Under the identity, a shift and a quarter
    // turn about z with a lift, the counts, the double use and the volume 2000 pi stay.
    let body = cylinder(&Frame::WORLD, mm(10.0), mm(20.0), &doc())
        .unwrap()
        .body;
    let twice = |b: &Brep| {
        b.faces().any(|f| {
            f.loops().any(|l| {
                let ids: Vec<_> = l.uses().map(|u| u.edge().id()).collect();
                ids.iter()
                    .any(|e| ids.iter().filter(|x| *x == e).count() > 1)
            })
        })
    };
    assert!(twice(&body));
    for a in [
        Affine::IDENTITY,
        Affine::translation(Vec3::new(10.0, 10.0, 0.0)),
        Affine::translation(Vec3::new(10.0, 10.0, 30.0))
            * Affine::rotation(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0), PI / 2.0).unwrap(),
    ] {
        let m = moved(&body, &a);
        assert_eq!(counts(&m), counts(&body));
        assert!(twice(&m), "the seam stays used twice");
        assert!((vol(&m) - 2000.0 * PI).abs() < 1e-6, "{}", vol(&m));
        assert!(proved(&m));
    }
}
