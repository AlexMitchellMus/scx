// Written for solidcorex. Apache-2.0.
//! A sheet of revolution thickened toward a bend's centre by its radius or more
//! (brep-bench row `BB5`: `thicken/cup-past-its-bend`, `narrow-cup-thickened-twice-its-bend`,
//! `pan-thickened-three-times-its-bend`). The bend's offset turns inside out; the floor
//! moved up and the wall moved in meet in a concave edge instead, and the bend fills the
//! quarter disc behind it. Each is held to its closed-form volume and area, the check
//! (`Solid`) and equal record bytes on a second run.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{PI, TAU};
use scx_brep::op::PlainCx;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Bound, face};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, Thicken, thicken};
use scx_planar::{Region, Segment};
use scx_stitch::{Want, stitch};
use scx_surface::{Cylinder, Surface, Torus};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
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

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-8 * b.abs().max(1.0), "{a} != {b}");
}

fn at(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn on_box(s: &Surface, u0: f64, v0: f64, u1: f64, v1: f64) -> Brep {
    let b = Bound::Box(Extent2d::from_bounds(u0, v0, u1, v1).unwrap());
    face(s, &b, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

/// The cup: the floor disc of radius `c` in z = 0, the quarter torus of tube radius `r`
/// about the circle of radius `c` at z = r, and the cylinder of radius `c + r` up to `top`.
fn cup(c: f64, r: f64, top: f64) -> Brep {
    let d = Document::default();
    let disc = Region::new(
        vec![Segment::circle(Point2::new(0.0, 0.0), c, Sense::Forward)],
        vec![],
        d.resolution(),
    )
    .unwrap();
    let floor = scx_make::sheet(&[disc], &at(0.0), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body;
    let t = Torus::new(at(r), mm(c), mm(r), Sense::Forward).unwrap();
    let bend = on_box(&Surface::Torus(t), 0.0, 0.75, 1.0, 1.0);
    let w = Cylinder::new(at(r), mm(c + r), Sense::Forward).unwrap();
    let wall = on_box(&Surface::Cylinder(w), 0.0, 0.0, TAU * (c + r), top - r);
    let parts = [floor, bend, wall];
    let refs: Vec<&Brep> = parts.iter().collect();
    with_cx(|cx| stitch(&refs, Want::Sheets, cx))
        .unwrap()
        .done
        .body
}

/// The cup thickened `t >= r` inward: the floor's slab, the wall's, less the ring they
/// share, and the bend's quarter disc turned (Pappus); the area of the floor, bend and
/// wall, the moved floor and wall, and the rim.
fn truth(c: f64, r: f64, top: f64, t: f64) -> (f64, f64) {
    let big = c + r;
    let w = big - t;
    let v = PI * c * c * t + PI * (big * big - w * w) * (top - r) - PI * (c * c - w * w) * (t - r)
        + PI * PI * r * r / 2.0 * (c + 4.0 * r / (3.0 * PI));
    let a = PI * c * c
        + PI * PI * r * (c + 2.0 * r / PI)
        + 2.0 * PI * big * (top - r)
        + PI * w * w
        + 2.0 * PI * w * (top - t)
        + PI * (big * big - w * w);
    (v, a)
}

fn held(c: f64, r: f64, top: f64, t: f64) {
    let sheet = cup(c, r, top);
    let how = Thicken::Toward {
        point: Point3::new(c + r - 0.5, 0.0, top - 1.0),
        thickness: mm(t),
    };
    let run = || {
        with_cx(|cx| thicken(&sheet, how, Join::Extend, cx))
            .unwrap_or_else(|e| panic!("{e:?}"))
            .body
    };
    let made = run();
    let (v, a) = truth(c, r, top, t);
    let mut scratch = Scratch::new();
    let (stop, mut budget) = (Stop::new(), Budget::unlimited());
    close(
        volume(&made, acc(), &mut scratch, &mut budget, &stop)
            .unwrap()
            .value,
        v,
    );
    close(
        area(&made, acc(), &mut scratch, &mut budget, &stop)
            .unwrap()
            .value,
        a,
    );
    let class = with_cx(|cx| scx_check::check(&made, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
    assert_eq!(
        scx_record::encode(&made).unwrap(),
        scx_record::encode(&run()).unwrap()
    );
}

#[test]
fn a_cup_thickened_past_its_bend_meets_in_a_concave_edge() {
    // brep-bench: volume 903.1013080004373, area 700.99218061949393.
    let (v, a) = truth(4.0, 2.0, 10.0, 3.0);
    close(v, 903.101_308_000_437_3);
    close(a, 700.992_180_619_493_9);
    held(4.0, 2.0, 10.0, 3.0);
}

#[test]
fn a_narrow_cup_thickened_twice_its_bend() {
    held(3.0, 2.0, 10.0, 4.0);
}

#[test]
fn a_pan_thickened_three_times_its_bend() {
    held(5.0, 1.0, 8.0, 3.0);
}

#[test]
fn a_cup_thickened_by_less_than_its_bend_keeps_its_layers() {
    // Below the bend's radius the layered thicken builds it; the same volume by Pappus:
    // the floor's slab, the wall's, and the bend's quarter annulus.
    let (c, r, top, t) = (4.0, 2.0, 10.0, 1.0);
    let sheet = cup(c, r, top);
    let how = Thicken::Toward {
        point: Point3::new(c + r - 0.5, 0.0, top - 1.0),
        thickness: mm(t),
    };
    let made = with_cx(|cx| thicken(&sheet, how, Join::Extend, cx))
        .unwrap()
        .body;
    let big = c + r;
    let ring = (r * r - (r - t) * (r - t)) * PI / 4.0;
    let inner = r - t;
    let centroid =
        c + 4.0 * (r * r * r - inner * inner * inner) / (3.0 * PI * (r * r - inner * inner));
    let v = PI * c * c * t
        + PI * (big * big - (big - t) * (big - t)) * (top - r)
        + TAU * centroid * ring;
    let mut scratch = Scratch::new();
    close(
        volume(
            &made,
            acc(),
            &mut scratch,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value,
        v,
    );
}
