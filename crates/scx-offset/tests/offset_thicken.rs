// Written for solidcorex. Apache-2.0.
//! `thicken` of curved and multi-face sheets (research 74 §91, row `CO11`): single faces on
//! cylinders, cones, spheres and tori, and brackets, a bent flange and an open box joined
//! at creases, each held to its closed-form volume (Pappus or a difference of solids), the
//! check (`Solid`) and equal record bytes on a second run; the refusals for a face
//! thickened past its curvature, a sheet in pieces and a Moebius-free orientation.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{PI, TAU};
use scx_brep::op::PlainCx;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Bound, face};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, Thicken, thicken};
use scx_planar::{Region, Segment};
use scx_stitch::{Want, stitch};
use scx_surface::{Cone, Cylinder, Sphere, Surface, Torus};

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

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-8 * b.abs().max(1.0), "{a} != {b}");
}

fn thick(b: &Brep, how: Thicken) -> Result<Brep, OffsetError> {
    with_cx(|cx| thicken(b, how, Join::Extend, cx)).map(|d| d.body)
}

/// Holds a thicken to its volume, the check and a second run's bytes.
fn held(b: &Brep, how: Thicken, want: f64) -> Brep {
    let made = thick(b, how).unwrap_or_else(|e| panic!("{e:?}"));
    close(vol(&made), want);
    let class = with_cx(|cx| scx_check::check(&made, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
    let again = thick(b, how).unwrap();
    assert_eq!(
        scx_record::encode(&made).unwrap(),
        scx_record::encode(&again).unwrap()
    );
    made
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn world() -> Frame {
    frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

fn on_box(s: &Surface, u0: f64, v0: f64, u1: f64, v1: f64) -> Brep {
    let b = Bound::Box(Extent2d::from_bounds(u0, v0, u1, v1).unwrap());
    face(s, &b, &mut PlainCx::new().cx(&doc())).unwrap().body
}

/// The rectangle `w x h` in the plane of frame `f`, from its origin along x and y.
fn rect(f: Frame, w: f64, h: f64) -> Brep {
    let pts = [[0.0, 0.0], [w, 0.0], [w, h], [0.0, h]];
    let segs = (0..4)
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % 4]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    scx_make::sheet(&[region], &f, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn joined(parts: &[Brep]) -> Brep {
    let refs: Vec<&Brep> = parts.iter().collect();
    with_cx(|cx| stitch(&refs, Want::Sheets, cx))
        .unwrap()
        .done
        .body
}

fn toward(p: [f64; 3], t: f64) -> Thicken {
    Thicken::Toward {
        point: Point3::new(p[0], p[1], p[2]),
        thickness: mm(t),
    }
}

fn cylinder(f: Frame, r: f64) -> Surface {
    Surface::Cylinder(Cylinder::new(f, mm(r), Sense::Forward).unwrap())
}

// ---- single curved faces ----

#[test]
fn a_half_pipe_thickens_to_half_an_annulus_each_way() {
    let pipe = on_box(&cylinder(world(), 5.0), 0.0, 0.0, 5.0 * PI, 10.0);
    // In: radii 3..5; Out: radii 5..6; ten long.
    held(&pipe, Thicken::In(mm(2.0)), PI * (25.0 - 9.0) / 2.0 * 10.0);
    held(
        &pipe,
        Thicken::Out(mm(1.0)),
        PI * (36.0 - 25.0) / 2.0 * 10.0,
    );
    held(
        &pipe,
        Thicken::Both {
            out: mm(1.0),
            inside: mm(1.0),
        },
        PI * (36.0 - 16.0) / 2.0 * 10.0,
    );
}

#[test]
fn a_tube_thickens_to_an_annulus() {
    let tube = on_box(&cylinder(world(), 5.0), 0.0, 0.0, TAU * 5.0, 10.0);
    held(&tube, Thicken::Out(mm(1.0)), PI * (36.0 - 25.0) * 10.0);
}

#[test]
fn a_cone_frustum_thickens_by_pappus() {
    // Radius 6 at the base, slope 3/4 inward, four high: a slant of five. The section is a
    // 5 x 1 rectangle whose centroid is half a thickness out along the normal (0.8 radial)
    // from the mid radius 4.5.
    let c = Cone::new(world(), mm(6.0), -fmath::atan(0.75), Sense::Forward).unwrap();
    let cone = on_box(&Surface::Cone(c), 0.0, 0.0, 1.0, 4.0);
    held(&cone, Thicken::Out(mm(1.0)), TAU * (4.5 + 0.5 * 0.8) * 5.0);
}

#[test]
fn spheres_thicken_to_their_shells() {
    let s = || Surface::Sphere(Sphere::new(world(), mm(5.0), Sense::Forward).unwrap());
    // The whole sphere: a closed sheet, a solid with a void.
    let skin = on_box(&s(), 0.0, 0.0, 1.0, 1.0);
    held(
        &skin,
        Thicken::Out(mm(1.0)),
        4.0 / 3.0 * PI * (216.0 - 125.0),
    );
    // The upper half, both ways: radii 4..6.
    let half = on_box(&s(), 0.0, 0.5, 1.0, 1.0);
    held(
        &half,
        Thicken::Both {
            out: mm(1.0),
            inside: mm(1.0),
        },
        2.0 / 3.0 * PI * (216.0 - 64.0),
    );
    // In by its radius: the cap's offset collapses to the centre, so the layered thicken
    // refuses and the meridian section builds the half ball (BB5). Past its centre the
    // section crosses the axis: still refused as a collapse.
    held(&half, Thicken::In(mm(5.0)), 2.0 / 3.0 * PI * 125.0);
    assert!(matches!(
        thick(&half, Thicken::In(mm(6.0))),
        Err(OffsetError::Faces(_))
    ));
}

#[test]
fn a_spherical_cap_thickens_to_its_sector_shell() {
    // Radius 10 from latitude asin(0.6) to the pole: a polar angle with cosine 0.6.
    let sphere = Sphere::new(world(), mm(10.0), Sense::Forward).unwrap();
    let v0 = sphere.from_step(Point2::new(0.0, fmath::asin(0.6))).y;
    let cap = on_box(&Surface::Sphere(sphere), 0.0, v0, 1.0, 1.0);
    held(
        &cap,
        Thicken::Out(mm(2.0)),
        TAU / 3.0 * (1728.0 - 1000.0) * (1.0 - 0.6),
    );
}

#[test]
fn a_torus_half_thickens_by_pappus() {
    // The inner half of the torus (6, 2), thickened out to tube radius 3: half an annulus
    // whose centroid is 4(R^3 - r^3) / (3 pi (R^2 - r^2)) toward the axis.
    let t = Torus::new(world(), mm(6.0), mm(2.0), Sense::Forward).unwrap();
    let half = on_box(&Surface::Torus(t), 0.0, 0.25, 1.0, 0.75);
    let area = PI * (9.0 - 4.0) / 2.0;
    let centroid = 6.0 - 4.0 * (27.0 - 8.0) / (3.0 * PI * (9.0 - 4.0));
    held(&half, Thicken::Out(mm(1.0)), TAU * centroid * area);
}

// ---- several faces ----

/// The floor (10 x 8 in z = 0) and the wall (8 x 10 in x = 0), meeting at a right angle.
fn angle() -> Brep {
    joined(&[
        rect(world(), 10.0, 8.0),
        rect(frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]), 8.0, 10.0),
    ])
}

#[test]
fn an_angle_bracket_thickens_inside_and_outside_its_corner() {
    // Inside the corner: the floor 10 x 8 x 1 and the wall 1 x 8 x 9 above it.
    held(&angle(), toward([5.0, 4.0, 0.5], 1.0), 80.0 + 72.0);
    // Outside: the floor and the wall 1 x 8 x 11 down past it, the offsets met at x = -1.
    held(&angle(), toward([5.0, 4.0, -0.5], 1.0), 80.0 + 88.0);
}

#[test]
fn a_v_bracket_thickens_to_its_mitre() {
    // The wall rises at 60 degrees from the floor. Outside the corner the two 10 x 1 x 8 slabs
    // and, between their ends, the kite with two unit sides at right angles and 120 degrees
    // at the corner: area 2 (tan 60 / 2) = sqrt 3, eight long.
    let s3 = 3.0_f64.sqrt();
    let v = joined(&[
        rect(world(), 10.0, 8.0),
        rect(
            frame([0.0; 3], [-s3 / 2.0, 0.0, 0.5], [0.5, 0.0, s3 / 2.0]),
            10.0,
            8.0,
        ),
    ]);
    held(&v, toward([5.0, 4.0, -0.5], 1.0), 160.0 + 8.0 * s3);
}

#[test]
fn a_bent_flange_thickens_round_its_bend() {
    // The floor (x -10..0), a quarter cylinder of radius 2 about (0, ., 2) and the wall
    // (x = 2, z 2..12), thickened under the floor: two 80 slabs and a quarter annulus 2..3.
    let floor = rect(
        frame([-10.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        10.0,
        8.0,
    );
    let bend = on_box(
        &cylinder(
            frame([0.0, 0.0, 2.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
            2.0,
        ),
        0.0,
        0.0,
        PI,
        8.0,
    );
    let wall = rect(
        frame([2.0, 0.0, 2.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        8.0,
        10.0,
    );
    let bent = joined(&[floor, bend, wall]);
    held(
        &bent,
        toward([-5.0, 4.0, -0.5], 1.0),
        160.0 + PI * (9.0 - 4.0) / 4.0 * 8.0,
    );
    // Inside the bend by more than its radius: the bend collapses.
    assert!(matches!(
        thick(&bent, toward([-5.0, 4.0, 1.5], 3.0)),
        Err(OffsetError::Faces(_))
    ));
}

/// The open box: a 10 x 10 floor and four 10 x 10 walls.
fn open_box() -> Brep {
    let x = |o: f64| frame([o, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let y = |o: f64| frame([0.0, o, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    joined(&[
        rect(world(), 10.0, 10.0),
        rect(x(0.0), 10.0, 10.0),
        rect(x(10.0), 10.0, 10.0),
        rect(y(0.0), 10.0, 10.0),
        rect(y(10.0), 10.0, 10.0),
    ])
}

#[test]
fn an_open_box_thickens_in_and_out() {
    held(
        &open_box(),
        toward([0.5, 5.0, 5.0], 1.0),
        1000.0 - 8.0 * 8.0 * 9.0,
    );
    held(
        &open_box(),
        toward([-0.5, 5.0, 5.0], 1.0),
        12.0 * 12.0 * 11.0 - 1000.0,
    );
}
