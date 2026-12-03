// Written for solidcorex. Apache-2.0.
//! `replace_faces` against closed forms (TP-src-c, 81 §54): ports of the pin's
//! `topology/brep/local_operation.rs` rows that no scx test held. A tilted top meets
//! the sides on the exact plane, a far top and a raised cylinder top give the closed-form
//! volume, a surface given its own changes nothing, a wider coaxial torus grows to
//! `2 pi^2 R r^2`, and a cylinder one rounding wider moves by that rounding.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_local::{LocalError, Replaced, replace_faces};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Plane, Surface, Torus};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn frame_at(z: f64) -> Frame {
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn replace(b: &Brep, with: &[(FaceId, Surface)]) -> Result<Done<Replaced>, LocalError> {
    with_cx(|cx| replace_faces(b, with, cx))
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

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

fn counts(b: &Brep) -> (usize, usize, usize) {
    (b.faces().len(), b.edges().len(), b.vertices().len())
}

fn rel(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol * b.abs(), "{a} vs {b}");
}

fn block(size: f64) -> scx_make::Made<scx_make::BlockFaces> {
    scx_make::block(
        &frame_at(0.0),
        [mm(size); 3],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
}

fn cylinder() -> scx_make::Made<scx_make::CylinderFaces> {
    scx_make::cylinder(
        &frame_at(0.0),
        mm(5.0),
        mm(10.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
}

#[test]
fn a_tilted_top_meets_the_sides_on_the_exact_plane() {
    // The cube's top given the plane z = 25 - 0.1 x - 0.2 y: the four kept corners stay
    // bit for bit and each new corner is on a side edge at the plane's height; the volume
    // is the base times the mean height, 400 (25 - 1 - 2).
    let m = block(20.0);
    let n = Vec3::new(0.1, 0.2, 1.0);
    let tilt = Frame::new(Point3::new(0.0, 0.0, 25.0), n, Vec3::new(1.0, 0.0, -0.1)).unwrap();
    let done = replace(&m.body, &[(m.faces.top, Surface::Plane(Plane::new(tilt)))]).unwrap();
    assert_eq!(counts(&done.body), (6, 12, 8));
    let mut points: Vec<Point3> = done.body.vertices().map(scx_brep::Vertex::point).collect();
    points.sort_by(|p, q| (p.z, p.x, p.y).partial_cmp(&(q.z, q.x, q.y)).unwrap());
    for (p, (x, y)) in points[..4]
        .iter()
        .zip([(0.0, 0.0), (0.0, 20.0), (20.0, 0.0), (20.0, 20.0)])
    {
        assert_eq!(*p, Point3::new(x, y, 0.0), "a kept corner moved");
    }
    for p in &points[4..] {
        let on_sides = [p.x, p.y]
            .iter()
            .all(|c| c.abs() <= 1e-12 || (c - 20.0).abs() <= 1e-12);
        let z = 25.0 - 0.1 * p.x - 0.2 * p.y;
        assert!(
            on_sides && (p.z - z).abs() <= 1e-12 * 25.0,
            "{p:?} vs z {z}"
        );
    }
    rel(vol(&done.body), 8800.0, 1e-9);
    assert_eq!(class(&done.body), Class::Solid);
}

#[test]
fn a_top_moved_further_than_the_cubes_size_is_a_box_of_that_height() {
    for height in [80.0, 1000.0] {
        let m = block(20.0);
        let top = Surface::Plane(Plane::new(frame_at(height)));
        let done = replace(&m.body, &[(m.faces.top, top)]).unwrap();
        assert_eq!(counts(&done.body), (6, 12, 8));
        rel(vol(&done.body), 400.0 * height, 1e-9);
        assert_eq!(class(&done.body), Class::Solid);
    }
}

#[test]
fn a_raised_cylinder_top_gives_the_raised_cylinders_volume_on_its_own_circle() {
    let m = cylinder();
    let before = counts(&m.body);
    let done = replace(
        &m.body,
        &[(m.faces.top, Surface::Plane(Plane::new(frame_at(10.5))))],
    )
    .unwrap();
    assert_eq!(counts(&done.body), before);
    rel(vol(&done.body), PI * 25.0 * 10.5, 1e-9);
    assert_eq!(class(&done.body), Class::Solid);
}

#[test]
fn a_surface_given_its_own_changes_nothing_for_every_analytic_kind() {
    let doc = Document::default();
    let id = Frame::new(Point3::new(1.0, 2.0, 3.0), Vec3::Z, Vec3::X).unwrap();
    let bodies: Vec<(&str, Brep, FaceId, f64)> = vec![
        {
            let m = cylinder();
            ("cylinder", m.body, m.faces.wall, PI * 25.0 * 10.0)
        },
        {
            let m = scx_make::cone(
                &id,
                [mm(2.0), mm(1.0)],
                mm(3.0),
                &mut PlainCx::new().cx(&doc),
            )
            .unwrap();
            (
                "frustum",
                m.body,
                m.faces.wall,
                PI * 3.0 / 3.0 * (4.0 + 2.0 + 1.0),
            )
        },
        {
            let m = scx_make::sphere(&id, mm(1.5), &mut PlainCx::new().cx(&doc)).unwrap();
            (
                "sphere",
                m.body,
                m.faces.face,
                4.0 / 3.0 * PI * (1.5 * 1.5 * 1.5),
            )
        },
        {
            let m = scx_make::torus(&id, mm(3.0), mm(1.0), &mut PlainCx::new().cx(&doc)).unwrap();
            ("torus", m.body, m.faces.face, 2.0 * PI * PI * 3.0)
        },
    ];
    for (what, body, face, want) in bodies {
        let own = body.face(face).unwrap().surface().clone();
        let before = counts(&body);
        let done = replace(&body, &[(face, own)]).unwrap();
        assert_eq!(counts(&done.body), before, "{what}");
        rel(vol(&done.body), want, 1e-9);
        assert_eq!(class(&done.body), Class::Solid, "{what}");
    }
}

#[test]
fn a_torus_given_a_wider_coaxial_torus_grows_to_it_with_the_same_topology() {
    let doc = Document::default();
    let id = frame_at(0.0);
    let m = scx_make::torus(&id, mm(3.0), mm(1.0), &mut PlainCx::new().cx(&doc)).unwrap();
    let before = counts(&m.body);
    let wider = Surface::Torus(Torus::new(id, mm(3.0), mm(1.5), Sense::Forward).unwrap());
    let done = replace(&m.body, &[(m.faces.face, wider)]).unwrap();
    assert_eq!(counts(&done.body), before);
    rel(vol(&done.body), 2.0 * PI * PI * 3.0 * 1.5 * 1.5, 1e-9);
    assert_eq!(class(&done.body), Class::Solid);
}

#[test]
fn a_cylinder_given_one_a_rounding_wider_moves_by_that_rounding() {
    let m = cylinder();
    let r = f64::from_bits(5.0_f64.to_bits() + 1);
    let wall = Surface::Cylinder(Cylinder::new(frame_at(0.0), mm(r), Sense::Forward).unwrap());
    let done = replace(&m.body, &[(m.faces.wall, wall)]).unwrap();
    assert_eq!(class(&done.body), Class::Solid);
    // The volume is pi r^2 h for the radius given, and within one ulp's worth of the input's.
    rel(vol(&done.body), PI * r * r * 10.0, 1e-9);
    rel(vol(&done.body), vol(&m.body), 1e-12);
}
