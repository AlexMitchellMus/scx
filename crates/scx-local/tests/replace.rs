// Written for solidcorex. Apache-2.0.
//! `replace_faces` (research 78 LO3): closed-form volumes after a replacement, the result
//! held to the check by the test, and each refusal by name.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_local::{
    LocalCause, LocalError, LocalRefusal, ReplaceRefusal, ReplaceUnsupported, Replaced,
    replace_faces,
};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cone, Cylinder, Plane, Surface};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn frame_at(z: f64, up: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, up),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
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

/// The check's class, applied by the test (the operation does not run it).
fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

/// A 10 x 10 x 10 block.
fn block() -> scx_make::Made<scx_make::BlockFaces> {
    scx_make::block(&frame_at(0.0, 1.0), [mm(10.0); 3], &Document::default()).unwrap()
}

/// A cylinder of radius 5 and height 10.
fn cylinder() -> scx_make::Made<scx_make::CylinderFaces> {
    scx_make::cylinder(&frame_at(0.0, 1.0), mm(5.0), mm(10.0), &Document::default()).unwrap()
}

fn plane(z: f64, up: f64) -> Surface {
    Surface::Plane(Plane::new(frame_at(z, up)))
}

#[test]
fn box_top_to_a_parallel_plane() {
    for d in [3.0, -4.0, 0.5] {
        let m = block();
        let done = replace(&m.body, &[(m.faces.top, plane(10.0 + d, 1.0))]).unwrap();
        close(vol(&done.body), 100.0 * (10.0 + d));
        assert_eq!(class(&done.body), Class::Solid);
        // The SSI calls: one per edge of the top; the vertex hits: one per corner.
        assert_eq!(done.report.work, 4 + 4, "work for d = {d}");
        assert_eq!(done.body.faces().len(), 6);
        assert_eq!(done.body.edges().len(), 12);
    }
}

#[test]
fn box_top_with_its_normal_turned_is_oriented_by_the_old_face() {
    let m = block();
    let done = replace(&m.body, &[(m.faces.top, plane(12.0, -1.0))]).unwrap();
    close(vol(&done.body), 1200.0);
    assert_eq!(class(&done.body), Class::Solid);
}

#[test]
fn box_top_and_a_side_together() {
    let m = block();
    let side = m.faces.sides[0];
    let s = m.body.face(side).unwrap().surface().clone();
    // The side moved out by 2 along its own normal.
    let Surface::Plane(p) = &s else { panic!() };
    let f = p.frame();
    let n = f.z().as_vec();
    let moved = Frame::new(f.origin() + n * 2.0, n, f.x().as_vec()).unwrap();
    let done = replace(
        &m.body,
        &[
            (m.faces.top, plane(13.0, 1.0)),
            (side, Surface::Plane(Plane::new(moved))),
        ],
    )
    .unwrap();
    close(vol(&done.body), 10.0 * 12.0 * 13.0);
    assert_eq!(class(&done.body), Class::Solid);
}

#[test]
fn cylinder_to_a_larger_radius() {
    for r in [7.5, 3.0] {
        let m = cylinder();
        let wall =
            Surface::Cylinder(Cylinder::new(frame_at(0.0, 1.0), mm(r), Sense::Forward).unwrap());
        let done = replace(&m.body, &[(m.faces.wall, wall)]).unwrap();
        close(vol(&done.body), core::f64::consts::PI * r * r * 10.0);
        assert_eq!(class(&done.body), Class::Solid);
        // Two rim sections; two vertex hits (the seam ruling on each cap).
        assert_eq!(done.report.work, 2 + 2, "work for r = {r}");
    }
}

#[test]
fn cylinder_cap_moved() {
    let m = cylinder();
    let done = replace(&m.body, &[(m.faces.top, plane(14.0, 1.0))]).unwrap();
    close(vol(&done.body), core::f64::consts::PI * 25.0 * 14.0);
    assert_eq!(class(&done.body), Class::Solid);
}

#[test]
fn cylinder_wall_to_a_frustum() {
    // Radius 5 at z = 0 narrowing to 3 at z = 10.
    let m = cylinder();
    let a = scx_num::fmath::atan(-0.2);
    let wall = Surface::Cone(Cone::new(frame_at(0.0, 1.0), mm(5.0), a, Sense::Forward).unwrap());
    let done = replace(&m.body, &[(m.faces.wall, wall)]).unwrap();
    let want = core::f64::consts::PI * 10.0 / 3.0 * (25.0 + 15.0 + 9.0);
    close(vol(&done.body), want);
    assert_eq!(class(&done.body), Class::Solid);
}

#[test]
fn own_surface_is_no_change() {
    let m = block();
    let own = m.body.face(m.faces.top).unwrap().surface().clone();
    let done = replace(&m.body, &[(m.faces.top, own)]).unwrap();
    assert_eq!(done.report.work, 0);
    close(vol(&done.body), 1000.0);
}

#[test]
fn top_below_the_bottom_does_not_close() {
    let m = block();
    let e = replace(&m.body, &[(m.faces.top, plane(-5.0, 1.0))]).unwrap_err();
    assert!(
        matches!(
            e,
            LocalError::Refused(LocalRefusal::Replace(
                ReplaceRefusal::GapDoesNotClose { .. }
            ))
        ),
        "{e:?}"
    );
}

#[test]
fn cone_past_its_apex() {
    // Apex at z = 5, between the caps.
    let m = cylinder();
    let a = scx_num::fmath::atan(-1.0);
    let wall = Surface::Cone(Cone::new(frame_at(0.0, 1.0), mm(5.0), a, Sense::Forward).unwrap());
    let e = replace(&m.body, &[(m.faces.wall, wall)]).unwrap_err();
    assert_eq!(
        e,
        LocalError::Refused(LocalRefusal::Replace(ReplaceRefusal::ConePastApex {
            face: m.faces.wall
        }))
    );
}

#[test]
fn cone_closing_the_top_rim() {
    // Apex exactly on the top cap: the top rim would shrink to a point.
    let m = cylinder();
    let a = scx_num::fmath::atan(-0.5);
    let wall = Surface::Cone(Cone::new(frame_at(0.0, 1.0), mm(5.0), a, Sense::Forward).unwrap());
    let e = replace(&m.body, &[(m.faces.wall, wall)]).unwrap_err();
    assert!(
        matches!(
            e,
            LocalError::Refused(LocalRefusal::Replace(ReplaceRefusal::ClosesBand { .. }))
        ),
        "{e:?}"
    );
}

#[test]
fn seam_on_a_plane_opens() {
    let m = cylinder();
    let flat = Surface::Plane(Plane::new(
        Frame::new(
            Point3::new(5.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap(),
    ));
    let e = replace(&m.body, &[(m.faces.wall, flat)]).unwrap_err();
    assert_eq!(
        e,
        LocalError::Refused(LocalRefusal::Replace(ReplaceRefusal::SeamOpens {
            face: m.faces.wall
        }))
    );
}

#[test]
fn nurbs_surface_is_unsupported_by_name() {
    let m = block();
    let Surface::Plane(p) = plane(12.0, 1.0) else {
        panic!()
    };
    let over = Extent2d::from_intervals(
        Extent1d::new(-20.0, 20.0).unwrap(),
        Extent1d::new(-20.0, 20.0).unwrap(),
    );
    let n = Surface::Nurbs(std::sync::Arc::new(p.to_nurbs(&over).unwrap()));
    let e = replace(&m.body, &[(m.faces.top, n)]).unwrap_err();
    assert_eq!(
        e,
        LocalError::Unsupported(LocalCause::Replace(ReplaceUnsupported::NotAnalytic {
            face: m.faces.top
        }))
    );
}

#[test]
fn tangent_meet_is_unsupported() {
    // The +x side replaced by a cylinder about a y-parallel axis at x = z = 5 of radius 5:
    // tangent to the top and the bottom.
    let m = block();
    let side = m.faces.sides[1];
    let axis = Frame::new(
        Point3::new(5.0, 0.0, 5.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let cyl = Surface::Cylinder(Cylinder::new(axis, mm(5.0), Sense::Forward).unwrap());
    let e = replace(&m.body, &[(side, cyl)]).unwrap_err();
    assert!(
        matches!(
            e,
            LocalError::Unsupported(LocalCause::Replace(ReplaceUnsupported::TangentMeet { .. }))
        ),
        "{e:?}"
    );
}

#[test]
fn a_face_named_twice_is_refused() {
    let m = block();
    let e = replace(
        &m.body,
        &[
            (m.faces.top, plane(11.0, 1.0)),
            (m.faces.top, plane(12.0, 1.0)),
        ],
    )
    .unwrap_err();
    assert_eq!(
        e,
        LocalError::Refused(LocalRefusal::Replace(ReplaceRefusal::Repeated {
            face: m.faces.top
        }))
    );
}

#[test]
fn errors_are_the_crates_one_type_with_computed_kinds() {
    // A face the body does not hold is the crate's shared refusal, not a replace cause.
    let m = block();
    let nine = FaceId::from_raw(99);
    let e = replace(&m.body, &[(nine, plane(11.0, 1.0))]).unwrap_err();
    assert_eq!(e, LocalError::Refused(LocalRefusal::NoFace(nine)));
    assert_eq!(e.kind(), ErrorKind::Refused);
    let Surface::Plane(p) = plane(12.0, 1.0) else {
        panic!()
    };
    let over = Extent2d::from_intervals(
        Extent1d::new(-20.0, 20.0).unwrap(),
        Extent1d::new(-20.0, 20.0).unwrap(),
    );
    let n = Surface::Nurbs(std::sync::Arc::new(p.to_nurbs(&over).unwrap()));
    let e = replace(&m.body, &[(m.faces.top, n)]).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Unsupported);
    assert_eq!(LocalError::Stopped.kind(), ErrorKind::Cancelled);
}
