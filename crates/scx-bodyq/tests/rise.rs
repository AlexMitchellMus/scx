// Written for solidcorex. Apache-2.0. Row LP3-B: the pin's `face_rise` (`spline_face_rise`,
// `ray_face_rise`, `material_reentry_along`) checked against closed forms, not the pin's
// numbers.
//! `face_rise` and `material_reentry` on shapes whose answers are closed forms: a sphere's
//! cap, a cylinder's wall across its axis, a block's top under a tilted axis, a bilinear
//! patch's saddle (inside its trim and past it), and a column through two stacked cubes.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

#[path = "common/mod.rs"]
mod common;

use std::sync::Arc;

use scx_bodyq::{BodyqError, BodyqRefusal, Rise, face_rise, material_reentry};
use scx_brep::{Brep, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn rise(body: &Brep, face: FaceId, foot: Point3, axis: Vec3, r: f64) -> Option<f64> {
    let got = face_rise(
        body,
        face,
        foot,
        axis,
        mm(r),
        mm(1e-6),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("{e}"));
    if let Some(Rise { basis, .. }) = got {
        assert_eq!(
            basis,
            Basis::Sampled {
                owed: Owed::ColumnRise
            }
        );
    }
    got.map(|r| r.height)
}

/// The world-frame primitive named `name`, and its face whose surface `pick` takes.
fn primitive(name: &str, pick: impl Fn(&Surface) -> bool) -> (Brep, FaceId) {
    let (_, body, _) = common::primitives()
        .into_iter()
        .find(|(n, _, _)| n == name)
        .unwrap();
    let face = body.faces().find(|f| pick(f.surface())).unwrap().id();
    (body, face)
}

/// The face of `body` lying highest: the plane face whose box's middle stands highest.
fn top_face(body: &Brep) -> FaceId {
    body.faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .max_by(|a, b| {
            let z = |f: &scx_brep::Face<'_>| f.bounding_box().unwrap().mid().z;
            z(a).total_cmp(&z(b))
        })
        .unwrap()
        .id()
}

#[test]
fn a_sphere_rises_to_its_pole() {
    let (body, face) = primitive("sphere world", |s| matches!(s, Surface::Sphere(_)));
    let c = body.bounding_box().unwrap().mid();
    let got = rise(&body, face, c, Vec3::new(0.0, 0.0, 1.0), 0.5).unwrap();
    assert!((got - 1.3).abs() < 1e-9, "{got}");
    // Its NURBS twin is read through its Bézier patches; the hull's top may stand past the
    // best point by the settling height at most.
    let twin = common::nurbs_twin(&body);
    let got = twin
        .faces()
        .filter_map(|f| rise(&twin, f.id(), c, Vec3::new(0.0, 0.0, 1.0), 0.5))
        .fold(0.0_f64, f64::max);
    assert!((got - 1.3).abs() < 2e-4, "{got}");
}

#[test]
fn a_cylinder_wall_rises_across_its_axis_to_the_column_rim() {
    let (body, face) = primitive("cylinder world", |s| matches!(s, Surface::Cylinder(_)));
    let b = body.bounding_box().unwrap();
    let c = b.mid();
    let foot = Point3::new(c.x, c.y + 0.6, b.z_min() + 1.0);
    // The column of radius 0.3 about the x line through the foot comes within 0.3 of the
    // cylinder's axis in y: the wall there stands sqrt(1.2^2 - 0.3^2) out.
    let got = rise(&body, face, foot, Vec3::new(1.0, 0.0, 0.0), 0.3).unwrap();
    let want = 1.35_f64.sqrt();
    assert!((got - want).abs() < 1e-6, "{got} vs {want}");
    let twin = common::nurbs_twin(&body);
    let got = twin
        .faces()
        .filter_map(|f| rise(&twin, f.id(), foot, Vec3::new(1.0, 0.0, 0.0), 0.3))
        .fold(0.0_f64, f64::max);
    assert!((got - want).abs() < 2e-4, "{got} vs {want}");
}

#[test]
fn a_block_top_rises_under_a_tilted_axis() {
    let (body, _) = primitive("block world", |_| true);
    let face = top_face(&body);
    let b = body.bounding_box().unwrap();
    let c = b.mid();
    // The block stands on the world plane, 1.5 high (the body's box is padded).
    let top = 1.5;
    let (sa, ca) = scx_num::fmath::sin_cos(0.3);
    let (r, foot) = (0.25, Point3::new(c.x, c.y, top - 0.5));
    let got = rise(&body, face, foot, Vec3::new(0.0, sa, ca), r).unwrap();
    let want = (top - foot.z + r * sa) / ca;
    assert!((got - want).abs() < 1e-6, "{got} vs {want}");
    // Above the top, nothing rises.
    let high = Point3::new(c.x, c.y, top + 0.5);
    assert_eq!(rise(&body, face, high, Vec3::new(0.0, 0.0, 1.0), r), None);
}

/// The box over `[0, 2]^2` whose top is the bilinear patch `z = 1 + x y / 4`, a face of the
/// bilinear surface over `[0, 4]^2` trimmed to the box: its top face.
fn saddle() -> (Brep, FaceId) {
    let mut b = common::Builder::new();
    let at = |x: f64, y: f64, z: f64| [x, y, z];
    let v: Vec<_> = [
        at(0.0, 0.0, 0.0),
        at(2.0, 0.0, 0.0),
        at(2.0, 2.0, 0.0),
        at(0.0, 2.0, 0.0),
        at(0.0, 0.0, 1.0),
        at(2.0, 0.0, 1.0),
        at(2.0, 2.0, 2.0),
        at(0.0, 2.0, 1.0),
    ]
    .into_iter()
    .map(|p| b.vertex(p))
    .collect();
    for ring in [
        [0, 3, 2, 1],
        [0, 1, 5, 4],
        [1, 2, 6, 5],
        [2, 3, 7, 6],
        [3, 0, 4, 7],
    ] {
        b.polygon(&ring.map(|i| v[i]));
    }
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let pts = vec![
        [0.0, 0.0, 1.0],
        [0.0, 4.0, 1.0],
        [4.0, 0.0, 1.0],
        [4.0, 4.0, 5.0],
    ];
    let s = Surface::Nurbs(Arc::new(
        NurbsSurface::new(k(), k(), Net::new(2, 2, pts).unwrap(), None).unwrap(),
    ));
    let uses = [[4, 5], [5, 6], [6, 7], [7, 4]].map(|[p, q]| b.line(v[p], v[q]));
    let top = b.fitted_face(s, &[uses.to_vec()]);
    (b.finish(), top)
}

#[test]
fn a_bilinear_saddle_rises_to_its_rim() {
    let (body, face) = saddle();
    let r = 0.5_f64;
    let got = rise(
        &body,
        face,
        Point3::new(1.0, 1.0, 1.25),
        Vec3::new(0.0, 0.0, 1.0),
        r,
    )
    .unwrap();
    // The greatest x y over the disc about (1, 1) is on its rim along the diagonal.
    let s = 1.0 + r / 2.0_f64.sqrt();
    let want = (s * s - 1.0) / 4.0;
    assert!((got - want).abs() < 1e-6, "{got} vs {want}");
}

#[test]
fn a_saddle_peak_past_the_trim_falls_back_to_the_trimmed_face() {
    let (body, face) = saddle();
    // The surface's peak in the disc lies past the box's corner (2, 2), where the face is
    // highest at z = 2: the rays and the bisection toward the peak find it from inside.
    let got = rise(
        &body,
        face,
        Point3::new(1.8, 1.8, 1.5),
        Vec3::new(0.0, 0.0, 1.0),
        0.5,
    )
    .unwrap();
    assert!(got <= 0.5 + 1e-9 && got > 0.5 - 5e-3, "{got}");
}

#[test]
fn bad_columns_are_refused() {
    let (body, face) = saddle();
    let mut budget = Budget::unlimited();
    let stop = Stop::new();
    let foot = Point3::new(1.0, 1.0, 1.0);
    let z = Vec3::new(0.0, 0.0, 1.0);
    let mut run = |axis: Vec3, r: f64, acc: f64| {
        face_rise(&body, face, foot, axis, mm(r), mm(acc), &mut budget, &stop)
    };
    assert_eq!(
        run(z, 0.0, 0.0),
        Err(BodyqError::Refused(BodyqRefusal::NotPositive))
    );
    assert_eq!(
        run(Vec3::new(0.0, 0.0, 0.0), 1.0, 0.0),
        Err(BodyqError::Refused(BodyqRefusal::NoDirection))
    );
    assert_eq!(
        run(z, 1.0, -1.0),
        Err(BodyqError::Refused(BodyqRefusal::Tolerance))
    );
}

/// Unit cubes at the origin and three above it, two lumps of one body.
fn stacked() -> Brep {
    let mut b = common::Builder::new();
    b.cube([0.0; 3]);
    b.new_solid();
    b.cube([0.0, 0.0, 3.0]);
    b.finish()
}

fn reentry(body: &Brep, origin: [f64; 3], reach: f64, top: f64) -> Result<Option<f64>, BodyqError> {
    material_reentry(
        body,
        Point3::new(origin[0], origin[1], origin[2]),
        Vec3::new(0.0, 0.0, 1.0),
        mm(reach),
        mm(top),
        mm(1e-3),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map(|r| r.map(|r| r.height))
}

#[test]
fn material_comes_back_at_the_upper_cube() {
    let body = stacked();
    // From the lower cube's middle the column leaves it at 0.5 and enters the upper one at
    // 2.5.
    let got = reentry(&body, [0.5, 0.5, 0.5], 0.3, 5.0).unwrap().unwrap();
    assert!((got - 2.5).abs() < 1e-9, "{got}");
    // Below the upper cube's bottom, nothing comes back.
    assert_eq!(reentry(&body, [0.5, 0.5, 0.5], 0.3, 2.0).unwrap(), None);
    // One cube alone never re-enters.
    let mut one = common::Builder::new();
    one.cube([0.0; 3]);
    assert_eq!(
        reentry(&one.finish(), [0.5, 0.5, 0.5], 0.3, 5.0).unwrap(),
        None
    );
    assert_eq!(
        reentry(&body, [0.5, 0.5, 0.5], 0.0, 5.0),
        Err(BodyqError::Refused(BodyqRefusal::NotPositive))
    );
}
