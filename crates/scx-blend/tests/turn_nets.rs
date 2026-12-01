// Written for solidcorex. Apache-2.0.
//! Chamfer turns on nets against closed forms (row `BL9n`'s truth). A face replaced by its
//! exact NURBS image is the same point set, so its chamfer is a net (no closed form is read
//! off a NURBS support) whose surface is still the chamfer plane. Two equal chamfers `d` on
//! the 10 mm block's top x and y edges then mitre on the line their planes meet in, traced
//! as the nets' intersection, and the block loses `10 d² - d³/3` (the two prisms `d²/2`
//! along 10 less their overlap `d³/3`), as on the planes.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn block() -> Brep {
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(&f, [Length::from_mm(10.0); 3], &Document::default())
        .unwrap()
        .body
}

/// The edge whose curve passes nearest `q` at its middle.
fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

/// The plane face normal to `n` through the points with `n . x = at`.
fn plane_face(body: &Brep, n: Vec3, at: f64) -> FaceId {
    let mut found = body.faces().filter(|f| {
        let Surface::Plane(pl) = f.surface() else {
            return false;
        };
        let z = pl.frame().z().as_vec();
        z.cross(n).length() < 1e-9
            && ((pl.frame().origin() - Point3::ORIGIN).dot(n) - at).abs() < 1e-9
    });
    let f = found.next().unwrap().id();
    assert!(found.next().is_none());
    f
}

/// The body with each of `faces` replaced by its NURBS image over the face's box.
fn as_nurbs(body: &Brep, faces: &[FaceId]) -> Brep {
    let mut draft = body.clone().into_draft();
    for &f in faces {
        let face = body.face(f).unwrap();
        let image = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
        draft.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(image));
    }
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

fn run(body: &Brep, edges: Vec<EdgeId>, d: f64) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
        section: Section::Chord,
    };
    blend(body, &[ask], &mut cx)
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

fn sound(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

#[test]
fn two_chamfers_on_nurbs_supports_mitre_as_on_the_planes() {
    let body = block();
    let faces = [
        plane_face(&body, Vec3::new(0.0, 0.0, 1.0), 10.0),
        plane_face(&body, Vec3::new(1.0, 0.0, 0.0), 10.0),
        plane_face(&body, Vec3::new(0.0, 1.0, 0.0), 10.0),
    ];
    let body = as_nurbs(&body, &faces);
    for d in [0.5, 1.0, 2.5] {
        let edges = vec![
            edge_at(&body, p(5.0, 10.0, 10.0)),
            edge_at(&body, p(10.0, 5.0, 10.0)),
        ];
        let out = run(&body, edges, d).unwrap().done.body;
        sound(&out);
        let want = 1000.0 - (10.0 * d * d - d * d * d / 3.0);
        let got = vol(&out);
        // the mitre is traced to the resolution's approx; its area is under 2 d²
        assert!((got - want).abs() <= 1e-6 * want, "{d}: {got} != {want}");
        // the mitre's ends: on the top at (10-d, 10-d, 10), on the sharp edge at z = 10-d
        for q in [p(10.0 - d, 10.0 - d, 10.0), p(10.0, 10.0, 10.0 - d)] {
            assert!(
                out.vertices().any(|v| (v.point() - q).length() < 1e-5),
                "{d}: no vertex at {q:?}"
            );
        }
    }
}
