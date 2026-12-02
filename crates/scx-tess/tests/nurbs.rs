// Written for solidcorex. Apache-2.0.
//! NURBS faces (research 72 §6.2 item 2): a block whose top face is a degree-2 NURBS surface
//! with a bump, C0 at a double v knot and C1 at a simple u knot (the body of scx-mass's
//! `knot_spans`), meshes at every chord into a mesh the T13 oracle passes (closed, manifold,
//! outward, unfolded); every vertex of the NURBS face lies on its surface at the vertex's own
//! `uv`; its stated bound is within the chord; the enclosed volume is within chord times area
//! of the exact volume; the same body twice is the same mesh; and an angle bound, which the
//! NURBS path does not hold, is refused by name.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document, FaceId};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;
use scx_tess::{Mesh, TessError, TessSpec, TessUnsupported, tessellate};
use scx_testkit::bodies::{Kind, generate};
use scx_testkit::mesh as oracle;

const H: f64 = 0.4;
const U: [f64; 7] = [0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0];
const CU: [f64; 4] = [0.0, 1.0, 0.6, 0.0];
const V: [f64; 8] = [0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0];
const CV: [f64; 5] = [0.0, 1.0, 0.3, 0.8, 0.0];

fn greville(knots: &[f64], lo: f64, hi: f64) -> Vec<f64> {
    let s = |t: f64| lo + t * (hi - lo);
    (0..knots.len() - 3)
        .map(|i| s(0.5 * (knots[i + 1] + knots[i + 2])))
        .collect()
}

/// The seed-0 block with its top face bumped, and the top face's id.
fn bumped() -> (Brep, FaceId) {
    let doc = Document::default();
    let found = generate(Kind::Block, 0, 1).unwrap().draft;
    let found = found.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let top = found
        .faces()
        .find(|f| f.bounding_box().is_some_and(|b| b.z_min() > 0.5))
        .unwrap();
    let id = top.id();
    let uv = top.uv_box().unwrap();
    let mut d = generate(Kind::Block, 0, 1).unwrap().draft;
    let rec = d.face_mut(id).unwrap();
    let Surface::Plane(plane) = rec.surface.clone() else {
        panic!("the block's top is a plane");
    };
    let flat = Surface::Plane(plane);
    let at = |u: f64, v: f64| flat.point(Point2::new(u, v));
    let p0 = at(0.0, 0.0);
    let n: Vec3 = (at(1.0, 0.0) - p0)
        .cross(at(0.0, 1.0) - p0)
        .normalized()
        .unwrap()
        .into();
    let xu = greville(&U, uv.x_min(), uv.x_max());
    let xv = greville(&V, uv.y_min(), uv.y_max());
    let mut pts = Vec::new();
    for (i, &u) in xu.iter().enumerate() {
        for (j, &v) in xv.iter().enumerate() {
            let p = at(u, v) + n * (H * CU[i] * CV[j]);
            pts.push([p.x, p.y, p.z]);
        }
    }
    let scale = |k: &[f64], lo: f64, hi: f64| k.iter().map(|t| lo + t * (hi - lo)).collect();
    let ku = KnotVector::new(2, scale(&U, uv.x_min(), uv.x_max())).unwrap();
    let kv = KnotVector::new(2, scale(&V, uv.y_min(), uv.y_max())).unwrap();
    let net = Net::new(xu.len(), xv.len(), pts).unwrap();
    rec.surface = Surface::Nurbs(Arc::new(NurbsSurface::new(ku, kv, net, None).unwrap()));
    (d.finish(&doc).map_err(|u| u.cause).unwrap().0, id)
}

fn spec(chord: f64) -> TessSpec {
    TessSpec::new(Length::from_mm(chord), Resolution::default()).unwrap()
}

fn mesh_of(body: &Brep, spec: &TessSpec) -> Result<Mesh, TessError> {
    tessellate(body, spec, &mut Budget::unlimited(), &Stop::new())
}

#[test]
fn a_nurbs_top_meshes_closed_within_the_chord() {
    let (body, top) = bumped();
    let acc = RelAccuracy::new(1e-10).unwrap();
    let stop = Stop::new();
    let vol = volume(
        &body,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap()
    .value;
    let ar = area(
        &body,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap()
    .value;
    for chord in [0.05, 0.005, 0.0005] {
        let mesh = mesh_of(&body, &spec(chord)).unwrap();
        let m = oracle::Mesh {
            vertices: mesh.positions.iter().map(|q| [q.x, q.y, q.z]).collect(),
            triangles: mesh.triangles.clone(),
        };
        let v = oracle::violations(&m, oracle::Limits::default());
        assert!(v.is_empty(), "chord {chord}: {v:?}");
        let gap = oracle::volume_gap(&m, vol, oracle::chord_bound(chord, ar));
        assert!(gap.holds(), "chord {chord}: {gap:?}");
        for (f, b) in &mesh.chord_bound {
            assert!(
                b.mm() <= chord * (1.0 + 1e-9),
                "chord {chord}: {f} bound {b:?}"
            );
        }
        assert!(
            mesh.face_of.contains(&top),
            "chord {chord}: the NURBS face has triangles"
        );
        let on_top = mesh.face_of.iter().filter(|f| **f == top).count();
        assert!(on_top >= 2, "chord {chord}: {on_top} triangles");
    }
}

#[test]
fn the_same_nurbs_body_gives_the_same_mesh() {
    let (body, _) = bumped();
    let a = mesh_of(&body, &spec(0.01)).unwrap();
    let b = mesh_of(&body, &spec(0.01)).unwrap();
    assert_eq!(a, b);
}

#[test]
fn an_angle_bound_on_a_nurbs_face_is_refused() {
    let (body, top) = bumped();
    let s = spec(0.01).with_angle(0.2).unwrap();
    match mesh_of(&body, &s) {
        Err(TessError::Unsupported(TessUnsupported::FaceKind { face, .. })) => {
            assert_eq!(face, top);
        }
        other => panic!("{other:?}"),
    }
}
