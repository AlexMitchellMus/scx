// Written for solidcorex. Apache-2.0.
//! NURBS faces (research 72 §6.2 item 2): a block whose top face is a degree-2 NURBS surface
//! with a bump, C0 at a double v knot and C1 at a simple u knot (the body of scx-mass's
//! `knot_spans`), meshes at every chord into a mesh the T13 oracle passes (closed, manifold,
//! outward, unfolded); every vertex of the NURBS face lies on its surface at the vertex's own
//! `uv`; its stated bound is within the chord; the enclosed volume is within chord times area
//! of the exact volume; the same body twice is the same mesh; and under an angle bound the
//! surface's normal turns at most the angle along every side of the face's triangles (of a
//! C1 top; a top creased along a C0 knot line is refused by name).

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
    bumped_with(&V, &CV)
}

/// [`bumped`] over the `v` knots `v` with the bump's `v` profile `cv`.
fn bumped_with(v_knots: &[f64], cv: &[f64]) -> (Brep, FaceId) {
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
    let xv = greville(v_knots, uv.y_min(), uv.y_max());
    let mut pts = Vec::new();
    for (i, &u) in xu.iter().enumerate() {
        for (j, &v) in xv.iter().enumerate() {
            let p = at(u, v) + n * (H * CU[i] * cv[j]);
            pts.push([p.x, p.y, p.z]);
        }
    }
    let scale = |k: &[f64], lo: f64, hi: f64| k.iter().map(|t| lo + t * (hi - lo)).collect();
    let ku = KnotVector::new(2, scale(&U, uv.x_min(), uv.x_max())).unwrap();
    let kv = KnotVector::new(2, scale(v_knots, uv.y_min(), uv.y_max())).unwrap();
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

/// The angle between two unit normals, in radians.
fn turn(a: Vec3, b: Vec3) -> f64 {
    let c = a.normalized().unwrap().as_vec();
    let d = b.normalized().unwrap().as_vec();
    2.0 * scx_num::fmath::asin((c - d).length() * 0.5)
}

/// [`bumped`] with a simple `v` knot: C1 everywhere.
const V1: [f64; 7] = [0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0];
const CV1: [f64; 4] = [0.0, 1.0, 0.8, 0.0];

#[test]
fn an_angle_bound_on_a_creased_nurbs_face_is_refused() {
    let (body, top) = bumped();
    let s = spec(0.01).with_angle(0.2).unwrap();
    match mesh_of(&body, &s) {
        Err(TessError::Unsupported(TessUnsupported::FaceKind { face, .. })) => {
            assert_eq!(face, top);
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn an_angle_bound_holds_on_a_nurbs_face() {
    let (body, top) = bumped_with(&V1, &CV1);
    let doc = Document::default();
    let face = body.face(top).unwrap();
    let surface = face.surface();
    // The top's `uv` is its plane's: a vertex's `uv` is its offset along the plane's axes.
    let found = generate(Kind::Block, 0, 1).unwrap().draft;
    let flat = found.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let plane = flat.face(top).unwrap().surface().clone();
    let at = |u: f64, v: f64| plane.point(Point2::new(u, v));
    let p0 = at(0.0, 0.0);
    let (ex, ey) = (at(1.0, 0.0) - p0, at(0.0, 1.0) - p0);
    let uv_of = |p: scx_num::vector3d::Point3| {
        let d = p - p0;
        Point2::new(d.dot(ex) / ex.dot(ex), d.dot(ey) / ey.dot(ey))
    };
    let unbounded = mesh_of(&body, &spec(0.01)).unwrap();
    for a in [0.3, 0.1] {
        let mesh = mesh_of(&body, &spec(0.01).with_angle(a).unwrap()).unwrap();
        let m = oracle::Mesh {
            vertices: mesh.positions.iter().map(|q| [q.x, q.y, q.z]).collect(),
            triangles: mesh.triangles.clone(),
        };
        let v = oracle::violations(&m, oracle::Limits::default());
        assert!(v.is_empty(), "angle {a}: {v:?}");
        for (f, b) in &mesh.chord_bound {
            assert!(b.mm() <= 0.01 * (1.0 + 1e-9), "angle {a}: {f} bound {b:?}");
        }
        let mut worst = 0.0_f64;
        for (k, t) in mesh.triangles.iter().enumerate() {
            if mesh.face_of[k] != top {
                continue;
            }
            // Along each side the surface's normal turns at most `a`: its corners' normals,
            // and the normal at points along the side against both ends.
            for (i, j) in [(0, 1), (1, 2), (2, 0)] {
                let (p, q) = (mesh.positions[t[i] as usize], mesh.positions[t[j] as usize]);
                let (np, nq) = (mesh.normals[k][i], mesh.normals[k][j]);
                worst = worst.max(turn(np, nq));
                let (up, uq) = (uv_of(p), uv_of(q));
                for s in 1..8 {
                    let f = f64::from(s) / 8.0;
                    let uv = Point2::new(up.x + (uq.x - up.x) * f, up.y + (uq.y - up.y) * f);
                    let n: Vec3 = surface
                        .normal(uv, [scx_nurbs::Approach::Above; 2])
                        .unwrap()
                        .as_vec();
                    let n = if n.dot(np) < 0.0 { -n } else { n };
                    worst = worst.max(turn(n, np)).max(turn(n, nq));
                }
            }
        }
        assert!(worst <= a * (1.0 + 1e-9), "angle {a}: a side turns {worst}");
        let on = |m: &Mesh| m.face_of.iter().filter(|f| **f == top).count();
        // The bound binds: at the smaller angles the face needs more triangles than the
        // chord alone asks for.
        if a <= 0.1 {
            assert!(on(&mesh) > on(&unbounded), "angle {a}");
        }
    }
}
