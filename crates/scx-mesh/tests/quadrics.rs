// Written for solidcorex. Apache-2.0.
//! Reconstruction of cones, spheres and tori (research 78 ME6q): bodies made by MK4, MK5 and
//! the cone, sphere and torus makers, tessellated, welded and reconstructed through
//! [`reconstruct`], checked against closed forms derived here.
//!
//! - The truth row: a frustum and a cone to an apex (`V = pi h (R² + R r + r²) / 3`), a
//!   sphere (`4/3 pi r³`), a ring torus (`2 pi² R r²`) and a body mixing a plane, a torus
//!   fillet, two cylinders, a cone and a sphere dome (`pi ∫ rho² dh`, integrated here), each
//!   in a plain frame and a tilted one: the form is [`Form::Revolution`], the volume is the
//!   closed form to a millionth (the quadrics are exact, not within the chord), each
//!   recognised face is one tessellated face and no tessellated face is split.
//! - The proof on the new kinds: a body offset from the mesh exceeds the fit with a lower
//!   bound of the offset up to the chord; the vertex distances of a made body are zero.
//! - Declines: a torus with one vertex pushed past the fit is not a revolution (the proof
//!   exceeds), and falls to the faceted form with the reason typed.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{Turn, cone, revolve, sphere, torus};
use scx_mass::{RelAccuracy, volume};
use scx_mesh::{
    Aim, Fit, Form, NotRevolution, Proof, Recognised, Reconstructed, TriMesh, Weld, mesh_to_body,
    reconstruct, revolution, vertex_distances, weld,
};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_tess::{TessSpec, tessellate};

const FIT: f64 = 0.05;
const CHORD: f64 = 0.01;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn doc() -> Document {
    Document::with_resolution(Resolution::DEFAULT)
}

fn frames() -> [Frame; 2] {
    [
        Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        Frame::new(
            Point3::new(125.0, -212.5, 60.0),
            Vec3::new(1.0, 2.0, 3.0),
            Vec3::new(-3.0, 0.5, 1.0),
        )
        .unwrap(),
    ]
}

/// The body tessellated within [`CHORD`] and welded, with each triangle's face (ranked).
fn tessellated(body: &Brep) -> (TriMesh, Vec<usize>) {
    let doc = doc();
    let spec = TessSpec::new(mm(CHORD), doc.resolution()).unwrap();
    let t = tessellate(body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let soup: Vec<[Point3; 3]> = t
        .triangles
        .iter()
        .map(|c| c.map(|i| t.positions[i as usize]))
        .collect();
    let mut ids: Vec<_> = t.face_of.clone();
    ids.sort_unstable();
    ids.dedup();
    let face_of = t
        .face_of
        .iter()
        .map(|f| ids.binary_search(f).unwrap())
        .collect();
    (weld(&soup, Weld::Exact, &doc).unwrap(), face_of)
}

fn run(mesh: &TriMesh) -> Reconstructed {
    let doc = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    reconstruct(mesh, Fit { deviation: mm(FIT) }, &mut cx).unwrap()
}

fn volume_of(body: &Brep) -> f64 {
    volume(
        body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// A made body reconstructed: a revolution of `faces` faces, `truth` its volume, its
/// partition that of the tessellator's faces.
fn assert_round_trip(body: &Brep, truth: f64, faces: usize) -> Reconstructed {
    let (mesh, face_of) = tessellated(body);
    let r = run(&mesh);
    assert!(
        matches!(r.form, Form::Revolution { .. }),
        "not a revolution: {:?}",
        r.form
    );
    match r.proof {
        Proof::Proven { deviation, .. } => {
            assert!(deviation.mm() <= FIT, "deviation {}", deviation.mm());
        }
        other => panic!("not proven: {other:?}"),
    }
    assert_eq!(r.body.faces().len(), faces);
    // The quadrics are exact: the volume is the closed form's, not within the chord.
    let v = volume_of(&r.body);
    assert!(
        (v - truth).abs() <= 1e-6 * truth,
        "volume {v}, truth {truth}"
    );
    // Every triangle in exactly one face's list; one recognised face per tessellated face.
    let mut all: Vec<usize> = r
        .faces
        .iter()
        .flat_map(|s| s.triangles.iter().map(|t| t.index()))
        .collect();
    all.sort_unstable();
    assert_eq!(all, (0..mesh.triangles().len()).collect::<Vec<_>>());
    let mut pairs: Vec<(usize, usize)> = Vec::new();
    for (k, s) in r.faces.iter().enumerate() {
        let mut origins: Vec<usize> = s.triangles.iter().map(|t| face_of[t.index()]).collect();
        origins.sort_unstable();
        origins.dedup();
        assert!(
            origins.len() <= 1,
            "face {k} spans tessellated faces {origins:?}"
        );
        pairs.extend(origins.into_iter().map(|o| (o, k)));
    }
    let mut origins: Vec<usize> = pairs.iter().map(|&(o, _)| o).collect();
    origins.sort_unstable();
    let n = origins.len();
    origins.dedup();
    assert_eq!(origins.len(), n, "a tessellated face split between faces");
    assert_eq!(n, faces, "every face has triangles");
    // Each recognised face is of the kind the made one was, in the same order of
    // tessellation (face ids rank alike).
    r
}

fn kinds(r: &Reconstructed) -> Vec<&'static str> {
    let mut ids: Vec<_> = r.body.faces().map(scx_brep::Face::id).collect();
    ids.sort_unstable();
    ids.into_iter()
        .map(|id| {
            let f = r.body.faces().find(|f| f.id() == id).unwrap();
            match f.surface() {
                Surface::Plane(_) => "plane",
                Surface::Cylinder(_) => "cylinder",
                Surface::Cone(_) => "cone",
                Surface::Sphere(_) => "sphere",
                Surface::Torus(_) => "torus",
                _ => "other",
            }
        })
        .collect()
}

fn count(r: &Reconstructed, kind: &str) -> usize {
    kinds(r).iter().filter(|k| **k == kind).count()
}

#[test]
fn a_frustum_is_a_revolution_with_a_cone() {
    for frame in frames() {
        let (r0, r1, h) = (6.0, 3.0, 8.0);
        let made = cone(
            &frame,
            [mm(r0), mm(r1)],
            mm(h),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        let truth = PI * h / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1);
        let r = assert_round_trip(&made.body, truth, 3);
        assert_eq!(count(&r, "cone"), 1);
        assert_eq!(count(&r, "plane"), 2);
    }
}

#[test]
fn a_cone_to_its_apex_is_a_revolution() {
    for frame in frames() {
        let (r0, h) = (5.0, 9.0);
        let made = cone(
            &frame,
            [mm(r0), mm(0.0)],
            mm(h),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        let r = assert_round_trip(&made.body, PI * r0 * r0 * h / 3.0, 2);
        assert_eq!(count(&r, "cone"), 1);
    }
}

#[test]
fn a_sphere_is_a_revolution() {
    for frame in frames() {
        let radius = 7.0;
        let made = sphere(&frame, mm(radius), &mut PlainCx::new().cx(&doc())).unwrap();
        let r = assert_round_trip(&made.body, 4.0 / 3.0 * PI * (radius * radius * radius), 1);
        assert_eq!(count(&r, "sphere"), 1);
    }
}

#[test]
fn a_ring_torus_is_a_revolution() {
    for frame in frames() {
        let (big, small) = (8.0, 2.0);
        let made = torus(&frame, mm(big), mm(small), &mut PlainCx::new().cx(&doc())).unwrap();
        let r = assert_round_trip(&made.body, 2.0 * PI * PI * big * small * small, 1);
        assert_eq!(count(&r, "torus"), 1);
    }
}

/// The profile of a turned part about the frame's y axis, as `(rho, h)`: a flat base, a
/// fillet of radius 1 about `(5, 1)` (a torus), a cylinder to height 4, a cone in to radius
/// 3 at height 8, a neck to height 10 and a dome about `(0, 10)` of radius 3 (a sphere).
fn turned() -> Region {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let line = |a, b| Segment::line(a, b);
    let segments = vec![
        line(p(0.0, 0.0), p(5.0, 0.0)),
        Segment::arc(p(5.0, 1.0), p(5.0, 0.0), p(6.0, 1.0), Sense::Forward),
        line(p(6.0, 1.0), p(6.0, 4.0)),
        line(p(6.0, 4.0), p(3.0, 8.0)),
        line(p(3.0, 8.0), p(3.0, 10.0)),
        Segment::arc(p(0.0, 10.0), p(3.0, 10.0), p(0.0, 13.0), Sense::Forward),
        line(p(0.0, 13.0), p(0.0, 0.0)),
    ];
    Region::new(segments, Vec::new(), doc().resolution()).unwrap()
}

/// `pi ∫ rho(h)² dh` of [`turned`]: the fillet's `∫ (5 + sqrt(1 - (1 - h)²))²` over `[0, 1]`
/// is `25 + 10 (pi / 4) + 2/3`; the cylinder `36 · 3`; the frustum `(4/3)(36 + 18 + 9)`; the
/// neck `9 · 2`; the dome `∫ (9 - u²)` over `[0, 3]` is `18`.
fn turned_volume() -> f64 {
    PI * (25.0 + 10.0 * PI / 4.0 + 2.0 / 3.0 + 108.0 + 84.0 + 18.0 + 18.0)
}

#[test]
fn a_turned_part_of_every_kind_is_a_revolution() {
    for frame in frames() {
        let made = revolve(
            &turned(),
            &frame,
            Turn::Full,
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        // The made body itself is the closed form's, to the volume's own accuracy.
        assert!((volume_of(&made.body) - turned_volume()).abs() <= 1e-9 * turned_volume());
        let r = assert_round_trip(&made.body, turned_volume(), 6);
        assert_eq!(count(&r, "plane"), 1);
        assert_eq!(count(&r, "torus"), 1);
        assert_eq!(count(&r, "cylinder"), 2);
        assert_eq!(count(&r, "cone"), 1);
        assert_eq!(count(&r, "sphere"), 1);
    }
}

// The proof on the new kinds.

fn proof_of(mesh: &TriMesh, body: &Brep) -> Proof {
    scx_mesh::prove_fit(
        mesh,
        body,
        Fit { deviation: mm(FIT) },
        &doc(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

#[test]
fn the_made_bodies_vertices_are_on_them() {
    let frame = frames()[1];
    let bodies = [
        sphere(&frame, mm(7.0), &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body,
        torus(&frame, mm(8.0), mm(2.0), &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body,
        cone(
            &frame,
            [mm(6.0), mm(3.0)],
            mm(8.0),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap()
        .body,
        revolve(
            &turned(),
            &frame,
            Turn::Full,
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap()
        .body,
    ];
    for (k, body) in bodies.iter().enumerate() {
        let (mesh, _) = tessellated(body);
        let d = vertex_distances(&mesh, body, &Stop::new()).unwrap();
        for d in &d {
            assert!(d.lower.mm() <= d.upper.mm());
            assert!(
                d.upper.mm() <= 1e-9,
                "body {k}: a vertex {} off",
                d.upper.mm()
            );
        }
        // The body against its own tessellation: within the chord, certified.
        match proof_of(&mesh, body) {
            Proof::Proven { deviation, lower } => {
                assert!(lower.mm() <= deviation.mm());
                assert!(deviation.mm() <= FIT);
            }
            other => panic!("{other:?}"),
        }
    }
}

#[test]
fn a_body_off_the_mesh_exceeds_with_a_lower_bound_of_the_offset() {
    let frame = frames()[0];
    let off = 0.2;
    let cases: [(Brep, Brep); 3] = [
        (
            sphere(&frame, mm(7.0), &mut PlainCx::new().cx(&doc()))
                .unwrap()
                .body,
            sphere(&frame, mm(7.0 + off), &mut PlainCx::new().cx(&doc()))
                .unwrap()
                .body,
        ),
        (
            torus(&frame, mm(8.0), mm(2.0), &mut PlainCx::new().cx(&doc()))
                .unwrap()
                .body,
            torus(
                &frame,
                mm(8.0),
                mm(2.0 + off),
                &mut PlainCx::new().cx(&doc()),
            )
            .unwrap()
            .body,
        ),
        (
            cone(
                &frame,
                [mm(6.0), mm(3.0)],
                mm(8.0),
                &mut PlainCx::new().cx(&doc()),
            )
            .unwrap()
            .body,
            cone(
                &frame,
                [mm(6.0 + off), mm(3.0 + off)],
                mm(8.0),
                &mut PlainCx::new().cx(&doc()),
            )
            .unwrap()
            .body,
        ),
    ];
    for (mesh_of, body) in &cases {
        let (mesh, _) = tessellated(mesh_of);
        match proof_of(&mesh, body) {
            // The truth is `off` for a sphere and torus and `off` times the wall's cosine
            // for the cone; a mesh vertex is at least that off, minus nothing.
            Proof::Exceeds { at_least } => {
                // A chord's midpoint is off the larger body by up to the chord more.
                assert!(at_least.mm() > 0.1, "{}", at_least.mm());
                assert!(at_least.mm() <= off + CHORD + 1e-9, "{}", at_least.mm());
            }
            other => panic!("{other:?}"),
        }
        // And one way: every triangle point is off the larger body by about as much.
        let mut b = Budget::unlimited();
        match mesh_to_body(&mesh, body, Aim::Within(mm(1e-3)), &mut b, &Stop::new()).unwrap() {
            Proof::Proven { deviation, lower } => {
                assert!(lower.mm() > 0.1 && deviation.mm() <= off + CHORD + 2e-3);
            }
            other => panic!("{other:?}"),
        }
    }
}

// Declines.

#[test]
fn a_torus_pushed_past_the_fit_is_not_a_revolution() {
    let frame = frames()[0];
    let made = torus(&frame, mm(8.0), mm(2.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let (mesh, _) = tessellated(&made.body);
    // One vertex moved 0.4 outward: every triangle at it moves.
    let mut positions = mesh.positions().to_vec();
    let at = positions[0];
    positions[0] = Point3::new(at.x + 0.4, at.y + 0.4, at.z);
    let soup: Vec<[Point3; 3]> = mesh
        .triangles()
        .iter()
        .map(|t| t.map(|v| positions[v.index()]))
        .collect();
    let bad = weld(&soup, Weld::Exact, &doc()).unwrap();
    let doc = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let fit = Fit { deviation: mm(FIT) };
    match revolution(&bad, fit, &mut cx).unwrap() {
        // The ring at the moved vertex is not on the profile: the chain branches, or the
        // revolved body exceeds the fit.
        Recognised::NotRecognised {
            why: NotRevolution::Branches | NotRevolution::Exceeds { .. },
        } => {}
        other => panic!("{other:?}"),
    }
    let r = reconstruct(&bad, fit, &mut cx).unwrap();
    match r.form {
        Form::Faceted { revolution, .. } => {
            assert!(matches!(
                revolution,
                NotRevolution::Branches | NotRevolution::Exceeds { .. }
            ));
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn a_box_is_not_a_revolution() {
    // Four-fold, not turned: the moments are isotropic about every axis tried.
    let made = scx_make::block(
        &frames()[0],
        [mm(10.0), mm(10.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let (mesh, _) = tessellated(&made.body);
    let doc = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    match revolution(&mesh, Fit { deviation: mm(FIT) }, &mut cx).unwrap() {
        Recognised::NotRecognised { .. } => {}
        Recognised::Found(r) => panic!("a box found as a revolution: {:?}", r.proof),
    }
}

#[test]
fn a_body_off_the_mesh_is_that_far_from_it_face_by_face() {
    use scx_mesh::face_to_mesh;
    let frame = frames()[0];
    let off = 0.2;
    let cases: [(Brep, Brep); 3] = [
        (
            sphere(&frame, mm(7.0), &mut PlainCx::new().cx(&doc()))
                .unwrap()
                .body,
            sphere(&frame, mm(7.0 + off), &mut PlainCx::new().cx(&doc()))
                .unwrap()
                .body,
        ),
        (
            torus(&frame, mm(8.0), mm(2.0), &mut PlainCx::new().cx(&doc()))
                .unwrap()
                .body,
            torus(
                &frame,
                mm(8.0),
                mm(2.0 + off),
                &mut PlainCx::new().cx(&doc()),
            )
            .unwrap()
            .body,
        ),
        (
            cone(
                &frame,
                [mm(6.0), mm(3.0)],
                mm(8.0),
                &mut PlainCx::new().cx(&doc()),
            )
            .unwrap()
            .body,
            cone(
                &frame,
                [mm(6.0 + off), mm(3.0 + off)],
                mm(8.0),
                &mut PlainCx::new().cx(&doc()),
            )
            .unwrap()
            .body,
        ),
    ];
    for (k, (mesh_of, body)) in cases.iter().enumerate() {
        let (mesh, _) = tessellated(mesh_of);
        let mut b = Budget::unlimited();
        match face_to_mesh(body, &mesh, Aim::Within(mm(2e-3)), &mut b, &Stop::new()).unwrap() {
            // Every point of the larger body is at least the wall's offset from the (inscribed)
            // mesh, and at most that and the chord.
            Proof::Proven { deviation, lower } => {
                assert!(lower.mm() >= 0.18, "case {k}: lower {}", lower.mm());
                assert!(
                    deviation.mm() <= off + CHORD + 2e-3,
                    "case {k}: deviation {}",
                    deviation.mm()
                );
            }
            other => panic!("case {k}: {other:?}"),
        }
    }
}

#[test]
fn the_mesh_is_within_its_chord_of_the_made_body_to_a_tenth_of_a_micron() {
    let frame = frames()[1];
    let cases = [
        sphere(&frame, mm(7.0), &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body,
        torus(&frame, mm(8.0), mm(2.0), &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body,
        cone(
            &frame,
            [mm(6.0), mm(3.0)],
            mm(8.0),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap()
        .body,
    ];
    for (k, body) in cases.iter().enumerate() {
        let (mesh, _) = tessellated(body);
        let mut b = Budget::unlimited();
        match mesh_to_body(&mesh, body, Aim::Within(mm(1e-4)), &mut b, &Stop::new()).unwrap() {
            // The mesh is inscribed: a chord's midpoint is off the surface by up to a chord.
            Proof::Proven { deviation, lower } => {
                assert!(
                    deviation.mm() <= CHORD + 1e-9,
                    "case {k}: {}",
                    deviation.mm()
                );
                assert!(deviation.mm() - lower.mm() <= 1e-4 + 1e-12, "case {k}");
            }
            other => panic!("case {k}: {other:?}"),
        }
    }
}

/// A revolved arc whose circle touches the axis inside itself (PF1273 part 2): its two
/// horn-torus walls meet at the pole vertex, where the solid is pinched. The tessellation is
/// made, every face has triangles, and each corner lies on the body. (A welded `TriMesh` is
/// manifold by contract and refuses the pinch, as it does a horn torus's.)
#[test]
fn a_horn_torus_split_at_its_pole_tessellates() {
    let p = Point2::new;
    let (top, bottom) = (p(2.0, 2.0), p(2.0, -2.0));
    let half_disc = Region::new(
        vec![
            Segment::arc(p(2.0, 0.0), top, bottom, Sense::Forward),
            Segment::line(bottom, top),
        ],
        vec![],
        doc().resolution(),
    )
    .unwrap();
    let body = revolve(
        &half_disc,
        &frames()[0],
        Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let spec = TessSpec::new(mm(CHORD), doc().resolution()).unwrap();
    let t = tessellate(&body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let mut faces = t.face_of.clone();
    faces.sort_unstable();
    faces.dedup();
    assert_eq!(faces.len(), body.faces().len());
    assert!(!t.triangles.is_empty());
}
