// Written for solidcorex. Apache-2.0.
//! The mesh of a slender horn (PF11286): a loft from a circle of radius 10 through a second circle
//! to a point far aside. Toward the point the wall is thinner than the chord, so its two sheets lie
//! within one triangle's length of each other.
//!
//! Work and triangles are counted, not time.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_make::loft::{LoftEnd, Section, loft_to_point};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_tess::{CurvedFaces, FaceModes, MeshTolerance, PlanarFaces, display_plan};
use scx_testkit::relations::{Map, moved, turned};

fn horn(r: f64) -> Brep {
    let doc = Document::default();
    let ring = |z: f64, r: f64| {
        let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        let circle = Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward);
        Section::new(frame, vec![circle])
    };
    loft_to_point(
        &[ring(0.0, 10.0), ring(6.0, r)],
        Point3::new(40.0, 0.0, 12.0),
        LoftEnd::Free,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// What is asked of a mesh.
#[derive(Clone, Copy, Debug)]
enum Ask {
    /// The display's angle between normals.
    Display,
    /// An export at a smallest angle whose curved faces are held to the chord alone and whose flat
    /// ones are filled with no point inside.
    Chord,
}

/// The triangles of `body`'s mesh, checked: every face meshed within `chord`, no more than `work`
/// spent, and the volume the triangles enclose within `chord` times their area of the body's.
fn meshed(body: &Brep, ask: Ask, chord: f64, proofs: Proofs, work: u64) -> usize {
    let name = format!("{ask:?} {proofs:?} chord {chord}");
    let tolerance = match ask {
        Ask::Display => MeshTolerance::display(chord),
        Ask::Chord => MeshTolerance::chord(chord),
    };
    let mut spec = tolerance
        .spec(scx_tess::extent(body), body.resolution())
        .unwrap();
    if matches!(ask, Ask::Chord) {
        spec = spec
            .with_min_angle(25.0_f64.to_radians())
            .unwrap()
            .with_faces(FaceModes {
                planar: PlanarFaces::Compact,
                curved: CurvedFaces::Chord,
            });
    }
    let mut budget = Budget::new(work);
    let (plan, _) = display_plan(body, &spec, proofs, &mut budget, &Stop::new())
        .unwrap_or_else(|e| panic!("{name}: {e:?}"));
    assert!(plan.unmeshed.is_empty(), "{name}: {:?}", plan.unmeshed);
    let mesh = &plan.mesh;
    assert_eq!(mesh.chord_bound.len(), body.faces().count(), "{name}");
    for (face, sag) in &mesh.chord_bound {
        assert!(sag.mm() <= chord * (1.0 + 1e-9), "{name}: {face:?} {sag:?}");
    }
    let origin = mesh.positions[0];
    let (mut enclosed, mut area) = (0.0, 0.0);
    for t in &mesh.triangles {
        let [a, b, c] = t.map(|i| mesh.positions[i as usize] - origin);
        enclosed += a.dot(b.cross(c)) / 6.0;
        area += (b - a).cross(c - a).length() / 2.0;
    }
    let exact = volume(
        body,
        RelAccuracy::new(1e-8).unwrap(),
        &mut Scratch::default(),
        &mut Budget::new(1 << 30),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!(
        (enclosed - exact).abs() <= chord * area,
        "{name}: the mesh encloses {enclosed}, the body {exact}"
    );
    mesh.triangles.len()
}

/// The whole wall is meshed under every mode. Its proof was refused near the point: a point put
/// inside a long triangle that folds leaves it as long.
#[test]
fn a_slender_horn_is_meshed_whole_under_every_mode() {
    for (r, chord) in [
        (3.0, 0.1),
        (3.0, 0.055),
        (3.0, 0.0134),
        (10.0, 0.055),
        (20.0, 0.055),
    ] {
        let body = horn(r);
        for proofs in [Proofs::Defer, Proofs::Sample, Proofs::Prove] {
            let count = meshed(&body, Ask::Display, chord, proofs, 1_500_000);
            let most = if proofs == Proofs::Prove {
                300_000
            } else {
                20_000
            };
            assert!(count <= most, "r {r} chord {chord} {proofs:?}: {count}");
        }
    }
}

/// The wall's two sheets shared a chord across the thin part, and the repair, which knew a chord by
/// its points' numbers, could not find one that ends at a point inside the face.
#[test]
fn a_chord_both_sheets_of_a_horn_share_is_split() {
    for chord in [0.0475, 0.055, 0.0675] {
        let body = horn(3.0);
        for proofs in [Proofs::Defer, Proofs::Sample] {
            let count = meshed(&body, Ask::Chord, chord, proofs, 100_000);
            assert!(count <= 10_000, "chord {chord} {proofs:?}: {count}");
        }
    }
}

/// Folds that multiply beside the point, each halved into more, are held to the rounds: the proof
/// ends far inside its budget, whether or not it gives the wall.
#[test]
fn folds_that_multiply_beside_a_point_end() {
    let body = horn(2.5);
    let spec = MeshTolerance::chord(0.0552)
        .spec(scx_tess::extent(&body), body.resolution())
        .unwrap()
        .with_faces(FaceModes {
            planar: PlanarFaces::Compact,
            curved: CurvedFaces::Chord,
        });
    let mut budget = Budget::new(1_000_000);
    display_plan(&body, &spec, Proofs::Prove, &mut budget, &Stop::new()).unwrap();
}

/// The same horn far out and turned.
#[test]
fn a_slender_horn_moved_is_meshed_whole() {
    let far = Map {
        name: "far",
        affine: Affine::translation(Vec3::new(700.0, -450.0, 300.0)),
        scale: 1.0,
    };
    for map in [far, turned()] {
        let body = moved(&horn(3.0), &map).unwrap();
        for (ask, proofs) in [
            (Ask::Display, Proofs::Defer),
            (Ask::Display, Proofs::Prove),
            (Ask::Chord, Proofs::Sample),
        ] {
            meshed(&body, ask, 0.055, proofs, 1_500_000);
        }
    }
}
