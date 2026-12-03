// Written for solidcorex. Apache-2.0.
//! Reconstruction of mixed bodies (research 78 ME-mix): plates and blocks with bosses and
//! dimples, made by Booleans of the makers' bodies, tessellated, welded and reconstructed
//! through [`reconstruct`], checked against closed forms derived here.
//!
//! - The truth row: a plate with a cylinder boss (`20·20·4 + 36 pi`), a plate with a cone
//!   boss (`1600 + 112 pi / 3`, the frustum above the plate from radius 4 to 2 over 4) and a
//!   block with a spherical dimple (`1600 - 52 pi / 3`, a cap of height 2 of a ball of
//!   radius 5), each in a plain frame and a tilted one: the volume is the closed form to a
//!   millionth (every surface is exact), the proof within the fit, each recognised face one
//!   tessellated face and no tessellated face split, the face kinds as made, and a second
//!   run the same to the bit.
//! - Recursion: a plate with a cone boss and a dimple is two cuts deep.
//! - Declines: a cone boss with one vertex pushed past the fit is not a mixed body and falls
//!   to the faceted form with the reason typed; a box has no hole.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{block, cone, cylinder, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_mesh::{
    Assembly, Fit, Form, Join, MeshError, MeshRefusal, NotMixed, PieceForm, Proof, Recognised,
    Reconstructed, TriMesh, Weld, mixed, reconstruct, weld,
};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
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

/// `frame` moved to its own point `(x, y, z)`, its axes kept.
fn at(frame: &Frame, x: f64, y: f64, z: f64) -> Frame {
    let o =
        frame.origin() + frame.x().as_vec() * x + frame.y().as_vec() * y + frame.z().as_vec() * z;
    Frame::from_axes(o, frame.x().as_vec(), frame.z().as_vec()).unwrap()
}

fn cx_run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    cx_run(|cx| boolean(a, b, o, cx).unwrap().body)
}

/// The plate `[-10, 10]² x [0, 4]` in `frame` (or `[-15, 15] x [-10, 10] x [0, 4]`).
fn plate(frame: &Frame, wide: bool) -> Brep {
    let (x, w) = if wide { (-15.0, 30.0) } else { (-10.0, 20.0) };
    block(
        &at(frame, x, -10.0, 0.0),
        [mm(w), mm(20.0), mm(4.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// A frustum from radius 5 at height 2 to radius 2 at height 8 about `(x, 0)`: above the
/// plate (from height 4) radius 4 to 2.
fn cone_boss(frame: &Frame, x: f64) -> Brep {
    cone(
        &at(frame, x, 0.0, 2.0),
        [mm(5.0), mm(2.0)],
        mm(6.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// The ball of radius 5 about `(x, 0, 7)`: below the plate's top a cap of height 2.
fn dimple_ball(frame: &Frame, x: f64) -> Brep {
    sphere(
        &at(frame, x, 0.0, 7.0),
        mm(5.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

const PLATE: f64 = 1600.0;
const CONE_ABOVE: f64 = 112.0 * PI / 3.0;
const CAP: f64 = 52.0 * PI / 3.0;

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
    cx_run(|cx| reconstruct(mesh, Fit { deviation: mm(FIT) }, cx).unwrap())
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

fn kinds(body: &Brep) -> [usize; 4] {
    let mut k = [0; 4];
    for f in body.faces() {
        let i = match f.surface() {
            Surface::Plane(_) => 0,
            Surface::Cylinder(_) => 1,
            Surface::Cone(_) => 2,
            Surface::Sphere(_) => 3,
            other => panic!("unexpected kind {other:?}"),
        };
        k[i] += 1;
    }
    k
}

/// A made body reconstructed: `faces` faces of `kinds` (planes, cylinders, cones, spheres),
/// `truth` its volume to a millionth, proven within the fit, its partition that of the
/// tessellator's faces, and a second run the same to the bit.
fn assert_round_trip(
    body: &Brep,
    truth: f64,
    faces: usize,
    kinds_made: [usize; 4],
) -> Reconstructed {
    // The made body itself is the closed form's.
    assert!((volume_of(body) - truth).abs() <= 1e-9 * truth);
    let (mesh, face_of) = tessellated(body);
    let r = run(&mesh);
    match r.proof {
        Proof::Proven { deviation, .. } => {
            assert!(deviation.mm() <= FIT, "deviation {}", deviation.mm());
        }
        ref other => panic!("not proven: {other:?}"),
    }
    assert_eq!(r.body.faces().len(), faces, "{:?}", kinds(&r.body));
    assert_eq!(kinds(&r.body), kinds_made);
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
    // Deterministic: a second run is the same to the bit.
    let again = run(&mesh);
    assert_eq!(volume_of(&again.body).to_bits(), v.to_bits());
    assert_eq!(format!("{:?}", again.proof), format!("{:?}", r.proof));
    assert_eq!(format!("{:?}", again.faces), format!("{:?}", r.faces));
    assert_eq!(format!("{:?}", again.body), format!("{:?}", r.body));
    r
}

/// The assembly's join and its base's and feature's piece forms, for a one-cut assembly.
fn one_cut(form: &Form) -> (Join, PieceForm, PieceForm) {
    let Form::Mixed { assembly, .. } = form else {
        panic!("not mixed: {form:?}");
    };
    let Assembly::Joined {
        base,
        feature,
        join,
        ..
    } = assembly
    else {
        panic!("not joined: {assembly:?}");
    };
    let (Assembly::Piece(b), Assembly::Piece(f)) = (base.as_ref(), feature.as_ref()) else {
        panic!("deeper than one cut: {assembly:?}");
    };
    (*join, b.form, f.form)
}

#[test]
fn a_plate_with_a_cone_boss_is_a_prism_and_a_revolution_joined() {
    for frame in frames() {
        let body = op(
            &plate(&frame, false),
            &cone_boss(&frame, 0.0),
            BooleanOp::Union,
        );
        // Six plate faces (the top holed), the cone and the boss's top.
        let r = assert_round_trip(&body, PLATE + CONE_ABOVE, 8, [7, 0, 1, 0]);
        let (join, base, feature) = one_cut(&r.form);
        assert_eq!(join, Join::Add);
        assert!(matches!(base, PieceForm::Extrusion { .. }), "{base:?}");
        assert!(
            matches!(feature, PieceForm::Revolution { .. }),
            "{feature:?}"
        );
    }
}

#[test]
fn a_block_with_a_spherical_dimple_is_a_prism_less_a_revolution() {
    for frame in frames() {
        let body = op(
            &plate(&frame, false),
            &dimple_ball(&frame, 0.0),
            BooleanOp::Subtract,
        );
        let r = assert_round_trip(&body, PLATE - CAP, 7, [6, 0, 0, 1]);
        let (join, base, feature) = one_cut(&r.form);
        assert_eq!(join, Join::Remove);
        assert!(matches!(base, PieceForm::Extrusion { .. }), "{base:?}");
        assert!(
            matches!(feature, PieceForm::Revolution { .. }),
            "{feature:?}"
        );
    }
}

#[test]
fn a_plate_with_a_cylinder_boss_round_trips_and_is_mixed_too() {
    for frame in frames() {
        let boss = cylinder(
            &at(&frame, 0.0, 0.0, 2.0),
            mm(3.0),
            mm(6.0),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap()
        .body;
        let body = op(&plate(&frame, false), &boss, BooleanOp::Union);
        let truth = PLATE + 36.0 * PI;
        // Shoulder parts take it first (R14's order); the mixed form finds it too, as two
        // prisms.
        let r = assert_round_trip(&body, truth, 8, [7, 1, 0, 0]);
        assert!(matches!(r.form, Form::Parts { .. }), "{:?}", r.form);
        let (mesh, _) = tessellated(&body);
        let found = cx_run(|cx| mixed(&mesh, Fit { deviation: mm(FIT) }, cx).unwrap());
        let Recognised::Found(m) = found else {
            panic!("not mixed: {found:?}");
        };
        assert!(matches!(m.proof, Proof::Proven { .. }), "{:?}", m.proof);
        assert!((volume_of(&m.body) - truth).abs() <= 1e-6 * truth);
        let Assembly::Joined {
            base,
            feature,
            join: Join::Add,
            ..
        } = &m.assembly
        else {
            panic!("{:?}", m.assembly);
        };
        for side in [base, feature] {
            assert!(
                matches!(
                    side.as_ref(),
                    Assembly::Piece(p) if matches!(p.form, PieceForm::Extrusion { .. })
                ),
                "{side:?}"
            );
        }
    }
}

/// How many cuts deep an assembly is.
fn depth(a: &Assembly) -> usize {
    match a {
        Assembly::Piece(_) => 0,
        Assembly::Joined { base, feature, .. } => 1 + depth(base).max(depth(feature)),
    }
}

#[test]
fn a_boss_and_a_dimple_are_two_cuts() {
    let frame = frames()[1];
    let wide = plate(&frame, true);
    let body = op(&wide, &cone_boss(&frame, -7.0), BooleanOp::Union);
    let body = op(&body, &dimple_ball(&frame, 8.0), BooleanOp::Subtract);
    let r = assert_round_trip(&body, 2400.0 + CONE_ABOVE - CAP, 9, [7, 0, 1, 1]);
    let Form::Mixed { assembly, .. } = &r.form else {
        panic!("{:?}", r.form);
    };
    assert_eq!(depth(assembly), 2);
}

#[test]
fn a_damaged_boss_is_declined_by_name_and_faceted() {
    let frame = frames()[0];
    let body = op(
        &plate(&frame, false),
        &cone_boss(&frame, 0.0),
        BooleanOp::Union,
    );
    let (mesh, _) = tessellated(&body);
    // Push the cone's vertex farthest along +x at heights 5 to 7 out by 0.4 (the lowest
    // index among ties).
    let positions = mesh.positions();
    let (k, _) = positions
        .iter()
        .enumerate()
        .filter(|(_, p)| p.z > 5.0 && p.z < 7.0)
        .max_by(|a, b| a.1.x.total_cmp(&b.1.x).then(b.0.cmp(&a.0)))
        .unwrap();
    let soup: Vec<[Point3; 3]> = mesh
        .triangles()
        .iter()
        .map(|t| {
            t.map(|v| {
                let p = positions[v.index()];
                if v.index() == k {
                    p + Vec3::new(0.4, 0.0, 0.0)
                } else {
                    p
                }
            })
        })
        .collect();
    let damaged = weld(&soup, Weld::Exact, &doc()).unwrap();
    let r = run(&damaged);
    match r.form {
        Form::Faceted { mixed, .. } => assert!(
            matches!(
                mixed,
                NotMixed::Exceeds { .. } | NotMixed::Piece { .. } | NotMixed::Attempts
            ),
            "{mixed:?}"
        ),
        other => panic!("{other:?}"),
    }
}

#[test]
fn a_box_has_no_hole_and_refusals_are_typed() {
    let frame = frames()[0];
    let (mesh, _) = tessellated(&plate(&frame, false));
    let found = cx_run(|cx| mixed(&mesh, Fit { deviation: mm(FIT) }, cx).unwrap());
    assert!(
        matches!(
            found,
            Recognised::NotRecognised {
                why: NotMixed::NoHole
            }
        ),
        "{found:?}"
    );
    let below = cx_run(|cx| {
        mixed(
            &mesh,
            Fit {
                deviation: mm(1e-9),
            },
            cx,
        )
    });
    assert!(
        matches!(
            below,
            Err(MeshError::Refused(MeshRefusal::DeviationBelowResolution))
        ),
        "{below:?}"
    );
}
