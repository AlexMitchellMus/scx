// Written for solidcorex. Apache-2.0.
//! brep-bench's `boolean/unequal-lens-aslant` and `singular/ball-dimpled-a-hair-from-its-
//! cutters-pole`: two balls whose meeting circle passes a hair from a pole of the smaller one
//! (its south pole lies 0.8 um, then 80 nm, inside the larger ball), so the circle's pcurve
//! on the smaller sphere sweeps round the pole in u, and its enclosure is not finite over a
//! part through the pass until that part is halved many times (scx-brep `boundary.rs` and
//! scx-mass `enclose.rs`, `SPLITS`). The
//! common and the cut are the closed forms' lens volumes; the pin gives 42.245011348187845
//! and 4188.4725011621595.

#![allow(missing_docs, clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_tess::{TessSpec, tessellate};
use scx_testkit::bodies::made::sphere;
use scx_testkit::mesh as oracle;
use scx_testkit::ssi_truth::sphere_lens_volume;

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn ball(c: [f64; 3], r: f64, doc: Document) -> Brep {
    let f = Frame::new(Point3::new(c[0], c[1], c[2]), Vec3::Z, Vec3::X).unwrap();
    sphere(&f, Length::from_mm(r), &doc).unwrap().body
}

fn op(a: &Brep, b: &Brep, which: BooleanOp, doc: Document) -> Brep {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, which, &mut cx)
        .unwrap_or_else(|e| panic!("{which:?}: {e}"))
        .body;
    scx_check::contract(&body, &mut cx, scx_check::Contacts::Refused)
        .unwrap_or_else(|e| panic!("{which:?}: contract {e:?}"));
    body
}

fn near(got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "volume {got}, want {want}"
    );
}

#[test]
fn unequal_lens_aslant_is_the_lens() {
    let doc = Document::default();
    let c = [4.231, 3.467, 2.653];
    let (a, b) = (ball([0.0; 3], 5.511, doc), ball(c, 3.317, doc));
    let d = (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt();
    near(
        volume(&op(&a, &b, BooleanOp::Intersect, doc)),
        sphere_lens_volume(5.511, 3.317, d),
    );
}

/// The dimpled ball and its exact volume.
fn dimpled(doc: Document) -> (Brep, f64) {
    let (z, t) = (5.501_f64, 120_f64.to_radians());
    let rho = (10.4_f64 * 10.4 - z * z).sqrt();
    let c = [rho * fmath::cos(t), rho * fmath::sin(t), z];
    let (a, b) = (ball([0.0; 3], 10.0, doc), ball(c, 0.8, doc));
    let d = (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt();
    (
        op(&a, &b, BooleanOp::Subtract, doc),
        4.0 / 3.0 * PI * 1000.0 - sphere_lens_volume(10.0, 0.8, d),
    )
}

#[test]
fn ball_dimpled_a_hair_from_its_cutters_pole_loses_the_lens() {
    let (body, exact) = dimpled(Document::default());
    near(volume(&body), exact);
}

/// `body` meshes at every chord, from the brep-bench runner's (5e-5 of the box's diagonal) to
/// 1 mm, with no fold or other violation and its volume within the chord's bound of `exact`.
fn meshes_at_every_chord(body: &Brep, exact: f64, doc: Document) {
    let bb = body.bounding_box().unwrap();
    let size = (bb.max() - bb.min()).length();
    for chord in [size * 5e-5, 1e-2, 1e-1, 1.0] {
        let spec = TessSpec::new(Length::from_mm(chord), doc.resolution()).unwrap();
        let m = tessellate(body, &spec, &mut Budget::unlimited(), &Stop::new())
            .unwrap_or_else(|e| panic!("{chord}: {e}"));
        let m = oracle::Mesh {
            vertices: m.positions.iter().map(|p| [p.x, p.y, p.z]).collect(),
            triangles: m.triangles,
        };
        let bad = oracle::violations(&m, oracle::Limits::default());
        assert!(bad.is_empty(), "{chord}: {bad:?}");
        let gap = oracle::volume_gap(&m, exact, oracle::chord_bound(chord, m.area()));
        assert!(gap.holds(), "{chord}: {gap:?}");
    }
}

/// PF1558: the dimple's rim passes about 0.1 um from the small ball's pole, so a side of its
/// boundary short in space runs half round the pole in `uv`; it is cut. The pin leaves the
/// dimple unmeshed at the runner's chord and at 1, and folds one triangle at its pole at 0.01
/// and 0.1.
#[test]
fn ball_dimpled_a_hair_from_its_cutters_pole_meshes_at_every_chord() {
    let doc = Document::default();
    let (body, exact) = dimpled(doc);
    meshes_at_every_chord(&body, exact, doc);
}

/// The lens's rim passes 2.4e-4 rad from the small ball's pole: at 1 mm a side of it from a
/// hair off the pole strays in `uv` from its chord, and is cut.
#[test]
fn unequal_lens_aslant_meshes_at_every_chord() {
    let doc = Document::default();
    let c = [4.231, 3.467, 2.653];
    let body = op(
        &ball([0.0; 3], 5.511, doc),
        &ball(c, 3.317, doc),
        BooleanOp::Intersect,
        doc,
    );
    let d = (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt();
    meshes_at_every_chord(&body, sphere_lens_volume(5.511, 3.317, d), doc);
}
