// Written for solidcorex. Apache-2.0.
//! Two frusta of one cone stacked (PF2605): the cone `rho = 14 - z / 5`, from z -2 to 0 and
//! from 0 to 1, each written from its own frame, so their half angles are 9e-16 apart. Their
//! union is one frustum, either way round: one cone face, and the closed-form volume.
//! Also the closed-form volumes and meshes of the two parts of an oblique cut (#740).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The frustum about z from `z0` up `h`, radii `r0` to `r1`.
fn frustum(z0: f64, r0: f64, r1: f64, h: f64) -> Brep {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, z0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let mm = Length::from_mm;
    made::cone(&frame, [mm(r0), mm(r1)], mm(h), &Document::default())
        .unwrap()
        .body
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
fn two_stacked_frusta_of_one_cone_unite_into_one_cone_face_either_way_round() {
    let (low, high) = (
        frustum(-2.0, 14.4, 14.0, 2.0),
        frustum(0.0, 14.0, 13.8, 1.0),
    );
    let pi = std::f64::consts::PI;
    let want = pi / 3.0 * (14.4 * 14.4 + 14.4 * 13.8 + 13.8 * 13.8) * 3.0;
    for (a, b, name) in [(&low, &high, "long first"), (&high, &low, "short first")] {
        let body = with_cx(|cx| boolean(a, b, BooleanOp::Union, cx).unwrap().body);
        let report = with_cx(|cx| scx_check::check(&body, cx, Scope::Import)).unwrap();
        assert_eq!(report.class, Class::Solid, "{name}: {report:?}");
        let cones = body
            .faces()
            .filter(|f| matches!(f.surface(), scx_surface::Surface::Cone(_)))
            .count();
        assert_eq!(cones, 1, "{name}: one cone face");
        assert_eq!(body.faces().count(), 3, "{name}: the wall and two caps");
        assert!((volume(&body) - want).abs() < 1e-9 * want, "{name}");
    }
}

/// Cut the frustum [base, top, height] by z = c + k x, missing both caps.
/// The cone above the cut, extended to its tip, has an elliptical base.
/// Its projection has semiaxes r(c)/a and r(c)/sqrt(a), a = 1 - (m k)².
/// The tilt factor in its area cancels the one in its height. Remove the
/// little cone above the top cap to get the upper part of the frustum.
fn cut_stump([base, top, height]: [f64; 3], [c, k]: [f64; 2], seam: f64, chords: &[f64]) {
    use scx_num::cert::Proofs;
    use scx_num::fmath::sin_cos;
    use scx_tess::{TessSpec, tessellate};
    use std::f64::consts::PI;

    assert!(c > k * base && c + k * top < height);
    let m = (base - top) / height;
    let upper = if m == 0. {
        PI * base * base * (height - c)
    } else {
        let a = 1. - (m * k) * (m * k);
        let r = base - m * c;
        PI / (3. * m) * (r * r * r / (a * a.sqrt()) - top * top * top)
    };
    let whole = PI * height / 3. * (base * base + base * top + top * top);
    let doc = Document::default();
    let mm = Length::from_mm;
    let (sin, cos) = sin_cos(seam.to_radians());
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::new(cos, sin, 0.)).unwrap();
    let stump = if base == top {
        made::cylinder(&f, mm(base), mm(height), &doc).unwrap().body
    } else {
        made::cone(&f, [mm(base), mm(top)], mm(height), &doc)
            .unwrap()
            .body
    };
    let length = (1. + k * k).sqrt();
    let x = Vec3::new(1. / length, 0., k / length);
    let z = Vec3::new(-k / length, 0., 1. / length);
    let origin = Point3::new(0., -100., c) - x * 100. - z * 200.;
    let frame = Frame::new(origin, z, x).unwrap();
    let tool = made::block(&frame, [mm(200.); 3], &doc).unwrap().body;
    let stop = Stop::new();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        for (op, want) in [
            (BooleanOp::Intersect, whole - upper),
            (BooleanOp::Subtract, upper),
        ] {
            let what = format!("R{base} to {top}, c={c}, k={k}, seam {seam}, {op:?}, {proofs:?}");
            let part = boolean(&stump, &tool, op, &mut cx)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                .body;
            scx_check::contract(&part, &mut cx, scx_check::Contacts::Refused)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            let v = volume(&part);
            assert!((v - want).abs() < 1e-9 * whole, "{what}: {v} vs {want}");
            for &chord in chords {
                let spec = TessSpec::new(mm(chord), part.resolution()).unwrap();
                let mesh = tessellate(&part, &spec, &mut Budget::unlimited(), &stop)
                    .unwrap_or_else(|e| panic!("{what}, chord {chord}: {e:?}"));
                assert_eq!(mesh.chord_bound.len(), part.faces().count(), "{what}");
                assert!(
                    mesh.chord_bound
                        .iter()
                        .all(|&(_, bound)| bound.mm() <= chord),
                    "{what}"
                );
                let skin = mesh.faceted();
                assert!(skin.is_closed(), "{what}, chord {chord}");
                let got = skin.volume_mm3();
                assert!(
                    got > 0. && (got - want).abs() <= chord * skin.area_mm2(),
                    "{what}, chord {chord}: {got} vs {want}"
                );
            }
        }
    }
}

#[test]
fn both_sides_of_a_slanted_cone_cut_mesh_around_the_turn() {
    for seam in (0..360).step_by(15) {
        cut_stump([5., 1., 8.], [4., 0.5], f64::from(seam), &[0.01, 0.001]);
    }
}

#[test]
fn a_slanted_rim_meshes_at_other_tapers_scales_and_chords() {
    for (stump, c) in [
        ([5., 2., 8.], 3.),
        ([5., 2., 8.], 4.),
        ([10., 5., 20.], 8.),
        ([10., 7., 20.], 8.),
        ([5., 4., 8.], 4.),
        ([5., 5., 8.], 4.),
    ] {
        cut_stump(
            stump,
            [c, 0.5],
            0.,
            &[0.05, 0.02, 0.01, 0.005, 0.002, 0.001],
        );
    }
    cut_stump([5., 0.5, 8.], [6., 1.], 90., &[0.002]);
    cut_stump([5., 3., 8.], [2., 0.1], 180., &[0.002]);
    for scale in [0.1, 10.] {
        cut_stump(
            [5. * scale, scale, 8. * scale],
            [4. * scale, 0.5],
            37.,
            &[0.01 * scale],
        );
    }
}
