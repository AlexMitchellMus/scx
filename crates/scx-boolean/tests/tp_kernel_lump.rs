// Written for solidcorex. Apache-2.0.
//! The pin's kernel `body_lump` cases (TP-kernel-c, 81 §46) that the Boolean and the body
//! queries answer, judged against closed forms. The pin groups a body's material into "lumps";
//! here a lump is a solid region (a connected piece of material, with its cavities as further
//! shells of the region), so the checks are the solid regions, each one's volume, and where a
//! point falls.
//!
//! - nested cavities: a hollow cube, a smaller cube filling its cavity's middle, and a hole
//!   through that one: two solid regions (a 56000 island and a 488000 shell) among five regions;
//! - the same body moved and scaled (0.01, 0.25, 2) keeps its regions and where points fall;
//! - a sphere cut at a corner of a part with a sealed void keeps the void;
//! - a cube with a spherical cavity and a sphere island in it, a smaller sphere cut from the
//!   island: the closed-form volumes, two regions;
//! - two spheres apart united are two regions of 4/3 pi 1000.
#![allow(
    clippy::disallowed_methods, // test fixtures' closed forms; the tested paths use fmath
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_bodyq::{PointClass, classify_point};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, RegionId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, sphere};

fn frame(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn cube(lo: [f64; 3], hi: [f64; 3], doc: Document) -> Brep {
    let size = [0, 1, 2].map(|i| Length::from_mm(hi[i] - lo[i]));
    block(&frame(lo), size, &doc).unwrap().body
}

fn ball(c: [f64; 3], r: f64, doc: Document) -> Brep {
    sphere(&frame(c), Length::from_mm(r), &doc).unwrap().body
}

fn op(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).unwrap().body
}

fn solid_regions(b: &Brep) -> Vec<RegionId> {
    b.regions()
        .filter(|r| r.is_solid())
        .map(scx_brep::Region::id)
        .collect()
}

/// A region's volume: its shells' midpoint enclosures, each at most `1e-4` wide.
fn region_volume(b: &Brep, r: RegionId) -> f64 {
    b.region(r)
        .unwrap()
        .shells()
        .map(|s| {
            let e =
                scx_mass::enclose_shell(b, s.id(), 1e-4, &mut Budget::unlimited(), &Stop::new())
                    .unwrap();
            0.5 * (e.lo + e.hi)
        })
        .sum()
}

fn volumes(b: &Brep) -> Vec<f64> {
    let mut v: Vec<f64> = solid_regions(b)
        .into_iter()
        .map(|r| region_volume(b, r))
        .collect();
    v.sort_by(f64::total_cmp);
    v
}

fn is_material(b: &Brep, p: [f64; 3]) -> bool {
    let c = classify_point(
        b,
        Point3::new(p[0], p[1], p[2]),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    match c {
        PointClass::In(r) => b.region(r).unwrap().is_solid(),
        other => panic!("{p:?} is not in a region: {other:?}"),
    }
}

fn near(got: f64, want: f64, rel: f64) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "got {got}, want {want}"
    );
}

fn cube_about(half: f64, doc: Document) -> Brep {
    cube([-half; 3], [half; 3], doc)
}

/// A shell of side 100 with a cavity of side 80, a block of side 40 in the cavity's middle,
/// and a hole of side 20 through the block's middle.
fn nested_island() -> Brep {
    let doc = Document::default();
    let hollow = op(
        &cube_about(50.0, doc),
        &cube_about(40.0, doc),
        BooleanOp::Subtract,
    );
    let joined = op(&cube_about(20.0, doc), &hollow, BooleanOp::Union);
    op(&joined, &cube_about(10.0, doc), BooleanOp::Subtract)
}

const NESTED_PROBES: [([f64; 3], bool); 4] = [
    ([0.0, 0.0, 0.0], false),
    ([15.0, 0.0, 0.0], true),
    ([30.0, 0.0, 0.0], false),
    ([45.0, 0.0, 0.0], true),
];

#[test]
fn nested_cavities_stay_with_their_material_islands() {
    let body = nested_island();
    // The outside, the outer material, the void round the island, the island and its sealed
    // middle: five regions.
    assert_eq!(body.regions().count(), 5);
    // The island: 40^3 - 20^3 = 56000; the shell: 100^3 - 80^3 = 488000.
    let v = volumes(&body);
    assert_eq!(v.len(), 2, "{v:?}");
    near(v[0], 56_000.0, 1e-6);
    near(v[1], 488_000.0, 1e-6);
    for (p, want) in NESTED_PROBES {
        assert_eq!(is_material(&body, p), want, "{p:?}");
    }
}

#[test]
fn moved_and_scaled_nested_voids_keep_their_regions_and_membership() {
    let doc = Document::default();
    let origin = Vec3::new(1234.0, -987.0, 765.0);
    for scale in [0.01, 0.25, 2.0] {
        let mut d = nested_island().edit();
        d.transform(
            &Affine::uniform_scaling(Point3::ORIGIN, scale).unwrap(),
            &doc,
        )
        .unwrap();
        d.transform(&Affine::translation(origin), &doc).unwrap();
        let (body, _) = d
            .finish(&doc)
            .unwrap_or_else(|u| panic!("scale {scale}: {}", u.cause));
        let v = volumes(&body);
        assert_eq!(v.len(), 2, "scale {scale}: {v:?}");
        let k = scale.powi(3);
        near(v[0], 56_000.0 * k, 1e-6);
        near(v[1], 488_000.0 * k, 1e-6);
        for (p, want) in NESTED_PROBES {
            let at = [
                origin.x + p[0] * scale,
                origin.y + p[1] * scale,
                origin.z + p[2] * scale,
            ];
            assert_eq!(is_material(&body, at), want, "scale {scale}: {p:?}");
        }
    }
}

#[test]
fn a_sphere_cut_far_from_a_sealed_void_keeps_the_void() {
    // A block of 40 with a cavity of 5 at its far corner; a ball of 8 cuts the opposite
    // corner: the block less the cavity less the eighth of the ball.
    let doc = Document::default();
    let block = cube([0.0; 3], [40.0; 3], doc);
    let cavity = cube([25.0; 3], [30.0; 3], doc);
    let hollow = op(&block, &cavity, BooleanOp::Subtract);
    assert_eq!(
        hollow.regions().count(),
        3,
        "the outside, the block, the cavity"
    );
    let cut = op(
        &hollow,
        &ball([0.0, 0.0, 40.0], 8.0, doc),
        BooleanOp::Subtract,
    );
    let want = 64_000.0 - 125.0 - PI * 512.0 / 6.0;
    let v = volumes(&cut);
    assert_eq!(v.len(), 1, "{v:?}");
    near(v[0], want, 1e-6);
    assert_eq!(cut.regions().count(), 3, "the cavity stays a sealed void");
    for (p, material) in [
        ([27.5, 27.5, 27.5], false),
        ([1.0, 1.0, 39.0], false),
        ([20.0, 20.0, 20.0], true),
    ] {
        assert_eq!(is_material(&cut, p), material, "{p:?}");
    }
}

#[test]
fn a_curved_void_with_an_island_in_it_keeps_the_closed_form_volumes() {
    // A cube of side 40 with a ball of 10 taken out, a ball of 4 put back in the middle
    // (an island), and a ball of 2 taken out of that: the island is 4/3 pi (4^3 - 2^3), the
    // rest 64000 - 4/3 pi 10^3. Uniting in the other order gives the same volume.
    let doc = Document::default();
    let hollow = op(
        &cube_about(20.0, doc),
        &ball([0.0; 3], 10.0, doc),
        BooleanOp::Subtract,
    );
    let island = ball([0.0; 3], 4.0, doc);
    let joined = op(&island, &hollow, BooleanOp::Union);
    let reverse = op(&hollow, &island, BooleanOp::Union);
    near(
        volumes(&joined).iter().sum(),
        volumes(&reverse).iter().sum(),
        1e-9,
    );
    let body = op(&joined, &ball([0.0; 3], 2.0, doc), BooleanOp::Subtract);
    let v = volumes(&body);
    assert_eq!(v.len(), 2, "{v:?}");
    near(v[0], 4.0 / 3.0 * PI * 56.0, 1e-6);
    near(v[1], 64_000.0 - 4.0 / 3.0 * PI * 1000.0, 1e-6);
    for (p, want) in [
        ([0.0, 0.0, 0.0], false),
        ([3.0, 0.0, 0.0], true),
        ([7.0, 0.0, 0.0], false),
        ([15.0, 0.0, 0.0], true),
    ] {
        assert_eq!(is_material(&body, p), want, "{p:?}");
    }
}

#[test]
fn two_spheres_apart_united_are_two_regions() {
    let doc = Document::default();
    let d = Vec3::new(1.0, 2.0, 3.0);
    let k = 21.0 / 14.0_f64.sqrt();
    let a = ball([0.0; 3], 10.0, doc);
    let far = ball([d.x * k, d.y * k, d.z * k], 10.0, doc);
    let both = op(&a, &far, BooleanOp::Union);
    let v = volumes(&both);
    assert_eq!(v.len(), 2, "{v:?}");
    for x in v {
        near(x, 4.0 / 3.0 * PI * 1000.0, 1e-6);
    }
}
