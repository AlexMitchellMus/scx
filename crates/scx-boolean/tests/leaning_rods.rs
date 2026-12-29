// Written for solidcorex. Apache-2.0.
//! PF11532: two leaning rods, a hair deep in each other: the lens between them is thinner than the resolution.
//!
//! Volumes are closed forms: the lens is at most `pi d^2 (r1 r2)^(1/2) / sin(tilt)`, under 1e-6 mm3 here.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document};
use scx_check::{Finding, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::cylinder;

const POST: [f64; 2] = [20.0, 40.0];
const ROD: [f64; 2] = [4.0, 30.0];

/// An upright post and a rod leaning by `tilt` degrees along its wall, `deep` into it where they touch:
/// half way up the post and `along` the rod from its foot. `seams`: the angle of each from the touch.
fn bodies(tilt: f64, deep: f64, along: f64, seams: [f64; 2]) -> [Brep; 2] {
    bodies_of([POST, ROD], tilt, deep, along, seams)
}

/// [`bodies`] of another size: `[radius, height]` of the post, then of the rod.
fn bodies_of(
    [post, rod]: [[f64; 2]; 2],
    tilt: f64,
    deep: f64,
    along: f64,
    seams: [f64; 2],
) -> [Brep; 2] {
    let (s, c) = tilt.to_radians().sin_cos();
    let made = |o: Point3, z: Vec3, x: Vec3, [r, h]: [f64; 2]| {
        let f = Frame::new(o, z, x).unwrap();
        let (r, h) = (Length::from_mm(r), Length::from_mm(h));
        cylinder(&f, r, h, &Document::default()).unwrap().body
    };
    let [(sa, ca), (sb, cb)] = seams.map(f64::sin_cos);
    let foot = Point3::new(
        post[0] + rod[0] - deep,
        s * along,
        0.5 * post[1] - c * along,
    );
    [
        made(Point3::ORIGIN, Vec3::Z, Vec3::new(ca, sa, 0.0), post),
        made(
            foot,
            Vec3::new(0.0, -s, c),
            Vec3::new(-cb, -sb * c, -sb * s),
            rod,
        ),
    ]
}

/// `a op b`: its volume, its solids, the warnings asked for, and what the full check finds.
fn made(
    [a, b]: [&Brep; 2],
    op: BooleanOp,
    proofs: Proofs,
    tag: &str,
) -> (f64, usize, Vec<WarningKind>, Vec<Finding>) {
    let (doc, stop) = (Document::default(), Stop::new());
    let mut scratch = Scratch::new();
    let settings = Settings::new().with_proofs(proofs);
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, op, &mut cx).unwrap_or_else(|e| panic!("{tag}: {e:?}"));
    let said = done.report.warnings.iter().map(|w| w.kind).collect();
    if done.body.faces().count() == 0 {
        return (0.0, 0, said, Vec::new());
    }
    let found = scx_check::check(&done.body, &mut cx, Scope::Full).unwrap();
    let acc = scx_mass::RelAccuracy::new(1e-10).unwrap();
    let v = scx_mass::volume(
        &done.body,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    let solids = done.body.regions().filter(|r| r.is_solid()).count();
    (v.unwrap().value, solids, said, found.list)
}

/// Half way up both, where no rim cuts the lens: 5e-6 deep is a touch as 1e-7 is, though the rods lean by a
/// degree only and the lens is some 70 times as long as wide. The join is two solids that share the point.
#[test]
fn a_long_lens_under_the_resolution_is_one_touch() {
    let whole = [POST, ROD].map(|[r, h]| PI * r * r * h);
    let [post, rod] = &bodies(1.0, 5e-6, 0.5 * ROD[1], [1.6, 1.6]);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (v, solids, said, found) = made([post, rod], BooleanOp::Union, proofs, "join");
        assert!((v - whole[0] - whole[1]).abs() < 2e-6, "{v}");
        assert_eq!((solids, found.len()), (2, 0), "{found:?}");
        let pinched = |k: &WarningKind| matches!(k, WarningKind::Pinched { .. });
        assert!(said.iter().any(pinched), "{said:?}");
        for (pair, whole) in [([post, rod], whole[0]), ([rod, post], whole[1])] {
            let (v, solids, _, found) = made(pair, BooleanOp::Subtract, proofs, "cut");
            assert!((v - whole).abs() < 2e-6, "{v} for {whole}");
            assert_eq!((solids, found.len()), (1, 0), "{found:?}");
        }
        let (v, solids, said, _) = made([post, rod], BooleanOp::Intersect, proofs, "common");
        assert_eq!((v, solids), (0.0, 0), "common");
        let gone = |k: &WarningKind| matches!(k, WarningKind::FeatureRemoved { .. });
        assert!(said.iter().any(gone), "{said:?}");
    }
}

/// The same rods as deep as the resolution to the bit: the lens stays, and they are one solid. 1e-8 mm less deep
/// they are two that touch.
#[test]
fn a_lens_as_deep_as_the_resolution_stays() {
    let whole: f64 = [POST, ROD].map(|[r, h]| PI * r * r * h).iter().sum();
    for tilt in [1.0, 30.0] {
        for (deep, is) in [(1e-5, 1), (9.99e-6, 2)] {
            let [post, rod] = &bodies(tilt, deep, 0.5 * ROD[1], [1.6, 1.6]);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let tag = format!("{tilt} deg, {deep:e} deep, {proofs:?}");
                let (v, solids, _, found) = made([post, rod], BooleanOp::Union, proofs, &tag);
                assert!((v - whole).abs() < 2e-6, "{tag}: {v}");
                assert_eq!((solids, found.len()), (is, 0), "{tag}: {found:?}");
            }
        }
    }
}
