// Written for solidcorex. Apache-2.0.
//! PF11532: two leaning rods that meet at a rim, a hair deep in each other. The rim cuts the lens between them
//! open, and the lens is thinner than the resolution. A join keeps it as the walls' crossing and makes one
//! solid; a cut and a common part leave it out. Wherever the seams lie. Where no rim cuts the lens it is one touch for all three.
//!
//! Volumes are closed forms: the lens is at most `pi d^2 (r1 r2)^(1/2) / sin(tilt)`, under 1e-6 mm3 here.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Finding, Scope, Undecided};
use scx_curve::{ShapeTest, bounded_radius_tol};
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
    pair: [&Brep; 2],
    op: BooleanOp,
    proofs: Proofs,
    tag: &str,
) -> (f64, usize, Vec<WarningKind>, Vec<Finding>) {
    let (_, v, solids, said, (found, _)) = whole(pair, op, proofs, tag);
    (v, solids, said, found)
}

/// [`made`], with the body before and what the check leaves undecided after.
#[allow(clippy::type_complexity)]
fn whole(
    [a, b]: [&Brep; 2],
    op: BooleanOp,
    proofs: Proofs,
    tag: &str,
) -> (
    Brep,
    f64,
    usize,
    Vec<WarningKind>,
    (Vec<Finding>, Vec<Undecided>),
) {
    let (doc, stop) = (Document::default(), Stop::new());
    let mut scratch = Scratch::new();
    let settings = Settings::new().with_proofs(proofs);
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, op, &mut cx).unwrap_or_else(|e| panic!("{tag}: {e:?}"));
    let said = done.report.warnings.iter().map(|w| w.kind).collect();
    if done.body.faces().count() == 0 {
        return (done.body, 0.0, 0, said, Default::default());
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
    let v = v.unwrap().value;
    (done.body, v, solids, said, (found.list, found.undecided))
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

/// The least radius of the section of [`POST`]'s and [`ROD`]'s walls about its far tip, and where: the exact
/// cylinders', with no traced curve in it. The section is an ellipse near the touch, `y^2 / 40 + (c y + s z)^2 / 8 =
/// deep`, whose places are moved onto both walls by Newton's method. The curvature of the two walls' section is
/// `|t x t'| / |t|^3` with `t = grad f x grad g` and `t'` its derivative along itself.
fn tip(tilt: f64, deep: f64) -> (f64, Point3) {
    let (s, c) = tilt.to_radians().sin_cos();
    let ([ra, _], [rb, _]) = (POST, ROD);
    let mid = Point3::new(ra + rb - deep, 0.0, 0.5 * POST[1]);
    let axis = [Vec3::Z, Vec3::new(0.0, -s, c)];
    let off = |p: Point3, k: usize| {
        let v = p - [Point3::ORIGIN, mid][k];
        v - axis[k] * v.dot(axis[k])
    };
    // The longer axis of the ellipse is `z = (cot 2x)`'s: `M` halved over its two eigenvectors.
    let (yy, yz, zz) = (
        0.5 / ra + 0.5 * c * c / rb,
        0.5 * c * s / rb,
        0.5 * s * s / rb,
    );
    let turn = 0.5 * (2.0 * yz).atan2(yy - zz);
    let (short, long) = ([turn.cos(), turn.sin()], [turn.sin(), -turn.cos()]);
    let size = |[y, z]: [f64; 2]| (deep / (yy * y * y + 2.0 * yz * y * z + zz * z * z)).sqrt();
    let (b, a) = (size(short), size(long));
    let mut least = (f64::INFINITY, mid);
    for i in -500..=500 {
        // `z` up the post: the far tip is the one past the rod's foot, up the rod.
        let x = f64::from(i) * 1e-3;
        let (u, v) = (b * x.sin(), -a * x.cos());
        let (y, z) = (short[0] * u + long[0] * v, short[1] * u + long[1] * v);
        let mut p = mid + Vec3::new(-rb, y, z);
        for _ in 0..20 {
            let [f, g] = [0, 1].map(|k| off(p, k));
            let miss = [f.dot(f) - ra * ra, g.dot(g) - rb * rb].map(|x| 0.5 * x);
            let (ff, fg, gg) = (f.dot(f), f.dot(g), g.dot(g));
            let det = ff * gg - fg * fg;
            p = p
                - f * ((miss[0] * gg - miss[1] * fg) / det)
                - g * ((miss[1] * ff - miss[0] * fg) / det);
        }
        let (f, g) = (off(p, 0), off(p, 1));
        let t = f.cross(g);
        let flat = |k: usize| t - axis[k] * t.dot(axis[k]);
        let bend = flat(0).cross(g) + f.cross(flat(1));
        let radius = t.length().powi(3) / t.cross(bend).length();
        if radius < least.0 {
            least = (radius, p);
        }
    }
    least
}

/// The one finding a join of [`POST`] and a [`ROD`] leaning by a degree may have: its section turns at the lens's far
/// tip by a radius under the check's tolerance, a ten-thousandth of the edge's size, as the exact section does.
fn turns_as_it_must(body: &Brep, found: &[Finding], (deep, along): (f64, f64), tag: &str) {
    let [
        Finding::CurveShape {
            edge,
            test: ShapeTest::Radius,
            at,
        },
    ] = found
    else {
        panic!("{tag}: {found:?}");
    };
    let edge = body.edge(*edge).unwrap();
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        panic!("{tag}: no curve");
    };
    let (radius, mut p) = tip(1.0, deep);
    if along > 0.0 {
        // The rod's head is the rim: the lens lies the other way from the touch, turned by a half.
        p = Point3::new(p.x, -p.y, POST[1] - p.z);
    }
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for i in 0..=1000 {
        let t = interval.min() + interval.length() * f64::from(i) / 1000.0;
        let q = curve.point(t);
        for (k, x) in [q.x, q.y, q.z].into_iter().enumerate() {
            (lo[k], hi[k]) = (lo[k].min(x), hi[k].max(x));
        }
    }
    let size = Vec3::new(hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]).length();
    let tol = bounded_radius_tol(size, interval.length());
    assert!(radius < tol, "{tag}: {radius:e} against {tol:e}");
    // The edge turns there, not elsewhere: within a few of its radii of the exact tip.
    let off = curve.point(*at).distance(p);
    assert!(off < 10.0 * radius, "{tag}: {off:e} from the tip");
}

/// The walls' section at the far tip of the reported pair's lens has a radius of 5.3e-6 mm: the ellipse's, its short
/// half squared over its long half, and the exact walls'.
#[test]
fn the_reported_lens_turns_by_five_nanometres() {
    let (radius, p) = tip(1.0, 1e-7);
    assert!((radius / 5.3e-6 - 1.0).abs() < 0.02, "{radius:e}");
    assert!((p.z - 20.0 - 0.1256).abs() < 1e-3, "{p:?}");
}

/// The reported pair and its neighbours, refused before with the post's seam on the touch. Joined, the rods are
/// one solid: the rod's foot is cut where it goes into the post and where it comes out, and the post's seam where
/// the walls' section crosses it. Each less the other is whole, and they have nothing in common, said as removed.
#[test]
fn rods_a_hair_deep_at_a_rim_are_joined_there_and_cut_whole() {
    let whole = [POST, ROD].map(|[r, h]| PI * r * r * h);
    for (tilt, deep, along) in [
        (1.0, 1e-7, 0.0),
        (1.0, 5e-6, 0.0),
        (30.0, 1e-7, 0.0),
        (30.0, 5e-6, 0.0),
        (1.0, 1e-7, ROD[1]),
    ] {
        for seams in [[0.0, 0.0], [0.0, 1.6], [1.6, 0.0], [1.6, 1.6]] {
            let [post, rod] = &bodies(tilt, deep, along, seams);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let tag = format!("{tilt} deg, {deep:e} deep, {along} along, {seams:?} {proofs:?}");
                for pair in [[post, rod], [rod, post]] {
                    let (body, v, solids, said, (found, open)) =
                        self::whole(pair, BooleanOp::Union, proofs, &tag);
                    assert!((v - whole[0] - whole[1]).abs() < 2e-6, "{tag}: {v}");
                    assert_eq!(solids, 1, "{tag}");
                    let lost = |k: &WarningKind| {
                        matches!(
                            k,
                            WarningKind::Pinched { .. } | WarningKind::FeatureRemoved { .. }
                        )
                    };
                    assert!(!said.iter().any(lost), "{tag}: {said:?}");
                    if !found.is_empty() && tilt == 1.0 {
                        turns_as_it_must(&body, &found, (deep, along), &tag);
                    } else {
                        assert!(found.is_empty(), "{tag}: {found:?}");
                    }
                    // Undecided there too, with the post's seam in the lens: whether the walls cross beside it.
                    let beside = |u: &Undecided| matches!(u, Undecided::FacesCross { .. });
                    assert!(open.is_empty() || tilt == 1.0, "{tag}: {open:?}");
                    assert!(open.iter().all(beside), "{tag}: {open:?}");
                    let (v, solids, said, _) = made(pair, BooleanOp::Intersect, proofs, &tag);
                    assert_eq!((v, solids), (0.0, 0), "{tag}: common");
                    let gone = |k: &WarningKind| matches!(k, WarningKind::FeatureRemoved { .. });
                    assert!(said.iter().any(gone), "{tag}: {said:?}");
                }
                for (pair, whole) in [([post, rod], whole[0]), ([rod, post], whole[1])] {
                    let (v, solids, _, found) = made(pair, BooleanOp::Subtract, proofs, &tag);
                    assert!((v - whole).abs() < 2e-6, "{tag}: {v} for {whole}");
                    assert_eq!((solids, found.len()), (1, 0), "{tag}: {found:?}");
                }
            }
        }
    }
}

/// The post's seam beside the touch, still over the lens: the lens's middle along the seam lies past the rod's
/// foot, where neither wall is, and the seam is cut all the same.
#[test]
fn a_seam_beside_the_touch_is_cut_where_the_section_crosses_it() {
    let whole = 2.0 * PI * 25.0 * 40.0;
    let same = [5.0, 40.0];
    let [post, rod] = &bodies_of([same, same], 30.0, 5e-6, 0.0, [5e-4, 1.6]);
    for pair in [[post, rod], [rod, post]] {
        let (v, solids, _, found) = made(pair, BooleanOp::Union, Proofs::Prove, "beside");
        assert!((v - whole).abs() < 2e-6, "{v}");
        assert_eq!((solids, found.len()), (1, 0), "{found:?}");
    }
}

/// A lens exactly as deep as the resolution stays: the rods are one solid, its walls cross along the lens's
/// edge, and the rod's rim is cut where it goes into the post and where it comes out.
#[test]
fn rods_as_deep_as_the_resolution_are_one() {
    let whole: f64 = [POST, ROD].map(|[r, h]| PI * r * r * h).iter().sum();
    let [post, rod] = &bodies(1.0, 1e-5, 0.0, [1.6, 1.6]);
    for pair in [[post, rod], [rod, post]] {
        let (v, solids, _, found) = made(pair, BooleanOp::Union, Proofs::Prove, "1e-5");
        assert!((v - whole).abs() < 2e-6, "{v}");
        assert_eq!((solids, found.len()), (1, 0), "{found:?}");
    }
}
