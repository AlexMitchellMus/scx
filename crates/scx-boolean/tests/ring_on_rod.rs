// Written for solidcorex. Apache-2.0.
//! A ring lying against a rod (PF5039): a ring of radii 20 and 5 about `z` and a rod of radius 3,
//! 80 long, along `x`, whose lowest line lies in the plane of the ring's top circle, `z = 5`. The
//! line is tangent to the circle, the figure no second-order reading of the walls tells from a
//! crossing, or stands beside that.
//!
//! By hand: the ring is `2 pi^2 20 5^2 = 9869.604401`, the rod `pi 3^2 80 = 2261.946711`. They
//! only touch, so the join is their sum, two solids sharing the touch's vertex and saying so
//! (`Pinched`), as a ball resting on a plate is told; a cut leaves its body whole and the common
//! part is empty. solidcore 97225bb2a3 gives the same volumes.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, NoItems, boolean};
use scx_brep::op::{Cx, Done, NoTrace, Proofs, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{cylinder, torus};

const RING: f64 = 2.0 * PI * PI * 20.0 * 25.0;
const ROD: f64 = PI * 9.0 * 80.0;

fn bodies(y: f64, up: f64) -> [Brep; 2] {
    let doc = Document::default();
    let mm = Length::from_mm;
    // Neither seam at the touch.
    let ring = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::new(0.8, 0.6, 0.0)).unwrap();
    let rod = Frame::new(
        Point3::new(-40.0, y, 8.0 + up),
        Vec3::X,
        Vec3::new(0.0, 0.8, 0.6),
    )
    .unwrap();
    [
        torus(&ring, mm(20.0), mm(5.0), &doc).unwrap().body,
        cylinder(&rod, mm(3.0), mm(80.0), &doc).unwrap().body,
    ]
}

fn net(b: &Brep) -> Brep {
    scx_bodyq::nurbs_twin(b, &[]).unwrap().body
}

/// The result, held to its volume and the Full check.
fn made([a, b]: [&Brep; 2], op: BooleanOp, proofs: Proofs, want: f64, tag: &str) -> Done<NoItems> {
    let (doc, settings, stop) = (
        Document::default(),
        Settings::new().with_proofs(proofs),
        Stop::new(),
    );
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, op, &mut cx).unwrap_or_else(|e| panic!("{tag}: {e}"));
    if want == 0.0 {
        assert_eq!(done.body.faces().count(), 0, "{tag}");
        return done;
    }
    let v = scx_mass::volume(
        &done.body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap()
    .value;
    assert!((v - want).abs() < 1e-7, "{tag}: {v} for {want}");
    let report = scx_check::check(&done.body, &mut cx, Scope::Full).unwrap();
    assert!(report.list.is_empty(), "{tag}: {:?}", report.list);
    done
}

fn solids(b: &Brep) -> usize {
    b.regions().filter(|r| r.is_solid()).count()
}

/// Exact faces and nets, both orders and both modes: at the tangent line, 1e-5 and 1e-3 to either
/// side of it, and 1e-3 clear.
#[test]
fn a_ring_against_a_rod_is_joined_at_its_touches_and_cut_nowhere() {
    // where the rod's line runs, how far over the ring's top, and at how many places it touches
    for (y, up, n) in [
        (20.0, 0.0, 1),
        (20.0 + 1e-5, 0.0, 1),
        (20.0 - 1e-5, 0.0, 2),
        (20.0 + 1e-3, 0.0, 1),
        (20.0 - 1e-3, 0.0, 2),
        (20.0, 1e-3, 0),
    ] {
        let [ring, rod] = bodies(y, up);
        let [ring_net, rod_net] = [&ring, &rod].map(net);
        for (kind, ring, rod) in [("exact", &ring, &rod), ("nets", &ring_net, &rod_net)] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let tag = format!("{kind} {proofs:?} y {y} up {up}");
                for pair in [[ring, rod], [rod, ring]] {
                    let join = made(pair, BooleanOp::Union, proofs, RING + ROD, &tag);
                    let pinched = |k: &WarningKind| matches!(k, WarningKind::Pinched { .. });
                    let said = join.report.warnings.iter().any(|w| pinched(&w.kind));
                    assert_eq!((solids(&join.body), said), (2, n > 0), "{tag}");
                    // Two rims of the rod, a seam and its two ends, the ring's one corner; each touch
                    // is a vertex of both.
                    assert_eq!(join.body.vertices().count(), 3 + n, "{tag}");
                    made(pair, BooleanOp::Intersect, proofs, 0.0, &tag);
                }
                made([ring, rod], BooleanOp::Subtract, proofs, RING, &tag);
                made([rod, ring], BooleanOp::Subtract, proofs, ROD, &tag);
            }
        }
    }
}

/// The rod sunk by less than the resolution: the lens between them is not cut from either body, and
/// the common part names it as gone.
#[test]
fn a_dent_thinner_than_the_resolution_is_not_cut() {
    for up in [-1e-7, -5e-6] {
        let [ring, rod] = bodies(20.0, up);
        let tag = format!("up {up}");
        made(
            [&ring, &rod],
            BooleanOp::Subtract,
            Proofs::Prove,
            RING,
            &tag,
        );
        made([&rod, &ring], BooleanOp::Subtract, Proofs::Prove, ROD, &tag);
        let none = made(
            [&ring, &rod],
            BooleanOp::Intersect,
            Proofs::Prove,
            0.0,
            &tag,
        );
        // The one lens is named on the ring's piece and on the rod's.
        assert_eq!(crate::x::removed_named(&none), 2, "{tag}");
    }
}

/// Across the ring, where the rod touches it at two places far apart: sunk by less than the resolution,
/// a join keeps the two lenses as crossings and is one solid, on nets as on exact faces. A net read as
/// its ring was told a touch there, and the join was two solids whose faces cross.
#[test]
fn a_join_keeps_a_thin_lens_on_nets_as_on_exact_faces() {
    let [ring, rod] = bodies(0.0, -5e-6);
    let [ring_net, rod_net] = [&ring, &rod].map(net);
    for (kind, ring, rod) in [("exact", &ring, &rod), ("nets", &ring_net, &rod_net)] {
        for pair in [[ring, rod], [rod, ring]] {
            let join = made(pair, BooleanOp::Union, Proofs::Prove, RING + ROD, kind);
            assert_eq!(solids(&join.body), 1, "{kind}");
        }
    }
}
