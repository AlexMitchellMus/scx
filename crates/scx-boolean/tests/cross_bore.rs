// Written for solidcorex. Apache-2.0.
//! A radial bore through a cylinder: an R20 cylinder about `z` (`z` 0..50) less an R3
//! cylinder along `x` (`x` -30..30) whose axis crosses it at `z = 25` (PF2054). The bore's
//! rims are the closed quartics where the walls meet, one vertex each where the bore's seam
//! crosses them. The boolean's own body must pass the full check: a rim cut a few
//! thousandths of a micron short of its closing point kept a span of coincident control
//! points there, which the check refuses as an inner pole (the pin's `HasInternalPole`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::Contacts;
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// The bore of radius `rb`, its axis moved by `off` (along `y`, along `z`), both seams
/// turned to `(cos, sin)` = `seam` about their axes.
fn bore(seam: [f64; 2], rb: f64, off: [f64; 2]) -> Brep {
    let doc = Document::default();
    let mm = Length::from_mm;
    let [c, s] = seam;
    let a = cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [c, s, 0.0]),
        mm(20.0),
        mm(50.0),
        &doc,
    )
    .unwrap()
    .body;
    let b = cylinder(
        &frame([-30.0, off[0], 25.0 + off[1]], [1.0, 0.0, 0.0], [0.0, c, s]),
        mm(rb),
        mm(60.0),
        &doc,
    )
    .unwrap()
    .body;
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&a, &b, BooleanOp::Subtract, &mut cx).unwrap().body
}

/// Holds `body` to the full check and the contract.
fn passes(body: &Brep, label: &str) {
    let doc = Document::default();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(body, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{label}: {:?}", found.list);
    assert!(found.undecided.is_empty(), "{label}: {:?}", found.undecided);
    scx_check::contract(body, &mut cx, Contacts::Refused)
        .unwrap_or_else(|e| panic!("{label}: contract {e:?}"));
}

/// SolidCraft's bore: both seams turned 0.6131 rad (the right rim closed 2.3e-9 short of
/// the seam's vertex before), and two more turns, one of which (0.6, 0.8) left both rims a
/// pole span.
#[test]
fn a_radial_bore_passes_the_full_check() {
    for seam in [
        [0.817_868_193_157_977_4, 0.575_405_612_260_173_8],
        [1.0, 0.0],
        [0.6, 0.8],
    ] {
        passes(&bore(seam, 3.0, [0.0, 0.0]), &format!("seam {seam:?}"));
    }
}

/// Bores off the axis and of other radii, each at its own seam turn.
#[test]
fn bores_off_the_axis_pass_the_full_check() {
    for (seam, rb, off) in [
        (0.013_f64, 2.5, [7.0, 0.0]),
        (1.584, 5.0, [0.0, 3.3]),
        (3.154, 0.8, [0.0, 0.0]),
        (4.725, 2.5, [7.0, 0.0]),
    ] {
        let (s, c) = fmath::sin_cos(seam);
        passes(
            &bore([c, s], rb, off),
            &format!("seam {seam} rb {rb} off {off:?}"),
        );
    }
}

/// PF2131: an R0.8 bore on the axis, both seams turned 3.6768 rad. A vertex of the far rim's
/// march lay 9.7e-6 from a quarter-arc knot line of the bore; the certificate moved only its
/// parameter onto the line, which left its point off the bore by as much, past the residual's
/// bar, and the field path wrote the rim as 4,227 chords instead: a kink at every vertex,
/// more runs than the radial-order certificate's pieces, `RadialOrder { why: Exhausted }`.
/// Both rims are now the march's C1 cubics.
#[test]
fn a_thin_bore_with_its_seams_turned_keeps_its_rims_smooth() {
    let (s, c) = fmath::sin_cos(3.6768);
    let body = bore([c, s], 0.8, [0.0, 0.0]);
    passes(&body, "seam 3.6768 rb 0.8");
    smooth(&body);
}

/// Holds every NURBS edge of `body` under 400 spans: a rim the march proved is about a
/// hundred, the dense fallback's chords thousands.
fn smooth(body: &Brep) {
    for e in body.edges() {
        if let EdgeShape::Curve {
            curve: Curve::Nurbs(n),
            ..
        } = e.shape()
        {
            let mut knots = n.knots().to_vec();
            knots.dedup();
            assert!(
                knots.len() < 400,
                "edge {:?}: {} spans",
                e.id(),
                knots.len() - 1
            );
        }
    }
}

/// PF2135: an R0.8 bore 7 off the axis, both seams turned 5.2476 rad. The trace started the
/// far rim's loop 1.9e-4 past the bore's seam, so the loop crossed the seam only from its
/// last vertex back to its first, a pair the seam cuts did not read: uncut, the march's proof
/// guessed points across that chord a whole period apart and refused, and the dense fallback
/// missed the bar (`Uncertified`). The loop is now cut at the seam there.
#[test]
fn a_bore_whose_rim_starts_just_past_its_seam_is_cut_there() {
    let (s, c) = fmath::sin_cos(5.2476);
    let body = bore([c, s], 0.8, [7.0, 0.0]);
    passes(&body, "seam 5.2476 rb 0.8 off (7, 0)");
    smooth(&body);
}

/// The bore at 24 seam turns, three radii and four placements (288 Booleans), each held to
/// the full check: run by hand (`--ignored`) after a change to the march or the rims; it
/// prints every case that fails and then fails.
#[test]
#[ignore = "sweep: 288 Booleans, run by hand after a change to the march or the rims"]
fn bore_sweep_passes_the_full_check() {
    let mut failed = Vec::new();
    for k in 0..24 {
        let seam = 3.6768 + f64::from(k) * core::f64::consts::TAU / 24.0;
        let (s, c) = fmath::sin_cos(seam);
        for rb in [0.8, 2.5, 5.0] {
            for off in [[0.0, 0.0], [7.0, 0.0], [0.0, 3.3], [7.0, 3.3]] {
                let label = format!("seam {seam:.4} rb {rb} off {off:?}");
                let got = std::panic::catch_unwind(|| passes(&bore([c, s], rb, off), &label));
                if got.is_err() {
                    eprintln!("FAIL {label}");
                    failed.push(label);
                }
            }
        }
    }
    assert!(failed.is_empty(), "{} failed: {failed:?}", failed.len());
}

/// The cube of 40 about the origin less three bores of radius 9 along its axes and two of radius
/// 4 along `x` at `y` -10 and 10, their seams turned `seam` degrees from `+z` towards `+y`, then
/// two of radius 4 along `y` at `x` -10 and 10, `lift` higher. With `nets` the last cut's two
/// bodies are NURBS copies.
fn seven_bores(seam: f64, lift: f64, proofs: Proofs, nets: bool) -> Brep {
    let doc = Document::default();
    let mm = Length::from_mm;
    let (s, c) = fmath::sin_cos(seam.to_radians());
    let (bs, bc) = fmath::sin_cos(0.6131);
    let mut body = block(
        &frame([-20.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [mm(40.0); 3],
        &doc,
    )
    .unwrap()
    .body;
    let (x, y, z) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let bores = [
        ([-21.0, 0.0, 0.0], x, [0.0, bc, bs], 9.0),
        ([0.0, -21.0, 0.0], y, [bs, 0.0, bc], 9.0),
        ([0.0, 0.0, -21.0], z, [bc, bs, 0.0], 9.0),
        ([-21.0, -10.0, 0.0], x, [0.0, s, c], 4.0),
        ([-21.0, 10.0, 0.0], x, [0.0, s, c], 4.0),
        ([-10.0, -21.0, lift], y, z, 4.0),
        ([10.0, -21.0, lift], y, z, 4.0),
    ];
    for (n, (at, axis, start, r)) in bores.into_iter().enumerate() {
        let mut tool = cylinder(&frame(at, axis, start), mm(r), mm(42.0), &doc)
            .unwrap()
            .body;
        let mut settings = Settings::new().with_proofs(proofs);
        if nets {
            settings = settings.with_geometry_promotion_disabled(true);
            if n + 1 == bores.len() {
                [body, tool] = [&body, &tool].map(|b| scx_bodyq::nurbs_twin(b, &[]).unwrap().body);
            }
        }
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        body = boolean(&body, &tool, BooleanOp::Subtract, &mut cx)
            .unwrap_or_else(|e| panic!("seam {seam} lift {lift:e} {proofs:?}: {e}"))
            .body;
    }
    body
}

/// PF10078: the cut must not depend on where a bore's seam lies. Beside `(-8.25, 8.25, 3.597)`,
/// where the walls of four bores nearly meet, a traced edge ends up to `2e-6` off its corner,
/// farther or nearer by the seam, and the corner stands `0.899 lift` off the last bores' walls:
/// the two together passed the zone at some seams, and the cut was refused (at 35.1279 degrees
/// only from lift `1.02e-5`). The volume is
/// integrated over the slices at height `z` (rectangles less a disc): 39190.471507791 at lift
/// `1e-5`, and the same to `1e-8` at `1.02e-5`.
#[test]
fn seven_crossing_bores_build_at_every_seam() {
    for (seam, lift, proofs) in [
        (54.8721, 1e-5, Proofs::Sample),
        (54.8721, 1e-5, Proofs::Prove),
        (35.1279, 1.02e-5, Proofs::Sample),
    ] {
        let label = format!("seam {seam} lift {lift:e} {proofs:?}");
        let body = seven_bores(seam, lift, proofs, false);
        passes(&body, &label);
        holds_the_bores_volume(&body, &label);
    }
}

fn holds_the_bores_volume(body: &Brep, label: &str) {
    let volume = scx_mass::volume(
        body,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!(
        (volume - 39_190.471_507_79).abs() < 1e-6,
        "{label}: {volume}"
    );
}

/// PF10078: the same cut on NURBS copies. The traced edge lies `1.078e-5` off the last bore's
/// net and its record said `5.9e-6`: the pcurve's fit takes a curve that far off, and nothing
/// recorded the distance, so the check found the edge off its face. Under `Prove` the check
/// leaves pairs of nearly touching nets undecided, no edge.
#[test]
fn seven_crossing_bores_on_nets_record_how_far_an_edge_stands_off() {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let label = format!("nets {proofs:?}");
        let body = seven_bores(54.8721, 1e-5, proofs, true);
        let doc = Document::default();
        let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let found = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
        assert!(found.list.is_empty(), "{label}: {:?}", found.list);
        assert!(
            found
                .undecided
                .iter()
                .all(|u| matches!(u, scx_check::Undecided::SsiRefused { .. })),
            "{label}: {:?}",
            found.undecided
        );
        holds_the_bores_volume(&body, &label);
    }
}
