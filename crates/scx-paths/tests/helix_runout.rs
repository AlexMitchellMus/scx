// Written for solidcorex. Apache-2.0.
//! #742: check all the walls left by a groove, including a vanishing last turn.
#![allow(clippy::unwrap_used)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_check::{Class, Contacts, Scope, check, contract};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::{Helix, sweep_helix};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

/// The radial section is 1 mm high. A whole turn from radius 5 to 6 removes
/// (36 - 25) pi cubic mm. Supply the removed volume in units of pi.
fn groove(z: f64, turns: f64, law: &[(f64, f64)], seam: f64, removed: f64) {
    let doc = Document::default();
    let (s, c) = fmath::sin_cos(seam.to_radians());
    let base = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::new(c, s, 0.)).unwrap();
    let plane = Frame::new(Point3::ORIGIN, Vec3::new(0., -1., 0.), Vec3::X).unwrap();
    let [a, b, d, e] =
        [(5., z), (7., z), (7., z + 1.), (5., z + 1.)].map(|(r, h)| Point2::new(r, h));
    let edges = [(a, b), (b, d), (d, e), (e, a)].map(|(p, q)| Segment::line(p, q));
    let profile = Region::new(edges.to_vec(), Vec::new(), doc.resolution()).unwrap();
    let helix = Helix {
        pitch: 2.,
        turns,
        law,
    };
    let expected = PI * (432. - removed);
    for mode in [Proofs::Prove, Proofs::Sample] {
        let case = format!("{mode:?}, {turns} turns, law {law:?}, seam {seam}");
        let settings = Settings::new().with_proofs(mode);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let bar = scx_make::cylinder(&base, Length::from_mm(6.), Length::from_mm(12.), cx)
            .unwrap()
            .body;
        let tool = sweep_helix(&profile, &plane, Point3::ORIGIN, Vec3::Z, &helix, cx)
            .unwrap()
            .body;
        let body = boolean(&bar, &tool, BooleanOp::Subtract, cx).unwrap().body;
        contract(&body, cx, Contacts::Manifold).unwrap();
        let got = volume(
            &body,
            RelAccuracy::new(1e-9).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &stop,
        )
        .unwrap()
        .value;
        assert!(
            (got - expected).abs() <= 1e-8 * expected,
            "{case}: {got} vs {expected}"
        );
        let r = check(&body, cx, Scope::Full).unwrap();
        assert_eq!(r.class, Class::Solid, "{case}");
        assert!(
            r.is_clean() && !r.ran_short(),
            "{case}: {r:?}, faces: {:?}",
            body.faces()
                .map(|f| {
                    let kind = match f.surface() {
                        Surface::Plane(_) => "plane",
                        Surface::Cylinder(_) => "cylinder",
                        Surface::Procedural(p) if p.is_screw_sweep() => "screw",
                        _ => "other",
                    };
                    (
                        f.id(),
                        kind,
                        f.uses().map(|u| u.edge().id()).collect::<Vec<_>>(),
                    )
                })
                .collect::<Vec<_>>()
        );
        assert!(
            r.unchecked
                .iter()
                .all(|(_, owed)| *owed != Owed::CrossPairs),
            // Sample files unsettled pairs as debt. On failure report the
            // actual pair and cause from the same body, before that filing.
            "{case}: {r:?}, pairs: {:?}, rims: {:?}",
            scx_check::faces_cross(&body, cx).unwrap().undecided,
            body.faces()
                .map(|f| {
                    let pad = match f.surface() {
                        Surface::Procedural(p) => p.bound(),
                        _ => 0.0,
                    };
                    (f.id(), pad, f.rim_accuracy())
                })
                .collect::<Vec<_>>()
        );
        if mode == Proofs::Prove {
            assert!(r.is_proved(), "{case}: {r:?}");
        }
    }
}

#[test]
fn three_full_turns_inside_the_bar() {
    groove(2., 3., &[], 0., 33.);
}

fn runout(h: f64) {
    // Over the final half turn integrate 36 - (5 + x)^2 against dx/(2 h).
    // Once the tool has left the stock the integrand is zero.
    let x = h.min(1.);
    let last = (11. * x - 5. * x * x - x * x * x / 3.) / (2. * h);
    groove(2., 2.5, &[(2., 0.), (2.5, h)], 0., 22. + last);
}

#[test]
fn running_out_inside_the_wall() {
    runout(0.9);
}

#[test]
fn running_out_at_the_wall() {
    runout(1.);
}

#[test]
fn running_out_past_the_wall() {
    runout(1.2);
}

#[test]
fn through_both_ends_with_and_without_a_seam_at_the_start_angle() {
    // At every angle exactly half the 12 mm height is cut away between R5 and R6.
    for seam in [0., 37.] {
        groove(-3., 9., &[], seam, 6. * 11.);
    }
}
