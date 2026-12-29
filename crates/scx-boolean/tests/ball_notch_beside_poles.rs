// Written for solidcorex. Apache-2.0.
//! A ball less, and common with, the box `x > 0, y > g`, whose upright corner edge passes both of the
//! ball's poles `g` beside them (#2455, PF11783).
//!
//! The edge crosses the ball at `(0, g, +-sqrt(r^2 - g^2))`, which is `sqrt(2 r (r - sqrt(r^2 - g^2)))`,
//! about `g + g^3 / 8 r^2`, from the pole. The pole stands `g` from the edge and from the wall `y = g`. With
//! the one distance over the resolution and the other not, one step took the pole as on the wall and
//! the next as apart from it. Where the merge keeps pole and crossing apart the edge is a real one; where
//! it takes them for one place, from a radius of 0.3 on at exactly the resolution among others, the body
//! has the two within it, recorded (PF10945).
//!
//! What stays is half the ball and what of the other half lies under `y = g`:
//! `pi r^3 + pi g (r^2 / 2 - g^2 / 6)`.
#![allow(
    clippy::disallowed_methods, // the closed form and the seam's turn; the tested paths use fmath
    clippy::unwrap_used
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Scope, check};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

/// The resolution, in mm.
const ZONE: f64 = 1e-5;

/// The ball of radius `r`, its seam `seam` degrees from the box's x axis, and the box. The ball's
/// poles and the box's corner edge are on `z`.
fn operands(r: f64, g: f64, (z, x): (Vec3, Vec3), seam: f64) -> [Brep; 2] {
    let (doc, y) = (Document::default(), z.cross(x));
    let (s, c) = seam.to_radians().sin_cos();
    let at = Frame::new(Point3::ORIGIN, z, x * c + y * s).unwrap();
    let ball = made::sphere(&at, Length::from_mm(r), &doc).unwrap().body;
    let at = Frame::new(Point3::ORIGIN + y * g - z * (2.0 * r), z, x).unwrap();
    let sides = [2.0 * r, 2.0 * r - g, 4.0 * r].map(Length::from_mm);
    [ball, made::block(&at, sides, &doc).unwrap().body]
}

/// What is not right of the cut and the common part, with either proofs: three faces, the volume and a
/// clean full check.
fn wrong(r: f64, g: f64, seam: f64) -> Vec<String> {
    let upright = (Vec3::Z, Vec3::X);
    let turned = (Vec3::new(0.768, -0.576, 0.28), Vec3::new(0.6, 0.8, 0.0));
    let kept = PI * r * r * r + PI * g * (r * r / 2.0 - g * g / 6.0);
    let mut out = Vec::new();
    for axes in [upright, turned] {
        let [ball, tool] = operands(r, g, axes, seam);
        for (op, want) in [
            (BooleanOp::Subtract, kept),
            (BooleanOp::Intersect, 4.0 * PI * r * r * r / 3.0 - kept),
        ] {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let doc = Document::default();
                let mut settings = Settings::new();
                settings.proofs = proofs;
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let name = format!("r {r} g {g:e} seam {seam} z {:?} {op:?} {proofs:?}", axes.0);
                let body = match boolean(&ball, &tool, op, &mut cx) {
                    Ok(done) => done.body,
                    Err(e) => {
                        out.push(format!("{name}: {e}"));
                        continue;
                    }
                };
                let got = scx_mass::volume(
                    &body,
                    RelAccuracy::new(1e-9).unwrap(),
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap()
                .value;
                let found = check(&body, &mut cx, Scope::Full).unwrap();
                let faces = body.faces().count();
                // Where the pole takes the corner within the resolution of it, the body has no more
                // than `2 pi r g^2` less. An edge a hundredth of the resolution off would move the
                // volume by `pi / 2 r^2` times that, more than all of this.
                let volume = (got - want).abs() <= 7.0 * r * g * g + 2e-9 * want;
                if faces != 3 || !volume || !found.is_clean() || !found.undecided.is_empty() {
                    let off = got - want;
                    let found = (&found.list, &found.undecided);
                    out.push(format!("{name}: {faces} faces, off {off:e}, {found:?}"));
                }
            }
        }
    }
    out
}

/// Every row of `sizes` and `gaps` with the seam in the notch's wall, beside it and across from it.
fn all_wrong(sizes: &[f64], gaps: &[f64]) -> Vec<String> {
    let mut out = Vec::new();
    for &r in sizes {
        for &g in gaps {
            for seam in [0.0, 45.0, 200.0] {
                out.extend(wrong(r, g, seam));
                out.extend(wrong(r, -g, seam));
            }
        }
    }
    out
}

#[test]
fn a_notch_exactly_the_resolution_beside_a_ball_s_poles_is_cut() {
    let bad = all_wrong(&[0.05, 0.1, 0.2, 0.25, 0.3, 0.35, 0.4, 1.0, 10.0], &[ZONE]);
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// Where the wall is under the resolution from the pole and the edge's crossing over it: the lower end of
/// that stretch, for a ball of 0.1, is `1.25e-9` of the resolution under it.
#[test]
fn a_notch_between_the_two_distances_is_cut() {
    let part = ZONE * ZONE / (8.0 * 0.1 * 0.1);
    let gaps = [0.25, 0.5, 0.75, 1.0, 1.25].map(|k| ZONE * (1.0 - k * part));
    let bad = all_wrong(&[0.1], &gaps);
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

#[test]
fn a_notch_about_the_resolution_beside_a_ball_s_poles_is_cut_as_before() {
    let bad = all_wrong(&[0.1], &[0.999_9e-5, 1.000_1e-5, 2e-5]);
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}
