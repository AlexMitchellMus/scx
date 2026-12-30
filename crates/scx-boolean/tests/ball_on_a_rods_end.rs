// Written for solidcorex. Apache-2.0.
//! A ball about the middle of a rod's end, a hair wider or narrower than the rod (PF12791).
//!
//! A ball `d` wider crosses the rod's wall in the circle `sqrt(2 r d)` below the end, 1e-4 for a radius
//! of 5 and 1e-9. The seams of both were read as touching at the end instead, and the circle ran round
//! the ball uncut: `Defect(Loops)`, or `Defect(Trace)` with the circle a little over the resolution from
//! the rim. The strip of the wall between the two is a real one: the body keeps it, with an edge at the
//! circle. A ball `d` narrower lies under the wall by `d` at the rim, and the rod less that ball was
//! refused; the lip is thinner than the resolution and goes, with a warning.
//!
//! Volumes by hand: the part of the ball in the rod is the wall's own disc down to the circle and the
//! ball's cap below it.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{cylinder, sphere};

/// Where the two bodies stand.
#[derive(Debug, Clone, Copy)]
enum Place {
    Origin,
    Far,
    Tilted,
}

impl Place {
    fn frame(self, up: f64, seam: f64, lean: f64) -> Frame {
        let (z, x, y) = match self {
            Self::Tilted => (
                Vec3::new(1.0, 2.0, 2.0) / 3.0,
                Vec3::new(2.0, 1.0, -2.0) / 3.0,
                Vec3::new(-2.0, 2.0, -1.0) / 3.0,
            ),
            _ => (Vec3::Z, Vec3::X, Vec3::Y),
        };
        let from = match self {
            Self::Far => Point3::new(5000.0, 2500.0, 0.0),
            _ => Point3::ORIGIN,
        };
        let out = x * seam.cos() + y * seam.sin();
        Frame::new(
            from + z * up,
            z * lean.cos() + out * lean.sin(),
            out * lean.cos() - z * lean.sin(),
        )
        .unwrap()
    }
}

/// A rod of `radius` and `height` and a ball `wider`, its middle in the middle of the rod's end; the
/// ball's seam `seam` radians from the rod's.
#[derive(Debug, Clone, Copy)]
struct Pair {
    radius: f64,
    height: f64,
    wider: f64,
    seam: f64,
    /// The ball's poles leant this far from the rod's axis, towards its seam.
    lean: f64,
    place: Place,
}

impl Pair {
    /// The volumes of the rod, of the ball and of what they share.
    fn volumes(&self) -> [f64; 3] {
        let (r, ball) = (self.radius, self.radius + self.wider);
        let down = (self.wider * (r + ball)).max(0.0).sqrt();
        let cap = PI * (ball * ball * (ball - down) - (ball.powi(3) - down.powi(3)) / 3.0);
        [
            PI * r * r * self.height,
            4.0 / 3.0 * PI * ball.powi(3),
            PI * r * r * down + cap,
        ]
    }

    /// The pair joined, cut and shared, in both proof modes: each at the volume by hand to 1e-9 of it,
    /// with nothing found by a full check.
    fn holds(&self) {
        let doc = Document::default();
        let mm = Length::from_mm;
        let rod = cylinder(
            &self.place.frame(0.0, 0.0, 0.0),
            mm(self.radius),
            mm(self.height),
            &doc,
        )
        .unwrap()
        .body;
        let ball = sphere(
            &self.place.frame(self.height, self.seam, self.lean),
            mm(self.radius + self.wider),
            &doc,
        )
        .unwrap()
        .body;
        let [r, b, both] = self.volumes();
        for (op, want) in [
            (BooleanOp::Union, r + b - both),
            (BooleanOp::Subtract, r - both),
            (BooleanOp::Intersect, both),
        ] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let tag = format!("{self:?} {op:?} {proofs:?}");
                let settings = Settings::new().with_proofs(proofs);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let done = boolean(&rod, &ball, op, &mut cx)
                    .unwrap_or_else(|e| panic!("{tag}: {e:?}"))
                    .body;
                let found = scx_check::check(&done, &mut cx, Scope::Full).unwrap();
                assert!(
                    found.is_clean() && found.undecided.is_empty(),
                    "{tag}: {:?} {:?}",
                    found.list,
                    found.undecided
                );
                let got = volume(&done);
                assert!((got - want).abs() <= 1e-9 * want, "{tag}: {got} for {want}");
            }
        }
    }
}

fn volume(b: &Brep) -> f64 {
    let acc = scx_mass::RelAccuracy::new(1e-12).unwrap();
    scx_mass::volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The ball 1e-9 wider, on four rods, the seams together and a radian apart, at the origin, far off
/// and tilted.
#[test]
fn a_rod_and_a_ball_a_hair_wider_on_its_end() {
    for radius in [0.7, 5.0, 7.3, 250.0] {
        for seam in [0.0, 1.0] {
            for place in [Place::Origin, Place::Far, Place::Tilted] {
                Pair {
                    radius,
                    height: 3.0 * radius + 1e-4,
                    wider: 1e-9,
                    seam,
                    lean: 0.0,
                    place,
                }
                .holds();
            }
        }
    }
}

/// The circle 1.2e-5 below the rim, a little over the resolution.
#[test]
fn a_ball_that_crosses_the_rod_just_over_the_resolution_below_its_rim() {
    for seam in [0.0, 1.0] {
        for place in [Place::Origin, Place::Tilted] {
            Pair {
                radius: 5.0,
                height: 15.000_012,
                wider: 1.44e-11,
                seam,
                lean: 0.0,
                place,
            }
            .holds();
        }
    }
}

/// Up to the resolution, at it and past it.
#[test]
fn a_ball_as_much_wider_as_the_resolution() {
    for wider in [1e-7, 9e-6, 1e-5, 1.1e-5] {
        for seam in [0.0, 1.0] {
            Pair {
                radius: 5.0,
                height: 15.0,
                wider,
                seam,
                lean: 0.0,
                place: Place::Origin,
            }
            .holds();
        }
    }
}

/// The lip of the rod about a narrower ball is under the resolution, and goes.
#[test]
fn a_ball_a_hair_narrower_than_the_rod() {
    for wider in [-1e-9, -9e-6] {
        for seam in [0.0, 1.0] {
            Pair {
                radius: 5.0,
                height: 15.0,
                wider,
                seam,
                lean: 0.0,
                place: Place::Origin,
            }
            .holds();
        }
    }
}

/// The ball's poles leant over, and laid down so that one is on the rim.
#[test]
fn a_ball_a_hair_wider_with_its_poles_leant() {
    for (radius, wider) in [(0.7, 1e-9), (5.0, 1e-9), (5.0, 9e-6)] {
        for lean in [0.4, core::f64::consts::FRAC_PI_2] {
            Pair {
                radius,
                height: 3.0 * radius,
                wider,
                seam: 0.3,
                lean,
                place: Place::Origin,
            }
            .holds();
        }
    }
}
