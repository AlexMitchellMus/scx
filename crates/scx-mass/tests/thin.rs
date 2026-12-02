// Written for solidcorex. Apache-2.0.
//! Thin walls at the finest accuracy (88 PF38): quarter shells with a thin round (inner
//! radius down to 1e-6) or a thin wall (thickness 1e-4), at the origin and moved off it,
//! each within its stated error of the closed forms for volume, first moment, area and the
//! area's first moment. Before, a round under about 1e-3 off the origin, or 1e-6 on it,
//! stopped the 1e-12 integration's step control.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::f64::consts::PI;

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::quarter_shell;

/// The quarter shell of inner radius `r`, thickness `t` and length 1, moved by `at`.
fn shell(r: f64, t: f64, at: Vec3) -> Brep {
    let fine = Document::with_resolution(scx_testkit::bodies::build_resolution());
    let mut d = quarter_shell(r, t, 1.0).unwrap();
    d.transform(&Affine::translation(at), &fine).unwrap();
    d.finish(&fine).map_err(|u| u.cause).unwrap().0
}

/// The closed forms about the origin: volume, first moment, area, area's first moment.
/// The section is the quarter annulus `r..R` in the first quadrant, swept along z for 1.
fn truth(r: f64, t: f64, at: Vec3) -> (f64, Vec3, f64, Vec3) {
    let big = r + t;
    let (r2, big2) = (r * r, big * big);
    let cap = PI / 4.0 * (big2 - r2);
    let volume = cap;
    // V x = (R^3 - r^3) / 3 per unit length; z at the half length.
    let mx = (big * big2 - r * r2) / 3.0;
    let first = Vec3::new(mx, mx, volume / 2.0);
    // Two quarter cylinders (area pi rho / 2, centroid 2 rho / pi), two caps (first moment
    // (R^3 - r^3) / 3 each), two flat walls of area t (centroid (r + R) / 2 along one axis).
    let area = PI / 2.0 * (r + big) + 2.0 * cap + 2.0 * t;
    let ax = (r2 + big2) + 2.0 * mx + t * (r + big) / 2.0;
    let area_first = Vec3::new(ax, ax, area / 2.0);
    (volume, first + at * volume, area, area_first + at * area)
}

/// `mass` at `acc` about the origin: each closed form within its stated error, and that
/// error within the accuracy asked of the largest term.
fn holds(r: f64, t: f64, at: Vec3, acc: f64) {
    let name = format!("shell ({r:e}, {t:e}) at {at:?}, {acc:e}");
    let b = shell(r, t, at);
    let spec = MassSpec::new(RelAccuracy::new(acc).unwrap()).with_about(Point3::ORIGIN);
    let m = mass(
        &b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("{name}: {e}"));
    let (volume, first, area, area_first) = truth(r, t, at);
    // The largest term of each sum: the area times the body's reach from the origin to the
    // power of the moment (a thin wall's volume cancels fluxes far larger than itself).
    let reach = at.length() + r + t + 1.0;
    let check = |what: &str, got: f64, err: f64, want: f64, power: i32| {
        let miss = (got - want).abs();
        let largest = want.abs().max(area * scx_num::fmath::powi(reach, power));
        assert!(
            miss <= err && err <= acc * largest,
            "{name} {what}: {got:e} error {err:e} vs {want:e}, miss {miss:e}"
        );
    };
    check("volume", m.volume, m.error.volume, volume, 1);
    check("area", m.area, m.error.area, area, 0);
    for (k, (g, e, w)) in [
        (m.first.x, m.error.first.x, first.x),
        (m.first.y, m.error.first.y, first.y),
        (m.first.z, m.error.first.z, first.z),
    ]
    .into_iter()
    .enumerate()
    {
        check(&format!("first {k}"), g, e, w, 2);
    }
    for (k, (g, e, w)) in [
        (m.area_first.x, m.error.area_first.x, area_first.x),
        (m.area_first.y, m.error.area_first.y, area_first.y),
        (m.area_first.z, m.error.area_first.z, area_first.z),
    ]
    .into_iter()
    .enumerate()
    {
        check(&format!("area first {k}"), g, e, w, 1);
    }
}

const OFF: Vec3 = Vec3::new(8.0, 2.0, 8.0);

/// Thin rounds: a wall of thickness 1 about an inner radius of 1e-3, 1e-4 and 1e-6, on the
/// origin and off it (the 1e-3 and 1e-4 rounds off it, and the 1e-6 round on it, stopped
/// before).
#[test]
fn thin_rounds_meet_the_finest_accuracy() {
    for r in [1e-3, 1e-4, 1e-6] {
        for at in [Vec3::ZERO, OFF] {
            for acc in [1e-9, 1e-12] {
                holds(r, 1.0, at, acc);
            }
        }
    }
}

/// Thin shells: thickness 1e-4 at radii 1 and 10, on the origin and off it.
#[test]
fn thin_shells_meet_the_finest_accuracy() {
    for r in [1.0, 10.0] {
        for at in [Vec3::ZERO, OFF] {
            for acc in [1e-9, 1e-12] {
                holds(r, 1e-4, at, acc);
            }
        }
    }
}
