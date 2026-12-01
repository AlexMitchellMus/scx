// Written for solidcorex. Apache-2.0.
//! Lofts on spiral guides (`CO32c`): the two brep-bench cases, judged against their closed forms.

#![allow(
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{PI, TAU};

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document};
use scx_make::loft::{Loft, LoftError, LoftFaces, LoftRefusal, Section, Spiral, loft_spirals};
use scx_make::{Made, MakeError, RailFit};
use scx_mass::{Mass, MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_testkit::bodies::check::{Tolerance, violations};

fn level(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn polygon(p: &[[f64; 2]]) -> Vec<Segment> {
    (0..p.len())
        .map(|i| {
            let (a, b) = (p[i], p[(i + 1) % p.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect()
}

fn spiral(radius: [f64; 2], angle: [f64; 2], height: [f64; 2]) -> Spiral {
    Spiral {
        axis: level(0.0),
        radius,
        angle,
        height,
    }
}

fn spirals_loft(
    sections: &[Section],
    spirals: &[Spiral],
    tol: f64,
) -> Result<Made<LoftFaces>, MakeError> {
    loft_spirals(
        sections,
        &Loft::new(),
        spirals,
        RailFit::Scale,
        Accuracy::new(Length::from_mm(tol)).unwrap(),
        &Document::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

fn measure(b: &Brep) -> Mass {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// `base` turned by `turn` and scaled by `scale` over the height `h`, its corners on spirals,
/// listed as `steps + 1` exact sections (each the base turned and scaled in proportion).
fn twisted(
    base: &[[f64; 2]],
    h: f64,
    turn: f64,
    scale: f64,
    steps: usize,
    tol: f64,
) -> Result<Made<LoftFaces>, MakeError> {
    let at = |f: f64| {
        let (c, s) = (
            (turn * f).cos() * (1.0 + (scale - 1.0) * f),
            (turn * f).sin() * (1.0 + (scale - 1.0) * f),
        );
        let p: Vec<[f64; 2]> = base
            .iter()
            .map(|p| [c * p[0] - s * p[1], s * p[0] + c * p[1]])
            .collect();
        Section::new(level(h * f), polygon(&p))
    };
    let sections: Vec<Section> = (0..=steps).map(|i| at(i as f64 / steps as f64)).collect();
    let spirals: Vec<Spiral> = base
        .iter()
        .map(|p| {
            let (r, a) = (p[0].hypot(p[1]), p[1].atan2(p[0]));
            spiral([r, r * scale], [a, a + turn], [0.0, h])
        })
        .collect();
    spirals_loft(&sections, &spirals, tol)
}

/// The blade: the rectangle 40 x 0.4 turned a whole turn over 60.
fn blade(steps: usize, tol: f64) -> Result<Made<LoftFaces>, MakeError> {
    let (a, b) = (20.0, 0.2);
    twisted(
        &[[-a, -b], [a, -b], [a, b], [-a, b]],
        60.0,
        TAU,
        1.0,
        steps,
        tol,
    )
}

/// The tapering square: side 30 at z = 0 to side 10 at z = 40, a half turn.
fn tapering(steps: usize, tol: f64) -> Result<Made<LoftFaces>, MakeError> {
    let c = 15.0;
    twisted(
        &[[-c, -c], [c, -c], [c, c], [-c, c]],
        40.0,
        PI,
        1.0 / 3.0,
        steps,
        tol,
    )
}

/// The blade's closed forms: volume 40 x 0.4 x 60, and area the two ends plus two helicoid
/// strips of each half width `a`, `W(a) = h (a sqrt(1 + k^2 a^2) + asinh(k a) / k)`, `k = 2 pi / h`.
fn blade_truth() -> (f64, f64) {
    let k = TAU / 60.0;
    let w = |a: f64| 60.0 * (a * (1.0 + k * k * a * a).sqrt() + (k * a).asinh() / k);
    (960.0, 2.0 * 40.0 * 0.4 + 2.0 * w(20.0) + 2.0 * w(0.2))
}

fn refusal(r: Result<Made<LoftFaces>, MakeError>) -> LoftRefusal {
    match r {
        Err(MakeError::Loft(LoftError::Refused(why))) => why,
        Err(e) => panic!("not a refusal: {e:?}"),
        Ok(_) => panic!("built"),
    }
}

#[test]
fn a_blade_turned_a_whole_turn_on_spirals_holds_its_closed_forms() {
    let m = blade(1, 2e-5).unwrap();
    assert_eq!(m.faces.walls.len(), 4);
    let bad = violations(&m.body.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
    let (v, a) = blade_truth();
    let got = measure(&m.body);
    assert!(((got.volume - v) / v).abs() < 1e-6, "{} vs {v}", got.volume);
    assert!(((got.area - a) / a).abs() < 1e-6, "{} vs {a}", got.area);
}

#[test]
fn a_half_turn_tapering_square_is_refused_by_name() {
    // The ruled first guess between a square and its half-turned copy passes every corner
    // through the axis at three quarters height, so the stations there are points in a line.
    assert!(matches!(
        refusal(tapering(1, 2e-5)),
        LoftRefusal::RailsInLine { .. }
    ));
}

#[test]
fn a_spiral_without_rise_or_radius_is_refused() {
    let sq = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]];
    let sections = [
        Section::new(level(0.0), polygon(&sq)),
        Section::new(level(5.0), polygon(&sq)),
    ];
    let good = |a: f64| spiral([2f64.sqrt(), 2f64.sqrt()], [a, a + 1.0], [0.0, 5.0]);
    let mut flat: Vec<Spiral> = [-0.75, -0.25, 0.25, 0.75]
        .iter()
        .map(|q| good(q * PI))
        .collect();
    flat[2].height = [0.0, 0.0];
    assert!(matches!(
        refusal(spirals_loft(&sections, &flat, 2e-5)),
        LoftRefusal::Spiral { rail: 2 }
    ));
    flat[2] = good(0.25 * PI);
    flat[1].radius = [0.0, 0.0];
    assert!(matches!(
        refusal(spirals_loft(&sections, &flat, 2e-5)),
        LoftRefusal::Spiral { rail: 1 }
    ));
}

#[test]
fn a_tolerance_not_twice_the_resolution_is_refused() {
    // Half goes to the fit and half to the rail loft, and each half must clear the resolution.
    assert!(matches!(
        refusal(blade(1, 1.5e-5)),
        LoftRefusal::Tolerance { .. }
    ));
}
