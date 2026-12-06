// Written for solidcorex. Apache-2.0.
//! A cubic Bézier curve's standing and pieces (`scx_curve::cubic`), against the pin's own
//! tests (`solidcore-ops` curve.rs `a_cubic_is_its_chord_only_within_the_zone_tolerance`,
//! `solidcore-kernel` `hermite_curve.rs` `cubic_chord_bound_covers_closed_and_overshooting_control_hulls`,
//! SolidCraft io/svg.rs `imported_cubic_outlines_extrude_to_valid_solids` and the folded cubic of
//! #16190) and the pin's answers on the same control points, recorded from its `classify_cubic`
//! and `cubic_pieces` at the current pin.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_curve::{
    CubicCheck, CubicError, CubicStanding, CubicTest, check_cubic, cubic_chord_bound, cubic_pieces,
    cubic_standing,
};
use scx_num::Resolution;
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Point3;

use CubicStanding::{Chord, Curve, Refused};

type Cubic = [Point3; 4];

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// SVG user units to millimetres, as SolidCraft's reader scales a 96 dpi drawing.
fn s(x: f64, y: f64) -> Point3 {
    let k = 25.4 / 96.0;
    p(x * k, y * k, 0.0)
}

fn standing(c: Cubic) -> CubicStanding {
    cubic_standing(
        c,
        Resolution::DEFAULT,
        &mut Budget::new(1 << 22),
        &Stop::new(),
    )
    .unwrap()
}

fn pieces(c: Cubic) -> Vec<CubicStanding> {
    cubic_pieces(
        c,
        Resolution::DEFAULT,
        &mut Budget::new(1 << 24),
        &Stop::new(),
    )
    .unwrap()
    .iter()
    .map(|q| q.standing)
    .collect()
}

fn check(c: Cubic) -> CubicCheck {
    check_cubic(
        c,
        Resolution::DEFAULT,
        &mut Budget::new(1 << 22),
        &Stop::new(),
    )
    .unwrap()
}

/// The pin's `cubic_chord_bound_covers_closed_and_overshooting_control_hulls`.
#[test]
fn the_chord_bound_covers_closed_and_overshooting_control_hulls() {
    let b = cubic_chord_bound([p(0., 0., 0.), p(1., 2., 0.), p(2., -1., 0.), p(3., 0., 0.)]);
    assert!((b - 2.0).abs() < 1e-15, "{b}");
    let b = cubic_chord_bound([p(0., 0., 0.), p(-2., 0., 0.), p(4., 0., 0.), p(3., 0., 0.)]);
    assert!((b - 2.0).abs() < 1e-15, "{b}");
    let b = cubic_chord_bound([p(0., 0., 0.), p(0., 3., 0.), p(0., 0., 4.), p(0., 0., 0.)]);
    assert!((b - 4.0).abs() < 1e-15, "{b}");
    assert_eq!(cubic_chord_bound([p(1., 2., 3.); 4]), 0.0);
}

/// The pin's `a_cubic_is_its_chord_only_within_the_zone_tolerance`: chord 10 along x, zone 1e-5.
#[test]
fn a_cubic_is_its_chord_only_within_the_zone() {
    let off = |y: f64| [p(0., 0., 0.), p(3., y, 0.), p(7., 0., 0.), p(10., 0., 0.)];
    assert_eq!(standing(off(0.)), Chord);
    assert_eq!(standing(off(0.9e-5)), Chord);
    assert_eq!(standing(off(1.1e-5)), Curve);
    assert_eq!(standing(off(2.)), Curve);
    // A point is its own chord.
    assert_eq!(standing([p(1., 2., 3.); 4]), Chord);
    // Inner control points almost on the start, 0.002 off a chord of 100: refused (#16190).
    let hook = [
        p(0., 0., 0.),
        p(0.001, 0.002, 0.),
        p(0.002, 0.001, 0.),
        p(0., 100., 0.),
    ];
    assert_eq!(standing(hook), Refused);
    let bad = |x: f64| {
        cubic_standing(
            [p(x, 0., 0.); 4],
            Resolution::DEFAULT,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    assert_eq!(bad(f64::NAN), Err(CubicError::NotFinite));
    assert_eq!(bad(f64::INFINITY), Err(CubicError::NotFinite));
}

/// The pin refuses the hook of #16190 (its comment: the speed falls below the check's tolerance
/// just after the start) and splits it into four curves. The check reads the radius at the ends
/// first, and the radius at the start is already far under the tolerance.
#[test]
fn a_hook_at_the_start_splits_into_curves_the_check_passes() {
    let hook = [
        p(0., 0., 0.),
        p(0.001, 0.002, 0.),
        p(0.002, 0.001, 0.),
        p(0., 100., 0.),
    ];
    assert_eq!(check(hook), CubicCheck::Fails(CubicTest::Radius));
    assert_eq!(pieces(hook), [Curve; 4]);
}

/// SolidCraft's `imported_cubic_outlines_extrude_to_valid_solids` cubics (after the reader's
/// scale), with the pin's standings and pieces.
#[test]
fn svg_outline_cubics_stand_as_the_pin_has_them() {
    let e1 = [
        s(2000., 1500.),
        s(1990., 1500.01),
        s(1980., 1500.02),
        s(1900., 1500.03),
    ];
    let e2 = [
        s(1900., 1500.03),
        s(1899.99, 1500.031),
        s(1899.98, 1500.032),
        s(1800., 1500.),
    ];
    let f1 = [
        s(2000., 200.),
        s(2100., 200.),
        s(2200., 300.),
        s(2200., 400.),
    ];
    let f2 = [
        s(2200., 400.),
        s(2200.001, 400.002),
        s(2200.002, 400.001),
        s(2200., 500.),
    ];
    let g = [
        s(1000.0001, 1500.),
        s(1000.0002, 1500.0001),
        s(1000.0001, 1500.0002),
        s(1000., 1500.0001),
    ];
    let h1 = [
        s(2000., 1500.),
        s(1500., 1500.),
        s(1200., 1600.),
        s(1000., 1500.),
    ];
    let h2 = [
        s(1000., 1500.),
        s(900., 1450.),
        s(1100., 1600.),
        s(1000., 1499.99),
    ];
    for (name, c, whole, split) in [
        ("e1", e1, Curve, vec![Curve]),
        ("e2", e2, Refused, vec![Curve; 2]),
        ("f1", f1, Curve, vec![Curve]),
        ("f2", f2, Refused, vec![Curve; 4]),
        ("g", g, Curve, vec![Curve]),
        ("h1", h1, Curve, vec![Curve]),
        ("h2", h2, Curve, vec![Curve]),
    ] {
        assert_eq!(standing(c), whole, "{name}");
        assert_eq!(pieces(c), split, "{name}");
    }
}

/// The pieces are the exact de Casteljau halves, in order, joined end to end.
#[test]
fn pieces_are_exact_halves_in_order() {
    let f2 = [
        s(2200., 400.),
        s(2200.001, 400.002),
        s(2200.002, 400.001),
        s(2200., 500.),
    ];
    let got = cubic_pieces(
        f2,
        Resolution::DEFAULT,
        &mut Budget::new(1 << 24),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(got.first().unwrap().points[0], f2[0]);
    assert_eq!(got.last().unwrap().points[3], f2[3]);
    for w in got.windows(2) {
        assert_eq!(w[0].points[3], w[1].points[0]);
    }
}

/// Cubics no split serves stay whole and refused: one folded back along its chord (#16190's
/// `M0 0 C3 0 2 0 1 0`), ones whose end control points coincide (a zero-speed end keeps a
/// refused piece there down to a point), and one with a cusp.
#[test]
fn cubics_no_split_serves_stay_whole_and_refused() {
    let folded = [p(0., 0., 0.), p(3., 0., 0.), p(2., 0., 0.), p(1., 0., 0.)];
    let start = [p(0., 0., 0.), p(0., 0., 0.), p(5., 3., 0.), p(10., 0., 0.)];
    let end = [p(0., 0., 0.), p(5., 3., 0.), p(10., 0., 0.), p(10., 0., 0.)];
    let cusp = [
        p(0., 0., 0.),
        p(10., 10., 0.),
        p(0., 10., 0.),
        p(10., 0., 0.),
    ];
    for (name, c) in [
        ("folded", folded),
        ("start", start),
        ("end", end),
        ("cusp", cusp),
    ] {
        assert_eq!(pieces(c), [Refused], "{name}");
    }
    assert_eq!(check(folded), CubicCheck::Fails(CubicTest::Speed));
    assert_eq!(check(start), CubicCheck::Fails(CubicTest::StartPoles));
    assert_eq!(check(end), CubicCheck::Fails(CubicTest::EndPoles));
    assert_eq!(check(cusp), CubicCheck::Fails(CubicTest::Speed));
}

/// More of the pin's answers: a loop and a curve in space pass; a slow start and a hairpin
/// split into the pin's pieces (chords where a piece is within the zone of its chord).
#[test]
fn more_cubics_split_as_the_pin_splits_them() {
    let looped = [
        p(0., 0., 0.),
        p(20., 10., 0.),
        p(-10., 10., 0.),
        p(10., 0., 0.),
    ];
    let space = [p(0., 0., 0.), p(1., 2., 3.), p(4., -1., 2.), p(5., 5., 5.)];
    let slow = [
        p(0., 0., 0.),
        p(1e-4, 0., 0.),
        p(5., 3., 0.),
        p(10., 0., 0.),
    ];
    let hairpin = [
        p(0., 0., 0.),
        p(10., 0., 0.),
        p(10., 1e-3, 0.),
        p(0., 1e-3, 0.),
    ];
    assert_eq!(pieces(looped), [Curve]);
    assert_eq!(pieces(space), [Curve]);
    assert_eq!(standing(slow), Refused);
    assert_eq!(
        pieces(slow),
        [Chord, Curve, Curve, Curve, Curve, Curve, Curve]
    );
    let mut pin = vec![Curve; 3];
    pin.extend([Chord; 6]);
    pin.extend([Curve; 3]);
    assert_eq!(pieces(hairpin), pin);
}

/// A slow start is no stop inside the curve: the speed rises from its end, so test 12 passes
/// and only the radius decides.
#[test]
fn a_slow_end_is_not_a_stop_inside() {
    let slow = [
        p(0., 0., 0.),
        p(1e-4, 0., 0.),
        p(5., 3., 0.),
        p(10., 0., 0.),
    ];
    assert_eq!(check(slow), CubicCheck::Fails(CubicTest::Radius));
    // Slow at the start (speed 3e-4, under the tolerance of about 1e-3) but leaving along its
    // tangent: the pin passes it, and so does the check.
    let gentle = [
        p(0., 0., 0.),
        p(1e-4, 0., 0.),
        p(5., 0., 0.),
        p(10., 0.5, 0.),
    ];
    assert_eq!(check(gentle), CubicCheck::Passes);
}

/// The budget and the stop reach the searches.
#[test]
fn the_budget_and_the_stop_end_the_check() {
    // folded back along its chord: only the speed search decides it
    let folded = [p(0., 0., 0.), p(3., 0., 0.), p(2., 0., 0.), p(1., 0., 0.)];
    let out = cubic_pieces(
        folded,
        Resolution::DEFAULT,
        &mut Budget::new(3),
        &Stop::new(),
    );
    assert!(matches!(out, Err(CubicError::Search(_))), "{out:?}");
    let stop = Stop::new();
    stop.set();
    let out = cubic_standing(folded, Resolution::DEFAULT, &mut Budget::unlimited(), &stop);
    assert!(matches!(out, Err(CubicError::Search(_))), "{out:?}");
}

/// The pin's `assert_valid_reports_tiny_curvature_radius_in_2d_and_3d` and
/// `assert_valid_accepts_regular_curvature_and_linear_empty_analysis` (3D), on the cubic
/// elevation of their quadratic (the same curve): a parabola of width `w` has its least radius
/// `w² / 2` at its middle; 5e-7 at `w = 0.001` fails test 14, 2e-4 at `w = 0.02` passes (the
/// tolerance is about 5e-5). A straight line passes.
#[test]
fn a_parabola_fails_on_its_radius_only_when_it_is_tight() {
    let parabola = |w: f64| {
        let (a, b, c) = (
            p(-w / 2.0, 0.25, 0.),
            p(0., -0.25, 0.),
            p(w / 2.0, 0.25, 0.),
        );
        let third = |x: Point3, y: Point3| p((x.x + 2.0 * y.x) / 3.0, (x.y + 2.0 * y.y) / 3.0, 0.);
        [a, third(a, b), third(c, b), c]
    };
    assert_eq!(check(parabola(0.001)), CubicCheck::Fails(CubicTest::Radius));
    assert_eq!(check(parabola(0.02)), CubicCheck::Passes);
    let line = [
        p(0., 0., 0.),
        p(1. / 3., 0., 0.),
        p(2. / 3., 0., 0.),
        p(1., 0., 0.),
    ];
    assert_eq!(check(line), CubicCheck::Passes);
    assert_eq!(standing(line), Chord);
}

/// [`Property::SpeedRate`]: `(0,0) (1,1) (2,1) (3,0)` runs at `x = 3t`, `y = 3t (1 - t)`, so its
/// speed squared is `9 + 9 (1 - 2t)²`, least at `t = 1/2` and stationary nowhere else.
#[test]
fn the_speed_is_stationary_where_the_cubic_is_slowest() {
    use std::sync::Arc;

    use scx_curve::{Curve, Property, Zero};
    use scx_num::extent1d::Extent1d;
    use scx_nurbs::{KnotVector, NurbsCurve};

    let knots = KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap();
    let pts = vec![[0., 0., 0.], [1., 1., 0.], [2., 1., 0.], [3., 0., 0.]];
    let c = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, pts, None).unwrap()));
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let zeros = c
        .property_zeros(
            over,
            Property::SpeedRate,
            1e-12,
            &mut Budget::new(1 << 16),
            &Stop::new(),
        )
        .unwrap();
    let [Zero::At(t)] = zeros.as_slice() else {
        panic!("{zeros:?}");
    };
    assert!((t - 0.5).abs() < 1e-15, "{t}");
}
