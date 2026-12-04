// Written for solidcorex. Apache-2.0.
//! The length enclosure over part of a curve's domain and the parameter at an arc length
//! (research 88, area curve slice 1). Truths are closed forms; nothing is read from the pin.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::disallowed_methods
)]

use core::f64::consts::FRAC_1_SQRT_2;

use scx_num::extent1d::Extent1d;
use scx_nurbs::arc_length::{ArcLengthError, AtLength};
use scx_nurbs::{KnotVector, NurbsCurve};

/// `x = u^3` along a line over `[0, 1]`, two spans: its length from 0 to `u` is `u^3`.
fn cubic_ray() -> NurbsCurve<3> {
    // u^3 as a clamped cubic with a knot at 0.5: insert into the Bezier [0,0,0,1].
    let bez = NurbsCurve::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[0.0; 3], [0.0; 3], [0.0; 3], [1.0, 0.0, 0.0]],
        None,
    )
    .unwrap();
    bez.insert_knot(0.5, 1).unwrap()
}

/// The quarter of the unit circle as a rational quadratic, over `[0, 1]`: the angle at `u`
/// is `2 atan((2u - 1) tan(pi/8)) + pi/4`.
fn quarter() -> NurbsCurve<3> {
    NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]],
        Some(vec![1.0, FRAC_1_SQRT_2, 1.0]),
    )
    .unwrap()
}

fn angle(u: f64) -> f64 {
    2.0 * ((2.0 * u - 1.0) * (core::f64::consts::PI / 8.0).tan()).atan()
        + core::f64::consts::FRAC_PI_4
}

/// The enclosure over part of the domain holds the part's exact length and is as narrow as
/// asked; over the whole domain it is the whole curve's.
#[test]
fn a_part_of_the_domain_has_its_own_length_enclosed() {
    let c = cubic_ray();
    for (a, b) in [(0.0, 1.0), (0.1, 0.4), (0.3, 0.7), (0.5, 1.0), (0.55, 0.9)] {
        let (lo, hi) = c
            .length_enclosure_over(Extent1d::new(a, b).unwrap(), 1e-9)
            .unwrap()
            .unwrap();
        let exact = b * b * b - a * a * a;
        assert!(lo <= exact && exact <= hi, "[{a}, {b}]: {lo} {exact} {hi}");
        assert!(hi - lo <= 1e-9);
    }
    let q = quarter();
    for (a, b) in [(0.0, 0.3), (0.2, 0.9)] {
        let (lo, hi) = q
            .length_enclosure_over(Extent1d::new(a, b).unwrap(), 1e-5)
            .unwrap()
            .unwrap();
        let exact = angle(b) - angle(a);
        assert!(lo <= exact && exact <= hi, "[{a}, {b}]: {lo} {exact} {hi}");
    }
    assert_eq!(
        c.length_enclosure_over(c.domain(), 1e-6),
        c.length_enclosure(1e-6)
    );
    // outside the domain: no enclosure
    assert_eq!(
        c.length_enclosure_over(Extent1d::new(0.5, 1.5).unwrap(), 1e-6),
        Ok(None)
    );
}

/// The parameter at an arc length on `u^3`: `(u0^3 + s)^(1/3)` forwards and backwards.
#[test]
fn the_parameter_at_a_length_on_a_cubic_is_its_cube_root() {
    let c = cubic_ray();
    for (start, s) in [(0.0, 0.2), (0.2, 0.5), (0.9, -0.3), (0.6, -0.216)] {
        let AtLength::Reached { param, bound } = c.parameter_at_length(start, s, 1e-8).unwrap()
        else {
            panic!("{start} {s}")
        };
        assert!(bound <= 1e-8);
        let exact = (start * start * start + s).cbrt();
        assert!(
            (param.powi(3) - exact.powi(3)).abs() <= bound,
            "{start} {s}: {param} vs {exact}"
        );
    }
    assert!(matches!(
        c.parameter_at_length(0.5, 1.0, 1e-8),
        Ok(AtLength::PastEnd { param, .. }) if param == 1.0
    ));
    assert!(matches!(
        c.parameter_at_length(-0.1, 0.1, 1e-8),
        Err(ArcLengthError::StartOutside { .. })
    ));
    // an accuracy finer than the enclosure can reach is refused, never answered loosely
    assert!(matches!(
        quarter().parameter_at_length(0.0, 0.5, 1e-12),
        Err(ArcLengthError::NotEnclosed)
    ));
}
