// Written for solidcorex. Apache-2.0.
//! The numbers a law-extension strip is checked by (the pin's `ruled_strip`, #22629), held to
//! closed forms: the ruling angle is measured from the normal, a quarter arc leaning in folds
//! past its axis at `l = r / sin 60`, a far edge strays where it passes beyond the tolerance, and
//! what was not measured is never accepted.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::disallowed_methods
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_3, FRAC_PI_6};

use scx_num::fmath;
use scx_num::vector3d::Vec3;
use scx_surface::ruled_strip::{
    ANGLE_LIMIT, FAR_TOLERANCE, StripError, cut_away, far_tolerance, folds, halved_length,
    length_between, ruling_angle, strays, strip_folds,
};

#[test]
fn the_ruling_angle_is_measured_from_the_normal() {
    assert_eq!(ruling_angle(0.0), Ok(FRAC_PI_2));
    assert_eq!(ruling_angle(FRAC_PI_6), Ok(FRAC_PI_2 - FRAC_PI_6));
    assert_eq!(ruling_angle(-FRAC_PI_3), Ok(FRAC_PI_2 + FRAC_PI_3));
    assert!(ruling_angle(ANGLE_LIMIT).is_ok());
    for a in [FRAC_PI_2, -FRAC_PI_2, 2.0, f64::NAN, f64::INFINITY] {
        assert_eq!(ruling_angle(a), Err(StripError::AngleOutOfRange), "{a}");
    }
}

#[test]
fn the_far_tolerance_grows_with_size_and_length() {
    assert_eq!(far_tolerance(10.0, 5.0), FAR_TOLERANCE * 15.0);
}

#[test]
fn a_far_edge_running_against_its_edge_folds() {
    let x = Vec3::new(1.0, 0.0, 0.0);
    assert!(!folds(x, x));
    assert!(!folds(x, Vec3::new(0.5, 3.0, 0.0)));
    assert!(folds(x, Vec3::new(-0.5, 3.0, 0.0)));
    assert!(folds(x, Vec3::new(0.0, 0.0, 0.0)));
    assert!(folds(x, Vec3::new(f64::NAN, 0.0, 0.0)));
}

/// A quarter arc of radius 10 (tangent `10 (-sin phi, cos phi)` per unit of `phi = f pi/2`), its
/// rulings leaning in 60 degrees over a length `l`: the far edge is the arc of radius
/// `10 - l sin 60`, which runs backward past `l = 10 / sin 60 = 11.547` (its rulings cross on the
/// axis).
#[test]
fn an_arc_leaning_in_folds_past_its_axis() {
    let strip = |l: f64| {
        let r = 10.0 - l * fmath::sin(FRAC_PI_3);
        strip_folds(|f| {
            let phi = f * FRAC_PI_2;
            let t = Vec3::new(-fmath::sin(phi), fmath::cos(phi), 0.0);
            Some((t * 10.0, t * r))
        })
    };
    assert_eq!(strip(5.0), Ok(false));
    assert_eq!(strip(11.5), Ok(false));
    assert_eq!(strip(11.6), Ok(true));
    assert_eq!(strip(15.0), Ok(true));
    assert_eq!(strip_folds(|_| None), Err(StripError::NotEvaluated));
}

/// A far edge 1e-4 off its rulings' ends in the middle only (`f = 1/2`): it strays past 5e-5,
/// not past 2e-4. A distance that is not a number, or a tolerance that is not a finite,
/// non-negative number, is no measurement; a tolerance of 0 still accepts a far edge exactly on
/// its rulings' ends.
#[test]
fn a_far_edge_strays_where_it_passes_beyond_the_tolerance_and_is_never_accepted_unmeasured() {
    let at = |f: f64| {
        let off = if f == 0.5 { 1e-4 } else { 0.0 };
        Some((Vec3::new(f, off, 0.0), Vec3::new(f, 0.0, 0.0)))
    };
    assert_eq!(strays(5e-5, at), Ok(true));
    assert_eq!(strays(2e-4, at), Ok(false));
    assert_eq!(strays(1.0, |_| None), Err(StripError::NotEvaluated));
    let on = |f: f64| Some((Vec3::new(f, 0.0, 0.0), Vec3::new(f, 0.0, 0.0)));
    let nan = |f: f64| Some((Vec3::new(f64::NAN, 0.0, 0.0), Vec3::new(f, 0.0, 0.0)));
    assert_eq!(strays(1.0, nan), Err(StripError::NotANumber));
    for tol in [f64::NAN, f64::INFINITY, -1.0] {
        assert_eq!(strays(tol, on), Err(StripError::NotANumber), "{tol}");
    }
    assert_eq!(strays(0.0, on), Ok(false));
}

/// Halved: 2000 -> 1000; between 7.8125 and 15.625: 11.71875 (all exact in binary); between 1e308
/// and 1.6e308, whose sum overflows: 1.3e308. Corners meeting past each other cut a strip away.
#[test]
fn lengths_are_halved_and_bisected_and_corners_cut_a_strip_away() {
    assert_eq!(halved_length(2000.0), 1000.0);
    assert_eq!(length_between(7.8125, 15.625), 11.71875);
    assert!((length_between(1e308, 1.6e308) / 1.3e308 - 1.0).abs() < 1e-15);
    let x = Vec3::new(1.0, 0.0, 0.0);
    assert!(!cut_away(Vec3::new(2.0, 1.0, 0.0), x, 1e-9));
    assert!(cut_away(Vec3::new(0.0, 1.0, 0.0), x, 1e-9));
    assert!(cut_away(Vec3::new(-2.0, 0.0, 0.0), x, 1e-9));
}
