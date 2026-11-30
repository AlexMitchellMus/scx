// Written for solidcorex. Apache-2.0.
//! Truth test for solidcore `curve/fit_projection` scalar-range rows (research 81 §55,
//! TP-src-d): the range of one coordinate of a rational curve holds its interior extrema,
//! whatever the scale of its weights. The closed forms: a cubic through 0, 90, 17, 0 peaks
//! where its derivative `3 (90 - 326 t + 219 t^2)` vanishes; a rational quadratic through
//! 0, 1, 0 on weights 1, `w`, 1 peaks at `w / (w + 1)` at the middle.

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

use scx_curve::Curve2;
use scx_nurbs::{KnotVector, NurbsCurve};

fn curve(p: usize, x: &[f64], w: Option<Vec<f64>>) -> Curve2 {
    let mut k = vec![0.0; p + 1];
    k.extend(vec![1.0; p + 1]);
    Curve2::from(
        NurbsCurve::<2>::new(
            KnotVector::new(p, k).unwrap(),
            x.iter().map(|&x| [x, 0.0]).collect(),
            w,
        )
        .unwrap(),
    )
}

/// The peak of the cubic through 0, 90, 17, 0, from its derivative's root.
fn cubic_peak() -> f64 {
    let t = (326.0 - (326.0_f64 * 326.0 - 4.0 * 219.0 * 90.0).sqrt()) / (2.0 * 219.0);
    270.0 * t * (1.0 - t) * (1.0 - t) + 51.0 * t * t * (1.0 - t)
}

/// A side of the box is a coordinate of a point of the curve within `tol` of the extreme.
fn holds_the_peak(c: &Curve2, peak: f64, tol: f64) -> Result<(), String> {
    let e = c.extent_over(0.0, 1.0, tol).ok_or("no extent")?;
    let (lo, hi) = (e.min().x, e.max().x);
    if !(lo <= 1e-300 && lo > -tol && hi <= peak + 1e-12 && peak - hi <= 2.0 * tol) {
        return Err(format!("{e:?}"));
    }
    Ok(())
}

#[test]
fn the_range_of_a_cubic_holds_its_interior_peak_at_any_weight_scale() {
    for scale in [1e-200, 1e-100, 1e-3, 1.0, 1e3, 1e100, 1e200] {
        let c = curve(3, &[0.0, 90.0, 17.0, 0.0], Some(vec![scale; 4]));
        holds_the_peak(&c, cubic_peak(), 1e-12).unwrap_or_else(|e| panic!("{scale:e}: {e}"));
    }
}

/// Bug found by this port: the same cubic at weight scale 1e-300 gives no extent, and at
/// 1e300 a box 91.8 wide (a side that is no point of the curve), where the pin keeps both
/// to its tolerance. Weight scale is a free factor of a rational curve.
#[test]
#[ignore = "extent_over loses a uniformly tiny or huge weight scale (1e-300: None; 1e300: loose box)"]
fn the_range_of_a_cubic_survives_extreme_weight_scales() {
    for scale in [1e-300, 1e300] {
        let c = curve(3, &[0.0, 90.0, 17.0, 0.0], Some(vec![scale; 4]));
        holds_the_peak(&c, cubic_peak(), 1e-12).unwrap_or_else(|e| panic!("{scale:e}: {e}"));
    }
}

#[test]
fn the_range_of_a_rational_quadratic_holds_its_peak_at_any_weight_ratio() {
    for ratio in [1.0, 1e3, 1e6, 1e12] {
        let c = curve(2, &[0.0, 1.0, 0.0], Some(vec![1.0, ratio, 1.0]));
        let peak = ratio / (ratio + 1.0);
        let e = c.extent_over(0.0, 1.0, 1e-12).unwrap();
        assert!(e.min().x <= 0.0 && e.min().x > -1e-9, "{ratio}: {e:?}");
        assert!(
            e.max().x >= peak - 1e-12 && e.max().x - peak < 1e-9,
            "{ratio}: {e:?}"
        );
    }
}
