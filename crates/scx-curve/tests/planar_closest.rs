// Written for solidcorex. Apache-2.0.
//! The pin's `bspline_closest_retains_narrow_spans_and_all_subspan_minima`
//! (`curve/fit_projection.rs`), on `scx_curve::planar_closest::bspline_closest`: a span narrower
//! than 1e-15 is searched, the on-curve minimum of a sharp quadratic is found beside a close
//! second one, and the envelope-theorem gradient (the normal for the query, the basis times the
//! normal for each control point) matches central differences for open degrees 1 to 9 and a
//! closed quintic.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used
)]

use scx_curve::planar_closest::{PlanarClosest, PlanarClosestError, SplineKnots, bspline_closest};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, hypot, sin};

fn closest(
    ctrl: &[[f64; 2]],
    degree: usize,
    knots: SplineKnots<'_>,
    weights: Option<&[f64]>,
    q: [f64; 2],
) -> Result<PlanarClosest, PlanarClosestError> {
    bspline_closest(
        ctrl,
        degree,
        knots,
        weights,
        q,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

#[test]
fn bspline_closest_retains_narrow_spans_and_all_subspan_minima() {
    let narrow = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0]];
    let knots = [0.0, 0.0, 5e-16, 1.0, 1.0];
    let hit = closest(
        &narrow,
        1,
        SplineKnots::Given(&knots),
        Some(&[1.0, 1.0, 1.0]),
        [5.0, 0.0],
    )
    .unwrap();
    assert!(hit.signed_distance.abs() < 1e-12, "narrow span {hit:?}");

    let sharp = [[1.925, -0.035], [-43.075, 0.465], [911.925, 0.965]];
    let hit = closest(&sharp, 2, SplineKnots::OpenUniform, None, [0.0, 0.0]).unwrap();
    assert!(
        hit.signed_distance.abs() < 1e-12,
        "missed on-curve minimum: {hit:?}"
    );
    assert!(hit.smooth_foot, "a unique interior minimum: {hit:?}");

    for &(deg, count, periodic) in &[
        (1usize, 5usize, false),
        (2, 7, false),
        (3, 10, false),
        (5, 16, false),
        (7, 12, false),
        (9, 10, false),
        (5, 10, true),
    ] {
        let knots = if periodic {
            SplineKnots::ClosedUniform
        } else {
            SplineKnots::OpenUniform
        };
        let ctrl: Vec<[f64; 2]> = (0..count)
            .map(|i| {
                if periodic {
                    let a = std::f64::consts::TAU * (i as f64) / (count as f64);
                    let r = 20.0 + 3.0 * cos(2.0 * a);
                    [r * cos(a), r * sin(a)]
                } else {
                    [i as f64 * 4.0, 8.0 * sin(i as f64 * 0.55)]
                }
            })
            .collect();
        let q = if periodic {
            [22.5, 4.0]
        } else {
            [count as f64 * 2.0 + 0.3, 2.5]
        };
        let at = |c: &[[f64; 2]], q: [f64; 2]| closest(c, deg, knots, None, q).unwrap();
        let hit = at(&ctrl, q);
        assert!(hit.smooth_foot, "deg={deg} periodic={periodic}: {hit:?}");
        let normal = hit.normal.unwrap();
        let h = 1e-6;
        let dq_x = (at(&ctrl, [q[0] + h, q[1]]).signed_distance
            - at(&ctrl, [q[0] - h, q[1]]).signed_distance)
            / (2.0 * h);
        let dq_y = (at(&ctrl, [q[0], q[1] + h]).signed_distance
            - at(&ctrl, [q[0], q[1] - h]).signed_distance)
            / (2.0 * h);
        assert!(
            (dq_x - normal[0]).abs() < 1e-6 && (dq_y - normal[1]).abs() < 1e-6,
            "deg={deg} periodic={periodic}: dq=({dq_x},{dq_y}) vs {normal:?}"
        );
        for j in 0..count {
            let (mut plus, mut minus) = (ctrl.clone(), ctrl.clone());
            plus[j][1] += h;
            minus[j][1] -= h;
            let fd = (at(&plus, q).signed_distance - at(&minus, q).signed_distance) / (2.0 * h);
            let analytic: f64 = hit
                .controls
                .iter()
                .zip(&hit.basis)
                .filter(|(c, _)| **c == j)
                .map(|(_, b)| -b * normal[1])
                .sum();
            assert!(
                (fd - analytic).abs() < 1e-6,
                "deg={deg} periodic={periodic} j={j}: fd={fd} analytic={analytic}"
            );
        }
    }
}

/// Each refusal by its cause, and a near tie: the query at the centre of a closed spline
/// symmetric about it has its feet all round, so the gradient does not apply there.
#[test]
fn refusals_and_a_near_tie() {
    let line = [[0.0, 0.0], [1.0, 0.0]];
    let e = |r: Result<PlanarClosest, PlanarClosestError>| r.unwrap_err();
    assert_eq!(
        e(closest(
            &line[..1],
            1,
            SplineKnots::OpenUniform,
            None,
            [0.0, 0.0]
        )),
        PlanarClosestError::PointCount
    );
    assert_eq!(
        e(closest(
            &line,
            1,
            SplineKnots::OpenUniform,
            None,
            [f64::NAN, 0.0]
        )),
        PlanarClosestError::NotFinite
    );
    assert_eq!(
        e(closest(
            &line,
            0,
            SplineKnots::OpenUniform,
            None,
            [0.0, 0.0]
        )),
        PlanarClosestError::Degree
    );
    assert_eq!(
        e(closest(
            &line,
            1,
            SplineKnots::Given(&[0.0, 0.5, 1.0, 1.0]),
            None,
            [0.0, 0.0]
        )),
        PlanarClosestError::Knots
    );
    assert_eq!(
        e(closest(
            &line,
            1,
            SplineKnots::Given(&[0.0, 0.0, 1.0, 1.0]),
            Some(&[1.0, 2.0]),
            [0.0, 0.0]
        )),
        PlanarClosestError::Rational
    );
    let square = [[1.0, 1.0], [-1.0, 1.0], [-1.0, -1.0], [1.0, -1.0]];
    let hit = closest(&square, 3, SplineKnots::ClosedUniform, None, [0.0, 0.0]).unwrap();
    assert!(!hit.smooth_foot, "{hit:?}");
    // off the centre the foot is unique again
    let hit = closest(&square, 3, SplineKnots::ClosedUniform, None, [0.3, 0.0]).unwrap();
    assert!(hit.smooth_foot, "{hit:?}");
}

/// A polyline (degree 1) whose foot is a corner where it turns back sharply to the left: the
/// two sides' tangents put the query on opposite sides, and it lies outside the bend, on the
/// right, so the distance is negative (docs/12 `spline-corner-side`; the pin's sign follows the
/// span it searched first, here `+2.177`).
#[test]
fn a_corner_foot_is_outside_the_bend() {
    let ctrl = [
        [-5.5751724689350795, -4.111942457877264],
        [-1.3884208903076818, -9.244227499627796],
        [9.693194708958877, -2.2151959093999345],
        [-0.2322632350015308, -3.410048482550245],
        [9.615133261160992, -6.526385584035408],
        [-7.990627028091626, 4.232976532867205],
        [5.293719363109307, 0.5149941923395431],
        [-6.713912195997596, 7.122208219065147],
    ];
    let q = [7.350610914913371, 1.2287280719364055];
    let hit = closest(&ctrl, 1, SplineKnots::OpenUniform, None, q).unwrap();
    let corner = ctrl[6];
    let truth = hypot(q[0] - corner[0], q[1] - corner[1]);
    let (a, b) = (
        [corner[0] - ctrl[5][0], corner[1] - ctrl[5][1]],
        [ctrl[7][0] - corner[0], ctrl[7][1] - corner[1]],
    );
    assert!(a[0] * b[1] - a[1] * b[0] > 0.0, "a left turn");
    assert!((hit.signed_distance + truth).abs() < 1e-12, "{hit:?}");
    assert!(!hit.smooth_foot);
}

/// The pin's near tie counts the points its search settles beside a lone foot: here a degree-9
/// span's halving point at 7/8 lies 7e-4 along from the foot at 0.8743, nearer than the tie
/// band in distance, so the pin's `analytic_grad_ok` is false and so is `smooth_foot` (the
/// caller then takes the central difference). The pin's answer: 8.8517458261997, false.
#[test]
fn a_halving_point_beside_the_foot_is_the_pins_near_tie() {
    let ctrl = [
        [1.8190641510268097, 9.7963747570885],
        [-8.587724963062014, 9.373034190303851],
        [-7.191631462472412, 3.0499710161061344],
        [-9.231976886365022, -3.723237106937156],
        [-3.162723355475892, -1.9634027621961518],
        [1.724508272400394, 8.706468980065498],
        [-2.964587492112358, 1.2140031356938792],
        [-6.092804239059553, 8.006516054827202],
        [-1.6505125514675267, -8.237166883674238],
        [-5.322246373597201, -9.393762913770438],
    ];
    let q = [5.054371807079168, -4.500143542398455];
    let hit = closest(&ctrl, 9, SplineKnots::OpenUniform, None, q).unwrap();
    assert!(
        (hit.signed_distance - 8.8517458261997).abs() < 1e-12,
        "{hit:?}"
    );
    assert!((hit.at - 0.875).abs() < 1e-3);
    assert!(!hit.smooth_foot, "{hit:?}");
}
