// Written for solidcorex. Apache-2.0.
//! `certify_flat` (the pin's `develop/flat.rs` tests, on the pin's own test surfaces from
//! `develop/test_surfaces.rs`): developable B-splines with closed forms are certified flat on
//! the cells they cover; a sphere patch, a saddle and a bumped developable are refused with the
//! coefficient that is not zero; a roof, a fold and a fold along part of a knot line are
//! creases; a domain past the knots is refused, not extended.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::disallowed_methods
)]

use core::f64::consts::FRAC_1_SQRT_2 as W;

use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_sheetmetal::{FlatRefusal, certify_flat};

const UNIT: [[f64; 2]; 2] = [[0.0, 1.0], [0.0, 1.0]];

/// Quarter-circle knots of a degree-2 span.
const QUARTER: [f64; 6] = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];

/// The degree of `knots` for `n` controls.
fn knots(knots: &[f64], n: usize) -> KnotVector {
    KnotVector::new(knots.len() - n - 1, knots.to_vec()).expect("valid knots")
}

/// A rational surface from a homogeneous net, rows along u (the pin's `RationalSpline`).
fn rational(u: &[f64], v: &[f64], net: &[Vec<[f64; 4]>]) -> NurbsSurface<3> {
    let (nu, nv) = (net.len(), net[0].len());
    let weighted = net.iter().flatten().map(|h| [h[0], h[1], h[2]]).collect();
    let weights = net.iter().flatten().map(|h| h[3]).collect();
    NurbsSurface::from_homogeneous(
        knots(u, nu),
        knots(v, nv),
        Net::new(nu, nv, weighted).expect("net"),
        Net::new(nu, nv, weights).expect("weights"),
    )
    .expect("valid surface")
}

/// A polynomial surface, rows along u (the pin's `Spline`).
fn spline(u: &[f64], v: &[f64], net: &[Vec<[f64; 3]>]) -> NurbsSurface<3> {
    let (nu, nv) = (net.len(), net[0].len());
    NurbsSurface::new(
        knots(u, nu),
        knots(v, nv),
        Net::new(nu, nv, net.iter().flatten().copied().collect()).expect("net"),
        None,
    )
    .expect("valid surface")
}

/// The homogeneous controls of a quarter circle `p0 → p1 → p2` (weights 1, `W`, 1).
fn conic(p0: [f64; 3], p1: [f64; 3], p2: [f64; 3]) -> [[f64; 4]; 3] {
    [
        [p0[0], p0[1], p0[2], 1.0],
        [p1[0] * W, p1[1] * W, p1[2] * W, W],
        [p2[0], p2[1], p2[2], 1.0],
    ]
}

/// The net of a ruling between two rows: column `i` holds `row0[i]` at v = 0, `row1[i]` at 1.
fn ruled(row0: &[[f64; 4]], row1: &[[f64; 4]]) -> Vec<Vec<[f64; 4]>> {
    row0.iter().zip(row1).map(|(a, b)| vec![*a, *b]).collect()
}

fn right_cone_net() -> Vec<Vec<[f64; 4]>> {
    let r0 = 1.0;
    let r1 = 1.0 + 2.0 * 0.4_f64.tan();
    ruled(
        &conic([r0, 0.0, 0.0], [r0, r0, 0.0], [0.0, r0, 0.0]),
        &conic([r1, 0.0, 2.0], [r1, r1, 2.0], [0.0, r1, 2.0]),
    )
}

/// The right circular cone of radius 1 and half angle 0.4 over a quarter turn.
fn right_cone() -> NurbsSurface<3> {
    rational(&QUARTER, &[0.0, 0.0, 1.0, 1.0], &right_cone_net())
}

fn half_row(r: f64, z: f64) -> [[f64; 4]; 5] {
    let c = conic([r, 0.0, z], [r, r, z], [0.0, r, z]);
    [
        c[0],
        c[1],
        c[2],
        [-r * W, r * W, z * W, W],
        [-r, 0.0, z, 1.0],
    ]
}

/// The right circular cone over a half turn (u knots of two spans).
fn half_cone() -> NurbsSurface<3> {
    let r1 = 1.0 + 2.0 * 0.4_f64.tan();
    rational(
        &[0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0],
        &[0.0, 0.0, 1.0, 1.0],
        &ruled(&half_row(1.0, 0.0), &half_row(r1, 2.0)),
    )
}

fn moved_cone_net() -> Vec<Vec<[f64; 4]>> {
    right_cone_net()
        .into_iter()
        .map(|row| {
            row.into_iter()
                .map(|h| {
                    [
                        h[0] + 1000.0 * h[3],
                        h[1] + 2000.0 * h[3],
                        h[2] - 500.0 * h[3],
                        h[3],
                    ]
                })
                .collect()
        })
        .collect()
}

/// An oblique cone: base circle of radius 2, apex (1.5, 0, 4), the second row half way.
fn oblique_cone() -> NurbsSurface<3> {
    let row0 = conic([2.0, 0.0, 0.0], [2.0, 2.0, 0.0], [0.0, 2.0, 0.0]);
    let row1: Vec<[f64; 4]> = row0
        .iter()
        .map(|&[h0, h1, h2, w]| {
            [
                0.5 * h0 + 0.5 * w * 1.5,
                0.5 * h1,
                0.5 * h2 + 0.5 * w * 4.0,
                w,
            ]
        })
        .collect();
    rational(&QUARTER, &[0.0, 0.0, 1.0, 1.0], &ruled(&row0, &row1))
}

/// A cylinder over an ellipse (semi-axes 3 and 2), height 5.
fn elliptic_cylinder() -> NurbsSurface<3> {
    rational(
        &QUARTER,
        &[0.0, 0.0, 1.0, 1.0],
        &ruled(
            &conic([3.0, 0.0, 0.0], [3.0, 2.0, 0.0], [0.0, 2.0, 0.0]),
            &conic([3.0, 0.0, 5.0], [3.0, 2.0, 5.0], [0.0, 2.0, 5.0]),
        ),
    )
}

/// The Bézier controls of `c(u) + l c'(u)`, `c = (u, u², 2u³/3)`.
fn tangent_bezier(l: f64) -> [[f64; 3]; 4] {
    let bez = |a: [f64; 4]| {
        [
            a[0],
            a[0] + a[1] / 3.0,
            a[0] + 2.0 * a[1] / 3.0 + a[2] / 3.0,
            a[0] + a[1] + a[2] + a[3],
        ]
    };
    let [x0, x1, x2, x3] = bez([l, 1.0, 0.0, 0.0]);
    let [y0, y1, y2, y3] = bez([0.0, 2.0 * l, 1.0, 0.0]);
    let [z0, z1, z2, z3] = bez([0.0, 0.0, 2.0 * l, 2.0 / 3.0]);
    [[x0, y0, z0], [x1, y1, z1], [x2, y2, z2], [x3, y3, z3]]
}

/// The tangent developable of the twisted cubic between the rulings `l0` and `l1`.
fn tangent_developable_net(l0: f64, l1: f64) -> Vec<Vec<[f64; 3]>> {
    tangent_bezier(l0)
        .iter()
        .zip(tangent_bezier(l1).iter())
        .map(|(a, b)| vec![*a, *b])
        .collect()
}

const CUBIC: [f64; 8] = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
const LINEAR: [f64; 4] = [0.0, 0.0, 1.0, 1.0];
const TWO_LINEAR: [f64; 5] = [0.0, 0.0, 1.0, 2.0, 2.0];

#[test]
fn developable_splines_are_certified_flat() {
    for surface in [right_cone(), oblique_cone(), elliptic_cylinder()] {
        let flat = certify_flat(&surface, UNIT).expect("flat");
        assert_eq!(flat.cells(), &[[2, 1]]);
        assert!(flat.covers([2, 1]) && !flat.covers([1, 1]));
    }
    let td = spline(&CUBIC, &LINEAR, &tangent_developable_net(0.5, 1.5));
    assert_eq!(certify_flat(&td, UNIT).expect("flat").cells(), &[[3, 1]]);
}

#[test]
fn a_cone_moved_far_is_still_flat() {
    let moved = rational(&QUARTER, &LINEAR, &moved_cone_net());
    assert!(certify_flat(&moved, UNIT).is_ok());
}

#[test]
fn a_half_cone_is_flat_across_its_quarter_line() {
    let hc = half_cone();
    assert_eq!(
        certify_flat(&hc, [[0.0, 2.0], [0.0, 1.0]]).unwrap().cells(),
        &[[2, 1], [4, 1]]
    );
    assert_eq!(certify_flat(&hc, UNIT).unwrap().cells(), &[[2, 1]]);
    // A domain one point wide on the knot line meets both spans holding it.
    assert_eq!(
        certify_flat(&hc, [[1.0, 1.0], [0.0, 1.0]]).unwrap().cells(),
        &[[2, 1], [4, 1]]
    );
}

#[test]
fn a_sphere_patch_is_refused_naming_its_coefficient() {
    let l = [(1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
    let ws = [1.0, W, 1.0];
    let net: Vec<Vec<[f64; 4]>> = l
        .iter()
        .zip(ws)
        .map(|(&li, wi)| {
            l.iter()
                .zip(ws)
                .map(|(&lj, wj)| {
                    let w = wi * wj;
                    [
                        2.0 * lj.0 * li.0 * w,
                        2.0 * lj.0 * li.1 * w,
                        2.0 * lj.1 * w,
                        w,
                    ]
                })
                .collect()
        })
        .collect();
    let sphere = rational(&QUARTER, &QUARTER, &net);
    match certify_flat(&sphere, UNIT) {
        Err(FlatRefusal::CurvatureNotZero {
            cell, value, bound, ..
        }) => {
            assert_eq!(cell, [2, 2]);
            assert!(value.abs() > bound, "value {value}, bound {bound}");
        }
        other => panic!("expected CurvatureNotZero, got {other:?}"),
    }
}

#[test]
fn a_saddle_is_refused_with_its_curvature() {
    let saddle = spline(
        &LINEAR,
        &LINEAR,
        &[
            vec![[0.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
            vec![[1.0, 0.0, 0.0], [1.0, 1.0, 1.0]],
        ],
    );
    match certify_flat(&saddle, UNIT) {
        Err(FlatRefusal::CurvatureNotZero {
            cell,
            coefficient,
            value,
            bound,
        }) => {
            assert_eq!(cell, [1, 1]);
            assert_eq!(coefficient, [0, 0]);
            // z = u v: the numerator's constant term in the cell's halved parameters is
            // -1/256, the pin's figure, exact to rounding.
            assert!((value + 1.0 / 256.0).abs() <= 1e-12, "value {value}");
            assert!(bound <= 1e-12, "bound {bound}");
        }
        other => panic!("expected CurvatureNotZero, got {other:?}"),
    }
}

#[test]
fn a_bumped_developable_is_refused() {
    let mut net = tangent_developable_net(0.5, 1.5);
    net[1][1][2] += 1e-6;
    let bumped = spline(&CUBIC, &LINEAR, &net);
    assert!(matches!(
        certify_flat(&bumped, UNIT),
        Err(FlatRefusal::CurvatureNotZero { .. })
    ));
}

#[test]
fn a_crease_is_refused_naming_its_knot() {
    let roof = spline(
        &TWO_LINEAR,
        &LINEAR,
        &[
            vec![[0.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
            vec![[1.0, 0.0, 1.0], [1.0, 1.0, 1.0]],
            vec![[2.0, 0.0, 0.0], [2.0, 1.0, 0.0]],
        ],
    );
    assert_eq!(
        certify_flat(&roof, [[0.0, 2.0], [0.0, 1.0]]).err(),
        Some(FlatRefusal::Crease {
            axis: ParamAxis::U,
            knot: 1.0
        })
    );
    assert!(certify_flat(&roof, UNIT).is_ok());
}

#[test]
fn a_fold_is_refused_as_a_crease() {
    // Both pieces lie on z = 0 with parallel normals along u = 1, but opposite: a fold.
    let folded = spline(
        &TWO_LINEAR,
        &LINEAR,
        &[
            vec![[0.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
            vec![[1.0, 0.0, 0.0], [1.0, 1.0, 0.0]],
            vec![[0.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
        ],
    );
    assert_eq!(
        certify_flat(&folded, [[0.0, 2.0], [0.0, 1.0]]).err(),
        Some(FlatRefusal::Crease {
            axis: ParamAxis::U,
            knot: 1.0
        })
    );
    assert!(certify_flat(&folded, UNIT).is_ok());
}

#[test]
fn a_fold_along_part_of_a_knot_line_is_refused_as_a_crease() {
    // The normals agree at the line's middle (v = 1/2) and oppose below v = 1/4: the sign is
    // decided over the whole line, not at one point of it.
    let partly = spline(
        &TWO_LINEAR,
        &LINEAR,
        &[
            vec![[0.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
            vec![[1.0, 0.0, 0.0], [1.0, 1.0, 0.0]],
            vec![[0.75, 0.0, 0.0], [1.75, 1.0, 0.0]],
        ],
    );
    assert_eq!(
        certify_flat(&partly, [[0.0, 2.0], [0.0, 1.0]]).err(),
        Some(FlatRefusal::Crease {
            axis: ParamAxis::U,
            knot: 1.0
        })
    );
}

#[test]
fn a_domain_past_the_knots_is_refused_not_extended() {
    let hc = half_cone();
    assert_eq!(
        certify_flat(&hc, [[0.0, 3.0], [0.0, 1.0]]).err(),
        Some(FlatRefusal::OffSurface {
            axis: ParamAxis::U,
            range: [0.0, 3.0]
        })
    );
    assert_eq!(
        certify_flat(&hc, [[0.0, 1.0], [-0.5, 1.0]]).err(),
        Some(FlatRefusal::OffSurface {
            axis: ParamAxis::V,
            range: [-0.5, 1.0]
        })
    );
}

#[test]
fn a_bumped_cone_far_from_the_origin_is_refused() {
    // At 1e5 from the origin the widening is about gamma(7) 1e5 = 8e-11 per coordinate; a bump
    // of 1e-6 is past it, so the cone is not taken as flat.
    let mut net = moved_cone_net();
    for h in net.iter_mut().flatten() {
        h[0] += 1e5 * h[3];
    }
    net[1][1][2] += 1e-6 * net[1][1][3];
    let far = rational(&QUARTER, &LINEAR, &net);
    assert!(matches!(
        certify_flat(&far, UNIT),
        Err(FlatRefusal::CurvatureNotZero { .. })
    ));
}

#[test]
fn a_domain_that_is_not_finite_is_refused() {
    assert_eq!(
        certify_flat(&right_cone(), [[0.0, f64::NAN], [0.0, 1.0]]).err(),
        Some(FlatRefusal::DomainNotFinite)
    );
    assert_eq!(
        certify_flat(&right_cone(), [[1.0, 0.0], [0.0, 1.0]]).err(),
        Some(FlatRefusal::DomainNotFinite)
    );
}
