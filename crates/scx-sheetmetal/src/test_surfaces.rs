// Written for solidcorex. Apache-2.0.
//! The pin's `develop/test_surfaces.rs` fixtures the crate-private development's unit tests
//! read (the public ones' tests build their own in `tests/spline_flat.rs`).

use core::f64::consts::FRAC_1_SQRT_2 as W;

use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};

/// Half angle of the cones.
pub(crate) const AL: f64 = 0.4;

fn knots(knots: &[f64], n: usize) -> KnotVector {
    KnotVector::new(knots.len() - n - 1, knots.to_vec()).expect("valid knots")
}

/// A rational surface from a homogeneous net, rows along u.
fn rational(u: &[f64], v: &[f64], net: &[Vec<[f64; 4]>]) -> NurbsSurface<3> {
    let (nu, nv) = (net.len(), net.first().map_or(0, Vec::len));
    let weighted = net
        .iter()
        .flatten()
        .map(|&[x, y, z, _]| [x, y, z])
        .collect();
    let weights = net.iter().flatten().map(|&[_, _, _, w]| w).collect();
    NurbsSurface::from_homogeneous(
        knots(u, nu),
        knots(v, nv),
        Net::new(nu, nv, weighted).expect("net"),
        Net::new(nu, nv, weights).expect("weights"),
    )
    .expect("valid surface")
}

fn conic(r: f64, z: f64) -> [[f64; 4]; 3] {
    [[r, 0.0, z, 1.0], [r * W, r * W, z * W, W], [0.0, r, z, 1.0]]
}

fn half_row(r: f64, z: f64) -> [[f64; 4]; 5] {
    let [a, b, c] = conic(r, z);
    [a, b, c, [-r * W, r * W, z * W, W], [-r, 0.0, z, 1.0]]
}

fn ruled(row0: &[[f64; 4]], row1: &[[f64; 4]]) -> Vec<Vec<[f64; 4]>> {
    row0.iter().zip(row1).map(|(a, b)| vec![*a, *b]).collect()
}

fn top_radius() -> f64 {
    1.0 + 2.0 * scx_num::fmath::tan(AL)
}

/// The right circular cone of radius 1 and half angle 0.4 over a quarter turn, height 2.
pub(crate) fn right_cone() -> NurbsSurface<3> {
    let net = ruled(&conic(1.0, 0.0), &conic(top_radius(), 2.0));
    rational(&[0.0, 0.0, 0.0, 1.0, 1.0, 1.0], &[0.0, 0.0, 1.0, 1.0], &net)
}

/// The right circular cone over a half turn (u knots of two spans).
pub(crate) fn half_cone() -> NurbsSurface<3> {
    let net = ruled(&half_row(1.0, 0.0), &half_row(top_radius(), 2.0));
    rational(
        &[0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0],
        &[0.0, 0.0, 1.0, 1.0],
        &net,
    )
}

/// The double cover of the cone `z² = x² + y²`: `(u² − v², 2uv, u² + v²)` on `[−1, 1]²`,
/// singular at the origin only (a Bézier net of quadratics, one span each way).
pub(crate) fn double_cone_cover() -> NurbsSurface<3> {
    let a = [1.0, -1.0, 1.0];
    let b = [-1.0, 0.0, 1.0];
    let points = a
        .iter()
        .zip(&b)
        .flat_map(|(&ai, &bi)| {
            a.iter()
                .zip(&b)
                .map(move |(&aj, &bj)| [ai - aj, 2.0 * bi * bj, ai + aj])
        })
        .collect();
    let k = [-1.0, -1.0, -1.0, 1.0, 1.0, 1.0];
    NurbsSurface::new(
        knots(&k, 3),
        knots(&k, 3),
        Net::new(3, 3, points).expect("net"),
        None,
    )
    .expect("valid surface")
}
