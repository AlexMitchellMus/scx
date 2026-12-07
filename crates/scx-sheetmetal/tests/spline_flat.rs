// Written for solidcorex. Apache-2.0.
//! `certify_flat` (the pin's `develop/flat.rs` tests, on the pin's own test surfaces from
//! `develop/test_surfaces.rs`): developable B-splines with closed forms are certified flat on
//! the cells they cover; a sphere patch, a saddle and a bumped developable are refused with the
//! coefficient that is not zero; a roof, a fold and a fold along part of a knot line are
//! creases; a domain past the knots is refused, not extended.
//!
//! `develop_edge` (the pin's `develop/edge.rs` tests on the same surfaces): edges on cones, an
//! elliptic cylinder and a tangent developable develop to their closed forms or to quadrature
//! cross-checks within their certified bounds, through a knot line and a knot corner; the
//! refusals name their reason.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::disallowed_methods
)]

use core::f64::consts::FRAC_1_SQRT_2 as W;

use scx_num::interval::Ivl;
use scx_num::vector2d::{Point2, Vec2};
use scx_nurbs::KnotVector;
use scx_nurbs::NurbsCurve;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_sheetmetal::{
    DevelopedEdge, EdgeRefusal, FlatRefusal, Pose, certify_flat, develop_edge, read_edge,
};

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

// ---- develop_edge (the pin's develop/edge.rs tests) ----

const TARGET: f64 = 1e-6;
const AL: f64 = 0.4;

/// The roundings a reference value of these tests is computed with, at most (a few dozen
/// operations each): it lies within `gamma(REFERENCE_ROUNDINGS)` of its size of the exact value.
const REFERENCE_ROUNDINGS: usize = 64;

fn gamma(n: usize) -> f64 {
    scx_num::certified::gamma(n)
}

/// The half cone with its v range cut at 1/2 as well: the middle row of each u control is the
/// average of its two (the surface is linear in v, so the cut is exact). Its knot lines u = 1
/// and v = 1/2 meet at (1, 1/2).
fn half_cone_cut_in_v() -> NurbsSurface<3> {
    let r1 = 1.0 + 2.0 * AL.tan();
    let (low, high) = (half_row(1.0, 0.0), half_row(r1, 2.0));
    let net: Vec<Vec<[f64; 4]>> = low
        .iter()
        .zip(high.iter())
        .map(|(a, b)| {
            let mid = [
                0.5 * (a[0] + b[0]),
                0.5 * (a[1] + b[1]),
                0.5 * (a[2] + b[2]),
                0.5 * (a[3] + b[3]),
            ];
            vec![*a, mid, *b]
        })
        .collect();
    rational(
        &[0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0],
        &[0.0, 0.0, 0.5, 1.0, 1.0],
        &net,
    )
}

fn line(a: [f64; 2], b: [f64; 2]) -> NurbsCurve<2> {
    NurbsCurve::new(knots(&LINEAR, 2), vec![a, b], None).expect("a line")
}

fn start() -> Pose {
    Pose::at(Point2::ORIGIN, 0.0)
}

/// How far the developed edge may be from a reference of size `x`: the edge's certified bound
/// plus the reference's own rounding.
fn tol(e: &DevelopedEdge, x: f64) -> f64 {
    e.bound + gamma(REFERENCE_ROUNDINGS) * x.abs().max(1.0)
}

fn end_point(e: &DevelopedEdge) -> Point2 {
    e.spans.last().expect("a span").p[1]
}

fn length(p: Point2) -> f64 {
    p.x.hypot(p.y)
}

/// The end heads at `angle`, given within `slack` of its exact value: each enclosure of the
/// direction holds `cos`/`sin` of it, widened by that slack and the reference's rounding, and is
/// as tight as the target.
fn heads_at(e: &DevelopedEdge, angle: f64, slack: f64) -> bool {
    let [dx, dy] = e.end.direction;
    let room = slack + gamma(REFERENCE_ROUNDINGS);
    let fits = |d: Ivl, v: f64| d.lo - room <= v && v <= d.hi + room && d.hi - d.lo <= TARGET;
    fits(dx, angle.cos()) && fits(dy, angle.sin())
}

/// Composite Simpson's rule with 4000 intervals, and its error estimated by the difference from
/// 2000 intervals (the whole difference is taken, not the fifteenth Richardson gives).
fn simpson_checked(f: impl Fn(f64) -> f64 + Copy, a: f64, b: f64) -> (f64, f64) {
    let fine = simpson(f, a, b, 4000);
    (fine, (fine - simpson(f, a, b, 2000)).abs())
}

fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: u32) -> f64 {
    let h = (b - a) / f64::from(n);
    let mut sum = f(a) + f(b);
    for i in 1..n {
        let w = if i % 2 == 1 { 4.0 } else { 2.0 };
        sum += w * f(a + h * f64::from(i));
    }
    sum * h / 3.0
}

/// The distance in the development of a right cone of half angle `AL` (radius `1 + z tan AL`)
/// at `depth` along its normal between the points at angles `p0`, `p1` and heights `z0`, `z1`:
/// the slant distances from the apex `r / sin AL + depth cot AL` (the offset of a cone is a cone
/// with its apex moved along the axis) and the developed angle `(p1 - p0) sin AL`.
fn cone_chord(depth: f64, [p0, z0]: [f64; 2], [p1, z1]: [f64; 2]) -> f64 {
    let rho = |z: f64| (1.0 + z * AL.tan()) / AL.sin() + depth / AL.tan();
    let (ra, rb) = (rho(z0), rho(z1));
    (ra * ra + rb * rb - 2.0 * ra * rb * ((p1 - p0) * AL.sin()).cos()).sqrt()
}

/// A start direction box of `[0, 0]` holds no unit vector: refused, not walked as a collapsed
/// edge.
#[test]
fn a_start_direction_holding_no_unit_vector_is_refused() {
    let cone = right_cone();
    let flat = certify_flat(&cone, UNIT).expect("flat");
    let zero = Ivl::from(0.0);
    let pose = Pose {
        point: [zero, zero],
        direction: [zero, zero],
    };
    let pc = line([0.0, 0.0], [1.0, 1.0]);
    let refused = develop_edge(&flat, 0.0, &pc, [0.0, 1.0], &pose, TARGET);
    assert_eq!(refused, Err(EdgeRefusal::NoUnitDirection));
}

/// The diagonal of a right cone, at depths 0 and 0.1: every span end is the cone's closed-form
/// distance from the start (the pin compared the chart's point; the distance is the part of it
/// a rigid motion keeps).
#[test]
fn a_right_cone_developed_as_a_spline_is_its_closed_form() {
    let cone = right_cone();
    let flat = certify_flat(&cone, UNIT).expect("flat");
    let angle = |t: f64| {
        (2.0 * W * t * (1.0 - t) + t * t).atan2((1.0 - t) * (1.0 - t) + 2.0 * W * t * (1.0 - t))
    };
    for depth in [0.0, 0.1] {
        let pc = line([0.0, 0.0], [1.0, 1.0]);
        let e = develop_edge(&flat, depth, &pc, [0.0, 1.0], &start(), TARGET).expect("developed");
        assert!(e.bound <= TARGET);
        for span in &e.spans {
            let [s0, s1] = span.t;
            for t in [s0, 0.5 * (s0 + s1), s1] {
                let want = cone_chord(depth, [0.0, 0.0], [angle(t), 2.0 * t]);
                let got = length(span.point(t));
                assert!(
                    (got - want).abs() <= tol(&e, want),
                    "t {t}: {got} vs {want}"
                );
            }
        }
    }
}

#[test]
fn an_oblique_cone_develops_about_its_apex() {
    let cone = oblique_cone();
    let flat = certify_flat(&cone, UNIT).expect("flat");
    let pc = line([0.0, 0.0], [1.0, 0.0]);
    let e = develop_edge(&flat, 0.0, &pc, [0.0, 1.0], &start(), TARGET).expect("developed");
    let r = |p: f64| [2.0 * p.cos() - 1.5, 2.0 * p.sin(), -4.0];
    let rd = |p: f64| [-2.0 * p.sin(), 2.0 * p.cos(), 0.0];
    let len = |v: [f64; 3]| (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    let cross = |a: [f64; 3], b: [f64; 3]| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let dotp = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let l = |p: f64| len(r(p));
    let x = |p: f64| len(cross(r(p), rd(p)));
    // A cross-check by quadrature: the apex angle psi has no closed form here.
    let quarter = core::f64::consts::FRAC_PI_2;
    let (psi, psi_err) = simpson_checked(|p| x(p) / (l(p) * l(p)), 0.0, quarter);
    let (l0, l1) = (l(0.0), l(quarter));
    let chord = (l0 * l0 + l1 * l1 - 2.0 * l0 * l1 * psi.cos()).sqrt();
    let dir = |p: f64| (x(p) / l(p)).atan2(dotp(r(p), rd(p)) / l(p));
    let turn = psi + dir(quarter) - dir(0.0);
    // The chord moves with psi by at most l0 l1 / chord per radian.
    let chord_err = l0 * l1 / chord * psi_err;
    assert!(e.bound <= TARGET);
    assert!((length(end_point(&e)) - chord).abs() <= tol(&e, chord) + chord_err);
    assert!(heads_at(&e, turn, psi_err));
}

#[test]
fn a_cylinder_over_an_ellipse_unrolls_to_its_arc_length() {
    let cylinder = elliptic_cylinder();
    let flat = certify_flat(&cylinder, UNIT).expect("flat");
    // The complete elliptic integral E(m) by the arithmetic-geometric mean (Abramowitz and
    // Stegun 17.6).
    let ellip = |m: f64| {
        let (mut a, mut b, mut c) = (1.0, (1.0 - m).sqrt(), m.sqrt());
        let mut p = 0.5;
        let mut s = c * c / 2.0;
        for _ in 0..40 {
            if c == 0.0 {
                break;
            }
            let (na, nb, nc) = (f64::midpoint(a, b), (a * b).sqrt(), (a - b) / 2.0);
            a = na;
            b = nb;
            c = nc;
            p *= 2.0;
            s += p * c * c;
        }
        core::f64::consts::PI / (2.0 * a) * (1.0 - s)
    };
    let per = 3.0 * ellip(1.0 - 4.0 / 9.0);

    let pc = line([0.0, 0.0], [1.0, 0.0]);
    let section = develop_edge(&flat, 0.0, &pc, [0.0, 1.0], &start(), TARGET).expect("section");
    let end = end_point(&section);
    assert!((end.x - per).abs() <= tol(&section, per));
    assert!(end.y.abs() <= tol(&section, 0.0));
    assert!(heads_at(&section, 0.0, 0.0));

    let pc = line([0.0, 0.0], [1.0, 1.0]);
    let diagonal = develop_edge(&flat, 0.0, &pc, [0.0, 1.0], &start(), TARGET).expect("diagonal");
    let chord = per.hypot(5.0);
    assert!((length(end_point(&diagonal)) - chord).abs() <= tol(&diagonal, chord));
    let sqrt2 = core::f64::consts::SQRT_2;
    assert!(heads_at(
        &diagonal,
        5.0_f64.atan2(3.0 * sqrt2) - 5.0_f64.atan2(2.0 * sqrt2),
        0.0
    ));
}

#[test]
fn a_tangent_developable_develops_with_its_edge_of_regression() {
    let td = spline(&CUBIC, &LINEAR, &tangent_developable_net(0.5, 1.5));
    let flat = certify_flat(&td, UNIT).expect("flat");
    let pc = line([0.0, 0.5], [1.0, 0.5]);
    let e = develop_edge(&flat, 0.0, &pc, [0.0, 1.0], &start(), TARGET).expect("developed");
    let sqrt2 = core::f64::consts::SQRT_2;
    let th = |u: f64| sqrt2 * (sqrt2 * u).atan();
    let a = |u: f64| 1.0 + 2.0 * u * u + 4.0 * u;
    let turn_total = (th(1.0) + 2.0_f64.atan2(a(1.0))) - (th(0.0) + 2.0_f64.atan2(a(0.0)));
    let rate = |u: f64| {
        let (s, c) = th(u).sin_cos();
        (a(u) * c - 2.0 * s, a(u) * s + 2.0 * c)
    };
    // The turn is closed form; the end point is a cross-check by quadrature.
    let (sx, ex) = simpson_checked(|u| rate(u).0, 0.0, 1.0);
    let (sy, ey) = simpson_checked(|u| rate(u).1, 0.0, 1.0);
    let a0 = 2.0_f64.atan2(1.0);
    let (s, c) = (-a0).sin_cos();
    let turned = Vec2::new(sx * c - sy * s, sx * s + sy * c);
    let want = Point2::new(turned.x, -turned.y);
    let got = end_point(&e);
    let off = (got.x - want.x).hypot(got.y - want.y);
    assert!(e.bound <= TARGET);
    assert!(heads_at(&e, -turn_total, 0.0));
    assert!(
        off <= tol(&e, length(want)) + ex.hypot(ey),
        "{got:?} vs {want:?}"
    );
}

#[test]
fn a_curve_across_a_quarter_line_is_developed_through_it() {
    let cone = half_cone();
    let flat = certify_flat(&cone, [[0.0, 2.0], [0.0, 1.0]]).expect("flat");
    let pc = line([0.5, 0.25], [1.5, 0.75]);
    let e = develop_edge(&flat, 0.0, &pc, [0.0, 1.0], &start(), TARGET).expect("developed");
    let chord = cone_chord(0.0, [0.0, 0.5], [core::f64::consts::FRAC_PI_2, 1.5]);
    assert!(e.bound <= TARGET);
    assert!((length(end_point(&e)) - chord).abs() <= tol(&e, chord));
    for pair in e.spans.windows(2) {
        assert_eq!(pair[0].p[1], pair[1].p[0]);
        assert_eq!(pair[0].t[1], pair[1].t[0]);
    }
    // The crossing of u = 1, at t = 1/2, lies inside one span: the sliver. Where the enclosure
    // of u(t) = 0.5 + t at t is W wide and u' = 1, u holds 1 only for t within W of 1/2, and the
    // bisection stops one ulp past it at each end: the sliver is at most 2 W + eps wide.
    let width = |t: f64| {
        let (x, []) = pc.jet_on_piece::<Ivl, 0>(1, Ivl::from(t)).expect("a piece");
        x[0].hi - x[0].lo
    };
    let span = e
        .spans
        .iter()
        .find(|s| s.t[0] < 0.5 && 0.5 < s.t[1])
        .expect("a sliver about t = 1/2");
    let w = width(span.t[0]).max(width(span.t[1])).max(width(0.5));
    assert!(
        span.t[1] - span.t[0] <= 2.0 * w + f64::EPSILON,
        "{span:?}, enclosure {w}"
    );
}

#[test]
fn a_curve_through_a_knot_corner_is_developed_through_it() {
    // The line crosses u = 1 and v = 1/2 at once: its sliver reaches the four cells about the
    // corner, and the end is the cone's closed form, as across the quarter line alone.
    let cone = half_cone_cut_in_v();
    let flat = certify_flat(&cone, [[0.0, 2.0], [0.0, 1.0]]).expect("flat");
    let pc = line([0.5, 0.25], [1.5, 0.75]);
    let e = develop_edge(&flat, 0.0, &pc, [0.0, 1.0], &start(), TARGET).expect("developed");
    let chord = cone_chord(0.0, [0.0, 0.5], [core::f64::consts::FRAC_PI_2, 1.5]);
    assert!(e.bound <= TARGET);
    assert!((length(end_point(&e)) - chord).abs() <= tol(&e, chord));
}

#[test]
fn a_curve_past_the_surfaces_knots_is_refused() {
    let cone = half_cone();
    let flat = certify_flat(&cone, [[0.0, 2.0], [0.0, 1.0]]).expect("flat");
    let pc = line([2.5, 0.25], [3.0, 0.75]);
    let err = develop_edge(&flat, 0.0, &pc, [0.0, 1.0], &start(), TARGET);
    assert!(
        matches!(err, Err(EdgeRefusal::OffSurface { .. })),
        "{err:?}"
    );
}

#[test]
fn the_refusals_name_their_reason() {
    // The tangent developable's edge of regression (l = 0) is singular.
    let td = spline(&CUBIC, &LINEAR, &tangent_developable_net(0.0, 1.0));
    let developable = certify_flat(&td, UNIT).expect("flat");
    let pc = line([0.0, 0.0], [1.0, 0.0]);
    let err = develop_edge(&developable, 0.0, &pc, [0.0, 1.0], &start(), TARGET);
    assert!(matches!(err, Err(EdgeRefusal::Singular { .. })), "{err:?}");

    let cone = right_cone();
    let flat = certify_flat(&cone, UNIT).expect("flat");
    let diagonal = line([0.0, 0.0], [1.0, 1.0]);
    let err = develop_edge(&flat, -1.2, &diagonal, [0.0, 1.0], &start(), TARGET);
    assert!(matches!(err, Err(EdgeRefusal::PastFocal { .. })), "{err:?}");

    // NotCertified (the pin's 1e-9 at level 5) is a unit test of spline_edge: the public
    // entry goes to level 10.

    // The half cone certified over its first cell only: the second is off the flat.
    let half = half_cone();
    let first = certify_flat(&half, UNIT).expect("flat");
    let across = line([0.5, 0.25], [1.5, 0.75]);
    let err = develop_edge(&first, 0.0, &across, [0.0, 1.0], &start(), TARGET);
    assert!(
        matches!(err, Err(EdgeRefusal::OffSurface { .. })),
        "{err:?}"
    );

    let err = develop_edge(&flat, 0.0, &diagonal, [0.0, 1.0], &start(), f64::NAN);
    assert_eq!(err, Err(EdgeRefusal::NotFinite));
    // The pin's pcurve with too few knots (NotSpline) cannot be built: its knots are refused.
    assert!(KnotVector::new(1, vec![0.0, 0.0, 1.0]).is_err());
}

/// An edge read once develops from a pose as `develop_edge` does.
#[test]
fn an_edge_read_once_develops_as_develop_edge() {
    let cone = right_cone();
    let flat = certify_flat(&cone, UNIT).expect("flat");
    let pc = line([0.1, 0.2], [0.9, 0.8]);
    for depth in [0.0, 0.25] {
        let read = read_edge(&flat, depth, &pc, [0.0, 1.0]).expect("read");
        let once = read.develop(&start(), TARGET).expect("developed");
        let direct = develop_edge(&flat, depth, &pc, [0.0, 1.0], &start(), TARGET).expect("direct");
        assert_eq!(once, direct);
    }
}

/// An edge's end frames are its rate and the surface normal at each end (the cone's S(0, v) =
/// (1 + 2 v tan AL, 0, 2 v) at v = 1/2 has rate (tan AL, 0, 1)).
#[test]
fn an_edges_end_frames_are_its_rate_and_the_normal() {
    let cone = right_cone();
    let flat = certify_flat(&cone, UNIT).expect("flat");
    let pc = line([0.0, 0.25], [0.0, 0.75]);
    let read = read_edge(&flat, 0.0, &pc, [0.0, 1.0]).expect("read");
    let [first, last] = read.frames().expect("frames");
    let encloses = |x: Ivl, exact: f64| x.lo - gamma(64) <= exact && exact <= x.hi + gamma(64);
    for frame in [first, last] {
        let [tx, ty, tz] = frame.tangent;
        let [nx, ny, nz] = frame.normal;
        assert!(encloses(tx, AL.tan()) && encloses(ty, 0.0) && encloses(tz, 1.0));
        assert!(encloses(nx, AL.cos()) && encloses(ny, 0.0) && encloses(nz, -AL.sin()));
    }
}

/// A non-finite target is refused after the edge is read.
#[test]
fn a_bad_target_is_refused_after_a_good_read() {
    let cone = right_cone();
    let flat = certify_flat(&cone, UNIT).expect("flat");
    let pc = line([0.1, 0.2], [0.9, 0.8]);
    let read = read_edge(&flat, 0.0, &pc, [0.0, 1.0]).expect("read");
    assert_eq!(
        read.develop(&start(), f64::NAN),
        Err(EdgeRefusal::NotFinite)
    );
}
