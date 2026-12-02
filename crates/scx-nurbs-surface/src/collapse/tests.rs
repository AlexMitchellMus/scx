// Written for solidcorex. Apache-2.0.
//! The pin's own inputs (`eval/collapse/tests.rs`, `eval/pole/tests.rs`) through
//! [`NurbsSurface::collapse`] and [`NurbsSurface::pole_normal`], checked against closed forms.

use scx_nurbs::{Approach, KnotVector};

use super::*;
use crate::Net;

const MID: f64 = core::f64::consts::FRAC_1_SQRT_2;
const L: f64 = 10.0;

/// The surface of degree `degree` on `knots` whose net is `rows[i][j]` (i along u),
/// Euclidean points with weights; polynomial when every weight is 1.
fn net(degree: [usize; 2], knots: [Vec<f64>; 2], rows: &[Vec<([f64; 3], f64)>]) -> NurbsSurface<3> {
    let [ku, kv] = knots;
    let (nu, nv) = (rows.len(), rows.first().map_or(0, Vec::len));
    let points: Vec<[f64; 3]> = rows.iter().flatten().map(|(p, _)| *p).collect();
    let weights: Vec<f64> = rows.iter().flatten().map(|(_, w)| *w).collect();
    let rational = weights.iter().any(|w| *w != 1.0);
    NurbsSurface::new(
        KnotVector::new(degree[0], ku).unwrap(),
        KnotVector::new(degree[1], kv).unwrap(),
        Net::new(nu, nv, points).unwrap(),
        rational.then(|| Net::new(nu, nv, weights).unwrap()),
    )
    .unwrap()
}

/// Clamped knots of degree `p` over `n` points, inner knots evenly spaced, on [0, 1].
fn clamped(p: usize, n: usize) -> Vec<f64> {
    let inner = n - p - 1;
    let mut k = vec![0.0; p + 1];
    k.extend((1..=inner).map(|i| f(i) / f(inner + 1)));
    k.extend(vec![1.0; p + 1]);
    k
}

fn spline(degree: [usize; 2], rows: &[Vec<([f64; 3], f64)>]) -> NurbsSurface<3> {
    let (nu, nv) = (rows.len(), rows[0].len());
    net(
        degree,
        [clamped(degree[0], nu), clamped(degree[1], nv)],
        rows,
    )
}

/// The quarter turn about z of the profile `profile` ((radius, height) control points with
/// weights, degree one less than their count), scaled and moved: u the profile, v the
/// quarter arc's rational parameter, both on [0, c].
fn turned_on(profile: &[([f64; 2], f64)], scale: f64, offset: [f64; 3], c: f64) -> NurbsSurface<3> {
    let arc = [([1.0, 0.0], 1.0), ([1.0, 1.0], MID), ([0.0, 1.0], 1.0)];
    let rows: Vec<Vec<([f64; 3], f64)>> = profile
        .iter()
        .map(|([r, z], wp)| {
            arc.iter()
                .map(|([ax, ay], wa)| {
                    let p = [
                        offset[0] + scale * r * ax,
                        offset[1] + scale * r * ay,
                        offset[2] + scale * z,
                    ];
                    (p, wp * wa)
                })
                .collect()
        })
        .collect();
    let p = profile.len() - 1;
    let mut ku = vec![0.0; p + 1];
    ku.extend(vec![c; p + 1]);
    net([p, 2], [ku, vec![0.0, 0.0, 0.0, c, c, c]], &rows)
}

fn turned(profile: &[([f64; 2], f64)], scale: f64, offset: [f64; 3]) -> NurbsSurface<3> {
    turned_on(profile, scale, offset, 1.0)
}

/// The cone of the profile (s², s²): its first two control points at the apex, so
/// `S_u = S_v = 0` there.
fn cone(scale: f64, offset: [f64; 3]) -> NurbsSurface<3> {
    turned(
        &[([0.0, 0.0], 1.0), ([0.0, 0.0], 1.0), ([1.0, 1.0], 1.0)],
        scale,
        offset,
    )
}

fn len(p: [f64; 3]) -> f64 {
    p.iter().map(|x| x * x).sum::<f64>().sqrt()
}

/// pin `an_apex_of_zero_speed_is_collapsed_along_its_row_anywhere_and_at_any_scale`.
#[test]
fn an_apex_is_collapsed_along_its_row_anywhere_and_at_any_scale() {
    let cases = [
        (10.0, [0.0, 0.0, 0.0]),
        (10.0, [10.0, 0.0, 0.0]),
        (10.0, [1000.0, 1000.0, 1000.0]),
        (1e-2, [0.01, 0.0, 0.0]),
        (1e4, [1e4, -2e4, 3e4]),
    ];
    for (scale, offset) in cases {
        let s = cone(scale, offset);
        let reach = 1e-7 * scale;
        for v in [0.0, 0.3, 0.77, 1.0] {
            let jet = s.jet::<1>([0.0, v], [Approach::Above; 2]).unwrap();
            let size = scale + offset.iter().map(|x| x.abs()).fold(0.0, f64::max);
            assert!(len(jet.get(1, 0).unwrap()) <= 1e-12 * size);
            assert!(len(jet.get(0, 1).unwrap()) <= 1e-12 * size);
            for r in [0.0, reach] {
                assert_eq!(
                    s.collapse([0.0, v], r).unwrap(),
                    Collapse::V,
                    "{scale} {v} {r}"
                );
            }
            assert_eq!(s.collapse([0.5, v], 0.0).unwrap(), Collapse::Neither);
            assert_eq!(s.collapse([0.5, v], reach).unwrap(), Collapse::Neither);
            // Beside the apex its circle (radius scale · u²) is within the reach, the
            // meridian is not.
            assert_eq!(s.collapse([1e-9, v], reach).unwrap(), Collapse::V);
            assert!(s.collapsed(ParamAxis::V, [0.0, v], 0.0, None).unwrap());
            assert!(!s.collapsed(ParamAxis::U, [0.0, v], 0.0, None).unwrap());
            assert!(!s.collapsed(ParamAxis::U, [0.0, v], reach, None).unwrap());
        }
    }
    let s = turned(
        &[([0.0, 0.0], 1.0), ([0.0, 0.0], 0.5), ([1.0, 1.0], 1.0)],
        10.0,
        [10.0, 0.0, 0.0],
    );
    for v in [0.0, 0.3, 1.0] {
        assert_eq!(s.collapse([0.0, v], 1e-6).unwrap(), Collapse::V);
    }
}

/// pin `degree_five_apexes_and_rows_are_decided_on_the_net`: a degree-5 apex is a pole; a
/// row whose first five points coincide and sixth does not is not, though its derivatives
/// to the fourth vanish at v = 0.
#[test]
fn degree_five_apexes_and_rows_are_decided_on_the_net() {
    let mut profile = vec![([0.0, 0.0], 1.0); 5];
    profile.push(([1.0, 1.0], 1.0));
    let s = turned(&profile, 10.0, [10.0, 20.0, 30.0]);
    assert_eq!(s.collapse([0.0, 0.3], 0.0).unwrap(), Collapse::V);
    assert_eq!(s.collapse([0.5, 0.3], 0.0).unwrap(), Collapse::Neither);

    let o = [0.0, 0.0, 0.0];
    let generic = |i: usize, j: usize| [f(i), f(j), f(i * j) + 1.0];
    let rows: Vec<Vec<([f64; 3], f64)>> = (0..3)
        .map(|i| {
            (0..6)
                .map(|j| {
                    let p = match (i, j) {
                        (0, 5) => [0.0, 0.0, 1.0],
                        (0, _) | (1, 0) => o,
                        _ => generic(i, j),
                    };
                    (p, 1.0)
                })
                .collect()
        })
        .collect();
    let s = spline([2, 5], &rows);
    let jet = s.jet::<4>([0.0, 0.0], [Approach::Above; 2]).unwrap();
    assert!((1..=4).all(|k| len(jet.get(0, k).unwrap()) == 0.0));
    for v in [0.0, 0.5] {
        assert_eq!(s.collapse([0.0, v], 0.0).unwrap(), Collapse::Neither, "{v}");
    }
}

/// pin `a_singular_point_is_no_pole_and_a_doubly_degenerate_corner_is_both`.
#[test]
fn a_singular_point_is_no_pole_and_a_doubly_degenerate_corner_is_both() {
    let o = [5.0, 6.0, 7.0];
    let generic = |i: usize, j: usize| [5.0 + f(i), 6.0 + f(j), 7.0 + f(i * i + j)];
    let make = |at_o: &dyn Fn(usize, usize) -> bool| {
        let rows: Vec<Vec<([f64; 3], f64)>> = (0..3)
            .map(|i| {
                (0..3)
                    .map(|j| (if at_o(i, j) { o } else { generic(i, j) }, 1.0))
                    .collect()
            })
            .collect();
        spline([2, 2], &rows)
    };
    let singular = make(&|i, j| matches!((i, j), (0, 0 | 1) | (1, 0)));
    let jet = singular.jet::<1>([0.0, 0.0], [Approach::Above; 2]).unwrap();
    assert!(len(jet.get(1, 0).unwrap()) == 0.0 && len(jet.get(0, 1).unwrap()) == 0.0);
    assert_eq!(
        singular.collapse([0.0, 0.0], 0.0).unwrap(),
        Collapse::Neither
    );

    let corner = make(&|i, j| i == 0 || j == 0);
    assert_eq!(corner.collapse([0.0, 0.0], 0.0).unwrap(), Collapse::Both);
    assert_eq!(corner.collapse([0.0, 0.5], 0.0).unwrap(), Collapse::V);
    assert_eq!(corner.collapse([0.5, 0.0], 0.0).unwrap(), Collapse::U);
    assert_eq!(corner.collapse([0.5, 0.5], 0.0).unwrap(), Collapse::Neither);
}

/// pin `a_sphere_of_revolution_is_collapsed_at_its_poles_only`, the sphere as a NURBS
/// surface (a half circle of two rational quarter arcs, turned a quarter), off the origin at
/// three scales.
#[test]
fn a_sphere_is_collapsed_at_its_poles_only() {
    for (r, o) in [
        (2.0, [0.0, 0.0, 0.0]),
        (2e-3, [1.0, -1.0, 2.0]),
        (2e3, [3e3, 0.0, -4e3]),
    ] {
        let pts = [[0.0, -r], [r, -r], [r, 0.0], [r, r], [0.0, r]];
        let ws = [1.0, MID, 1.0, MID, 1.0];
        let arc = [([1.0, 0.0], 1.0), ([1.0, 1.0], MID), ([0.0, 1.0], 1.0)];
        let rows: Vec<Vec<([f64; 3], f64)>> = pts
            .iter()
            .zip(ws)
            .map(|([x, z], w)| {
                arc.iter()
                    .map(|([ax, ay], wa)| ([o[0] + x * ax, o[1] + x * ay, o[2] + z], w * wa))
                    .collect()
            })
            .collect();
        let s = net(
            [2, 2],
            [
                vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0],
                vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            ],
            &rows,
        );
        for a in [0.0, 0.25, 1.0] {
            assert_eq!(s.collapse([0.0, a], 0.0).unwrap(), Collapse::V, "{r}");
            assert_eq!(s.collapse([1.0, a], 0.0).unwrap(), Collapse::V, "{r}");
            assert_eq!(
                s.collapse([0.25, a], 0.0).unwrap(),
                Collapse::Neither,
                "{r}"
            );
            assert_eq!(
                s.collapse([0.25, a], 1e-3 * r).unwrap(),
                Collapse::Neither,
                "{r}"
            );
        }
    }
}

/// pin `what_cannot_be_decided_is_refused`, with the typed causes.
#[test]
fn what_cannot_be_decided_is_refused() {
    let s = cone(10.0, [1.0, 2.0, 3.0]);
    let cause = |r: Result<Collapse>| match r {
        Err(NurbsSurfaceError::Collapse(c)) => Some(c.name()),
        _ => None,
    };
    assert_eq!(
        cause(s.collapse([f64::NAN, 0.3], 0.0)),
        Some("collapse_parameter_not_finite")
    );
    assert_eq!(
        cause(s.collapse([0.0, f64::INFINITY], 0.0)),
        Some("collapse_parameter_not_finite")
    );
    assert_eq!(
        cause(s.collapse([0.0, 0.3], f64::NAN)),
        Some("collapse_reach_invalid")
    );
    assert_eq!(
        cause(s.collapse([0.0, 0.3], -1.0)),
        Some("collapse_reach_invalid")
    );
    assert_eq!(
        cause(s.collapse([3.0, 0.3], 0.0)),
        Some("collapse_parameter_outside")
    );
    // A net with a point that is not finite cannot be built at all.
    let mut rows = vec![vec![([0.0, 0.0, 0.0], 1.0); 3]; 3];
    rows[2][2] = ([f64::NAN, 0.0, 0.0], 1.0);
    let (points, nu) = (rows.iter().flatten().map(|(p, _)| *p).collect(), rows.len());
    let k = || KnotVector::new(2, clamped(2, 3)).unwrap();
    assert!(NurbsSurface::new(k(), k(), Net::new(nu, 3, points).unwrap(), None).is_err());
    assert!(
        s.collapsed(ParamAxis::V, [0.0, 0.3], 0.0, Some([2.0, 3.0]))
            .is_err(),
        "a range that misses the domain"
    );
}

/// pin `reach_bounds_are_tight`, its net half: a row whose points lie at x = −e, e, −e
/// (e = 1e-7) moves by at most 2e-7: collapsed within 2.1e-7, not 1.9e-7, and not a point.
#[test]
fn reach_bounds_are_tight() {
    let e = 1e-7;
    let rows: Vec<Vec<([f64; 3], f64)>> = (0..3)
        .map(|i| {
            (0..3)
                .map(|j| {
                    let p = if i == 0 {
                        [if j == 1 { e } else { -e }, 0.0, 0.0]
                    } else {
                        [f(i), f(j), f(i * j)]
                    };
                    (p, 1.0)
                })
                .collect()
        })
        .collect();
    let s = spline([2, 2], &rows);
    assert!(s.collapsed(ParamAxis::V, [0.0, 0.4], 2.1e-7, None).unwrap());
    assert!(!s.collapsed(ParamAxis::V, [0.0, 0.4], 1.9e-7, None).unwrap());
    assert!(!s.collapsed(ParamAxis::V, [0.0, 0.4], 0.0, None).unwrap());
}

/// pin `a_row_collapsed_over_part_of_its_range_is_a_pole_there`.
#[test]
fn a_row_collapsed_over_part_of_its_range_is_a_pole_there() {
    let c = [1.0, 2.0, 3.0];
    let rows: Vec<Vec<([f64; 3], f64)>> = (0..3)
        .map(|i| {
            (0..4)
                .map(|j| {
                    let p = match (i, j) {
                        (0, 3) => [1.0, 2.0, 4.0],
                        (0, _) => c,
                        _ => [1.0 + f(i), 2.0 + f(j), 3.0 + f(i * j)],
                    };
                    (p, 1.0)
                })
                .collect()
        })
        .collect();
    let s = spline([2, 2], &rows); // v knots 0 0 0 ½ 1 1 1
    let at = [0.0, 0.2];
    assert!(
        s.collapsed(ParamAxis::V, at, 0.0, Some([0.0, 0.5]))
            .unwrap()
    );
    assert!(
        s.collapsed(ParamAxis::V, at, 0.0, Some([0.4, 0.1]))
            .unwrap()
    );
    assert!(
        !s.collapsed(ParamAxis::V, at, 0.0, Some([0.25, 0.75]))
            .unwrap()
    );
    assert!(!s.collapsed(ParamAxis::V, at, 0.0, None).unwrap());
}

/// `(cos θ, sin θ)` of the rational quarter arc's point at v (on [0, 1]).
fn radial(v: f64) -> (f64, f64) {
    let (b0, b1, b2) = ((1.0 - v) * (1.0 - v), 2.0 * v * (1.0 - v) * MID, v * v);
    let (c, s) = (b0 + b1, b1 + b2);
    let h = (c * c + s * s).sqrt();
    (c / h, s / h)
}

/// A small count as a double.
fn f(n: usize) -> f64 {
    f64::from(u32::try_from(n).unwrap())
}

fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    len([a[0] - b[0], a[1] - b[1], a[2] - b[2]])
}

fn unit(p: [f64; 2]) -> ([f64; 2], f64) {
    (p, 1.0)
}

/// pin `the_three_faces_have_their_closed_form_limits` (eval/pole/tests.rs): face 1, the
/// profile r = z²/L tangent to the axis (order 2), limit `−e_r(θ)`; face 2, the patch
/// L (u³, u³ v, u) with its row u = 0 collapsed (order 3), (−1, 0, 0); face 3, the 45° cone
/// (order 3), (−cos θ, −sin θ, 1) / √2, also with its apex at (1000, −500, 200).
#[test]
fn the_three_faces_have_their_closed_form_limits() {
    let face1 = turned(
        &[unit([0.0, 0.0]), unit([0.0, 0.5 * L]), unit([L, L])],
        1.0,
        [0.0; 3],
    );
    let cone = |o| turned(&[unit([0.0, 0.0]), unit([0.0, 0.0]), unit([L, L])], 1.0, o);
    let cube = [0.0, 0.0, 0.0, 1.0];
    let line = [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0];
    let rows: Vec<Vec<([f64; 3], f64)>> = (0..4)
        .map(|i| {
            (0..2)
                .map(|j| ([L * cube[i], L * cube[i] * f(j), L * line[i]], 1.0))
                .collect()
        })
        .collect();
    let face2 = net(
        [3, 1],
        [
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
        ],
        &rows,
    );
    for v in [0.0, 0.3, 0.77, 1.0] {
        let (cos, sin) = radial(v);
        let cases = [
            (&face1, [-cos, -sin, 0.0], 2),
            (&face2, [-1.0, 0.0, 0.0], 3),
            (&cone([0.0; 3]), [-cos * MID, -sin * MID, MID], 3),
            (
                &cone([1000.0, -500.0, 200.0]),
                [-cos * MID, -sin * MID, MID],
                3,
            ),
        ];
        for (k, (s, want, order)) in cases.iter().enumerate() {
            for dir in [[1.0, 0.0], [1.0, 0.3], [0.5, -0.2]] {
                let n = s.pole_normal([0.0, v], dir, 0.0).unwrap();
                assert!(
                    dist(n.normal, *want) <= 1e-13,
                    "case {k} v {v} {dir:?}: {n:?} vs {want:?}"
                );
                assert_eq!(n.order, *order, "case {k} v {v} {dir:?}");
            }
        }
    }
}

/// pin `off_a_pole_it_is_the_normal`.
#[test]
fn off_a_pole_it_is_the_normal() {
    let s = turned(
        &[unit([0.0, 0.0]), unit([0.0, 0.0]), unit([L, L])],
        1.0,
        [3.0, 2.0, 1.0],
    );
    let jet = s.jet::<1>([0.5, 0.3], [Approach::Above; 2]).unwrap();
    let (a, b) = (jet.get(1, 0).unwrap(), jet.get(0, 1).unwrap());
    let c = [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ];
    let want = c.map(|x| x / len(c));
    let n = s.pole_normal([0.5, 0.3], [0.2, 1.0], 0.0).unwrap();
    assert_eq!(n.order, 0);
    assert!(dist(n.normal, want) <= 1e-13);
}

/// pin `a_pole_of_order_above_three_is_refused`.
#[test]
fn a_pole_of_order_above_three_is_refused() {
    let s = turned(
        &[
            unit([0.0, 0.0]),
            unit([0.0, 0.0]),
            unit([0.0, 0.0]),
            unit([L, L]),
        ],
        1.0,
        [7.0, 0.0, -3.0],
    );
    for v in [0.0, 0.4] {
        assert!(matches!(
            s.pole_normal([0.0, v], [1.0, 0.0], 0.0),
            Err(NurbsSurfaceError::Collapse(
                CollapseCause::HighOrderPole { .. }
            ))
        ));
    }
    let face = cone(L, [0.0; 3]);
    for dir in [[0.0, 0.0], [f64::NAN, 1.0]] {
        assert!(matches!(
            face.pole_normal([0.0, 0.4], dir, 0.0),
            Err(NurbsSurfaceError::Collapse(CollapseCause::Direction { .. }))
        ));
    }
}

/// A profile and its pole's order.
type Profile<'a> = &'a [([f64; 2], f64)];

/// pin `the_limit_and_its_order_survive_a_scaled_parametrisation`: knots scaled by 1e-3 and
/// 1e3 give the same limit and order.
#[test]
fn the_limit_and_its_order_survive_a_scaled_parametrisation() {
    let profiles: [(Profile, usize); 2] = [
        (&[unit([0.0, 0.0]), unit([0.0, 0.5 * L]), unit([L, L])], 2),
        (&[unit([0.0, 0.0]), unit([0.0, 0.0]), unit([L, L])], 3),
    ];
    for (profile, order) in profiles {
        let one = turned_on(profile, 1.0, [10.0, -20.0, 30.0], 1.0);
        for v in [0.0, 0.3, 1.0] {
            for dir in [[1.0, 0.0], [1.0, 0.3]] {
                let n = one.pole_normal([0.0, v], dir, 0.0).unwrap();
                assert_eq!(n.order, order);
                for c in [1e-3, 1e3] {
                    let s = turned_on(profile, 1.0, [10.0, -20.0, 30.0], c);
                    let m = s.pole_normal([0.0, v * c], dir, 0.0).unwrap();
                    assert_eq!(m.order, order, "c {c} v {v} {dir:?}");
                    assert!(dist(n.normal, m.normal) <= 1e-12, "c {c} v {v} {dir:?}");
                }
            }
        }
    }
}

/// pin `a_pole_within_a_reach_gets_its_directional_limit`: apex rows spread by ±1e-9 mm are
/// a pole within a reach of 1e-6, and get the cone's limit of order 3.
#[test]
fn a_pole_within_a_reach_gets_its_directional_limit() {
    let arc = [([1.0, 0.0], 1.0), ([1.0, 1.0], MID), ([0.0, 1.0], 1.0)];
    let o = [1.0, 2.0, 3.0];
    let rows: Vec<Vec<([f64; 3], f64)>> = [[0.0, 0.0], [0.0, 0.0], [L, L]]
        .iter()
        .enumerate()
        .map(|(i, [r, z])| {
            arc.iter()
                .enumerate()
                .map(|(j, ([ax, ay], w))| {
                    let spread = if i < 2 {
                        if j % 2 == 0 { 1e-9 } else { -1e-9 }
                    } else {
                        0.0
                    };
                    ([o[0] + r * ax + spread, o[1] + r * ay, o[2] + z], *w)
                })
                .collect()
        })
        .collect();
    let s = net(
        [2, 2],
        [
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        ],
        &rows,
    );
    for v in [0.0, 0.3, 1.0] {
        let (cos, sin) = radial(v);
        let want = [-cos * MID, -sin * MID, MID];
        let got = s.pole_normal([0.0, v], [1.0, 0.0], 1e-6).unwrap();
        assert_eq!(got.order, 3);
        assert!(dist(got.normal, want) <= 1e-8, "v {v}: {got:?} vs {want:?}");
        assert!(!s.collapsed(ParamAxis::V, [0.0, v], 0.0, None).unwrap());
    }
}
