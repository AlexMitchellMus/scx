// Written for solidcorex. Apache-2.0.
//! Truth tests of control-point editing: ties read off surfaces whose seams and poles are
//! known by construction (the exact rational cylinder, sphere and torus), seams checked shut
//! by evaluating both sides at many parameters after a move, falloff shares against their
//! closed forms, and every point a move should not touch left bit for bit.

use super::*;
use core::f64::consts::FRAC_1_SQRT_2;
use scx_nurbs::{Approach, KnotVector};

const A: [Approach; 2] = [Approach::Above; 2];
const B: [Approach; 2] = [Approach::Below; 2];

/// A clamped knot vector of degree `p` on [0, 1] with the inner knots `inner`.
fn kv(p: usize, inner: &[f64]) -> KnotVector {
    let mut k = vec![0.0; p + 1];
    k.extend_from_slice(inner);
    k.extend(std::iter::repeat_n(1.0, p + 1));
    KnotVector::new(p, k).unwrap()
}

fn surface(
    u: KnotVector,
    v: KnotVector,
    f: impl Fn(usize, usize) -> [f64; 3],
    w: Option<&dyn Fn(usize, usize) -> f64>,
) -> NurbsSurface<3> {
    let (r, c) = (u.point_count(), v.point_count());
    let at = |i: usize| (0..c).map(move |j| (i, j));
    let pts = (0..r).flat_map(at).map(|(i, j)| f(i, j)).collect();
    let weights = w.map(|w| Net::new(r, c, (0..r).flat_map(at).map(|(i, j)| w(i, j)).collect()));
    NurbsSurface::new(
        u,
        v,
        Net::new(r, c, pts).unwrap(),
        weights.map(|w| w.unwrap()),
    )
    .unwrap()
}

/// The exact full circle of radius 1 in the xy plane (The NURBS Book, §7.5: nine points, a
/// quarter per span), as (x, y, weight) for point `k`.
fn circle(k: usize) -> (f64, f64, f64) {
    const XY: [(f64, f64); 9] = [
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
        (-1.0, 1.0),
        (-1.0, 0.0),
        (-1.0, -1.0),
        (0.0, -1.0),
        (1.0, -1.0),
        (1.0, 0.0),
    ];
    let (x, y) = XY[k];
    (x, y, if k % 2 == 1 { FRAC_1_SQRT_2 } else { 1.0 })
}

fn circle_knots() -> KnotVector {
    kv(2, &[0.25, 0.25, 0.5, 0.5, 0.75, 0.75])
}

/// The exact half circle from (0, 0, -1) to (0, 0, 1) through (1, 0, 0), as (r, z, weight).
fn half(k: usize) -> (f64, f64, f64) {
    const RZ: [(f64, f64); 5] = [(0.0, -1.0), (1.0, -1.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
    let (r, z) = RZ[k];
    (r, z, if k % 2 == 1 { FRAC_1_SQRT_2 } else { 1.0 })
}

/// The unit cylinder of height 2: u up it (linear), v round it (the circle).
fn cylinder() -> NurbsSurface<3> {
    surface(
        kv(1, &[]),
        circle_knots(),
        |i, j| {
            let (x, y, _) = circle(j);
            [x, y, 2.0 * i as f64]
        },
        Some(&|_, j| circle(j).2),
    )
}

/// The unit sphere: u pole to pole (the half circle), v round it.
fn sphere() -> NurbsSurface<3> {
    surface(
        kv(2, &[0.5, 0.5]),
        circle_knots(),
        |i, j| {
            let ((r, z, _), (x, y, _)) = (half(i), circle(j));
            [r * x, r * y, z]
        },
        Some(&|i, j| half(i).2 * circle(j).2),
    )
}

/// The torus of radii 3 and 1: u round the tube, v round the axis.
fn torus() -> NurbsSurface<3> {
    surface(
        circle_knots(),
        circle_knots(),
        |i, j| {
            let ((a, b, _), (x, y, _)) = (circle(i), circle(j));
            [(3.0 + a) * x, (3.0 + a) * y, b]
        },
        Some(&|i, j| circle(i).2 * circle(j).2),
    )
}

/// A wavy bicubic patch, nothing tied.
fn wavy() -> NurbsSurface<3> {
    surface(
        kv(3, &[0.4]),
        kv(3, &[0.3, 0.6]),
        |i, j| {
            let (x, y) = (i as f64 / 4.0, j as f64 / 5.0);
            [x, y, 0.1 * (i * j) as f64 + 0.05 * (j * j) as f64]
        },
        None,
    )
}

fn params(n: usize) -> impl Iterator<Item = f64> {
    (0..=n).map(move |k| k as f64 / n as f64)
}

fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    distance(a, b)
}

/// The largest gap between `s`'s `v = 0` and `v = 1` sides.
fn v_seam_gap(s: &NurbsSurface<3>) -> f64 {
    params(40)
        .map(|u| dist(s.point([u, 0.0], A).unwrap(), s.point([u, 1.0], B).unwrap()))
        .fold(0.0, f64::max)
}

/// The largest spread of `s`'s `u = u0` side from its first point (0 for a pole).
fn pole_spread(s: &NurbsSurface<3>, u0: f64) -> f64 {
    let side = if u0 == 0.0 { A } else { B };
    let head = s.point([u0, 0.0], side).unwrap();
    params(40)
        .map(|v| dist(head, s.point([u0, v], side).unwrap()))
        .fold(0.0, f64::max)
}

#[test]
fn falloff_is_its_closed_form() {
    assert_eq!(falloff_weight(None, 0), 1.0);
    assert_eq!(falloff_weight(None, 1), 0.0);
    for radius in [0_u32, 1, 3, 7] {
        for shape in [FalloffShape::Linear, FalloffShape::Smooth] {
            let f = Some(Falloff { radius, shape });
            for d in 0..12_usize {
                let s = d as f64 / (f64::from(radius) + 1.0);
                let want = if d > radius as usize {
                    0.0
                } else if shape == FalloffShape::Linear {
                    1.0 - s
                } else {
                    1.0 - (3.0 * s * s - 2.0 * s * s * s)
                };
                assert!(
                    (falloff_weight(f, d) - want).abs() <= 1e-15,
                    "{radius} {shape:?} {d}"
                );
            }
            assert_eq!(falloff_weight(f, 0), 1.0);
            assert_eq!(falloff_weight(f, usize::MAX), 0.0);
        }
    }
}

#[test]
fn net_weights_measure_index_distance() {
    let lin = Some(Falloff {
        radius: 2,
        shape: FalloffShape::Linear,
    });
    let w = net_weights(5, 4, &Picks::Rows(vec![1]), lin).unwrap();
    for i in 0..5 {
        for j in 0..4 {
            assert_eq!(*w.get(i, j).unwrap(), falloff_weight(lin, i.abs_diff(1)));
        }
    }
    let w = net_weights(5, 4, &Picks::Columns(vec![0, 3]), None).unwrap();
    for i in 0..5 {
        assert_eq!(w.row(i).unwrap(), &[1.0, 0.0, 0.0, 1.0]);
    }
    let w = net_weights(6, 6, &Picks::Points(vec![(2, 2)]), lin).unwrap();
    assert_eq!(*w.get(4, 3).unwrap(), falloff_weight(lin, 2));
    assert_eq!(*w.get(3, 1).unwrap(), falloff_weight(lin, 1));
    assert_eq!(*w.get(5, 2).unwrap(), 0.0);
    for bad in [
        Picks::Rows(vec![]),
        Picks::Columns(vec![4]),
        Picks::Points(vec![(0, 9)]),
    ] {
        assert_eq!(net_weights(5, 4, &bad, None), Err(NetEditError::Picks));
    }
    assert!(matches!(
        net_weights(0, 4, &Picks::Rows(vec![0]), None),
        Err(NetEditError::NetSize { .. })
    ));
    assert!(matches!(
        net_weights(1 << 11, 1 << 10, &Picks::Rows(vec![0]), None),
        Err(NetEditError::NetSize { .. })
    ));
}

#[test]
fn ties_of_closed_and_pole_surfaces() {
    let tol = 1e-9;
    assert_eq!(wavy().net_ties(tol).unwrap(), Vec::<Vec<Index>>::new());
    assert_eq!(
        cylinder().net_ties(tol).unwrap(),
        vec![vec![(0, 0), (0, 8)], vec![(1, 0), (1, 8)]]
    );
    let row = |i: usize| (0..9).map(|j| (i, j)).collect::<Vec<_>>();
    assert_eq!(
        sphere().net_ties(tol).unwrap(),
        vec![
            row(0),
            vec![(1, 0), (1, 8)],
            vec![(2, 0), (2, 8)],
            vec![(3, 0), (3, 8)],
            row(4)
        ]
    );
    let t = torus().net_ties(tol).unwrap();
    assert_eq!(t[0], vec![(0, 0), (0, 8), (8, 0), (8, 8)]);
    assert_eq!(t.len(), 1 + 7 + 7);
    assert!(t.contains(&vec![(0, 3), (8, 3)]) && t.contains(&vec![(3, 0), (3, 8)]));
    assert!(matches!(
        cylinder().net_ties(-1.0),
        Err(NetEditError::Tolerance { .. })
    ));
    assert!(matches!(
        cylinder().net_ties(f64::NAN),
        Err(NetEditError::Tolerance { .. })
    ));
}

#[test]
fn moving_a_tied_point_keeps_the_seam_shut() {
    let c = cylinder();
    assert!(v_seam_gap(&c) <= 1e-12);
    let moved = c
        .with_points_moved(&[((1, 8), [1.5, 0.2, 2.5])], 1e-9)
        .unwrap();
    assert!(v_seam_gap(&moved) <= 1e-12);
    assert_eq!(*moved.points().get(1, 0).unwrap(), [1.5, 0.2, 2.5]);
    assert_eq!(moved.weights(), c.weights());
    for (i, j) in (0..2).flat_map(|i| (1..8).map(move |j| (i, j))) {
        assert_eq!(moved.points().get(i, j), c.points().get(i, j));
    }
    // The same move with no ties (tolerance below the seam's) opens it.
    let ties = c.net_ties(1e-9).unwrap();
    let mut net = c.points().clone();
    net.row_mut(1).unwrap()[8] = [1.5, 0.2, 2.5];
    assert!(v_seam_gap(&c.with_points(net).unwrap()) > 0.1);
    assert_eq!(tied(&ties, (1, 3)), vec![(1, 3)]);
}

#[test]
fn a_soft_move_keeps_poles_and_seams() {
    let s = sphere();
    let lin = Some(Falloff {
        radius: 2,
        shape: FalloffShape::Smooth,
    });
    let delta = [0.0, 0.0, 0.3];
    let moved = s
        .displaced(&Picks::Points(vec![(4, 3)]), delta, lin, 1e-9)
        .unwrap();
    // The north pole moved whole, by the pick's full share, and stayed a point.
    assert!(pole_spread(&moved, 1.0) <= 1e-12);
    assert!((moved.point([1.0, 0.4], B).unwrap()[2] - 1.3).abs() <= 1e-12);
    assert!(pole_spread(&moved, 0.0) <= 1e-12);
    assert!(v_seam_gap(&moved) <= 1e-12);
    // Each point moved by its share of the move, the seam's twins by the larger of theirs.
    let w = net_weights(5, 9, &Picks::Points(vec![(4, 3)]), lin).unwrap();
    for i in 0..5 {
        for j in 0..9 {
            let want = if i == 4 {
                1.0
            } else if j == 0 || j == 8 {
                w.get(i, 0).unwrap().max(*w.get(i, 8).unwrap())
            } else {
                *w.get(i, j).unwrap()
            };
            let (a, b) = (
                s.points().get(i, j).unwrap(),
                moved.points().get(i, j).unwrap(),
            );
            assert_eq!(a[0], b[0]);
            assert_eq!(b[2], a[2] + want * 0.3, "{i} {j}");
        }
    }
    assert_eq!(moved.weights(), s.weights());
    // The south pole, out of reach, did not move.
    assert_eq!(moved.points().row(0), s.points().row(0));
}

#[test]
fn displace_moves_by_shares_all_or_nothing() {
    let s = wavy();
    let d = [0.5, -1.0, 2.0];
    let moved = s
        .displace(&[((1, 2), 0.5), ((1, 2), 0.25), ((3, 0), 1.0)], d)
        .unwrap();
    let (a, b) = (
        s.points().get(1, 2).unwrap(),
        moved.points().get(1, 2).unwrap(),
    );
    for k in 0..3 {
        assert_eq!(b[k], a[k] + 0.5 * d[k] + 0.25 * d[k]);
    }
    let changed = |m: &NurbsSurface<3>| {
        (0..5)
            .flat_map(|i| (0..6).map(move |j| (i, j)))
            .filter(|&(i, j)| m.points().get(i, j) != s.points().get(i, j))
            .count()
    };
    assert_eq!(changed(&moved), 2);
    assert_eq!(
        s.displace(&[((1, 2), 1.0), ((9, 0), 1.0)], d),
        Err(NetEditError::IndexPast { row: 9, column: 0 })
    );
    assert_eq!(
        s.displace(&[((1, 2), f64::NAN)], d),
        Err(NetEditError::NotFinite)
    );
    assert_eq!(
        s.displace(&[((1, 2), 1.0)], [f64::INFINITY, 0.0, 0.0]),
        Err(NetEditError::NotFinite)
    );
    assert!(matches!(
        s.displace(&[((1, 2), 1e300), ((1, 2), 1e300)], [1e10, 0.0, 0.0]),
        Err(NetEditError::Surface(_))
    ));
    assert_eq!(
        s.with_points_moved(&[((0, 0), [f64::NAN, 0.0, 0.0])], 0.0),
        Err(NetEditError::NotFinite)
    );
}

/// The two halves of `wavy` split at `u = 0.4`, which meet along `a`'s `u_max` and `b`'s
/// `u_min`.
fn halves() -> (NurbsSurface<3>, NurbsSurface<3>) {
    wavy().split(ParamAxis::U, 0.4).unwrap()
}

/// The largest gap between `a`'s side `sa` and `b`'s side `sb` at many parameters along them
/// (`b`'s run backward when `reversed`).
fn seam_gap(
    a: &NurbsSurface<3>,
    sa: Boundary,
    b: &NurbsSurface<3>,
    sb: Boundary,
    reversed: bool,
) -> f64 {
    let on = |s: &NurbsSurface<3>, side: Boundary, t: f64| {
        let ends = |axis| {
            let k = s.knots(axis);
            (k[0], k[k.len() - 1])
        };
        let ((u0, u1), (v0, v1)) = (ends(ParamAxis::U), ends(ParamAxis::V));
        let uv = match side {
            Boundary::UMin => [u0, v0 + t * (v1 - v0)],
            Boundary::UMax => [u1, v0 + t * (v1 - v0)],
            Boundary::VMin => [u0 + t * (u1 - u0), v0],
            Boundary::VMax => [u0 + t * (u1 - u0), v1],
        };
        s.point(uv, B).unwrap()
    };
    params(60)
        .map(|t| dist(on(a, sa, t), on(b, sb, if reversed { 1.0 - t } else { t })))
        .fold(0.0, f64::max)
}

#[test]
fn twins_move_together_and_keep_the_seam_shut() {
    let (a, b) = halves();
    let Seam::Tied(pairs) = seam_twins(&a, Boundary::UMax, &b, Boundary::UMin, 1e-9).unwrap()
    else {
        panic!("the halves of one surface are one curve's along their seam");
    };
    let last = a.points().nrows() - 1;
    assert_eq!(
        pairs,
        (0..6).map(|j| ((last, j), (0, j))).collect::<Vec<_>>()
    );
    // Move a twin pair to one place: both sides still one curve.
    let to = [0.3, 0.5, 0.9];
    let (ia, ib) = pairs[2];
    let a2 = a.with_points_moved(&[(ia, to)], 0.0).unwrap();
    let b2 = b.with_points_moved(&[(ib, to)], 0.0).unwrap();
    assert!(seam_gap(&a2, Boundary::UMax, &b2, Boundary::UMin, false) <= 1e-12);
    // One side alone opens it.
    assert!(seam_gap(&a2, Boundary::UMax, &b, Boundary::UMin, false) > 0.1);
}

#[test]
fn twins_pair_the_way_round_the_rows_run() {
    let (a, b) = halves();
    let b = b.reversed(ParamAxis::V);
    let Seam::Tied(pairs) = seam_twins(&a, Boundary::UMax, &b, Boundary::UMin, 1e-9).unwrap()
    else {
        panic!("a reversed half still shares the seam");
    };
    let last = a.points().nrows() - 1;
    assert_eq!(
        pairs,
        (0..6).map(|j| ((last, j), (0, 5 - j))).collect::<Vec<_>>()
    );
    let (ia, ib) = pairs[1];
    let to = [0.1, 0.2, -0.4];
    let a2 = a.with_points_moved(&[(ia, to)], 0.0).unwrap();
    let b2 = b.with_points_moved(&[(ib, to)], 0.0).unwrap();
    assert!(seam_gap(&a2, Boundary::UMax, &b2, Boundary::UMin, true) <= 1e-12);
    // A side that runs along u: swap b, its seam is now `v_min`.
    let Seam::Tied(swapped) =
        seam_twins(&a, Boundary::UMax, &b.swapped(), Boundary::VMin, 1e-9).unwrap()
    else {
        panic!("a swapped half still shares the seam");
    };
    assert_eq!(
        swapped,
        (0..6).map(|j| ((last, j), (5 - j, 0))).collect::<Vec<_>>()
    );
}

#[test]
fn seams_that_are_not_one_curve_say_why() {
    let (a, b) = halves();
    let twins = |b: &NurbsSurface<3>, tol: f64| {
        seam_twins(&a, Boundary::UMax, b, Boundary::UMin, tol).unwrap()
    };
    assert_eq!(
        twins(&b.elevate(ParamAxis::V, 1).unwrap(), 1e-9),
        Seam::Mismatched(SeamMismatch::Degree { a: 3, b: 4 })
    );
    assert_eq!(
        twins(&b.insert_knot(ParamAxis::V, 0.8, 1).unwrap(), 1e-9),
        Seam::Mismatched(SeamMismatch::KnotCount { a: 10, b: 11 })
    );
    // Knots at other places, the points still on one line of points: a moved inner knot.
    let moved_knot = surface(
        kv(3, &[]),
        kv(3, &[0.35, 0.6]),
        |i, j| *b.points().get(i.min(3), j).unwrap(),
        None,
    );
    let a0 = surface(
        kv(3, &[]),
        kv(3, &[0.3, 0.6]),
        |i, j| *b.points().get(i.min(3), j).unwrap(),
        None,
    );
    assert_eq!(
        seam_twins(&a0, Boundary::UMin, &moved_knot, Boundary::UMin, 1e-9).unwrap(),
        Seam::Mismatched(SeamMismatch::Knots { index: 4 })
    );
    // The same points, weighted otherwise along the row.
    let weighted = surface(
        kv(3, &[]),
        kv(3, &[0.3, 0.6]),
        |i, j| *b.points().get(i.min(3), j).unwrap(),
        Some(&|_, j| if j == 2 { 2.0 } else { 1.0 }),
    );
    assert_eq!(
        seam_twins(&a0, Boundary::UMin, &weighted, Boundary::UMin, 1e-9).unwrap(),
        Seam::Mismatched(SeamMismatch::Weights { index: 2 })
    );
    // Uniformly scaled weights are the same curve.
    let scaled = surface(
        kv(3, &[]),
        kv(3, &[0.3, 0.6]),
        |i, j| *b.points().get(i.min(3), j).unwrap(),
        Some(&|_, _| 3.0),
    );
    assert!(matches!(
        seam_twins(&a0, Boundary::UMin, &scaled, Boundary::UMin, 1e-9).unwrap(),
        Seam::Tied(_)
    ));
    // A point off its twin past the tolerance, and within a looser one.
    let mut net = b.points().clone();
    net.row_mut(0).unwrap()[3][2] += 0.01;
    let bumped = b.with_points(net).unwrap();
    match twins(&bumped, 1e-9) {
        Seam::Mismatched(SeamMismatch::Points { index: 3, gap }) => {
            assert!((gap - 0.01).abs() <= 1e-12);
        }
        other => panic!("{other:?}"),
    }
    assert!(matches!(twins(&bumped, 0.02), Seam::Tied(_)));
    // Rows that do not meet at all.
    assert!(matches!(
        seam_twins(&a, Boundary::UMin, &b, Boundary::UMax, 1e-9).unwrap(),
        Seam::Mismatched(SeamMismatch::Points { index: 0, .. })
    ));
    // Unclamped across: a's side first, then b's.
    let open = surface(
        KnotVector::new(2, vec![0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6]).unwrap(),
        kv(3, &[0.3, 0.6]),
        |i, j| [i as f64, j as f64, 0.0],
        None,
    );
    assert_eq!(
        seam_twins(&open, Boundary::UMin, &b, Boundary::UMin, 1e-9).unwrap(),
        Seam::Mismatched(SeamMismatch::Unclamped { first: true })
    );
    assert_eq!(
        seam_twins(&b, Boundary::UMin, &open, Boundary::UMax, 1e-9).unwrap(),
        Seam::Mismatched(SeamMismatch::Unclamped { first: false })
    );
    assert_eq!(
        seam_twins(&a, Boundary::UMax, &b, Boundary::UMin, -1.0),
        Err(NetEditError::Tolerance { tol: -1.0 })
    );
    assert_eq!(
        SeamMismatch::Points { index: 2, gap: 0.5 }.to_string(),
        "its rows' point 2 is 0.5 from its twin"
    );
}

#[test]
fn closed_rows_pair_the_way_they_run() {
    // A cylinder's top circle against another cylinder's bottom one, the second turned the
    // other way round: the closed rows' first points meet either way, the second points
    // pick the direction.
    let c = cylinder();
    let up = c
        .transformed(&scx_num::math::Affine::translation(
            scx_num::vector3d::Vec3::from_array([0.0, 0.0, 2.0]),
        ))
        .unwrap();
    let Seam::Tied(p) = seam_twins(&c, Boundary::UMax, &up, Boundary::UMin, 1e-9).unwrap() else {
        panic!("stacked cylinders share a circle");
    };
    assert_eq!(p[1], ((1, 1), (0, 1)));
    let back = up.reversed(ParamAxis::V);
    let Seam::Tied(p) = seam_twins(&c, Boundary::UMax, &back, Boundary::UMin, 1e-9).unwrap() else {
        panic!("a reversed circle is the same circle");
    };
    assert_eq!(p[1], ((1, 1), (0, 7)));
}
