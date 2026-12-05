// Written for solidcorex. Apache-2.0.
//! R10K5's net sweeps against closed forms: a line swung on a circle is a cylinder or a cone,
//! the translational sweep of two lines is a plane, and the derivative strip is the curve
//! plus the field.

use scx_num::fmath;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

use crate::sweeps::SweepError;
use scx_num::vector3d::Vec3;

use crate::{Boundary, Net, NurbsSurface};

const AT: [Approach; 2] = [Approach::Above, Approach::Above];

fn line<const D: usize>(a: [f64; D], b: [f64; D]) -> NurbsCurve<D> {
    NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![a, b],
        None,
    )
    .unwrap()
}

/// The unit circle in the plane, rational quadratic on nine points.
fn unit_circle() -> NurbsCurve<2> {
    let s = core::f64::consts::FRAC_1_SQRT_2;
    let points = vec![
        [1.0, 0.0],
        [1.0, 1.0],
        [0.0, 1.0],
        [-1.0, 1.0],
        [-1.0, 0.0],
        [-1.0, -1.0],
        [0.0, -1.0],
        [1.0, -1.0],
        [1.0, 0.0],
    ];
    let knots = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    NurbsCurve::new(
        KnotVector::new(2, knots).unwrap(),
        points,
        Some(vec![1.0, s, 1.0, s, 1.0, s, 1.0, s, 1.0]),
    )
    .unwrap()
}

fn grid() -> impl Iterator<Item = [f64; 2]> {
    (0..=8).flat_map(|i| (0..=16).map(move |j| [f64::from(i) / 8.0, f64::from(j) / 16.0]))
}

#[test]
fn a_vertical_line_swung_on_a_circle_is_a_cylinder() {
    let (r, h) = (1.5, 4.0);
    let s = NurbsSurface::swung(&line([r, 0.0], [r, h]), &unit_circle(), 1.0).unwrap();
    for uv in grid() {
        let [x, y, z] = s.point(uv, AT).unwrap();
        assert!((fmath::hypot(x, y) - r).abs() < 1e-14, "{uv:?}");
        assert!((z - h * uv[0]).abs() < 1e-14, "{uv:?}");
    }
    let twice = NurbsSurface::swung(&line([r, 0.0], [r, h]), &unit_circle(), 2.0).unwrap();
    let [x, y, _] = twice.point([0.3, 0.7], AT).unwrap();
    assert!((fmath::hypot(x, y) - 2.0 * r).abs() < 1e-14);
}

#[test]
fn a_slanted_line_swung_on_a_circle_is_a_cone() {
    let (r, h) = (2.0, 3.0);
    let s = NurbsSurface::swung(&line([0.0, 0.0], [r, h]), &unit_circle(), 1.0).unwrap();
    assert!(s.weights().is_some());
    for uv in grid() {
        let [x, y, z] = s.point(uv, AT).unwrap();
        assert!((fmath::hypot(x, y) - z * r / h).abs() < 1e-14, "{uv:?}");
    }
    assert!(matches!(
        NurbsSurface::swung(&line([0.0, 0.0], [r, h]), &unit_circle(), f64::NAN),
        Err(SweepError::Scale { .. })
    ));
}

#[test]
fn the_translational_sweep_of_two_lines_is_a_plane() {
    let (a, b) = ([1.0, 2.0, -0.5], [-0.3, 0.4, 2.0]);
    let s = NurbsSurface::translational(&line([0.0; 3], a), &line([0.5, 0.5, 0.5], b)).unwrap();
    for [u, v] in grid() {
        let p = s.point([u, v], AT).unwrap();
        let want: [f64; 3] = core::array::from_fn(|k| u * a[k] + 0.5 + v * (b[k] - 0.5));
        for (x, y) in p.iter().zip(want) {
            assert!((x - y).abs() < 1e-14);
        }
    }
}

#[test]
fn the_translational_sweep_is_the_sum_of_its_curves() {
    // The pin's test: a line along x and a line of uniform weight 2 up the y-z diagonal.
    let s = line([0.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let t = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![[0.0, 0.0, 0.0], [0.0, 2.0, 1.0]],
        Some(vec![2.0, 2.0]),
    )
    .unwrap();
    let sur = NurbsSurface::translational(&s, &t).unwrap();
    let p = sur.point([1.0, 1.0], AT).unwrap();
    assert_eq!(p, [1.0, 2.0, 1.0]);
    assert_eq!(sur.weights().unwrap().get(1, 1), Some(&2.0));
    // The pin's swung half: the profile in [x, z], the trajectory in [x, y], weights' product.
    let sw = NurbsSurface::swung(
        &line([0.0, 0.0], [1.0, 0.0]),
        &NurbsCurve::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            vec![[0.0, 0.0], [0.0, 2.0]],
            Some(vec![2.0, 2.0]),
        )
        .unwrap(),
        2.0,
    )
    .unwrap();
    assert_eq!(sw.weights().unwrap().get(1, 1), Some(&2.0));
    // A rational section: the circle plus a line is a cylinder's patch.
    let lift = line([0.0, 0.0], [0.0, 0.0]);
    let tube = NurbsSurface::translational(&unit_circle(), &lift).unwrap();
    for uv in grid() {
        let [x, y] = tube.point(uv, AT).unwrap();
        assert!((fmath::hypot(x, y) - 1.0).abs() < 1e-14);
    }
}

#[test]
fn the_derivative_strip_is_the_curve_and_the_field() {
    // The pin's test.
    let cur = line([0.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let field = line([1.0, 0.0, 0.0], [2.0, 0.0, 0.0]);
    let s = NurbsSurface::derivative_strip(&cur, &field, Boundary::UMin).unwrap();
    assert_eq!(s.points().get(1, 1), Some(&[2.0, 1.0, 0.0]));
    let s = NurbsSurface::derivative_strip(&cur, &field, Boundary::VMax).unwrap();
    assert_eq!(s.points().get(0, 0), Some(&[-1.0, 0.0, 0.0]));
    assert_eq!(s.points().get(0, 1), Some(&[0.0, 0.0, 0.0]));
    // Each side: the boundary is the curve and the cross derivative the field.
    for side in Boundary::ALL {
        let s = NurbsSurface::derivative_strip(&cur, &field, side).unwrap();
        for i in 0..=4 {
            let t = f64::from(i) / 4.0;
            let (on, off) = match side {
                Boundary::UMin => ([0.0, t], [1.0, t]),
                Boundary::UMax => ([1.0, t], [0.0, t]),
                Boundary::VMin => ([t, 0.0], [t, 1.0]),
                Boundary::VMax => ([t, 1.0], [t, 0.0]),
            };
            let c = cur.point(t, Approach::Above).unwrap();
            let v = field.point(t, Approach::Above).unwrap();
            let p = s.point(on, AT).unwrap();
            let q = s.point(off, AT).unwrap();
            let sign = if matches!(side, Boundary::UMin | Boundary::VMin) {
                1.0
            } else {
                -1.0
            };
            for k in 0..3 {
                assert!((p[k] - c[k]).abs() < 1e-15);
                assert!((q[k] - (c[k] + sign * v[k])).abs() < 1e-15);
            }
        }
    }
    let other = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 2.0, 2.0]).unwrap(),
        vec![[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
        None,
    )
    .unwrap();
    assert_eq!(
        NurbsSurface::derivative_strip(&cur, &other, Boundary::UMin).unwrap_err(),
        SweepError::FieldKnots
    );
}

/// A degree-1 by degree-1 surface on the net `rows x cols` of `points`, rational with
/// `weights`.
fn net(rows: usize, points: Vec<[f64; 3]>, weights: Option<Vec<f64>>) -> NurbsSurface<3> {
    let cols = points.len() / rows;
    let knots = |n: usize| {
        let mut k = vec![0.0];
        k.extend((0..n).map(|i| i as f64));
        k.push((n - 1) as f64);
        KnotVector::new(1, k).unwrap()
    };
    let weights = weights.map(|w| Net::new(rows, cols, w).unwrap());
    NurbsSurface::new(
        knots(rows),
        knots(cols),
        Net::new(rows, cols, points).unwrap(),
        weights,
    )
    .unwrap()
}

/// A net swept by one translation names its direction, across rows or columns and with
/// equal paired weights; a pair off the translation by an ulp, unequal paired weights,
/// or a net swept in neither direction names none.
#[test]
fn a_net_swept_by_one_translation_names_its_axis() {
    let base = [[0.0, 0.0, 0.0], [1.0, 0.5, 0.0], [2.0, 0.0, 0.0]];
    let up = |p: [f64; 3]| [p[0], p[1], p[2] + 3.0];
    let rows: Vec<[f64; 3]> = base
        .iter()
        .copied()
        .chain(base.iter().map(|&p| up(p)))
        .collect();
    let z = Vec3::new(0.0, 0.0, 1.0);
    assert_eq!(net(2, rows.clone(), None).extrusion_axis(), Some(z));
    let cols: Vec<[f64; 3]> = base.iter().flat_map(|&p| [p, up(p)]).collect();
    assert_eq!(net(3, cols, None).extrusion_axis(), Some(z));
    let w = vec![1.0, 0.5, 1.0, 1.0, 0.5, 1.0];
    assert_eq!(net(2, rows.clone(), Some(w)).extrusion_axis(), Some(z));
    let mut off = rows.clone();
    off[4][2] = f64::from_bits(off[4][2].to_bits() + 1);
    assert_eq!(net(2, off, None).extrusion_axis(), None);
    let unequal = vec![1.0, 0.5, 1.0, 1.0, 0.7, 1.0];
    assert_eq!(net(2, rows, Some(unequal)).extrusion_axis(), None);
    let bent: Vec<[f64; 3]> = (0_u8..9)
        .map(|i| [f64::from(i % 3), f64::from(i / 3), f64::from(i % 2)])
        .collect();
    assert_eq!(net(3, bent, None).extrusion_axis(), None);
}

/// A ruled net's rulings pair its two rows (or, failing that, its two columns) point by
/// point; a three by three net has none.
#[test]
fn a_ruled_net_pairs_its_rows_or_columns() {
    let base = [[0.0, 0.0, 0.0], [1.0, 0.5, 0.0], [2.0, 0.0, 0.0]];
    let up = |p: [f64; 3]| [p[0], p[1], p[2] + 3.0];
    let rows: Vec<[f64; 3]> = base
        .iter()
        .copied()
        .chain(base.iter().map(|&p| up(p)))
        .collect();
    assert_eq!(
        net(2, rows, None).ruling_pairs(),
        Some(vec![[(0, 0), (1, 0)], [(0, 1), (1, 1)], [(0, 2), (1, 2)]])
    );
    let cols: Vec<[f64; 3]> = base.iter().flat_map(|&p| [p, up(p)]).collect();
    assert_eq!(
        net(3, cols, None).ruling_pairs(),
        Some(vec![[(0, 0), (0, 1)], [(1, 0), (1, 1)], [(2, 0), (2, 1)]])
    );
    let bent: Vec<[f64; 3]> = (0_u8..9)
        .map(|i| [f64::from(i % 3), f64::from(i / 3), f64::from(i % 2)])
        .collect();
    assert_eq!(net(3, bent, None).ruling_pairs(), None);
}
/// A net swept by one translation to within a tolerance names its direction where the exact
/// test does not (row PF117: a loft's rational net carries rounding): a pair off by an ulp, or
/// by less than the tolerance, still names it; a pair off by more, unequal paired weights, or
/// a net swept in neither direction names none.
#[test]
fn a_net_swept_to_within_a_tolerance_names_its_axis() {
    let base = [[0.0, 0.0, 0.0], [1.0, 0.5, 0.0], [2.0, 0.0, 0.0]];
    let up = |p: [f64; 3]| [p[0], p[1], p[2] + 3.0];
    let rows: Vec<[f64; 3]> = base
        .iter()
        .copied()
        .chain(base.iter().map(|&p| up(p)))
        .collect();
    let z = Vec3::new(0.0, 0.0, 1.0);
    let tol = 1e-9;
    assert_eq!(net(2, rows.clone(), None).extrusion_within(tol), Some(z));
    let w = vec![1.0, 0.5, 1.0, 1.0, 0.5, 1.0];
    let mut off = rows.clone();
    off[4][2] = f64::from_bits(off[4][2].to_bits() + 1);
    assert_eq!(net(2, off.clone(), Some(w.clone())).extrusion_axis(), None);
    assert_eq!(net(2, off, Some(w)).extrusion_within(tol), Some(z));
    let mut near = rows.clone();
    near[4][0] += 0.5 * tol;
    assert_eq!(net(2, near, None).extrusion_within(tol), Some(z));
    let mut far = rows.clone();
    far[4][0] += 2.0 * tol;
    assert_eq!(net(2, far, None).extrusion_within(tol), None);
    let unequal = vec![1.0, 0.5, 1.0, 1.0, 0.7, 1.0];
    assert_eq!(net(2, rows, Some(unequal)).extrusion_within(tol), None);
    let bent: Vec<[f64; 3]> = (0_u8..9)
        .map(|i| [f64::from(i % 3), f64::from(i / 3), f64::from(i % 2)])
        .collect();
    assert_eq!(net(3, bent, None).extrusion_within(tol), None);
}
