// Written for solidcorex. Apache-2.0.
//! The standard form, the unit map and the net against closed forms.

use scx_nurbs::{Approach, KnotVector, NurbsCurve};

use super::coons::net;
use super::{H, project, standard, unit};

/// The rational quadratic quarter circle of radius 1 with its weights `(1, c, d)` (any
/// `c, d > 0` with `c^2 = d / 2` is the same quarter circle, differently parametrised).
fn quarter(d: f64) -> NurbsCurve<4> {
    let c = (d / 2.0).sqrt();
    let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let pts: Vec<H> = vec![[1.0, 0.0, 0.0, 1.0], [c, c, 0.0, c], [0.0, d, 0.0, d]];
    NurbsCurve::new(k, pts, None).unwrap()
}

fn at4(c: &NurbsCurve<4>, s: f64) -> [f64; 4] {
    c.point(s, Approach::Above).unwrap()
}

#[test]
fn the_standard_form_has_unit_end_weights_and_the_same_points() {
    for d in [0.25, 3.0, 10.0] {
        let c = quarter(d);
        let (s, rho) = standard(&c).unwrap();
        let pts = s.points();
        assert_eq!(pts.first().unwrap()[3], 1.0);
        assert!((pts.last().unwrap()[3] - 1.0).abs() < 1e-14, "{d}");
        assert!(rho != 1.0);
        for i in 0..=16 {
            let t = f64::from(i) / 16.0;
            let p = project(at4(&s, t));
            // On the circle...
            assert!(((p.x * p.x + p.y * p.y).sqrt() - 1.0).abs() < 1e-14);
            // ...at the old curve's parameter rho t / (1 + (rho - 1) t).
            let u = rho * t / (1.0 + (rho - 1.0) * t);
            let q = project(at4(&c, u));
            assert!(p.distance(q) < 1e-14, "{d} {t}");
        }
    }
}

#[test]
fn equal_end_weights_are_scaled_and_unit_ones_kept() {
    let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let c = NurbsCurve::new(k, vec![[2.0, 0.0, 0.0, 2.0], [0.0, 2.0, 0.0, 2.0]], None).unwrap();
    let (s, rho) = standard(&c).unwrap();
    assert_eq!(rho, 1.0);
    assert_eq!(s.points(), &[[1.0, 0.0, 0.0, 1.0], [0.0, 1.0, 0.0, 1.0]]);
    let (t, _) = standard(&s).unwrap();
    assert_eq!(t, s);
}

#[test]
fn the_unit_map_keeps_the_points() {
    let k = KnotVector::new(2, vec![3.0, 3.0, 3.0, 4.0, 5.0, 5.0, 5.0]).unwrap();
    let c = NurbsCurve::new(
        k,
        vec![
            [0.0; 4],
            [1.0, 2.0, 0.0, 1.0],
            [2.0, 0.0, 1.0, 1.0],
            [3.0; 4],
        ],
        None,
    )
    .unwrap();
    let u = unit(&c).unwrap();
    assert_eq!(u.domain().min(), 0.0);
    assert_eq!(u.domain().max(), 1.0);
    assert_eq!(u.knots(), &[0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]);
    assert_eq!(u.points(), c.points());
}

fn line4(a: [f64; 3], b: [f64; 3]) -> NurbsCurve<4> {
    let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    NurbsCurve::new(
        k,
        vec![[a[0], a[1], a[2], 1.0], [b[0], b[1], b[2], 1.0]],
        None,
    )
    .unwrap()
}

/// Four lines: the bilinear patch, its net the corners themselves.
#[test]
fn four_lines_net_is_the_bilinear_patch() {
    let c = [
        [0.0, 0.0, 0.0],
        [4.0, 0.5, 1.0],
        [5.0, 4.0, -1.0],
        [0.5, 3.0, 2.0],
    ];
    let s = net(
        &line4(c[0], c[1]),
        &line4(c[1], c[2]),
        &line4(c[3], c[2]),
        &line4(c[0], c[3]),
    )
    .unwrap();
    assert!(!s.is_rational());
    let got: Vec<[f64; 3]> = s.points().points().to_vec();
    assert_eq!(got, vec![c[0], c[3], c[1], c[2]]);
}

/// The net's `v = 0` row is the bottom bit for bit, and a rational bottom gives a rational
/// patch whose bottom is the arc.
#[test]
fn the_bottom_row_is_the_bottom_bit_for_bit() {
    let (b, _) = standard(&quarter(1.0)).unwrap();
    let pb = b.points();
    let (b0, b1) = (project(pb[0]), project(pb[2]));
    let up = |p: scx_num::vector3d::Point3| [p.x, p.y, 1.0];
    let t = {
        let pts: Vec<H> = pb.iter().map(|h| [h[0], h[1], h[3], h[3]]).collect();
        NurbsCurve::new(b.knot_vector().clone(), pts, None).unwrap()
    };
    let s = net(
        &b,
        &line4([b1.x, b1.y, 0.0], up(b1)),
        &t,
        &line4([b0.x, b0.y, 0.0], up(b0)),
    )
    .unwrap();
    assert!(s.is_rational());
    let w = s.weighted_points().unwrap();
    let weights = s.weights().unwrap();
    for (i, h) in pb.iter().enumerate() {
        assert_eq!(*w.get(i, 0).unwrap(), [h[0], h[1], h[2]]);
        assert_eq!(*weights.get(i, 0).unwrap(), h[3]);
    }
    // The cylinder of radius 1.
    for i in 0..=8 {
        for j in 0..=8 {
            let p = s
                .point(
                    [f64::from(i) / 8.0, f64::from(j) / 8.0],
                    [Approach::Above; 2],
                )
                .unwrap();
            assert!(((p[0] * p[0] + p[1] * p[1]).sqrt() - 1.0).abs() < 1e-14);
            assert!((p[2] - f64::from(j) / 8.0).abs() < 1e-14);
        }
    }
}
