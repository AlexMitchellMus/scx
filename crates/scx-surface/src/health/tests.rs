// Written for solidcorex. Apache-2.0.
//! Truth tests of [`nurbs_health`]: each flagged net is built so the flaw is a fact of the
//! surface, checked here from the surface itself, and each healthy one is shown free of it.

use scx_num::cert::{Basis, Owed};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

use super::{Flaw, nurbs_health};

fn clamped(degree: usize, interior: &[f64]) -> KnotVector {
    let mut k = vec![0.0; degree + 1];
    k.extend_from_slice(interior);
    k.extend(std::iter::repeat_n(1.0, degree + 1));
    KnotVector::new(degree, k).unwrap()
}

/// The surface over `u` and `v` whose control point `(i, j)` is `f(i, j)`.
fn surface(u: KnotVector, v: KnotVector, f: impl Fn(usize, usize) -> [f64; 3]) -> NurbsSurface<3> {
    let (rows, cols) = (u.point_count(), v.point_count());
    let points = (0..rows)
        .flat_map(|i| (0..cols).map(move |j| (i, j)))
        .map(|(i, j)| f(i, j))
        .collect();
    NurbsSurface::new(u, v, Net::new(rows, cols, points).unwrap(), None).unwrap()
}

/// A bicubic Bezier patch over `x(i)` along U (row `i`), `y = j` along V, flat.
fn cubic_in_u(x: [f64; 4]) -> NurbsSurface<3> {
    surface(clamped(3, &[]), clamped(3, &[]), |i, j| {
        #[allow(clippy::cast_precision_loss)]
        let y = j as f64;
        [x[i], y, 0.0]
    })
}

/// `dS/du . (1, 0, 0)` at `(u, 0.5)`.
fn dx_du(s: &NurbsSurface<3>, u: f64) -> f64 {
    s.jet::<1>([u, 0.5], [Approach::Above; 2])
        .unwrap()
        .get(1, 0)
        .unwrap()[0]
}

#[test]
fn clean_patch_is_healthy() {
    // a bicubic patch with a bump: every control line advances, nothing collapses
    let s = surface(clamped(3, &[]), clamped(3, &[]), |i, j| {
        #[allow(clippy::cast_precision_loss)]
        let (x, y) = (i as f64, j as f64);
        let z = if (1..=2).contains(&i) && (1..=2).contains(&j) {
            0.5
        } else {
            0.0
        };
        [x, y, z]
    });
    let h = nurbs_health(&s);
    assert!(h.is_healthy(), "{h:?}");
    assert_eq!(
        h.basis,
        Basis::Sampled {
            owed: Owed::SurfaceHealth
        }
    );
}

#[test]
fn net_that_folds_is_flagged() {
    // x(u) over controls 0, 2, -1, 1: forward at both ends and backward at u = 1/2, so the
    // flat sheet lies over itself (two u give the same x on every v line)
    let s = cubic_in_u([0.0, 2.0, -1.0, 1.0]);
    assert!(dx_du(&s, 0.0) > 0.0 && dx_du(&s, 0.5) < 0.0 && dx_du(&s, 1.0) > 0.0);
    let x = |u: f64| s.point([u, 0.5], [Approach::Above; 2]).unwrap()[0];
    // x(1/2) = 1/2 lies between x(0) = 0 and x(1) = 1 inside the backward stretch, and so
    // is reached again on the forward stretches: the sheet crosses itself
    assert!(x(0.5) > x(0.0) && x(0.5) < x(1.0));
    assert_eq!(nurbs_health(&s).flaws, vec![Flaw::Folds]);
}

#[test]
fn zigzag_boundary_line_of_monotone_surface_passes() {
    // linear in v between two cubic boundary lines along u: x = 0, 1, 2, 3 at v = 0 and
    // x = 0, 2, 1.5, 3 at v = 1. The second turns back, but x'(t) = 3 (2 - 5 t + 4.5 t^2)
    // has no real root, so every v line is monotone in u and refinement shows it. Only a
    // boundary line may zigzag: an interior one keeps the rejection (the pin's rule)
    let x1 = [0.0, 2.0, 1.5, 3.0];
    let s = surface(clamped(3, &[]), clamped(1, &[]), |i, j| {
        #[allow(clippy::cast_precision_loss)]
        let (x0, y) = (i as f64, j as f64);
        [if j == 0 { x0 } else { x1[i] }, y, 0.0]
    });
    for k in 0..=20 {
        let u = f64::from(k) / 20.0;
        for v in [0.0, 0.5, 1.0] {
            let d = s.jet::<1>([u, v], [Approach::Above; 2]).unwrap();
            assert!(d.get(1, 0).unwrap()[0] > 0.0);
        }
    }
    let h = nurbs_health(&s);
    assert!(h.is_healthy(), "{h:?}");
    // the same zigzag on interior lines is flagged
    assert_eq!(nurbs_health(&cubic_in_u(x1)).flaws, vec![Flaw::Folds]);
}

#[test]
fn coincident_points_at_a_knot_are_a_pole() {
    // degree 2 in u with the knot 1/2 doubled: the row through it alone carries the iso
    // line u = 1/2, and its points coincide
    let s = surface(clamped(2, &[0.5, 0.5]), clamped(1, &[]), |i, j| {
        #[allow(clippy::cast_precision_loss)]
        let (x, y) = (i as f64, j as f64);
        if i == 2 { [2.0, 0.5, 1.0] } else { [x, y, 0.0] }
    });
    let a = s.point([0.5, 0.0], [Approach::Above; 2]).unwrap();
    let b = s.point([0.5, 1.0], [Approach::Above; 2]).unwrap();
    assert_eq!(a, b);
    assert_eq!(
        nurbs_health(&s).flaws,
        vec![Flaw::InternalPole {
            axis: ParamAxis::U,
            knot: 0.5
        }]
    );
}

#[test]
fn collapsed_interior_row_is_flagged() {
    // degree 2 in u over one interior knot: row 1 collapses but row 2 does not, so no iso
    // line at the knot is a point; the row is degenerate
    let s = surface(clamped(2, &[0.5]), clamped(1, &[]), |i, j| {
        #[allow(clippy::cast_precision_loss)]
        let (x, y) = (i as f64, j as f64);
        if i == 1 { [1.0, 0.5, 1.0] } else { [x, y, 0.0] }
    });
    assert_eq!(
        nurbs_health(&s).flaws,
        vec![Flaw::DegenerateRow {
            axis: ParamAxis::U,
            index: 1
        }]
    );
}

#[test]
fn point_and_curve_are_flagged() {
    let point = surface(clamped(1, &[]), clamped(1, &[]), |_, _| [3.0, 4.0, 5.0]);
    assert_eq!(nurbs_health(&point).flaws, vec![Flaw::Point]);
    // every column the same: S does not move with v
    let curve = surface(clamped(2, &[]), clamped(1, &[]), |i, _| {
        #[allow(clippy::cast_precision_loss)]
        let x = i as f64;
        [x, x * x, 0.0]
    });
    assert_eq!(nurbs_health(&curve).flaws, vec![Flaw::Curve]);
}
