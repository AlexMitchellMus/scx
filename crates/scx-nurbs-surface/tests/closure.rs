// Written for solidcorex. Apache-2.0.
//! Truth tests for row `PT70` (`scx_nurbs_surface::closure`): a surface's closure,
//! periodicity and knot-line joins against surfaces whose answers are known in closed form.
//! A rational cylinder closes in u with a G2, C1 seam (a circle's curvature is the same
//! everywhere; its quarter arcs mirror each other, so the speed matches across the seam and
//! the along-curve acceleration flips); it is open in v. A plane patch is open both ways. A
//! circle of radius 1e-10 passes as closed within 1e-9, a hairpin of the same size does not.
//! A crease of 45 degrees is G0; a straight line whose speed jumps is G2 and C0; a planar net
//! kinked in one direction (a herringbone) is G1; a single knot of a cubic is C2. A plane
//! 2e-4 wide 1e5 from the origin is not periodic (the pin's #18634).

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

use scx_num::cert::{Basis, Owed};
use scx_num::vector3d::Vec3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::closure::{
    BASIS, End, JOIN_ANGLE_DEG, Join, Order, Tol, closes, closure, ends_within, join, knot_joins,
    periodic,
};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

type P = [f64; 3];

fn kv(degree: usize, knots: &[f64]) -> KnotVector {
    KnotVector::new(degree, knots.to_vec()).unwrap()
}

/// A tensor surface: `rows` along u (each a list of points along v).
fn surface(
    u: KnotVector,
    v: KnotVector,
    rows: &[Vec<P>],
    w: Option<&[Vec<f64>]>,
) -> NurbsSurface<3> {
    let (r, c) = (rows.len(), rows[0].len());
    let pts = Net::new(r, c, rows.concat()).unwrap();
    let w = w.map(|w| Net::new(r, c, w.concat()).unwrap());
    NurbsSurface::new(u, v, pts, w).unwrap()
}

/// The nine-point rational circle of radius `r` about the z axis at height `z`, with its
/// weights (four quarter arcs).
fn circle(r: f64, z: f64) -> (Vec<P>, Vec<f64>) {
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let xy = [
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
    let pts = xy.iter().map(|&(x, y)| [r * x, r * y, z]).collect();
    let w = (0..9).map(|i| if i % 2 == 1 { h } else { 1.0 }).collect();
    (pts, w)
}

const CIRCLE_U: [f64; 12] = [
    0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
];

/// A cylinder of radius `r`, height 1: u round the circle, v up the axis.
fn cylinder(r: f64) -> NurbsSurface<3> {
    let (bottom, w) = circle(r, 0.0);
    let (top, _) = circle(r, 1.0);
    let rows: Vec<Vec<P>> = bottom.iter().zip(&top).map(|(a, b)| vec![*a, *b]).collect();
    let ws: Vec<Vec<f64>> = w.iter().map(|&x| vec![x, x]).collect();
    surface(
        kv(2, &CIRCLE_U),
        kv(1, &[0.0, 0.0, 1.0, 1.0]),
        &rows,
        Some(&ws),
    )
}

/// The bilinear plane patch `[x0, x0 + wide] x [0, 1]` at z = 0.
fn plane(x0: f64, wide: f64) -> NurbsSurface<3> {
    let rows = vec![
        vec![[x0, 0.0, 0.0], [x0, 1.0, 0.0]],
        vec![[x0 + wide, 0.0, 0.0], [x0 + wide, 1.0, 0.0]],
    ];
    let k = kv(1, &[0.0, 0.0, 1.0, 1.0]);
    surface(k.clone(), k, &rows, None)
}

/// A degree-1-in-u strip through the points `xz` (u rows), one unit deep in y.
fn strip(xz: &[(f64, f64, f64)], knots: &[f64]) -> NurbsSurface<3> {
    let rows: Vec<Vec<P>> = xz
        .iter()
        .map(|&(x, y, z)| vec![[x, y, z], [x, y + 1.0, z]])
        .collect();
    surface(kv(1, knots), kv(1, &[0.0, 0.0, 1.0, 1.0]), &rows, None)
}

#[test]
fn a_cylinder_closes_round_its_axis_g2_and_c1() {
    let s = cylinder(2.0);
    let c = closure(&s, ParamAxis::U, Tol::Scaled);
    assert!(c.closed);
    let seam = c.seam.expect("a circle's seam joins");
    assert_eq!(seam.geometric, Order::Two);
    assert_eq!(seam.parametric, Order::One);
    assert_eq!(
        c.basis,
        Basis::Sampled {
            owed: Owed::SurfaceClosure
        }
    );
    let v = closure(&s, ParamAxis::V, Tol::Scaled);
    assert!(!v.closed);
    assert_eq!(v.seam, None);
}

#[test]
fn a_cylinder_is_periodic_round_its_axis_only() {
    let s = cylinder(2.0);
    assert!(periodic(&s, ParamAxis::U).periodic);
    assert!(!periodic(&s, ParamAxis::V).periodic);
}

#[test]
fn a_plane_patch_is_open_and_not_periodic() {
    let s = plane(0.0, 3.0);
    for axis in [ParamAxis::U, ParamAxis::V] {
        assert!(!closure(&s, axis, Tol::Scaled).closed);
        assert!(!closure(&s, axis, Tol::Within(1.0)).closed);
        assert!(!periodic(&s, axis).periodic);
    }
    assert_eq!(periodic(&s, ParamAxis::U).basis, BASIS);
}

#[test]
fn a_narrow_plane_far_away_is_not_periodic() {
    // 2e-4 wide at 1e5: its ends are within the scaled zero there, and so is its middle,
    // but its gap is past EFF_ZERO.
    let s = plane(1.0e5, 2.0e-4);
    assert!(!periodic(&s, ParamAxis::U).periodic);
}

#[test]
fn a_tiny_circle_closes_and_a_tiny_hairpin_does_not() {
    let r = 1.0e-10;
    let tol = Tol::Within(1.0e-9);
    assert!(closure(&cylinder(r), ParamAxis::U, tol).closed);
    // The hairpin: out 1e-10 along x and back, a quadratic in u.
    let rows = vec![
        vec![[0.0, 0.0, 0.0], [0.0, 0.0, 1.0]],
        vec![[r, 0.0, 0.0], [r, 0.0, 1.0]],
        vec![[0.0, 0.0, 0.0], [0.0, 0.0, 1.0]],
    ];
    let s = surface(
        kv(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
        kv(1, &[0.0, 0.0, 1.0, 1.0]),
        &rows,
        None,
    );
    assert!(!closure(&s, ParamAxis::U, tol).closed);
    // `closes` is `closure`'s answer from points alone.
    assert!(!closes(&s, ParamAxis::U, tol));
    assert!(closes(&cylinder(r), ParamAxis::U, tol));
}

/// Row `PT70b`: the iso curves at the ends of u of a cylinder are the same circle (its first
/// and last rows and weights are equal), so they are one curve exactly; the ends of v are
/// circles a unit apart.
#[test]
fn a_cylinders_seam_is_one_curve_exactly() {
    let s = cylinder(2.0);
    assert!(ends_within(&s, ParamAxis::U, 0.0));
    assert!(!ends_within(&s, ParamAxis::V, 0.5));
    assert!(ends_within(&s, ParamAxis::V, 1.0));
    assert!(closes(&s, ParamAxis::U, Tol::Scaled));
    assert!(!closes(&s, ParamAxis::V, Tol::Scaled));
}

/// Row `PT70b`: a flat strip whose last row is its first moved `d` in y: the two end iso
/// curves are lines a distance `d` apart at every parameter (polynomial, the difference is
/// the rows' difference), so they are one curve within `d` and not within less.
#[test]
fn ends_moved_apart_are_within_their_distance_only() {
    let d = 1.0e-4;
    let rows = vec![
        vec![[0.0, 0.0, 0.0], [0.0, 0.0, 1.0]],
        vec![[1.0, 0.5, 0.0], [1.0, 0.5, 1.0]],
        vec![[0.0, d, 0.0], [0.0, d, 1.0]],
    ];
    let s = surface(
        kv(1, &[0.0, 0.0, 0.5, 1.0, 1.0]),
        kv(1, &[0.0, 0.0, 1.0, 1.0]),
        &rows,
        None,
    );
    assert!(ends_within(&s, ParamAxis::U, d * (1.0 + 1e-12)));
    assert!(!ends_within(&s, ParamAxis::U, 0.5 * d));
}

/// Row `PT70b` (`scx_make::face_nurbs`'s old check compared points only): the end rows of a
/// quadratic in v have the same points `(0,0) (1,1) (0,2)` but middle weights 1 and 3. At
/// `v = 1/2` a curve is `(P0 + 2w P1 + P2) / (2 + 2w)`, so `x = 2w / (2 + 2w)`: `1/2` against
/// `3/4`. The two ends are different curves, a quarter apart there, and `ends_within` does not
/// show them one.
#[test]
fn equal_points_with_other_weights_are_not_one_curve() {
    let row = vec![[0.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 2.0, 0.0]];
    let mut moved = row.clone();
    for p in &mut moved {
        p[2] = 5.0;
    }
    let rows = vec![row.clone(), moved, row];
    let w = vec![
        vec![1.0, 1.0, 1.0],
        vec![1.0, 1.0, 1.0],
        vec![1.0, 3.0, 1.0],
    ];
    let s = surface(
        kv(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
        kv(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
        &rows,
        Some(&w),
    );
    let at = |u: f64| s.point([u, 0.5], [scx_nurbs::Approach::Above; 2]).unwrap();
    let (a, b) = (at(0.0), at(1.0));
    assert!(
        (a[0] - 0.5).abs() < 1e-12 && (b[0] - 0.75).abs() < 1e-12,
        "{a:?} {b:?}"
    );
    assert!(!ends_within(&s, ParamAxis::U, 0.1));
    assert!(!ends_within(&s, ParamAxis::U, 0.0));
}

#[test]
fn a_crease_is_g0() {
    // Flat to x = 1, then up at 45 degrees.
    let s = strip(
        &[(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (2.0, 0.0, 1.0)],
        &[0.0, 0.0, 1.0, 2.0, 2.0],
    );
    let k = knot_joins(&s, ParamAxis::U);
    assert_eq!(k.at.len(), 1);
    assert_eq!(k.at[0].0, 1.0);
    let j = k.at[0].1.unwrap();
    assert_eq!((j.geometric, j.parametric), (Order::Zero, Order::Zero));
    assert_eq!(k.min, Some(j));
    // Across v there is no interior knot.
    let v = knot_joins(&s, ParamAxis::V);
    assert!(v.at.is_empty());
    assert_eq!(v.min, Some(Join::TOP));
}

#[test]
fn a_speed_jump_on_a_flat_strip_is_g2_and_c0() {
    // Straight along x, one unit in the first span and two in the second.
    let s = strip(
        &[(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (3.0, 0.0, 0.0)],
        &[0.0, 0.0, 1.0, 2.0, 2.0],
    );
    let j = knot_joins(&s, ParamAxis::U).at[0].1.unwrap();
    assert_eq!((j.geometric, j.parametric), (Order::Two, Order::Zero));
}

#[test]
fn a_herringbone_is_g1() {
    // A planar net (z = 0) whose u lines turn at u = 1: the surface has one tangent plane.
    let s = strip(
        &[(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (2.0, 1.0, 0.0)],
        &[0.0, 0.0, 1.0, 2.0, 2.0],
    );
    let j = knot_joins(&s, ParamAxis::U).at[0].1.unwrap();
    assert_eq!((j.geometric, j.parametric), (Order::One, Order::Zero));
}

#[test]
fn a_cubic_across_a_single_knot_is_c2() {
    // y = 0 and 1 rows of a cubic in u through (x, x^3 / 10)-like points: any net of
    // degree 3 with a simple knot is C2 there.
    let xz = [
        (0.0, 0.0, 0.0),
        (1.0, 0.0, 0.5),
        (2.0, 0.0, -0.3),
        (3.0, 0.0, 0.8),
        (4.0, 0.0, 0.1),
    ];
    let s = strip_cubic(&xz);
    let j = knot_joins(&s, ParamAxis::U).at[0].1.unwrap();
    assert_eq!(j, Join::TOP);
}

fn strip_cubic(xz: &[(f64, f64, f64)]) -> NurbsSurface<3> {
    let rows: Vec<Vec<P>> = xz
        .iter()
        .map(|&(x, y, z)| vec![[x, y, z], [x, y + 1.0, z]])
        .collect();
    surface(
        kv(3, &[0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0]),
        kv(1, &[0.0, 0.0, 1.0, 1.0]),
        &rows,
        None,
    )
}

fn end(p: [f64; 3], d1: [f64; 3], d2: [f64; 3]) -> End {
    End {
        point: Vec3::from_array(p),
        d1: Vec3::from_array(d1),
        d2: Vec3::from_array(d2),
    }
}

#[test]
fn joins_of_curve_ends() {
    let o = [0.0; 3];
    // Apart: no join.
    assert_eq!(
        join(
            &end(o, [1.0, 0.0, 0.0], o),
            &end([1e-3, 0.0, 0.0], [1.0, 0.0, 0.0], o),
            JOIN_ANGLE_DEG
        ),
        None
    );
    // A right-angle corner: G0.
    let j = join(
        &end(o, [1.0, 0.0, 0.0], o),
        &end(o, [0.0, 1.0, 0.0], o),
        JOIN_ANGLE_DEG,
    )
    .unwrap();
    assert_eq!((j.geometric, j.parametric), (Order::Zero, Order::Zero));
    // Two arcs of the unit circle at (1, 0, 0), one at twice the speed: curvature 1 both, G2;
    // the first derivatives differ, C0.
    let a = end([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]);
    let b = end([1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [-4.0, 0.0, 0.0]);
    let j = join(&a, &b, JOIN_ANGLE_DEG).unwrap();
    assert_eq!((j.geometric, j.parametric), (Order::Two, Order::Zero));
    // The unit circle against the circle of radius 1/2 tangent there: G1 only.
    let c = end([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [-2.0, 0.0, 0.0]);
    let j = join(&a, &c, JOIN_ANGLE_DEG).unwrap();
    assert_eq!((j.geometric, j.parametric), (Order::One, Order::One));
    // The same end twice: C2.
    assert_eq!(join(&a, &a, JOIN_ANGLE_DEG), Some(Join::TOP));
}

// The proved period (88 `PT700c`): a cylinder's u ends are one circle, so it takes the
// domain's length as its period there and evaluates past either end on the other copy; its
// v ends are two circles, so it is refused there.

#[test]
fn a_cylinder_takes_its_period_round_its_axis_only() {
    use scx_num::domain::ParamDomain;
    use scx_nurbs_surface::NurbsSurfaceError;
    let c = cylinder(2.0);
    assert_eq!(c.period(ParamAxis::U), None);
    let p = c.clone().with_period(ParamAxis::U).unwrap();
    assert_eq!(p.period(ParamAxis::U), Some(1.0));
    assert_eq!(
        p.param_domain(ParamAxis::U),
        ParamDomain::periodic(1.0, 0.0).unwrap()
    );
    assert!(matches!(
        c.clone().with_period(ParamAxis::V),
        Err(NurbsSurfaceError::NotClosed { axis: ParamAxis::V })
    ));
    let both = c.clone().with_periods();
    assert_eq!(both.period(ParamAxis::U), Some(1.0));
    assert_eq!(both.period(ParamAxis::V), None);
    let open = plane(0.0, 1.0).with_periods();
    assert_eq!(open.period(ParamAxis::U), None);
    assert_eq!(open.period(ParamAxis::V), None);
}

#[test]
fn past_an_end_the_periodic_cylinder_is_the_other_copy() {
    use scx_nurbs::Approach::{Above, Below};
    let p = cylinder(2.0).with_period(ParamAxis::U).unwrap();
    let at = |u: f64, s| p.point([u, 0.5], [s, Above]).unwrap();
    // Whole periods of a dyadic parameter are exact: the same bits as the base copy.
    for (past, base) in [(1.25, 0.25), (-0.25, 0.75), (3.125, 0.125), (-1.875, 0.125)] {
        assert_eq!(at(past, Above), at(base, Above), "{past}");
    }
    // An end approached from outside is read at the other end.
    assert_eq!(at(0.0, Below), at(1.0, Below));
    assert_eq!(at(1.0, Above), at(0.0, Above));
    // On the circle of radius 2 everywhere (closed form).
    for u in [-0.4, 1.1, 2.7] {
        let q = at(u, Above);
        assert!(
            ((q[0] * q[0] + q[1] * q[1]).sqrt() - 2.0).abs() < 1e-14,
            "{u}"
        );
    }
}

#[test]
fn an_enclosure_across_the_cut_holds_both_sides() {
    use scx_num::interval::Ivl;
    use scx_nurbs::Approach::Above;
    let p = cylinder(2.0).with_period(ParamAxis::U).unwrap();
    let b = p.point_over([Ivl::new(0.9, 1.1), Ivl::from(0.5)], [Above, Above]);
    for u in [0.9, 0.95, 1.0, 0.0, 0.05, 0.1] {
        let q = p.point([u, 0.5], [Above, Above]).unwrap();
        for k in 0..3 {
            assert!(b[k].lo <= q[k] && q[k] <= b[k].hi, "{u} {k}");
        }
    }
    // Both sides of angle 0: y of both signs.
    assert!(b[1].lo < 0.0 && b[1].hi > 0.0, "{b:?}");
}
