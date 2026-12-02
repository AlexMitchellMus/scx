// Written for solidcorex. Apache-2.0.
//! Truth tests of boundary matching: the seam measured by exact partials at many parameters
//! along the boundary, against targets whose seam conditions are closed forms (planes, a
//! parabolic cylinder), and the rows past those that move left bit for bit.

use super::*;
use crate::Net;
use scx_num::fmath;

const A: [Approach; 2] = [Approach::Above; 2];

/// A clamped knot vector of degree `p` on [lo, hi] with the inner knots `inner`.
fn kv(p: usize, lo: f64, hi: f64, inner: &[f64]) -> KnotVector {
    let mut k = vec![lo; p + 1];
    k.extend_from_slice(inner);
    k.extend(std::iter::repeat_n(hi, p + 1));
    KnotVector::new(p, k).unwrap()
}

/// A polynomial surface on the knots `u`, `v` with the control point `f(i, j)` at row `i`
/// (along u) and column `j`.
fn surface(u: KnotVector, v: KnotVector, f: impl Fn(usize, usize) -> [f64; 3]) -> NurbsSurface<3> {
    let (r, c) = (u.point_count(), v.point_count());
    let pts = (0..r)
        .flat_map(|i| (0..c).map(move |j| (i, j)))
        .map(|(i, j)| f(i, j))
        .collect();
    NurbsSurface::new(u, v, Net::new(r, c, pts).unwrap(), None).unwrap()
}

/// The plane z = 0 over x in [0, 1], y in [0, 1], bilinear: u is x, v is y.
fn plane() -> NurbsSurface<3> {
    surface(kv(1, 0.0, 1.0, &[]), kv(1, 0.0, 1.0, &[]), |i, j| {
        [i as f64, j as f64, 0.0]
    })
}

/// A wavy bicubic patch over x in [1, 2], y in [0, 1] (u is x, v is y): its `u_min` side lies
/// near the plane's `u_max` side, off it and tilted.
fn wavy() -> NurbsSurface<3> {
    let u = kv(3, 0.0, 1.0, &[0.5, 0.75]);
    let v = kv(3, 0.0, 1.0, &[0.3, 0.6]);
    surface(u, v, |i, j| {
        let (x, y) = (1.0 + i as f64 / 4.0, j as f64 / 5.0);
        let z = 0.05
            + 0.2 * x * (1.0 + y) * fmath::sin(0.3 * j as f64)
            + 0.1 * i as f64 * y
            + 0.05 * (i * i) as f64;
        [x + 0.01 * fmath::cos(j as f64), y, z]
    })
}

/// The partials of `s` at `uv`: `S`, `S_u`, `S_v`, `S_uu`.
fn partials(s: &NurbsSurface<3>, uv: [f64; 2]) -> [Vec3; 4] {
    let d = s.jet::<2>(uv, A).unwrap();
    let g = |i, j| Vec3::from_array(d.get(i, j).unwrap());
    [g(0, 0), g(1, 0), g(0, 1), g(2, 0)]
}

/// Many parameters across [lo, hi], ends included.
fn samples(lo: f64, hi: f64) -> impl Iterator<Item = f64> {
    (0..=200).map(move |k| lo + (hi - lo) * f64::from(k) / 200.0)
}

fn how(rows: usize) -> MatchRows {
    MatchRows { rows, blend: 0.5 }
}

#[test]
fn g0_puts_the_boundary_on_the_plane_edge_everywhere() {
    let m = match_boundary(
        &wavy(),
        Boundary::UMin,
        &plane(),
        Boundary::UMax,
        MatchOrder::G0,
        how(1),
    )
    .unwrap();
    assert!(m.before.gap > 0.04);
    assert!(m.after.gap < 1e-14, "{:?}", m.after);
    assert!(matches!(m.basis, Basis::Sampled { owed } if owed == Owed::MatchSeam));
    // the target's edge is the line x = 1, z = 0, y from 0 to 1; a line is in the boundary's
    // spline space, so the interpolant is the line itself
    for v in samples(0.0, 1.0) {
        let [p, ..] = partials(&m.surface, [0.0, v]);
        assert!((p.x - 1.0).abs() < 1e-14 && p.z.abs() < 1e-14, "{v}: {p:?}");
    }
    assert!(m.moved[0] > 0.0 && m.moved[1] == 0.0);
}

#[test]
fn g1_leaves_into_the_plane_everywhere() {
    let m = match_boundary(
        &wavy(),
        Boundary::UMin,
        &plane(),
        Boundary::UMax,
        MatchOrder::G1,
        how(2),
    )
    .unwrap();
    assert!(m.before.angle > 0.1);
    assert!(m.after.angle < 1e-12, "{:?}", m.after);
    for v in samples(0.0, 1.0) {
        let [p, su, sv, _] = partials(&m.surface, [0.0, v]);
        assert!(p.z.abs() < 1e-14);
        // the tangent plane is z = 0: both partials level
        assert!(su.z.abs() < 1e-12 * su.length(), "{v}: {su:?}");
        assert!(sv.z.abs() < 1e-12 * sv.length());
        // and the surface leaves the plane's edge outward (x grows)
        assert!(su.x > 0.0);
    }
}

#[test]
fn g2_has_no_normal_curvature_across_the_plane_everywhere() {
    let m = match_boundary(
        &wavy(),
        Boundary::UMin,
        &plane(),
        Boundary::UMax,
        MatchOrder::G2,
        how(3),
    )
    .unwrap();
    assert!(m.before.curvature > 1e-2, "{:?}", m.before);
    assert!(m.after.curvature < 1e-9, "{:?}", m.after);
    for v in samples(0.0, 1.0) {
        let [_, su, _, suu] = partials(&m.surface, [0.0, v]);
        assert!(su.z.abs() < 1e-12 * su.length());
        // the normal curvature across: S_uu . n / |S_u|^2, the plane's is 0
        assert!(suu.z.abs() < 1e-9 * su.length_squared(), "{v}: {suu:?}");
    }
}

#[test]
fn g2_meets_a_curved_target_at_the_stations() {
    // the parabolic cylinder z = (x - 1)^2 - x over x in [0, 1]: at its x = 1 edge the
    // normal leans and the curvature across is not 0
    let t = surface(kv(2, 0.0, 1.0, &[]), kv(1, 0.0, 1.0, &[]), |i, j| {
        let x = i as f64 / 2.0;
        // control points of z = (x - 1)^2 - x on Bernstein: values at 0, 1/2, 1 of the
        // de Casteljau: b0 = 1, b1 = -1/2 - 1/2 = ... computed below
        let z = [1.0, -0.5, -1.0][i];
        [x, j as f64, z]
    });
    let m = match_boundary(
        &wavy(),
        Boundary::UMin,
        &t,
        Boundary::UMax,
        MatchOrder::G2,
        how(3),
    )
    .unwrap();
    assert!(m.after.gap < 1e-13, "{:?}", m.after);
    assert!(m.after.angle < 1e-11, "{:?}", m.after);
    assert!(m.after.curvature < 1e-8, "{:?}", m.after);
    assert!(m.before.curvature > 10.0 * m.after.curvature + 1e-3);
}

#[test]
fn rows_past_those_that_move_are_kept_bit_for_bit() {
    // no refinement: the surface is cubic both ways with 6 rows, the target bilinear
    let s = wavy();
    for (order, rows) in [
        (MatchOrder::G0, 1),
        (MatchOrder::G0, 2),
        (MatchOrder::G1, 2),
        (MatchOrder::G1, 3),
        (MatchOrder::G2, 3),
    ] {
        let m = match_boundary(
            &s,
            Boundary::UMin,
            &plane(),
            Boundary::UMax,
            order,
            how(rows),
        )
        .unwrap();
        assert_eq!(m.surface.knots(ParamAxis::U), s.knots(ParamAxis::U));
        assert_eq!(m.surface.knots(ParamAxis::V), s.knots(ParamAxis::V));
        for i in rows..s.points().nrows() {
            assert_eq!(
                m.surface.points().row(i),
                s.points().row(i),
                "{order:?} {rows}: row {i}"
            );
        }
        assert_ne!(m.surface.points().row(rows - 1), s.points().row(rows - 1));
    }
}

#[test]
fn blend_zero_moves_only_the_rows_the_order_fixes() {
    let s = wavy();
    let m = match_boundary(
        &s,
        Boundary::UMin,
        &plane(),
        Boundary::UMax,
        MatchOrder::G0,
        MatchRows {
            rows: 3,
            blend: 0.0,
        },
    )
    .unwrap();
    assert_eq!(m.surface.points().row(1), s.points().row(1));
    assert_eq!(m.moved[1], 0.0);
}

#[test]
fn every_side_matches_and_the_turn_round_trips() {
    let s = wavy();
    for side in Boundary::ALL {
        assert_eq!(s.turned(side).unturned(side), s);
        // the target: the surface's own side, offset; matching to it closes the gap
        let t = surface(kv(1, 0.0, 1.0, &[]), kv(1, 0.0, 1.0, &[]), |i, j| {
            let c = |u: f64, v: f64| Vec3::from_array(s.point([u, v], A).unwrap());
            let e = match side {
                Boundary::UMin => [c(0.0, 0.0), c(0.0, 1.0)],
                Boundary::UMax => [c(1.0, 0.0), c(1.0, 1.0)],
                Boundary::VMin => [c(0.0, 0.0), c(1.0, 0.0)],
                Boundary::VMax => [c(0.0, 1.0), c(1.0, 1.0)],
            };
            let p = if j == 0 { e[0] } else { e[1] };
            (p + Vec3::new(0.0, 0.0, 0.3) * i as f64 - Vec3::new(0.0, 0.0, 0.02)).to_array()
        });
        let m = match_boundary(&s, side, &t, Boundary::UMin, MatchOrder::G0, how(1)).unwrap();
        assert!(
            m.before.gap > 0.0 && m.after.gap < 1e-14,
            "{side}: {:?}",
            m.after
        );
        // the side opposite did not move
        let far = side.opposite();
        assert_eq!(
            s.turned(far).points().row(0),
            m.surface.turned(far).points().row(0),
            "{side}"
        );
    }
}

#[test]
fn a_target_running_against_the_boundary_is_paired_end_to_end() {
    // the plane with v running from y = 1 to y = 0
    let t = plane().reversed(ParamAxis::V);
    let m = match_boundary(
        &wavy(),
        Boundary::UMin,
        &t,
        Boundary::UMax,
        MatchOrder::G1,
        how(2),
    )
    .unwrap();
    assert!(
        m.after.gap < 1e-14 && m.after.angle < 1e-12,
        "{:?}",
        m.after
    );
    let [p, ..] = partials(&m.surface, [0.0, 0.0]);
    assert!(p.y.abs() < 1e-14, "{p:?}");
}

#[test]
fn refinement_carries_a_finer_target_exactly() {
    // the surface is quadratic along its boundary with no inner knots; the target's edge is a
    // cubic with inner knots: elevation and insertion put it in the boundary's space
    let s = surface(kv(2, 0.0, 1.0, &[]), kv(2, 0.0, 1.0, &[]), |i, j| {
        [1.0 + i as f64 / 2.0, j as f64 / 2.0, 0.1 * (i + j) as f64]
    });
    let t = surface(
        kv(1, 0.0, 1.0, &[]),
        kv(3, 0.0, 1.0, &[0.25, 0.5]),
        |i, j| [i as f64, j as f64 / 5.0, 0.1 * ((j * 7) % 3) as f64],
    );
    let m = match_boundary(
        &s,
        Boundary::UMin,
        &t,
        Boundary::UMax,
        MatchOrder::G0,
        how(1),
    )
    .unwrap();
    assert_eq!(m.surface.degree(ParamAxis::V), 3);
    for v in samples(0.0, 1.0) {
        let got = Vec3::from_array(m.surface.point([0.0, v], A).unwrap());
        let want = Vec3::from_array(t.point([1.0, v], A).unwrap());
        assert!((got - want).length() < 1e-13, "{v}: {got:?} {want:?}");
    }
}

#[test]
fn halving_gives_the_rows_that_must_stay() {
    // a 2-row (degree 1) surface: G1 raises across to degree 2 and halves to 4 rows
    let s = surface(kv(1, 0.0, 1.0, &[]), kv(2, 0.0, 1.0, &[]), |i, j| {
        [1.0 + i as f64, j as f64 / 2.0, 0.2 * i as f64 + 0.05]
    });
    let m = match_boundary(
        &s,
        Boundary::UMin,
        &plane(),
        Boundary::UMax,
        MatchOrder::G1,
        how(2),
    )
    .unwrap();
    assert!(m.surface.points().nrows() >= 4);
    assert!(
        m.after.gap < 1e-14 && m.after.angle < 1e-12,
        "{:?}",
        m.after
    );
    // the far side is where it was
    for v in samples(0.0, 1.0) {
        let a = s.point([1.0, v], A).unwrap();
        let b = m.surface.point([1.0, v], A).unwrap();
        assert!((Vec3::from_array(a) - Vec3::from_array(b)).length() < 1e-14);
    }
}

#[test]
fn mirror_g1_is_square_to_the_plane_everywhere() {
    let s = wavy();
    // the plane x = 1, the wavy patch's u_min side near it
    let m = match_plane(
        &s,
        Boundary::UMin,
        [1.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        MatchOrder::G1,
        how(2),
    )
    .unwrap();
    assert_eq!(m.basis, Basis::Measured);
    assert!(
        m.after.gap < 1e-14 && m.after.angle < 1e-12,
        "{:?}",
        m.after
    );
    assert!(m.after.curvature < 1e-9, "{:?}", m.after);
    for v in samples(0.0, 1.0) {
        let [p, su, ..] = partials(&m.surface, [0.0, v]);
        assert!((p.x - 1.0).abs() < 1e-14);
        // S_u along the plane's normal: square to the plane
        assert!(
            su.cross(Vec3::new(1.0, 0.0, 0.0)).length() < 1e-12 * su.length(),
            "{v}: {su:?}"
        );
    }
    let g0 = match_plane(
        &s,
        Boundary::UMin,
        [1.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        MatchOrder::G0,
        how(1),
    )
    .unwrap();
    assert!(g0.after.gap < 1e-14 && g0.before.gap > 0.0);
}

#[test]
fn refusals() {
    let (s, t) = (wavy(), plane());
    let go = |o, h| match_boundary(&s, Boundary::UMin, &t, Boundary::UMax, o, h).unwrap_err();
    assert_eq!(
        go(MatchOrder::G0, how(0)),
        MatchError::Rows { rows: 0, needed: 1 }
    );
    assert_eq!(
        go(MatchOrder::G0, how(4)),
        MatchError::Rows { rows: 4, needed: 1 }
    );
    assert_eq!(
        go(MatchOrder::G1, how(1)),
        MatchError::Rows { rows: 1, needed: 2 }
    );
    assert_eq!(
        go(MatchOrder::G2, how(2)),
        MatchError::Rows { rows: 2, needed: 3 }
    );
    for blend in [-0.1, 1.5, f64::NAN] {
        let e = go(MatchOrder::G0, MatchRows { rows: 1, blend });
        assert_eq!(e.name(), "match_blend");
        assert_eq!(e.kind(), ErrorKind::Refused);
    }
    let w = Net::new(
        s.points().nrows(),
        s.points().ncols(),
        vec![1.0; s.points().points().len()],
    )
    .unwrap();
    let r = NurbsSurface::new(
        s.knot_vector(ParamAxis::U).clone(),
        s.knot_vector(ParamAxis::V).clone(),
        s.points().clone(),
        Some(w),
    )
    .unwrap();
    assert_eq!(
        match_boundary(
            &r,
            Boundary::UMin,
            &t,
            Boundary::UMax,
            MatchOrder::G0,
            how(1)
        )
        .unwrap_err(),
        MatchError::Rational
    );
    assert_eq!(
        match_boundary(
            &s,
            Boundary::UMin,
            &r,
            Boundary::UMax,
            MatchOrder::G0,
            how(1)
        )
        .unwrap_err(),
        MatchError::Rational
    );
    // a target whose edge is a point
    let pt = surface(kv(1, 0.0, 1.0, &[]), kv(1, 0.0, 1.0, &[]), |i, _| {
        [i as f64, 0.0, 0.0]
    });
    let e = match_boundary(
        &s,
        Boundary::UMin,
        &pt,
        Boundary::UMax,
        MatchOrder::G0,
        how(1),
    )
    .unwrap_err();
    assert!(
        matches!(
            e,
            MatchError::TargetEdgeDegenerate | MatchError::TargetNoTangentPlane { .. }
        ),
        "{e:?}"
    );
    // the mirror: no normal, and a boundary leaving to both sides
    assert_eq!(
        match_plane(
            &s,
            Boundary::UMin,
            [1.0; 3],
            [0.0; 3],
            MatchOrder::G1,
            how(2)
        )
        .unwrap_err(),
        MatchError::NoNormal
    );
    assert_eq!(
        match_plane(
            &s,
            Boundary::UMin,
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            MatchOrder::G1,
            how(2)
        )
        .unwrap_err(),
        MatchError::NotOneSide
    );
    assert_eq!(
        match_plane(
            &s,
            Boundary::UMin,
            [1.0; 3],
            [1.0, 0.0, 0.0],
            MatchOrder::G2,
            how(1)
        )
        .unwrap_err(),
        MatchError::Rows { rows: 1, needed: 2 }
    );
}
