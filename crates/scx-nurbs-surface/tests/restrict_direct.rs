// Written for solidcorex. Apache-2.0.
//! The direct-factor restriction of a surface (`NurbsSurface::restrict_direct`): the pin's
//! `form_fill::rechart::chart::restricted`, which cuts each row of the net along u, then
//! along v, with `eval::pcurve::segment_guide` (`insert_guide_knot`, PF1828).
//!
//! - Truth: a surface whose u lines are the rational line from `(1, 0, v)` (weight `1e12`)
//!   to `(2, 0, v)` (weight 1), cut a few ulps from its light end, keeps the cut's point at
//!   the closed form `x = (b 1e12 + 2 (1 - b)) / (b 1e12 + 1 - b)`, `b = (2 - t) / 3`, as the
//!   curve test `a_direct_trim_or_insertion_a_few_ulps_from_a_heavy_line_s_end_stays_on_the_line`
//!   checks for one line.
//! - The pin's route: a rational bicubic restricted to a box is, line by line, the line cut
//!   with `NurbsCurve::trimmed_direct` along u and then along v, bit for bit.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

fn kv(p: usize, k: &[f64]) -> KnotVector {
    KnotVector::new(p, k.to_vec()).unwrap()
}

#[test]
fn a_direct_restriction_a_few_ulps_from_a_heavy_end_stays_on_the_line() {
    // Rows run along u: row 0 is the heavy end, row 1 the light one.
    let s = NurbsSurface::<3>::new(
        kv(1, &[-1., -1., 2., 2.]),
        kv(1, &[0., 0., 1., 1.]),
        Net::new(
            2,
            2,
            vec![[1., 0., 0.], [1., 0., 1.], [2., 0., 0.], [2., 0., 1.]],
        )
        .unwrap(),
        Some(Net::new(2, 2, vec![1e12, 1e12, 1., 1.]).unwrap()),
    )
    .unwrap();
    for ulps in [1.0, 2.0, 100.0, 1e6] {
        let tiny = 2.0 - ulps * f64::EPSILON;
        let beta = ulps * f64::EPSILON / 3.0;
        let want = (beta * 1e12 + 2.0 * (1.0 - beta)) / (beta * 1e12 + (1.0 - beta));
        let r = s
            .restrict_direct(&Extent2d::from_bounds(-1., 0., tiny, 1.).unwrap())
            .unwrap();
        assert_eq!(r.knots(ParamAxis::U), &[-1., -1., tiny, tiny]);
        for v in [0.0, 0.25, 1.0] {
            let got = r
                .point([tiny, v], [Approach::Below, Approach::Below])
                .unwrap();
            assert!(
                (got[0] - want).abs() <= 1e-9 && got[1] == 0.0 && (got[2] - v).abs() <= 1e-15,
                "{ulps} ulps, v {v}: the restriction is at {got:?}, the line at ({want}, 0, {v})"
            );
        }
    }
}

/// A rational bicubic of two spans each way, with uneven weights.
fn bicubic() -> NurbsSurface<3> {
    let (nu, nv) = (5, 5);
    let mut pts = Vec::new();
    let mut ws = Vec::new();
    for i in 0..nu {
        for j in 0..nv {
            let (x, y) = (i as f64, j as f64);
            pts.push([x, y, (0.7 * x).sin() + 0.3 * y * y - 0.1 * x * y]);
            ws.push(1.0 + 0.4 * ((i * 3 + j * 7) % 5) as f64);
        }
    }
    NurbsSurface::<3>::new(
        kv(3, &[0., 0., 0., 0., 0.4, 1., 1., 1., 1.]),
        kv(3, &[0., 0., 0., 0., 0.55, 1., 1., 1., 1.]),
        Net::new(nu, nv, pts).unwrap(),
        Some(Net::new(nu, nv, ws).unwrap()),
    )
    .unwrap()
}

/// The lines of `s` along `axis` as curves on their homogeneous points: along u, the column
/// `j` of the net for each `j`.
fn lines(s: &NurbsSurface<3>, axis: ParamAxis) -> Vec<NurbsCurve<3>> {
    let (p, w) = (s.weighted_points().unwrap(), s.weights().unwrap());
    let (nu, nv) = (
        s.knots(ParamAxis::U).len() - 4,
        s.knots(ParamAxis::V).len() - 4,
    );
    let (count, len) = match axis {
        ParamAxis::U => (nv, nu),
        ParamAxis::V => (nu, nv),
    };
    let at = |line: usize, k: usize| match axis {
        ParamAxis::U => (k, line),
        ParamAxis::V => (line, k),
    };
    (0..count)
        .map(|line| {
            let (pts, ws): (Vec<_>, Vec<_>) = (0..len)
                .map(|k| {
                    let (i, j) = at(line, k);
                    (*p.get(i, j).unwrap(), *w.get(i, j).unwrap())
                })
                .unzip();
            NurbsCurve::<3>::from_homogeneous(kv(3, s.knots(axis)), pts, ws).unwrap()
        })
        .collect()
}

#[test]
fn a_direct_restriction_is_each_line_trimmed_direct_along_u_then_v() {
    let s = bicubic();
    for [u0, v0, u1, v1] in [
        [0.1, 0.2, 0.7, 0.9],
        [0.0, 0.3, 0.4, 1.0],
        [0.4, 0.0, 1.0, 0.55],
        [0.25, 0.6, 0.3, 0.65],
    ] {
        let r = s
            .restrict_direct(&Extent2d::from_bounds(u0, v0, u1, v1).unwrap())
            .unwrap();
        // Along u: each column cut to [u0, u1]; rebuild the net, then each row cut to [v0, v1].
        let cut_u: Vec<_> = lines(&s, ParamAxis::U)
            .iter()
            .map(|c| c.trimmed_direct(Extent1d::new(u0, u1).unwrap()).unwrap())
            .collect();
        let nu = cut_u[0].points().len();
        let nv = cut_u.len();
        let mut pts = Vec::new();
        let mut ws = Vec::new();
        for i in 0..nu {
            for c in &cut_u {
                pts.push(c.weighted_points().unwrap()[i]);
                ws.push(c.weights().unwrap()[i]);
            }
        }
        let mid = NurbsSurface::<3>::from_homogeneous(
            kv(3, cut_u[0].knots()),
            kv(3, s.knots(ParamAxis::V)),
            Net::new(nu, nv, pts).unwrap(),
            Net::new(nu, nv, ws).unwrap(),
        )
        .unwrap();
        let cut_v: Vec<_> = lines(&mid, ParamAxis::V)
            .iter()
            .map(|c| c.trimmed_direct(Extent1d::new(v0, v1).unwrap()).unwrap())
            .collect();
        assert_eq!(r.knots(ParamAxis::U), cut_u[0].knots());
        assert_eq!(r.knots(ParamAxis::V), cut_v[0].knots());
        for (i, c) in cut_v.iter().enumerate() {
            for (j, q) in c.weighted_points().unwrap().iter().enumerate() {
                assert_eq!(
                    r.weighted_points().unwrap().get(i, j),
                    Some(q),
                    "box {u0} {v0} {u1} {v1} at {i} {j}"
                );
                assert_eq!(r.points().get(i, j), c.points().get(j));
                assert_eq!(
                    r.weights().unwrap().get(i, j),
                    c.weights().unwrap().get(j),
                    "box {u0} {v0} {u1} {v1} weight at {i} {j}"
                );
            }
        }
        // The same surface on the box: within rounding of the source.
        for u in [u0, (u0 + u1) / 2.0, u1] {
            for v in [v0, (v0 + v1) / 2.0, v1] {
                let side = [Approach::Below, Approach::Below];
                let (a, b) = (
                    r.point([u, v], side).unwrap(),
                    s.point([u, v], side).unwrap(),
                );
                let d = (0..3).map(|k| (a[k] - b[k]).abs()).fold(0.0, f64::max);
                assert!(d <= 1e-12, "box {u0} {v0} {u1} {v1} at ({u}, {v}): {d}");
            }
        }
    }
}

#[test]
fn a_direct_restriction_refuses_as_the_restriction_does() {
    let s = bicubic();
    for b in [
        Extent2d::from_bounds(-0.1, 0., 0.5, 1.).unwrap(),
        Extent2d::from_bounds(0.2, 0.3, 0.2, 0.9).unwrap(),
    ] {
        assert_eq!(
            s.restrict_direct(&b).unwrap_err(),
            s.restrict(&b).unwrap_err()
        );
    }
    let whole = Extent2d::from_bounds(0., 0., 1., 1.).unwrap();
    assert_eq!(s.restrict_direct(&whole).unwrap(), s);
}
