// Written for solidcorex. Apache-2.0.
//! A plane against a NURBS face whose net lies on one side of it (row `PF1502`, rig 2903's
//! rim round: the corner patches against the floor they leave tangentially).
//!
//! With positive weights a NURBS surface's point is a convex combination of its control
//! points, so its height over a plane is `h(u, v) = sum N_i(u) M_j(v) w_ij h_ij / sum N M w`,
//! `h_ij` the control points' heights. Where every `h_ij >= 0` (each sign found exactly, in
//! expansions, on the surface's own homogeneous points), `h >= 0` everywhere, and
//! `h(u, v) = 0` only where every control of positive height has a zero basis product there. Take the controls row by row across one parameter
//! (`k` its index along that parameter, `p` its degree, clamped knots, no interior knot past
//! multiplicity `p`): if every control of every row `k >= m` has positive height for some
//! `m <= p`, then at any parameter past the domain's low end some row `k >= m` has a basis
//! function positive there (their supports' interiors cover `(t_m, t_end)` and `t_m` is the
//! low end), and some control of that row has a positive basis product (the other
//! parameter's functions sum to one), so `h > 0`. The plane then meets the surface only on
//! the domain's low side in that parameter (likewise for the high side, rows `k <= last -
//! m`, and for `h <= 0`).
//!
//! A point of the face on its domain's side lies on the side of the face's uv box, so on
//! the face's boundary: no point of both faces lies deeper than nothing into this one, and
//! the pair holds no crossing. Exact, and decided from the nets before anything is asked.

use scx_num::expansion::Expansion;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Plane, Surface};

/// Whether the plane of one of `a`, `b` meets the other, a NURBS surface, only on sides of
/// its domain (module doc); false for any other pair of kinds.
pub(super) fn meets_on_sides_only(a: &Surface, b: &Surface) -> bool {
    match (a, b) {
        (Surface::Plane(p), Surface::Nurbs(n)) | (Surface::Nurbs(n), Surface::Plane(p)) => {
            on_sides(p, n)
        }
        _ => false,
    }
}

fn on_sides(plane: &Plane, n: &NurbsSurface<3>) -> bool {
    if !q_finite(n) {
        return false;
    }
    let f = plane.frame();
    let (o, z) = (f.origin(), f.z().as_vec());
    let (o, z) = ([o.x, o.y, o.z], [z.x, z.y, z.z]);
    let pts = n.points();
    let (rows, cols) = (pts.nrows(), pts.ncols());
    // Each control's height sign over the plane, exactly: `(w P - w O) . z` on the surface's
    // own homogeneous points where it is rational (`w > 0` required), `(P - O) . z` where not.
    let mut sign = Vec::with_capacity(rows * cols);
    match (n.weighted_points(), n.weights()) {
        (Some(wp), Some(w)) => {
            for (q, &w) in wp.rows().flatten().zip(w.rows().flatten()) {
                if w.is_nan() || w <= 0.0 {
                    return false;
                }
                let mut h = Expansion::default();
                for ((&qk, &ok), &zk) in q.iter().zip(&o).zip(&z) {
                    let d = Expansion::of(qk).sub(&Expansion::of(w).mul(&Expansion::of(ok)));
                    h = h.add(&d.mul(&Expansion::of(zk)));
                }
                sign.push(h.sign());
            }
        }
        _ => {
            for q in pts.rows().flatten() {
                let mut h = Expansion::default();
                for ((&qk, &ok), &zk) in q.iter().zip(&o).zip(&z) {
                    h = h.add(&Expansion::difference(qk, ok).mul(&Expansion::of(zk)));
                }
                sign.push(h.sign());
            }
        }
    }
    if sign.len() != rows * cols {
        return false;
    }
    [1, -1].into_iter().any(|way| {
        if sign.iter().any(|&x| x * way < 0) {
            return false;
        }
        let positive = |i: usize, j: usize| sign.get(i * cols + j).is_some_and(|&x| x * way > 0);
        // Row `k` along the u parameter is the controls `[k][*]`; along v, `[*][k]`.
        let full_u = |k: usize| (0..cols).all(|j| positive(k, j));
        let full_v = |k: usize| (0..rows).all(|i| positive(i, k));
        side(n.knot_vector(ParamAxis::U), rows, full_u)
            || side(n.knot_vector(ParamAxis::V), cols, full_v)
    })
}

/// Whether every control coordinate (and weight) is finite, which the exact signs need.
fn q_finite(n: &NurbsSurface<3>) -> bool {
    n.points()
        .rows()
        .flatten()
        .all(|q| q.iter().all(|x| x.is_finite()))
        && n.weighted_points()
            .is_none_or(|wp| wp.rows().flatten().all(|q| q.iter().all(|x| x.is_finite())))
}

/// Whether the rows along one parameter (`count` of them, on `knots`) leave the plane only
/// the domain's low or high side (module doc): every row from some `m <= p` up, or down to
/// `count - 1 - m`, is wholly of positive height.
fn side(knots: &KnotVector, count: usize, full: impl Fn(usize) -> bool) -> bool {
    let p = knots.degree();
    if !knots.is_clamped() || knots.check_continuous().is_err() || count <= p {
        return false;
    }
    let low = (p.min(count - 1)..count).all(&full);
    let high = (0..count - p).all(&full);
    low || high
}

#[cfg(test)]
mod tests {
    //! Closed forms: a rational biquadratic round leaving the floor `z = 3` tangentially
    //! (rig 2903's corner patch) meets it only on its low `v` side; the same patch pressed
    //! through the floor by 0.1 does not; a trough touching the floor along its middle
    //! (`z = 3 + (2u - 1)^2`, whose middle controls lie below it) is not decided.
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;

    use super::*;
    use scx_num::frame::Frame;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs_surface::Net;

    fn floor() -> Surface {
        Surface::Plane(Plane::new(
            Frame::new(
                Point3::new(0.0, 0.0, 3.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        ))
    }

    /// 2903's corner round F0 (rows along u, columns along v), lowered by `dz`.
    fn corner(dz: f64) -> Surface {
        let r = core::f64::consts::FRAC_1_SQRT_2;
        let pts = vec![
            [54.0, 36.0, 3.0],
            [54.0, 37.0, 3.0],
            [54.0, 37.0, 4.0],
            [56.0, 36.0, 3.0],
            [57.0, 37.0, 3.0],
            [57.0, 37.0, 4.0],
            [56.0, 34.0, 3.0],
            [57.0, 34.0, 3.0],
            [57.0, 34.0, 4.0],
        ]
        .into_iter()
        .map(|[x, y, z]| [x, y, z - dz])
        .collect();
        let w = vec![1.0, r, 1.0, r, 0.5, r, 1.0, r, 1.0];
        let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(
                k(),
                k(),
                Net::new(3, 3, pts).unwrap(),
                Some(Net::new(3, 3, w).unwrap()),
            )
            .unwrap(),
        ))
    }

    #[test]
    fn a_round_leaving_a_floor_tangentially_meets_it_only_on_its_side() {
        assert!(meets_on_sides_only(&floor(), &corner(0.0)));
        assert!(meets_on_sides_only(&corner(0.0), &floor()));
        assert!(!meets_on_sides_only(&floor(), &corner(0.1)));
    }

    #[test]
    fn a_trough_touching_a_floor_inside_its_domain_is_not_decided() {
        let mut pts = Vec::new();
        for (x, z) in [(0.0, 4.0), (1.0, 2.0), (2.0, 4.0)] {
            for y in [0.0, 1.0, 2.0] {
                pts.push([x, y, z]);
            }
        }
        let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let trough = Surface::Nurbs(Arc::new(
            NurbsSurface::new(k(), k(), Net::new(3, 3, pts).unwrap(), None).unwrap(),
        ));
        assert!(!meets_on_sides_only(&floor(), &trough));
    }
}
