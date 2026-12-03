// Written for solidcorex. Apache-2.0.
//! A NURBS support's point over a ring, by de Boor's triangle in difference form: each
//! step `d[i-1] + alpha (d[i] - d[i-1])`, along `v` for each row of the piece's net, then
//! along `u`, in homogeneous points, divided by the weight at the end.
//!
//! The series certificate needs it ([`super::surface_series`]). The basis-sum form
//! (`Σ N_i(u) Σ_j N_j(v) P_ij`, `NurbsSurface::point_over`) encloses each basis function
//! apart, so over a run whose parameters sweep a share `s` of the span the sum of the
//! basis values holds `[1 - 2s, 1 + 2s]` where it is 1: the enclosure widens by the
//! points' size times that share, wherever the piece lies, and a support far from the
//! origin, or a rational one (whose weight sum widens apart from its points'), loses its
//! normal. In difference form the width is the share times the points' differences, the
//! piece's own variation: equal points (a ruled or extruded direction, an equal weight)
//! give no width at all (research 80, `BL8n` decision 2).

use scx_num::ring::Ring;
use scx_num::vector2d::Point2;
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

/// de Boor's triangle on span `span` of `kv` at `t` over the homogeneous points `d` (the
/// span's `p + 1`, overwritten), in difference form: the point at `t`.
fn de_boor<T: Ring>(kv: &KnotVector, span: usize, t: T, d: &mut [[T; 4]]) -> Option<[T; 4]> {
    let p = kv.degree();
    let k = kv.knots();
    let first = span.checked_sub(p)?;
    for r in 1..=p {
        for i in (r..=p).rev() {
            let lo = T::lift(*k.get(first + i)?);
            let hi = T::lift(*k.get(span + 1 + i - r)?);
            let alpha = (t - lo) / (hi - lo);
            let prev = *d.get(i - 1)?;
            let cur = d.get_mut(i)?;
            for (c, &b) in cur.iter_mut().zip(&prev) {
                *c = b + alpha * (*c - b);
            }
        }
    }
    d.get(p).copied()
}

/// The point of `n`'s piece holding `home` at `(u, v)`, the piece's polynomial continued
/// past it; `None` where the net does not hold the piece's points.
///
/// The triangle runs about the piece's point at `home`, `c` (`w (P - c)`, formed in the
/// ring, and `c` added back to the quotient): a rational piece's quotient `x / w` over a
/// range encloses each coordinate with the weight's width times the coordinate's size, so
/// about the world's origin a piece far from it was enclosed that many times wider than its
/// own variation, and every coefficient of a series through it more so (row `SD1b`).
pub(super) fn point<T: Ring>(n: &NurbsSurface<3>, home: Point2, u: T, v: T) -> Option<[T; 3]> {
    let c = point_about::<f64>(n, home, home.x, home.y, [0.0; 3])?;
    point_about(n, home, u, v, c)
}

/// [`point`] with the triangle run about `c`.
fn point_about<T: Ring>(
    n: &NurbsSurface<3>,
    home: Point2,
    u: T,
    v: T,
    c: [f64; 3],
) -> Option<[T; 3]> {
    let (ku, kv) = (n.knot_vector(ParamAxis::U), n.knot_vector(ParamAxis::V));
    let su = ku.span(home.x, Approach::Above).ok()?;
    let sv = kv.span(home.y, Approach::Above).ok()?;
    let (p, q) = (ku.degree(), kv.degree());
    let (i0, j0) = (su.checked_sub(p)?, sv.checked_sub(q)?);
    let homog = |i: usize, j: usize| -> Option<[T; 4]> {
        let (xyz, w) = if let (Some(wp), Some(w)) = (n.weighted_points(), n.weights()) {
            (*wp.get(i, j)?, *w.get(i, j)?)
        } else {
            (*n.points().get(i, j)?, 1.0)
        };
        let w = T::lift(w);
        let [x, y, z] = core::array::from_fn(|k| {
            T::lift(xyz.get(k).copied().unwrap_or(f64::NAN))
                - w * T::lift(c.get(k).copied().unwrap_or(f64::NAN))
        });
        Some([x, y, z, w])
    };
    let mut rows = Vec::with_capacity(p + 1);
    let mut column = Vec::with_capacity(q + 1);
    for i in 0..=p {
        column.clear();
        for j in 0..=q {
            column.push(homog(i0 + i, j0 + j)?);
        }
        rows.push(de_boor(kv, sv, v, &mut column)?);
    }
    let [x, y, z, w] = de_boor(ku, su, u, &mut rows)?;
    let [cx, cy, cz] = c.map(T::lift);
    Some(if n.weights().is_some() {
        [x / w + cx, y / w + cy, z / w + cz]
    } else {
        [x + cx, y + cy, z + cz]
    })
}
