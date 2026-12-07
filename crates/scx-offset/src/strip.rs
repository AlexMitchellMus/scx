// Written for solidcorex. Apache-2.0.
//! Plane strips an inward shell eliminates: the pin's `offset_executive::eliminated_strip`
//! (row PF1869), decided up front from three planes.
//!
//! A plane face P of one loop of four edges, each shared with one other face, has two opposite
//! edges (its rails) on plane faces N1 and N2, both convex, the three planes parallel to one
//! direction: a chamfer between N1 and N2. Inset by d, P' is bounded by the lines P' ∩ N1' and
//! P' ∩ N2', which move towards each other at a constant rate; past the distance where they
//! meet no point of P' lies between them and P' is empty (the edge event of the straight
//! skeleton: Aichholzer et al. 1995; Barequet et al. 2008). N1' and N2' then meet directly, as
//! they would had the edge between N1 and N2 never been chamfered.
//!
//! With unit outward normals n = a n1 + b n2, P is a chamfer of the wedge of N1 and N2 only
//! where a > 0 and b > 0. The ridge N1' ∩ N2' stands
//! `h(d) = a n1 · (o1 - o) + b n2 · (o2 - o) - d (a + b - 1)` outside P' (o, o1, o2 points of
//! P, N1, N2), the same all along the ridge; the strip is eliminated where h(d) is at most the
//! body's tolerance. The rails are convex where each lies inside the other neighbour's
//! material half-space. N1 and N2 must not be parallel within the tangency angle (a rib's
//! top: the walls meet across the rib, not this event).
//!
//! The strip then joins the shell's dropped faces ([`crate::drop`]): the cavity is the offset
//! of the body with the strip deleted, N1 and N2 extended to meet. The pin mates the rails'
//! offsets across the strip in its executive; deleting the face before the offset is the same
//! body.

use std::collections::BTreeSet;

use scx_brep::{Brep, EdgeId, FaceId};
use scx_local::TANGENT_ANGLE;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

use crate::extinct::{Halfspace, plane_of};

/// The pin's `gamma(64)` (Higham's `γ_n = n u / (1 - n u)`): the bound on the triple product of
/// three unit normals parallel to one direction, rounding only.
fn gamma_64() -> f64 {
    let nu = 64.0 * f64::EPSILON / 2.0;
    nu / (1.0 - nu)
}

/// The faces of `asks` that are plane strips eliminated by their inward offset (module docs).
pub(crate) fn eliminated(body: &Brep, asks: &[(FaceId, Length)]) -> BTreeSet<FaceId> {
    let tol = body.resolution().xsect().mm();
    let asked: BTreeSet<FaceId> = asks.iter().map(|&(f, _)| f).collect();
    asks.iter()
        .filter(|&&(_, along)| along.mm() < 0.0)
        .filter(|&&(f, along)| rails(body, f, -along.mm(), tol, &asked).is_some())
        .map(|&(f, _)| f)
        .collect()
}

/// The face beyond edge `e` of face `p`: its one other fin's face.
fn neighbour(body: &Brep, p: FaceId, e: EdgeId) -> Option<FaceId> {
    let edge = body.edge(e)?;
    if edge.fins().len() != 2 {
        return None;
    }
    let mut other = edge.fins().map(|n| n.face).filter(|&f| f != p);
    let f = other.next()?;
    other.next().is_none().then_some(f)
}

/// The two rails of plane face `p` where its inset by `d` is empty between them; `None` for
/// any other face. `moved` are the faces the offset moves (a neighbour left in place is no
/// rail).
fn rails(
    body: &Brep,
    p: FaceId,
    d: f64,
    tol: f64,
    moved: &BTreeSet<FaceId>,
) -> Option<[EdgeId; 2]> {
    let strip = plane_of(body, p)?;
    let face = body.face(p)?;
    let mut loops = face.loops();
    let lp = loops.next()?;
    if loops.next().is_some() {
        return None;
    }
    let edges: Vec<EdgeId> = lp.uses().map(|u| u.edge().id()).collect();
    let [e0, e1, e2, e3] = edges.as_slice() else {
        return None;
    };
    if edges.iter().any(|&e| neighbour(body, p, e).is_none()) {
        return None;
    }
    let parallel = scx_num::fmath::sin(TANGENT_ANGLE);
    for (ea, eb) in [(*e0, *e2), (*e1, *e3)] {
        let (Some(f1), Some(f2)) = (neighbour(body, p, ea), neighbour(body, p, eb)) else {
            continue;
        };
        if ea == eb || f1 == f2 || !moved.contains(&f1) || !moved.contains(&f2) {
            continue;
        }
        let (Some(n1), Some(n2)) = (plane_of(body, f1), plane_of(body, f2)) else {
            continue;
        };
        let across = n1.outward.cross(n2.outward);
        if strip.outward.dot(across).abs() > gamma_64() || across.length() <= parallel {
            continue;
        }
        // the rails are no tangent sectors: the strip is not tangent to either neighbour
        if strip.outward.cross(n1.outward).length() <= parallel
            || strip.outward.cross(n2.outward).length() <= parallel
        {
            continue;
        }
        let (Some(rail_1), Some(rail_2), Some(ridge)) = (
            rail_from(strip, n1, n2),
            rail_from(strip, n2, n1),
            ridge_outside(strip, n1, n2, d),
        ) else {
            continue;
        };
        if rail_1 < -tol && rail_2 < -tol && ridge <= tol {
            return Some([ea, eb]);
        }
    }
    None
}

/// A point of the line where planes `a` and `b` meet; `None` where they are parallel.
fn meet(a: Halfspace, b: Halfspace) -> Option<Point3> {
    let c = a.outward.dot(b.outward);
    let den = 1.0 - c * c;
    if den <= 0.0 {
        return None;
    }
    let ha = a.outward.dot(a.origin - Point3::ORIGIN);
    let hb = b.outward.dot(b.origin - Point3::ORIGIN);
    let ka = (ha - hb * c) / den;
    let kb = (hb - ha * c) / den;
    let v: Vec3 = a.outward * ka + b.outward * kb;
    let x = Point3::ORIGIN + v;
    [x.x, x.y, x.z].into_iter().all(f64::is_finite).then_some(x)
}

/// Where the rail of `p` on `near` stands from `far`: the signed distance of the line
/// P ∩ `near` from `far`'s plane, negative on its material side.
fn rail_from(p: Halfspace, near: Halfspace, far: Halfspace) -> Option<f64> {
    let x = meet(p, near)?;
    let h = far.outward.dot(x - far.origin);
    h.is_finite().then_some(h)
}

/// `h(d)` of the module docs: how far the ridge of the insets by `d` of `n1` and `n2` stands
/// outside the inset of `p`, negative on its material side. `None` where `n1` and `n2` are
/// parallel, where `p`'s normal is not strictly between theirs, or the value is not finite.
fn ridge_outside(p: Halfspace, n1: Halfspace, n2: Halfspace, d: f64) -> Option<f64> {
    let c = n1.outward.dot(n2.outward);
    let den = 1.0 - c * c;
    if den <= 0.0 {
        return None;
    }
    let (m1, m2) = (p.outward.dot(n1.outward), p.outward.dot(n2.outward));
    let a = (m1 - c * m2) / den;
    let b = (m2 - c * m1) / den;
    if a <= 0.0 || b <= 0.0 {
        return None;
    }
    let h = a * n1.outward.dot(n1.origin - p.origin) + b * n2.outward.dot(n2.origin - p.origin)
        - d * (a + b - 1.0);
    h.is_finite().then_some(h)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::{Halfspace, rail_from, ridge_outside};
    use scx_num::vector3d::{Point3, Vec3};

    fn hs(o: [f64; 3], n: [f64; 3]) -> Halfspace {
        Halfspace {
            origin: Point3::new(o[0], o[1], o[2]),
            outward: Vec3::new(n[0], n[1], n[2]),
        }
    }

    /// The pin's `a_chamfers_ridge_reaches_its_inset_where_the_strip_closes`: a 0.5 chamfer
    /// between the wall x = 0 and the top z = 0; each rail 0.5 inside the other face; the ridge
    /// 0.5 / √2 - d (√2 - 1) outside the inset chamfer.
    #[test]
    fn a_chamfers_ridge_reaches_its_inset_where_the_strip_closes() {
        let s = std::f64::consts::FRAC_1_SQRT_2;
        let strip = hs([0.25, 3.0, -0.25], [-s, 0.0, s]);
        let wall = hs([0.0, 1.0, -4.0], [-1.0, 0.0, 0.0]);
        let top = hs([7.0, -2.0, 0.0], [0.0, 0.0, 1.0]);
        for (near, far) in [(wall, top), (top, wall)] {
            let got = rail_from(strip, near, far).unwrap();
            assert!((got + 0.5).abs() < 1e-14, "{got}");
        }
        let closes = 0.5 / (2.0 - std::f64::consts::SQRT_2);
        for d in [0.0, 0.5, closes, 1.0, 2.0] {
            let want = 0.5 * s - d * (std::f64::consts::SQRT_2 - 1.0);
            for (n1, n2) in [(wall, top), (top, wall)] {
                let got = ridge_outside(strip, n1, n2, d).unwrap();
                assert!((got - want).abs() < 1e-14, "{d}: {got} {want}");
            }
        }
    }

    /// The pin's `a_ridge_far_outside_a_strip_between_nearly_parallel_faces_is_measured_as_such`.
    #[test]
    fn a_ridge_far_outside_a_strip_between_nearly_parallel_faces_is_measured_as_such() {
        let (c, s) = (9999.0 / 10001.0, 200.0 / 10001.0);
        let strip = hs([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
        let left = hs([-1.0, 0.0, 0.0], [-c, 0.0, s]);
        let right = hs([1.0, 0.0, 0.0], [c, 0.0, s]);
        let tau = 1e-6;
        let d = (c - tau / 4.0) / (1.0 - s);
        let got = ridge_outside(strip, left, right, d).unwrap();
        let want = tau / (4.0 * s);
        assert!((got - want).abs() < 1e-12, "{got} {want}");
        assert!(got > 12.0 * tau);
        let closed = ridge_outside(strip, left, right, c / (1.0 - s)).unwrap();
        assert!(closed.abs() < 1e-12, "{closed}");
    }

    /// The pin's `a_base_between_flanks_leaning_together_is_no_strip_of_their_wedge`.
    #[test]
    fn a_base_between_flanks_leaning_together_is_no_strip_of_their_wedge() {
        let r = 181f64.sqrt();
        let base = hs([0.0, 0.0, 15.0], [0.0, -1.0, 0.0]);
        let left = hs([-10.0, 0.0, 0.0], [-10.0 / r, 9.0 / r, 0.0]);
        let right = hs([10.0, 0.0, 0.0], [10.0 / r, 9.0 / r, 0.0]);
        for d in [0.0, 1.5, 3.0, 50.0] {
            assert!(ridge_outside(base, left, right, d).is_none(), "{d}");
            assert!(ridge_outside(base, right, left, d).is_none(), "{d}");
        }
        let inside = rail_from(base, left, right).unwrap();
        assert!((inside + 200.0 / r).abs() < 1e-12, "{inside}");
    }
}
