// Written for solidcorex. Apache-2.0.
//! A sphere's seam that ends inside a closed round's band (the pin's `seams_short_of_rails`
//! and `seam_point_farthest_from_plane`, `fillet_corner/topology/join.rs`, solidcraft#21940;
//! row `PF1`).
//!
//! A closed edge rounded whole meets itself at its one vertex `v`, a Join. Where the one other
//! edge there is a seam of the round's support `F` (both its fins on `F`), `F` a sphere, that
//! runs from `v` to a pole (a vertex no other edge reaches but the pole's collapsed one), and
//! the round's other support `G` is a plane, the seam may lie wholly inside the band the round
//! takes off `F`: the round's contact line on `F` never crosses it, and nothing stands between
//! the round's ends there. The seam then goes with the band, and so do the pole's edge and
//! vertex; the rail on `F` is a whole closed curve.
//!
//! **Decided exactly.** The seam is an arc of a great circle of the sphere, less than half a
//! turn. The ball touching `F` at a point and touching `G` grows with the point's distance `h`
//! from `G`'s plane (`h r / (r - h)` for a nub as for a socket), so the largest ball along the
//! seam is the one at the arc's point farthest from the plane ([`farthest_from_plane`], in
//! closed form). The seam lies inside the band exactly where that ball is smaller than the
//! round's: the round's ball touching `F` there, its centre `p + R m` (`m` `F`'s normal toward
//! the ball), reaches past the plane, `|n_G . (p + R m - o)| < R`. The pin finds the same
//! answer by bisecting the ball's radius (`ball_touching_with`, 100 steps); here it is one
//! comparison. A point on `G`'s plane (within the body's zone) is not inside the band, as the
//! pin's `on_g`.
//!
//! **Only these supports.** The pin reads the seam of a sphere against a plane only, and so
//! does this. A seam that runs over the sphere's top and back down reaches the contact line
//! and stays a side edge.
//!
//! **Cost.** Only a closed edge's corner with one other edge reads it: a few edge and face
//! lookups and one closed form.

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide, VertexId};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::Bend;

/// A seam inside a closed round's band, and what goes with it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct ShortSeam {
    /// The seam.
    pub(crate) seam: EdgeId,
    /// The sphere face it lies on, both fins.
    pub(crate) face: FaceId,
    /// The pole it ends at.
    pub(crate) pole: VertexId,
    /// The pole's collapsed edges.
    pub(crate) collapsed: Vec<EdgeId>,
}

/// The seams at `v` that lie inside the band the round of the closed edge `e` (of bend
/// `bend` and radius `radius`) takes off its sphere support: at most one, the corner's one
/// other edge. Empty everywhere else (module docs).
pub(crate) fn short_seams(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    others: &[EdgeId],
    bend: Bend,
    radius: f64,
) -> Vec<ShortSeam> {
    match others {
        &[seam] => short_of_rails(body, v, e, seam, bend, radius)
            .into_iter()
            .collect(),
        _ => Vec::new(),
    }
}

/// `seam` at `v` where it lies inside the band of the round of `e` (module docs).
fn short_of_rails(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    seam: EdgeId,
    bend: Bend,
    radius: f64,
) -> Option<ShortSeam> {
    let edge = body.edge(e)?;
    let s = body.edge(seam)?;
    let supports: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
    let on: Vec<FaceId> = s.fins().map(|f| f.face).collect();
    let (&[a, b], &[f0, f1]) = (supports.as_slice(), on.as_slice()) else {
        return None;
    };
    // the seam's two fins on one support, the sphere `F`
    if f0 != f1 {
        return None;
    }
    let (f, g) = if f0 == a {
        (a, b)
    } else if f0 == b {
        (b, a)
    } else {
        return None;
    };
    let (face_f, face_g) = (body.face(f)?, body.face(g)?);
    let (Surface::Sphere(sphere), Surface::Plane(plane)) = (face_f.surface(), face_g.surface())
    else {
        return None;
    };
    // from `v` to a pole: the far vertex reaches no other edge but collapsed ones
    let [s0, s1] = s.ends();
    let far = if s0 == v { s1 } else { s0 };
    let pole = body.vertex(far)?;
    let mut collapsed = Vec::new();
    for x in pole.edges() {
        match x.shape() {
            EdgeShape::Collapsed => {
                if !collapsed.contains(&x.id()) {
                    collapsed.push(x.id());
                }
            }
            EdgeShape::Curve { .. } if x.id() == seam => {}
            EdgeShape::Curve { .. } => return None,
        }
    }
    if far == v {
        return None;
    }
    let at_v = body.vertex(v)?.point();
    let centre = sphere.frame().origin();
    let r = sphere.radius().mm();
    let o = plane.frame().origin();
    let n = *plane.frame().z();
    let p = farthest_from_plane(centre, r, at_v, pole.point(), o, n)?;
    // on `G`'s plane: the ball is empty there, the seam not inside the band (the pin's `on_g`)
    if n.dot(p - o).abs() <= body.resolution().zone().mm() {
        return None;
    }
    // `F`'s normal toward the ball: out of the material for a concave round, into it for a
    // convex one
    let natural = *(p - centre).normalized()? * sphere.sense().sign();
    let outward = if face_f.shell(FaceSide::Front).region().is_solid() {
        -natural
    } else {
        natural
    };
    let m = match bend {
        Bend::Concave => outward,
        Bend::Convex => -outward,
    };
    (n.dot(p + m * radius - o).abs() < radius).then_some(ShortSeam {
        seam,
        face: f,
        pole: far,
        collapsed,
    })
}

/// The point of the arc of the great circle of the sphere about `centre` of radius `radius`
/// from its point `from` to its point `to` (less than half a turn) farthest from the plane
/// through `o` square to the unit `n` (the pin's `seam_point_farthest_from_plane`). On the arc
/// `p(t) = c + r (cos t e1 + sin t e2)`, `t` in `[0, phi]`, the distance `n . (p - o)` is
/// `a + r (A cos t + B sin t)`, whose extrema lie at `atan2(B, A)` and half a turn from it;
/// the farthest of those inside the arc and the arc's ends is taken. `None` where the arc is
/// not defined (`to` on the line of `centre` and `from`).
pub(crate) fn farthest_from_plane(
    centre: Point3,
    radius: f64,
    from: Point3,
    to: Point3,
    o: Point3,
    n: Vec3,
) -> Option<Point3> {
    use core::f64::consts::PI;
    use scx_num::fmath;
    let e1 = *(from - centre).normalized()?;
    let w = to - centre;
    let e2 = *(w - e1 * w.dot(e1)).normalized()?;
    let phi = fmath::atan2(w.dot(e2), w.dot(e1));
    let (a, b) = (n.dot(e1), n.dot(e2));
    let point = |t: f64| {
        let (s, c) = fmath::sin_cos(t);
        centre + (e1 * c + e2 * s) * radius
    };
    let distance = |t: f64| n.dot(point(t) - o).abs();
    let peak = fmath::atan2(b, a);
    let mut best = (0.0, distance(0.0));
    for t in [phi, peak, peak + PI, peak - PI] {
        if (0.0..=phi).contains(&t) && distance(t) > best.1 {
            best = (t, distance(t));
        }
    }
    Some(point(best.0))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;

    /// The pin's `the_seam_s_farthest_point_from_the_plane_is_in_closed_form` (#21940): a
    /// sphere of radius 1 about the origin and the plane y = 0. Turned 0.1 about x, the seam
    /// from the rim's vertex (1, 0, 0) to the pole (0, -sin 0.1, cos 0.1) rises all the way:
    /// the pole is the farthest. An arc from (1, 0, 0) to (-cos 0.1, -sin 0.1, 0), as a seam
    /// running over the sphere's top, passes (0, -1, 0), the farthest, inside the arc, at
    /// distance 1.
    #[test]
    fn the_seams_farthest_point_from_the_plane_is_in_closed_form() {
        let (c, n, o) = (
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Point3::new(0.0, 0.0, 0.0),
        );
        let (s, co) = scx_num::fmath::sin_cos(0.1);
        let pole = Point3::new(0.0, -s, co);
        let p = farthest_from_plane(c, 1.0, Point3::new(1.0, 0.0, 0.0), pole, o, n).unwrap();
        assert!((p - pole).length() < 1e-12, "{p:?}");
        let far = Point3::new(-co, -s, 0.0);
        let p = farthest_from_plane(c, 1.0, Point3::new(1.0, 0.0, 0.0), far, o, n).unwrap();
        assert!((n.dot(p - o).abs() - 1.0).abs() < 1e-12, "{p:?}");
        assert!((p - Point3::new(0.0, -1.0, 0.0)).length() < 1e-12, "{p:?}");
    }

    /// An arc from a point to its antipode, or to itself, has no plane: no point.
    #[test]
    fn an_arc_with_no_plane_has_no_farthest_point() {
        let c = Point3::new(0.0, 0.0, 0.0);
        let (o, n) = (c, Vec3::new(0.0, 1.0, 0.0));
        let x = Point3::new(1.0, 0.0, 0.0);
        assert!(farthest_from_plane(c, 1.0, x, Point3::new(-1.0, 0.0, 0.0), o, n).is_none());
        assert!(farthest_from_plane(c, 1.0, x, x, o, n).is_none());
    }
}
