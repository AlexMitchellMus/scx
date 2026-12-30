// Written for solidcorex. Apache-2.0.
//! A ball about a place on the axis of a rod or a cone, a hair wider than the wall is there (PF12791).
//!
//! A ball `d` wider than the rod it is centred in crosses its wall in two circles, `sqrt(2 r d)` to
//! either side of its middle: 1e-4 for a radius of 5 and 1e-9. Between them each surface is as near the
//! other as `d`, and a seam of either there was read as touching the other once, in the middle. Where
//! the wall ends between the two circles, as a rod does that has its end in the middle of the ball, only
//! one of them is on both faces, and the touch stands at the rim, off it: the circle then ran round the
//! ball over its seam uncut, and the loops wound.
//!
//! A seam is no place of the shape: it meets the other surface where the two surfaces do, and that is
//! their section ([`seam_crossings`]). The rim is a true edge, and lies on the ball as before. So the
//! strip of the wall between the circle and the rim, and the ball's beside it, stay two bands of one
//! place within `d`, each bounded by the circle and the rim.

use std::f64::consts::TAU;

use scx_brep::{Edge, EdgeShape, Face, FaceId};
use scx_curve::{Circle, Curve};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::vector3d::Point3;
use scx_ssi::analytic::{Contact, Intersection, Rims};
use scx_surface::{Closed, Surface};

use crate::ball_ring::{on_edge, seam_surface};
use crate::cells::Membership;
use crate::error::BooleanError;
use crate::faceface::FaceFace;
use crate::geom::{Operands, Side};

/// Whether one of `a` and `b` is a ball and the other a cylinder or a cone.
pub(crate) fn pair(a: &Surface, b: &Surface) -> bool {
    use Surface::{Cone, Cylinder, Sphere};
    matches!(
        (a, b),
        (Sphere(_), Cylinder(_) | Cone(_)) | (Cylinder(_) | Cone(_), Sphere(_))
    )
}

/// Whether `a` and `b` are such a [`pair`], the ball's middle within `reach` of the wall's axis.
pub(crate) fn about_one_axis(a: &Surface, b: &Surface, reach: f64) -> bool {
    let ((Surface::Sphere(ball), wall) | (wall, Surface::Sphere(ball))) = (a, b) else {
        return false;
    };
    let axis = match wall {
        Surface::Cylinder(c) => c.frame(),
        Surface::Cone(c) => c.frame(),
        _ => return false,
    };
    let to = ball.frame().origin() - axis.origin();
    to.cross(axis.z().as_vec()).length() <= reach
}

/// The farthest `ball` stands out of `wall`, of a [`pair`] about one axis: its radius less the distance
/// of its middle from the wall's line.
fn stands_out(ball: &Surface, wall: &Surface) -> Option<f64> {
    let Surface::Sphere(k) = ball else {
        return None;
    };
    let middle = k.frame().origin();
    let to = match wall {
        Surface::Cylinder(c) => c.radius().mm(),
        Surface::Cone(c) => {
            let up = (middle - c.frame().origin()).dot(c.frame().z().as_vec());
            (c.radius().mm() + c.slope() * up) * fmath::cos(c.half_angle())
        }
        _ => return None,
    };
    Some(k.radius().mm() - to)
}

/// The parameters at which the seam `ed` of `side`, on `curve` over `interval`, runs through the circles its
/// surface crosses the face `other` in, one of the two a ball and the other a wall about an axis through
/// the ball's middle. They are the circles stage 4 is given, by the same closed form at the same reach.
/// `None` for any other edge or pair, and where the two do not cross in circles on both faces, or the
/// seam runs in the plane of one.
///
/// # Errors
///
/// [`Operands::closed_form`]'s.
// perf: one closed form per seam of such a pair with a touch, or a hit at its end.
pub(crate) fn seam_crossings(
    ops: Operands<'_>,
    (side, ed): (Side, Edge<'_>),
    (curve, interval): (&Curve, Extent1d),
    other: Face<'_>,
    reach: f64,
) -> Result<Option<Vec<f64>>, BooleanError> {
    let body = ops.of(side);
    let Some(own) = seam_surface(body, ed).filter(|own| pair(own, other.surface())) else {
        return Ok(None);
    };
    let Some(mine) = ed.fins().next().and_then(|fin| body.face(fin.face)) else {
        return Ok(None);
    };
    let (Some(of), Some(over)) = (mine.uv_box(), other.uv_box()) else {
        return Ok(None);
    };
    let found = ops.closed_form(
        [own, other.surface()],
        [&of, &over],
        mine.accuracy(),
        other.accuracy(),
        Rims::default(),
    )?;
    let Closed::Solved(Intersection::Pieces { curves, points }) = found else {
        return Ok(None);
    };
    if curves.is_empty() || !points.is_empty() {
        return Ok(None);
    }
    let mut at = Vec::with_capacity(curves.len());
    for c in &curves {
        let (Curve::Circle(circle), Contact::Transversal) = (&c.curve, c.contact) else {
            return Ok(None);
        };
        let Some(ts) = through(curve, circle) else {
            return Ok(None);
        };
        // the seam's own place on the circle, where that is on both faces
        let on = |t: &f64| {
            let p = circle.frame().to_local(curve.point(*t));
            let slack = reach / circle.radius().mm();
            on_edge(fmath::atan2(p.y, p.x), c.span, slack).is_some()
        };
        at.extend(
            ts.into_iter()
                .filter_map(|t| match curve {
                    Curve::Line(_) => interval.contains_value(t, 0.0).then_some(t),
                    _ => on_edge(t, interval, 0.0),
                })
                .filter(on),
        );
    }
    at.sort_by(f64::total_cmp);
    at.dedup();
    Ok(Some(at))
}

/// A ball and a wall that cross in circles, the wall ending past them within `reach` of the ball, where a
/// subtraction keeps what stands between the two there: the ball's collar between a circle and the rim,
/// or past two circles the wall's lip about the ball, tapering to the upper one. The lip is thickest at
/// the rim; the collar is no thicker than the ball stands out of the wall ([`stands_out`]), and is told
/// where that is within `reach`. Taking such a part away whole is not built.
// perf: a kind match per lying edge and face beside it; for a wall's end on a ball the sections once.
pub(crate) fn thin_part_kept(
    ops: Operands<'_>,
    ff: &FaceFace,
    solid: &dyn Fn(Membership) -> bool,
    tool: Membership,
    reach: f64,
) -> Option<[FaceId; 2]> {
    let kept = |m: Membership| solid(m) && !solid(Membership::A.union(tool));
    if !kept(Membership::A) && !kept(tool) {
        return None;
    }
    ff.lying.iter().find_map(|l| {
        let edge = ops.of(l.side).edge(l.edge)?;
        let EdgeShape::Curve {
            curve: Curve::Circle(rim),
            ..
        } = edge.shape()
        else {
            return None;
        };
        let ball = ops.of(l.side.other()).face(l.face)?.surface();
        edge.fins().find_map(|fin| {
            let wall = ops.of(l.side).face(fin.face)?.surface();
            let faces = match l.side {
                Side::A => [fin.face, l.face],
                Side::B => [l.face, fin.face],
            };
            if !matches!(ball, Surface::Sphere(_)) || !pair(ball, wall) {
                return None;
            }
            let mut circles: Vec<Point3> = Vec::with_capacity(2);
            for s in ff.sections.iter().filter(|s| s.faces == faces) {
                if let Curve::Circle(c) = &s.curve {
                    let at = c.frame().origin();
                    if circles.iter().all(|x| x.distance(at) > reach) {
                        circles.push(at);
                    }
                }
            }
            let end = rim.frame().origin();
            let (own, balls) = match l.side {
                Side::A => (Membership::A, tool),
                Side::B => (tool, Membership::A),
            };
            let collar = || kept(balls) && stands_out(ball, wall).is_some_and(|d| d <= reach);
            let left = match circles.len() {
                0 => false,
                1 => collar(),
                _ => collar() || kept(own),
            };
            (left && circles.iter().all(|x| x.distance(end) > reach)).then_some(faces)
        })
    })
}

/// The parameters at which `curve`, a ruling of the wall or a circle of the ball's own radius on it, runs
/// through the plane of the section `circle`: every place of such a curve in that plane is on the circle.
/// `None` for any other curve and where it runs along the plane.
fn through(curve: &Curve, circle: &Circle) -> Option<Vec<f64>> {
    let (o, n) = (circle.frame().origin(), circle.frame().z().as_vec());
    let along = match curve {
        Curve::Line(l) => {
            let rate = l.direction().dot(n);
            return (rate != 0.0).then(|| vec![(o - l.origin()).dot(n) / rate]);
        }
        Curve::Circle(c) => c,
        _ => return None,
    };
    let (f, r) = (along.frame(), along.radius().mm());
    let (x, y) = (f.x().as_vec().dot(n) * r, f.y().as_vec().dot(n) * r);
    let (most, up) = (fmath::hypot(x, y), (o - f.origin()).dot(n));
    // the plane passes the circle, or runs along it
    if up.abs() >= most {
        return (most > 0.0).then(Vec::new);
    }
    let (middle, half) = (fmath::atan2(y, x), fmath::acos(up / most));
    Some(vec![
        (middle - half).rem_euclid(TAU),
        (middle + half).rem_euclid(TAU),
    ])
}
