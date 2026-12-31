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

use std::collections::BTreeMap;
use std::f64::consts::TAU;

use scx_brep::{Edge, EdgeShape, Face, FaceId};
use scx_curve::{Circle, Curve};
use scx_num::budget::{Budget, Stop};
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
            (c.radius().mm() + c.slope_along_z() * up) * fmath::cos(c.half_angle())
        }
        _ => return None,
    };
    Some(k.radius().mm() - to)
}

/// The parameters at which the seam `ed` of `side`, on `curve` over `interval`, runs through the circles its
/// surface crosses the face `other` in, one of the two a ball and the other a wall about an axis through
/// the ball's middle. They are the circles stage 4 is given, by the same closed form at the same reach.
/// A seam is an edge with one surface on both sides: of one face, or between two faces a surface was drawn
/// in, which cross the other at the same places; either face's box holds the edge.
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
    // the kinds first: most edges are on no such pair, and the two surfaces are then not held together
    let Some(mine) = ed
        .fins()
        .next()
        .and_then(|fin| body.face(fin.face))
        .filter(|mine| pair(mine.surface(), other.surface()))
    else {
        return Ok(None);
    };
    let Some(own) = seam_surface(body, ed) else {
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

/// The centres of the circles each pair of faces, a ball's and a wall's, crosses in, one for a circle
/// however many arcs of it are kept: such a pair has two at most.
// perf: a kind match per section; a map entry and a distance or two for a circle of such a pair.
fn centres(
    ops: Operands<'_>,
    ff: &FaceFace,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<[FaceId; 2], Vec<Point3>>, BooleanError> {
    let mut out: BTreeMap<[FaceId; 2], Vec<Point3>> = BTreeMap::new();
    for s in &ff.sections {
        stop.check()?;
        budget.charge(1)?;
        let Curve::Circle(c) = &s.curve else {
            continue;
        };
        let [f, g] = s.faces;
        let (Some(f), Some(g)) = (ops.a.face(f), ops.b.face(g)) else {
            continue;
        };
        if !pair(f.surface(), g.surface()) {
            continue;
        }
        let (at, held) = (c.frame().origin(), out.entry(s.faces).or_default());
        if held.iter().all(|x| x.distance(at) > reach) {
            held.push(at);
        }
    }
    Ok(out)
}

/// A ball and a wall that cross in circles, the wall ending past them within `reach` of the ball, where a
/// subtraction keeps what stands between the two there: the ball's collar between a circle and the rim,
/// or past two circles the wall's lip about the ball, tapering to the upper one. The lip is thickest at
/// the rim; the collar is no thicker than the ball stands out of the wall ([`stands_out`]), and is told
/// where that is within `reach`. Taking such a part away whole is not built.
///
/// # Errors
///
/// Out of budget, or stopped.
// perf: for a subtraction the sections once ([`centres`]) where any edge lies on a face; a kind match per
// lying edge and face beside it.
pub(crate) fn thin_part_kept(
    ops: Operands<'_>,
    ff: &FaceFace,
    solid: &dyn Fn(Membership) -> bool,
    tool: Membership,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[FaceId; 2]>, BooleanError> {
    let kept = |m: Membership| solid(m) && !solid(Membership::A.union(tool));
    if ff.lying.is_empty() || (!kept(Membership::A) && !kept(tool)) {
        return Ok(None);
    }
    let centres = centres(ops, ff, reach, budget, stop)?;
    if centres.is_empty() {
        return Ok(None);
    }
    for l in &ff.lying {
        stop.check()?;
        budget.charge(1)?;
        let Some(edge) = ops.of(l.side).edge(l.edge) else {
            continue;
        };
        let EdgeShape::Curve {
            curve: Curve::Circle(rim),
            ..
        } = edge.shape()
        else {
            continue;
        };
        let end = rim.frame().origin();
        let Some(ball @ Surface::Sphere(_)) =
            ops.of(l.side.other()).face(l.face).map(Face::surface)
        else {
            continue;
        };
        let (own, balls) = match l.side {
            Side::A => (Membership::A, tool),
            Side::B => (tool, Membership::A),
        };
        for fin in edge.fins() {
            budget.charge(1)?;
            let faces = match l.side {
                Side::A => [fin.face, l.face],
                Side::B => [l.face, fin.face],
            };
            let Some(circles) = centres.get(&faces) else {
                continue;
            };
            let Some(wall) = ops.of(l.side).face(fin.face).map(Face::surface) else {
                continue;
            };
            let collar = kept(balls) && stands_out(ball, wall).is_some_and(|d| d <= reach);
            if (collar || (circles.len() > 1 && kept(own)))
                && circles.iter().all(|x| x.distance(end) > reach)
            {
                return Ok(Some(faces));
            }
        }
    }
    Ok(None)
}

/// Of the places `cuts` and `widened` that cut the circle `on` a ball crosses a wall in, each a parameter
/// and a point, those kept where the circle runs the resolution from the wall's rim: the rim's points are
/// within the reach of it by their own gap, and the circle's own are on it. One place has one cut, the
/// nearest point's; `off` is how far a cut's point stands from the circle.
///
/// # Errors
///
/// Out of budget, or stopped.
// perf: the cuts in order round the circle; per cut, those within `reach` of it, each paid.
pub(crate) fn nearest_cuts(
    on: &Circle,
    [cuts, widened]: [&mut Vec<(f64, usize)>; 2],
    off: impl Fn(&(f64, usize)) -> f64,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    /// A cut: its angle, its point, how far that is off, which list it is of and its place in it.
    type Cut = (f64, usize, f64, (usize, usize));
    let mut round: Vec<Cut> = Vec::with_capacity(cuts.len() + widened.len());
    for (list, of) in [&*cuts, &*widened].into_iter().enumerate() {
        for (k, cut) in of.iter().enumerate() {
            budget.charge(1)?;
            round.push((cut.0.rem_euclid(TAU), cut.1, off(cut), (list, k)));
        }
    }
    round.sort_by(|p, q| p.0.total_cmp(&q.0));
    // a chord no longer than the reach spans no more than this; a hair over it, for its rounding
    let half = (0.5 * reach / on.radius().mm()).min(1.0);
    let span = 2.0 * fmath::asin(half) * (1.0 + 1e-9) + 1e-12;
    let mut keep = [vec![true; cuts.len()], vec![true; widened.len()]];
    for (k, cut) in round.iter().enumerate() {
        stop.check()?;
        let at = on.point(cut.0);
        // on round the circle, then back
        let up = round.iter().cycle().skip(k + 1).take(round.len() - 1);
        let down = round.iter().rev().cycle().skip(round.len() - k);
        let up = up.take_while(|o| (o.0 - cut.0).rem_euclid(TAU) <= span);
        let down = down
            .take(round.len() - 1)
            .take_while(|o| (cut.0 - o.0).rem_euclid(TAU) <= span);
        for other in up.chain(down) {
            budget.charge(1)?;
            if other.1 != cut.1 && other.2 < cut.2 && on.point(other.0).distance(at) <= reach {
                let (list, place) = cut.3;
                if let Some(x) = keep.get_mut(list).and_then(|l| l.get_mut(place)) {
                    *x = false;
                }
                break;
            }
        }
    }
    for (of, keep) in [cuts, widened].into_iter().zip(keep) {
        let mut keep = keep.into_iter();
        of.retain(|_| keep.next().unwrap_or(true));
    }
    Ok(())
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

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, reason = "literal operands")]

    use super::*;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;
    use scx_surface::{Cone, Sphere};

    /// A cone of radius 5 at z = 0 that widens or narrows by a fifth upwards, and a ball about its axis at
    /// z = 2, a billionth wider than the wall is there: so much it stands out, whichever way the cone's
    /// own axis points.
    #[test]
    fn a_ball_stands_as_far_out_of_a_reversed_cone() {
        let frame = |z: f64| Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        for slope in [0.2_f64, -0.2] {
            let radius = (5.0 + 2.0 * slope) / (1.0 + slope * slope).sqrt() + 1e-9;
            let ball = Surface::Sphere(
                Sphere::new(frame(2.0), Length::from_mm(radius), Sense::Forward).unwrap(),
            );
            let angle = fmath::atan(slope);
            for (sense, angle) in [(Sense::Forward, angle), (Sense::Reversed, -angle)] {
                let wall = Cone::new(frame(0.0), Length::from_mm(5.0), angle, sense).unwrap();
                let top = wall.radius().mm() + 2.0 * wall.slope_along_z();
                assert!((top - (5.0 + 2.0 * slope)).abs() < 1e-14, "{sense:?}");
                let out = stands_out(&ball, &Surface::Cone(wall)).unwrap();
                assert!((out - 1e-9).abs() < 1e-14, "{slope} {sense:?}: {out:e}");
            }
        }
    }

    /// The cuts kept by the rule itself, every cut held against every other.
    fn by_all(on: &Circle, all: &[(f64, usize)], off: &[f64], reach: f64) -> Vec<(f64, usize)> {
        let far = |c: &(f64, usize)| off.get(c.1).copied().unwrap();
        let kept = |c: &&(f64, usize)| {
            !all.iter().any(|o| {
                o.1 != c.1 && on.point(o.0).distance(on.point(c.0)) <= reach && far(o) < far(c)
            })
        };
        all.iter().filter(kept).copied().collect()
    }

    /// The nearest cut of each place is kept, over the circle's own joint as anywhere, and the walk pays
    /// for the cuts beside each other alone.
    #[test]
    fn one_cut_is_kept_of_each_place_round_a_circle() {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let on = Circle::new(frame, Length::from_mm(5.0), Sense::Forward).unwrap();
        let reach = 1e-5;
        let run = |cuts: &[(f64, usize)], widened: &[(f64, usize)], off: &[f64]| {
            let (mut c, mut w) = (cuts.to_vec(), widened.to_vec());
            let mut budget = Budget::unlimited();
            let far = |cut: &(f64, usize)| off.get(cut.1).copied().unwrap();
            nearest_cuts(&on, [&mut c, &mut w], far, reach, &mut budget, &Stop::new()).unwrap();
            let all: Vec<_> = cuts.iter().chain(widened).copied().collect();
            let both: Vec<_> = c.iter().chain(&w).copied().collect();
            assert_eq!(both, by_all(&on, &all, off, reach));
            (c, w, budget.used())
        };
        // either side of the joint, 1e-6 radians apart; and a pair a quarter on, too far apart for one place
        let cuts = [(0.0, 0), (1.5, 1), (1.500_003, 2)];
        let widened = [(TAU - 1e-6, 3)];
        let (c, w, _) = run(&cuts, &widened, &[0.0, 2e-6, 0.0, 9e-6]);
        assert_eq!((c.len(), w.len()), (3, 0));
        let (c, w, _) = run(&cuts, &widened, &[9e-6, 2e-6, 0.0, 0.0]);
        assert_eq!((c.len(), w.len()), (2, 1));
        // a pair nearer than the reach has one
        let (c, _, _) = run(&[(1.5, 0), (1.500_001, 1)], &[], &[2e-6, 0.0]);
        assert_eq!(c, [(1.500_001, 1)]);
        // one alone, and none
        assert_eq!(run(&[(1.0, 0)], &[], &[1.0]).0.len(), 1);
        assert_eq!(run(&[], &[], &[]).2, 0);
        // 1000 places round the circle cost one unit each
        let many: Vec<(f64, usize)> = (0..1000_u32)
            .map(|k| (f64::from(k) * TAU / 1000.0, k as usize))
            .collect();
        let (c, _, used) = run(&many, &[], &vec![0.0; 1000]);
        assert_eq!((c.len(), used), (1000, 1000));
    }
}
