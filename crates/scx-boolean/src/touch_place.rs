// Written for solidcorex. Apache-2.0.
//! Where along an edge its touch with a face stands, by the face's own rim (PF12649).
//!
//! **The case.** A round's contact line is tangent to a hole's rim, both on one flat. The rim
//! touches the round there too, and leaves it by the fourth power of the way along (the line leaves
//! the rim by the square, and the round leaves the flat by the square of that): `1e-20` mm at
//! `2.5e-5` mm. No solve of the rim against the round can say where in that stretch the touch is. The hit
//! stood `2.5e-5` mm from the place where the rim meets the line, which the line's own hit on the
//! hole's wall gives to rounding. They are farther apart than the merge joins, so one touch became
//! two points with a short edge between, and the next Boolean, its hit elsewhere in the stretch, a third.
//!
//! **The rule.** A tangent hit that is on a rim of the face goes to the place where the edge and the rim
//! meet tangent to each other, where the edge is on the face's surface from the one to the other:
//!
//! - they meet there to the rounding of the two points, with one direction;
//! - the edge is proved within [`ON_IT`] of the reach of the surface over the whole stretch, so
//!   the hit is no better a place on the face than this one.
//!
//! Where one of these does not hold the hit stays where it was found. So two places at which an edge
//! really touches a face stay two (the edge leaves the surface between them), and so do the two
//! crossings of a shallow lens (no tangent meeting there). Only closed forms are read: a net is
//! not held to rounding.

use scx_brep::{Edge, EdgeShape, Face};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Aim, curve_surface_gap};

use crate::error::BooleanError;
use crate::guard::{closed_form_curve_origin, coords_rounding, inf_norm};
use crate::returning::unproved;

/// The share of the reach the edge may leave the surface by between the hit and the meeting.
const ON_IT: f64 = 1e-3;

/// Newton steps to the meeting. They only place it: that it is one is measured there.
const STEPS: usize = 4;

/// A touch of an edge with a rim: the parameter and point on each, the edge's first.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Meeting {
    /// On the edge.
    pub(crate) mine: (f64, Point3),
    /// On the rim.
    pub(crate) theirs: (f64, Point3),
}

/// The tangent meeting of `edge` with `rim` of the other side's face `face` that the edge's
/// tangent hit at `t` on that face stands for (see the module); `None` where the hit stays.
pub(crate) fn meeting(
    (edge, t): (Edge<'_>, f64),
    face: Face<'_>,
    (rim, t2): (Edge<'_>, f64),
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Meeting>, BooleanError> {
    let (
        EdgeShape::Curve { curve: a, interval },
        EdgeShape::Curve {
            curve: b,
            interval: over,
        },
    ) = (edge.shape(), rim.shape())
    else {
        return Ok(None);
    };
    let (Some(oa), Some(ob)) = (closed_form_curve_origin(a), closed_form_curve_origin(b)) else {
        return Ok(None);
    };
    let from = a.point(t);
    // perf: for a tangent hit on a rim alone: up to four steps of three jets each, and one gap
    // search over the stretch where the edge does meet the rim tangent.
    budget.charge(1)?;
    let mut at = (t, t2);
    for _ in 0..STEPS {
        let Some(next) = level(a, at.0, b, at.1) else {
            return Ok(None);
        };
        at = next;
    }
    // Either may end where they meet: a step past its end by rounding is that end.
    let at = (
        at.0.clamp(interval.min(), interval.max()),
        at.1.clamp(over.min(), over.max()),
    );
    let (p, q) = (a.point(at.0), b.point(at.1));
    let rounding = coords_rounding(inf_norm(p).max(inf_norm(q)), inf_norm(oa).max(inf_norm(ob)));
    // Within half the reach every hit of the touch is one place to the merge as it is.
    let here = p.distance(from) <= 0.5 * reach;
    let turn = turned(a, at.0, b, at.1).map(|(turn, _)| turn.length());
    if here || p.distance(q) > rounding || turn.is_none_or(|x| x.is_nan() || x > PARALLEL_ANGLE_RAD)
    {
        return Ok(None);
    }
    let Some(stretch) = Extent1d::new(t.min(at.0), t.max(at.0)) else {
        return Ok(None);
    };
    let bar = ON_IT * reach;
    match curve_surface_gap(a, &stretch, face.surface(), Aim::Against(bar), budget, stop) {
        Ok(gap) if gap.exceeds(bar) == Some(false) => Ok(Some(Meeting {
            mine: (at.0, p),
            theirs: (at.1, q),
        })),
        // Not shown to be on the surface between the two: the hit stays.
        Ok(_) => Ok(None),
        Err(e) => unproved(&e).map(|()| None),
    }
}

/// The unit tangent of `a` at `s` less that of `b` at `t`, whichever way `b` runs, and the curvature
/// vector of `a` less that of `b`; `None` where a curve stands still.
fn turned(a: &Curve, s: f64, b: &Curve, t: f64) -> Option<(Vec3, Vec3)> {
    let run = |c: &Curve, x: f64| {
        let d = c.jet::<2>(x, Approach::Above).d;
        let speed = d[0].length();
        let way = d[0] / speed;
        (speed > 0.0 && speed.is_finite())
            .then(|| (way, (d[1] - way * d[1].dot(way)) / (speed * speed)))
    };
    let ((u, p), (v, q)) = (run(a, s)?, run(b, t)?);
    let v = if u.dot(v) < 0.0 { -v } else { v };
    Some((u - v, p - q))
}

/// The parameters of `a` near `s` and of `b` near `t` where the two run level: one Newton step on the turn
/// between them along the way they bend apart, and one from there to `b`'s nearest point. `None` where
/// they bend alike.
fn level(a: &Curve, s: f64, b: &Curve, t: f64) -> Option<(f64, f64)> {
    let (turn, bend) = turned(a, s, b, t)?;
    let along = turn.dot(bend) / bend.dot(bend);
    let s = s - along / a.jet::<1>(s, Approach::Above).d[0].length();
    let on = b.jet::<1>(t, Approach::Above);
    let v = on.d[0];
    let t = t + (a.point(s) - on.point).dot(v) / v.dot(v);
    (s.is_finite() && t.is_finite()).then_some((s, t))
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_curve::{Circle, Curve, Line};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};

    use super::level;

    /// A line and a circle of radius 5 that touches it: from up to 0.01 mm along, four steps end where
    /// they touch, whichever way either runs. A line beside a line has no such place.
    #[test]
    fn the_steps_end_where_a_line_touches_a_circle() {
        let line = |way: f64| {
            let at = Point3::new(20.0, 0.5, 5.0);
            Curve::Line(Line::new(at, Vec3::new(43.0 * way, 0.0, 0.0)).unwrap())
        };
        let frame = Frame::new(
            Point3::new(20.0, 5.5, 5.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(0.0, -1.0, 0.0),
        )
        .unwrap();
        let round = Circle::new(frame, Length::from_mm(5.0), Sense::Forward).unwrap();
        let round = Curve::Circle(round);
        for way in [1.0, -1.0] {
            for off in [1e-2, 2.5e-5, -2e-5, -1e-2] {
                let mut at: (f64, f64) = (off / 5.0, way * off / 43.0);
                for _ in 0..super::STEPS {
                    at = level(&round, at.0, &line(way), at.1).unwrap();
                }
                let (s, t) = at;
                assert!(s.abs().max(t.abs()) < 1e-14, "{way} {off}: {s} {t}");
            }
            assert_eq!(level(&line(1.0), 0.0, &line(way), 0.0), None);
        }
    }
}
