// Written for solidcorex. Apache-2.0.
//! Whether the two ends of an open chain stay clear of each other between the blend's rails
//! (issue 3094).
//!
//! An end face that turns away from the edge is carried on over it, into the part, and the blend
//! ends on what is carried on. A curved one can reach the blend's other end there and come back,
//! short of the outer rail. Each rail then has its length and each end its cut, but the blend is in
//! two pieces, and one face bounded by both cuts crosses itself.
//!
//! Two flat end faces cannot do that. Their planes meet along a line. A cut lies in the triangle of
//! the edge's end and the ends of the two rails, and where these three are on one side of the line,
//! so is the cut.

use scx_brep::{Brep, Face};
use scx_curve::{CurveError, Meeting, Meetings};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::math::EFF_ZERO;
use scx_surface::Surface;

use crate::geom::{BlendFace, GeomError, Rib};

/// Refuses the faces of an open chain, in its order and with a blend of size `size` mm, whose first
/// end crosses its last between the rails.
///
/// The size that fits is not named here: `geom::passes_over` reads it from the end face that is
/// carried on, as it does for a rail that never meets that face.
///
/// # Errors
///
/// [`GeomError::EndsCross`], [`GeomError::Exhausted`] and [`GeomError::Stopped`].
// perf: a box test on an open chain with a curved end face, and a search for where two curves meet
// only where the boxes of its two ends do
pub(crate) fn check(
    body: &Brep,
    (faces, size): (&[BlendFace], f64),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), GeomError> {
    let (Some(first), Some(last)) = (faces.first(), faces.last()) else {
        return Ok(());
    };
    let [[start, _], [_, end]] = [&first.ends, &last.ends];
    for (own, other) in [(start, end), (end, start)] {
        for (face, cut) in own.cuts() {
            if matches!(
                body.face(face).map(Face::surface),
                Some(Surface::Plane(_)) | None
            ) {
                continue;
            }
            for rib in other.last_ribs() {
                if !near(cut, rib, tol) {
                    continue;
                }
                let met = match cut
                    .curve
                    .meetings(cut.over, &rib.curve, rib.over, tol, budget, stop)
                {
                    Ok(met) => met,
                    Err(CurveError::Exhausted(x)) => return Err(GeomError::Exhausted(x)),
                    Err(CurveError::Stopped) => return Err(GeomError::Stopped),
                    // a curve the search does not take says nothing of the ends: the blend is built
                    // and checked as it is without this reading
                    Err(_) => continue,
                };
                if crosses(&met, [cut.over, rib.over]) {
                    return Err(GeomError::EndsCross {
                        edge: first.lead(),
                        left: 0.0,
                        size,
                        fits: 0.0,
                    });
                }
            }
        }
    }
    Ok(())
}

/// Whether the boxes of two ribs come within `tol` of each other.
fn near(a: &Rib, b: &Rib, tol: f64) -> bool {
    let [p, q] = [a, b].map(|r| r.curve.enclose_over(r.over.min(), r.over.max()));
    [(p.x, q.x), (p.y, q.y), (p.z, q.z)]
        .into_iter()
        .all(|(p, q)| p.lo <= q.hi + tol && q.lo <= p.hi + tol)
}

/// Whether two ribs over `over` that meet so cross between their own ends.
///
/// On both rails the ends stand in the chain's order, so cuts that cross do it an even number of
/// times. A lone meeting is a touch, or two crossings nearer than the search tells apart. Where it
/// leaves a gap the blend narrows to that gap and is whole. Ribs that meet at an end of either are
/// a blend that runs out to a point on a rail, which is no crossing.
fn crosses(met: &Meetings, over: [Extent1d; 2]) -> bool {
    let inside = |t: [f64; 2]| (t.into_iter().zip(over)).all(|(t, o)| o.min() < t && t < o.max());
    let mut touch = None;
    for meeting in &met.meets {
        let gap = match *meeting {
            Meeting::Point { t, gap } if inside(t) => gap,
            Meeting::Overlap { over, .. }
                if inside(over.map(|o| o.min())) && inside(over.map(|o| o.max())) =>
            {
                return true;
            }
            _ => continue,
        };
        if touch.replace(gap).is_some() {
            return true;
        }
    }
    touch.is_some_and(|gap| gap <= EFF_ZERO)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_curve::{Circle, Curve, Line};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};

    use super::crosses;

    /// Whether the arc of radius 2 about the origin, from -60 to 60 degrees, crosses the line at `x`
    /// over `y` in `ys`.
    fn beside(x: f64, ys: [f64; 2]) -> bool {
        let arc =
            Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(2.0), Sense::Forward).unwrap());
        let line = Curve::Line(Line::new(Point3::new(x, 0.0, 0.0), Vec3::Y).unwrap());
        let third = core::f64::consts::FRAC_PI_3;
        let over = [
            Extent1d::new(-third, third).unwrap(),
            Extent1d::new(ys[0], ys[1]).unwrap(),
        ];
        let met = arc
            .meetings(
                over[0],
                &line,
                over[1],
                1e-6,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
        crosses(&met, over)
    }

    #[test]
    fn an_arc_through_a_line_and_back_crosses_it() {
        assert!(beside(1.9, [-1.7, 1.7]));
        assert!(beside(2.0 - 1e-5, [-1.7, 1.7]));
        // a touch leaves nothing between them
        assert!(beside(2.0, [-1.7, 1.7]));
    }

    #[test]
    fn an_arc_short_of_a_line_does_not() {
        for gap in [1e-9, 1e-7, 1e-6, 1e-5, 0.1] {
            assert!(!beside(2.0 + gap, [-1.7, 1.7]), "{gap:e}");
        }
    }

    #[test]
    fn a_meeting_at_an_end_is_not_a_crossing() {
        // the arc's end at y = 2 sin 60 lies on the line, whose own end is there too
        let y = 3.0_f64.sqrt();
        assert!(!beside(1.0, [y, 3.0]));
    }
}
