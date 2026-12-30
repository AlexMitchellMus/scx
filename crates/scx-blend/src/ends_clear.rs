// Written for solidcorex. Apache-2.0.
//! Whether the two ends of an open chain stay clear of each other between the blend's rails
//! (issue 3094).
//!
//! An end face that turns away from the edge is carried on over it, into the part, and the blend
//! ends on what is carried on. A curved one can reach the blend's other end there and come back,
//! short of the outer rail. Each rail then has its length and each end its cut, but the blend is in
//! two pieces, and one face bounded by both cuts crosses itself.
//!
//! The same happens at a joint inside the chain where the next face lies on another surface. The
//! face stops at the section there, and a cut that crosses the section leaves it in two pieces.
//!
//! Two flat end faces cannot do that. Their planes meet along a line. A cut lies in the triangle of
//! the edge's end and the ends of the two rails, and where these three are on one side of the line,
//! so is the cut.

use scx_brep::{Brep, Face};
use scx_curve::{CurveError, Meeting, Meetings};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::math::EFF_ZERO;
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use crate::geom::{BlendFace, FaceEnd, GeomError, Rib};

/// Refuses the faces of an open chain with a blend of size `size` mm where a curved cut at one end
/// crosses another end between the rails.
///
/// The ends are told by their kind. `faces` holds the pieces of the roll-ons after all others, and
/// a face's ends stand along its own edge, so neither says which are the chain's.
///
/// The size that fits is not named here: `geom::passes_over` reads it from the end face that is
/// carried on, as it does for a rail that never meets that face.
///
/// # Errors
///
/// [`GeomError::EndsCross`], [`GeomError::Exhausted`] and [`GeomError::Stopped`].
// perf: a box test for each curved cut against the ends of the chain's faces, and a search for where
// two curves meet only where the boxes do
pub(crate) fn check(
    body: &Brep,
    (faces, size): (&[BlendFace], f64),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), GeomError> {
    let ends = || {
        faces
            .iter()
            .flat_map(|face| face.ends.iter().map(move |end| (face, end)))
    };
    for (own, end) in ends() {
        for (over, cut) in end.cuts() {
            if matches!(
                body.face(over).map(Face::surface),
                Some(Surface::Plane(_)) | None
            ) {
                continue;
            }
            let others = ends().filter(|(_, other)| !core::ptr::eq(end, *other));
            let ribs = others.flat_map(|(_, other)| other.last_ribs());
            for rib in ribs.chain(joints(faces, cut, tol)) {
                if cross(cut, rib, tol, budget, stop)? {
                    return Err(GeomError::EndsCross {
                        edge: own.lead(),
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

/// The sections two of `faces` share whose surfaces part there. Where the two lie on one surface
/// they become one face, and `cut` may run over the section between them.
fn joints<'a>(faces: &'a [BlendFace], cut: &Rib, tol: f64) -> Vec<&'a Rib> {
    let sections: Vec<(&BlendFace, &Rib)> = faces
        .iter()
        .flat_map(|face| {
            let ends = face.ends.iter().zip(&face.surface_group);
            ends.filter_map(move |(end, group)| match end {
                FaceEnd::Join { rib, .. } | FaceEnd::Seam { rib, .. } if group.is_none() => {
                    Some((face, rib))
                }
                _ => None,
            })
        })
        .collect();
    let mut out = vec![];
    for (i, &(face, rib)) in sections.iter().enumerate() {
        let mut next = sections.iter().skip(i + 1);
        if next.any(|&(other, shared)| {
            !core::ptr::eq(face, other) && one_section(rib, shared, tol) && part(face, other, cut)
        }) {
            out.push(rib);
        }
    }
    out
}

/// Whether two ribs are one section: they end at the same two points, in either order.
fn one_section(a: &Rib, b: &Rib, tol: f64) -> bool {
    let [[p, q], [r, s]] = [a, b].map(|r| [r.over.min(), r.over.max()].map(|t| r.curve.point(t)));
    let near = |x: Point3, y: Point3| (x - y).length() <= tol;
    (near(p, r) && near(q, s)) || (near(p, s) && near(q, r))
}

/// Whether the surfaces of two faces that meet part from each other about `cut`. Not told of a net
/// beside a plane or another net, which may hold one another ([`crate::made_merge`]).
fn part(a: &BlendFace, b: &BlendFace, cut: &Rib) -> bool {
    match (&a.surface, &b.surface) {
        (a, b) if a == b => false,
        (Surface::Plane(_), Surface::Plane(_)) => {
            let at = cut.curve.enclose_over(cut.over.min(), cut.over.max());
            let [lo, hi] = [|x: Ivl| x.lo, |x: Ivl| x.hi]
                .map(|side| Point3::new(side(at.x), side(at.y), side(at.z)));
            !Extent3d::from_corners(lo, hi).is_some_and(|over| {
                crate::own_splits::rounding(&over).is_some_and(|near| {
                    scx_surface::same_surface(&a.surface, &b.surface, &over, near)
                })
            })
        }
        (Surface::Plane(_) | Surface::Nurbs(_), Surface::Plane(_) | Surface::Nurbs(_)) => false,
        _ => true,
    }
}

/// Whether `cut` crosses `rib` between the ends of both.
fn cross(
    cut: &Rib,
    rib: &Rib,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, GeomError> {
    if !near(cut, rib, tol) {
        return Ok(false);
    }
    match cut
        .curve
        .meetings(cut.over, &rib.curve, rib.over, tol, budget, stop)
    {
        Ok(met) => Ok(crosses(&met, [cut.over, rib.over])),
        Err(CurveError::Exhausted(x)) => Err(GeomError::Exhausted(x)),
        Err(CurveError::Stopped) => Err(GeomError::Stopped),
        // a curve the search does not take says nothing of the ends: the blend is built and checked
        // as it is without this reading
        Err(_) => Ok(false),
    }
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
