// Written for solidcorex. Apache-2.0.
//! Whether a carried on end face stays inside the chain's other end beside the blend
//! (issue 3242).
//!
//! An end face `W` that is carried on over the edge bounds the material the blend leaves there. The
//! new piece of it lies between three curves: the blend's own end, and on each support the side
//! where `W` crosses it, from the edge's vertex to the rail. The blend's ends can stay clear of each
//! other while that piece passes the other end `F`: a cylinder that leans passes it on the lower
//! support only, a ball in the middle only. The body would then keep the piece of `W` past `F`,
//! outside the part it was cut from.
//!
//! - **Through a side.** On each support the sides of the two ends start at the edge and end on the
//!   rail in the chain's order, as the blend's own ends do, so they are held to the same rule
//!   ([`super::crosses`]).
//! - **Between the sides.** A ball or a torus can pass a flat `F` and come back within the piece.
//!   They then meet along a closed curve inside the part of `F` that the blend takes, which no side
//!   and no end of the blend crosses. Any one point of it tells.
//!
//! What is read is what has a closed form: a side is the body's own edge carried on, so one written
//! as a net, which ends where the face does, is not followed, and `W` against a curved `F` is only
//! told through a side.

use core::f64::consts::TAU;

use scx_brep::{Brep, EdgeId, EdgeShape, Face, FaceId, VertexId};
use scx_curve::{Curve, CurveError, Inversion, Line, Meeting};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::units::Accuracy;
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::analytic::{self, Intersection};
use scx_surface::{Closed, Plane, Surface};

use super::{FACES, On, Piece, boxed, crosses, curved, near};
use crate::cliff::outward_at;
use crate::geom::{BlendFace, FaceEnd, GeomError};

/// Where an end face crosses a support, from the end's vertex to the rail on that support.
struct Side {
    support: FaceId,
    /// Whether the end face there is flat.
    flat: bool,
    curve: Curve,
    over: Extent1d,
    /// Whether it runs past the vertex, off the body's own edge: the end face is carried on there.
    carried: bool,
}

/// An end of the chain, cut by its end faces.
struct End<'a> {
    /// The one surface all its end faces lie on, where they do: a seam leaves two pieces of it.
    surface: Option<&'a Surface>,
    /// The blend's own end, in one piece for each end face.
    cuts: Vec<(&'a Curve, Extent1d)>,
    /// The sides on the two supports, where they are read.
    sides: [Option<Side>; 2],
    /// Whether its end face looks along the edge, so that the blend bares more of it. One that looks
    /// away is the wall of an opening the blend runs out to, and loses what the blend takes.
    bared: bool,
}

/// The edge at whose end the face, carried on, passes the other end's beside the blend.
///
/// # Errors
///
/// [`GeomError::Exhausted`] and [`GeomError::Stopped`].
// perf: two edges read at each end of an open chain, and a box test between them where an end face
// is curved
pub(super) fn passes(
    body: &Brep,
    faces: &[BlendFace],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EdgeId>, GeomError> {
    budget.charge((faces.len() / FACES) as u64)?;
    let cut: Vec<(&BlendFace, usize)> = faces
        .iter()
        .flat_map(|face| {
            let ends = face.ends.iter().enumerate();
            ends.filter(|(_, end)| matches!(end, FaceEnd::Cut { .. } | FaceEnd::Cuts { .. }))
                .map(move |(at, _)| (face, at))
        })
        .collect();
    let &[first, last] = &cut[..] else {
        return Ok(None);
    };
    let [Some(a), Some(b)] = [
        End::read(body, first, tol, budget, stop)?,
        End::read(body, last, tol, budget, stop)?,
    ] else {
        return Ok(None);
    };
    for (own, other, (face, _)) in [(&a, &b, first), (&b, &a, last)] {
        if own.through_a_side(other, body, tol, budget, stop)?
            || own.between_the_sides(other, body, tol, budget, stop)?
        {
            return Ok(Some(face.lead()));
        }
    }
    Ok(None)
}

/// What a failed reading of a curve means here: a stop stands as itself, anything else says nothing.
fn unread(e: CurveError) -> Result<(), GeomError> {
    match e {
        CurveError::Exhausted(x) => Err(GeomError::Exhausted(x)),
        CurveError::Stopped => Err(GeomError::Stopped),
        _ => Ok(()),
    }
}

impl<'a> End<'a> {
    /// End `at` (0 or 1) of the blend face `blend`; `None` where no end face cuts it.
    fn read(
        body: &'a Brep,
        (blend, at): (&'a BlendFace, usize),
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, GeomError> {
        let Some(end @ (FaceEnd::Cut { vertex, .. } | FaceEnd::Cuts { vertex, .. })) =
            blend.ends.get(at)
        else {
            return Ok(None);
        };
        let cuts = end.cuts();
        let (Some(first), Some(last)) = (cuts.first(), cuts.last()) else {
            return Ok(None);
        };
        let mut sides = [None, None];
        let mut bared = true;
        for ((slot, rail), &(wall, _)) in sides.iter_mut().zip(&blend.rails).zip([first, last]) {
            let [low, high] = [rail.over.min(), rail.over.max()].map(|t| rail.curve.point(t));
            let (to, along) = if at == 0 {
                (low, high - low)
            } else {
                (high, low - high)
            };
            bared &= outward_at(body, wall, to).is_some_and(|out| out.dot(along) > 0.0);
            // the rail ends on the side, as near as the rail itself is known
            let reach = tol + rail.bound.unwrap_or(0.0);
            *slot = Side::read(
                body,
                (*vertex, wall, rail.face),
                (to, reach, tol),
                budget,
                stop,
            )?;
        }
        let surface = |f: FaceId| body.face(f).map(Face::surface);
        let one = surface(first.0).filter(|s| cuts.iter().all(|(f, _)| surface(*f) == Some(s)));
        Ok(Some(Self {
            surface: one,
            cuts: cuts.iter().map(|(_, r)| (&r.curve, r.over)).collect(),
            sides,
            bared,
        }))
    }

    /// Whether this end's face passes `other`'s through one of its sides.
    fn through_a_side(
        &self,
        other: &Self,
        body: &Brep,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, GeomError> {
        for a in self.sides.iter().flatten().filter(|s| s.carried && !s.flat) {
            for b in other.sides.iter().flatten() {
                if a.support != b.support {
                    continue;
                }
                let [a, b] = [a.piece(body), b.piece(body)];
                if near(
                    &boxed(&[a], budget, stop)?,
                    &boxed(&[b], budget, stop)?,
                    tol,
                ) && crosses(&[a], &[b], tol, budget, stop)?
                {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    /// Whether this end's face passes `other`'s plane and comes back between its sides.
    fn between_the_sides(
        &self,
        other: &Self,
        body: &Brep,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, GeomError> {
        let (true, Some(wall), Some(Surface::Plane(flat)), [Some(c), Some(d)]) =
            (self.bared, self.surface, other.surface, &other.sides)
        else {
            return Ok(false);
        };
        // over its whole domain, which only a surface that closes on itself has bounds for
        let domain = wall.domain();
        let whole = |d: ParamDomain| match d {
            ParamDomain::Periodic { period, base, .. } => Extent1d::new(base, base + period),
            ParamDomain::Bounded(over) => Some(over),
            _ => None,
        };
        let (Some(u), Some(v)) = (whole(domain.u), whole(domain.v)) else {
            return Ok(false);
        };
        let mut rim = other.cuts.clone();
        rim.extend([(&c.curve, c.over), (&d.curve, d.over)]);
        let corners = (rim.iter()).flat_map(|(c, over)| {
            let b = c.enclose_over(over.min(), over.max());
            [
                Point3::new(b.x.lo, b.y.lo, b.z.lo),
                Point3::new(b.x.hi, b.y.hi, b.z.hi),
            ]
        });
        let Some(hull) = Extent3d::hull(corners) else {
            return Ok(false);
        };
        let [x, y] = flat.foot_over(&hull, tol);
        let on_flat = Extent2d::from_bounds(x.lo, y.lo, x.hi, y.hi);
        let (Some(on_flat), Some(on_wall)) = (
            on_flat,
            Extent2d::from_bounds(u.min(), v.min(), u.max(), v.max()),
        ) else {
            return Ok(false);
        };
        let met = analytic::intersect(
            wall,
            &on_wall,
            &Surface::Plane(*flat),
            &on_flat,
            [Accuracy::ZERO; 2],
            body.resolution(),
        );
        let Closed::Solved(Intersection::Pieces { curves, .. }) = met else {
            return Ok(false);
        };
        for c in curves {
            // the stored span of a whole conic is its period, to the rounding of the ends
            if matches!(c.curve, Curve::Circle(_) | Curve::Ellipse(_))
                && c.span.length() >= TAU - 4.0 * TAU * f64::EPSILON
                && within(
                    &rim,
                    (flat, c.curve.point(c.span.min())),
                    &hull,
                    tol,
                    budget,
                    stop,
                )?
            {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

impl Side {
    fn piece<'a>(&'a self, body: &'a Brep) -> Piece<'a> {
        Piece {
            curve: &self.curve,
            over: self.over,
            on: On::Body(body, self.support),
        }
    }

    /// The body's edge between end face `wall` and `support` at vertex `v`, from `v` to `to`,
    /// carried on where it has to be. `None` where there is none, or `to` is off it by more than
    /// `reach`.
    fn read(
        body: &Brep,
        (v, wall, support): (VertexId, FaceId, FaceId),
        (to, reach, tol): (Point3, f64, f64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, GeomError> {
        let Ok(Some(e)) = crate::corner::shared_edge_at(body, wall, support, v) else {
            return Ok(None);
        };
        let Some(edge) = body.edge(e) else {
            return Ok(None);
        };
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(None);
        };
        let (from, far) = match edge.ends() {
            [a, b] if a == v && b != v => (interval.min(), interval.max()),
            [a, b] if b == v && a != v => (interval.max(), interval.min()),
            _ => return Ok(None),
        };
        let foot = match curve.invert_within(to, None, budget, stop) {
            Ok(Inversion::Inside(foot) | Inversion::Outside(foot)) => foot,
            Err(e) => return unread(e).map(|()| None),
        };
        if foot.distance > reach {
            return Ok(None);
        }
        let to_far = (curve.point(far) - to).length() <= reach;
        let at = match curve.domain().period() {
            _ if to_far => far,
            None => foot.at,
            // on the edge where it is there, and otherwise past `v`, away from the edge
            Some(period) => {
                let turns = ((foot.at - interval.min()) / period).floor();
                let up = foot.at - turns * period;
                if up > interval.max() && from < far {
                    up - period
                } else {
                    up
                }
            }
        };
        let flat = !curved(body, wall, tol, budget, stop)?;
        let carried = if from < far { at < from } else { at > from };
        Ok(Extent1d::new(from.min(at), from.max(at)).map(|over| Self {
            support,
            flat,
            curve: curve.clone(),
            over,
            carried,
        }))
    }
}

/// Whether `p` lies within the closed `rim`, both on the plane `flat` and within `hull`.
///
/// A ray from `p` crosses the rim an odd number of times from within. One that comes on an end of a
/// curve or runs along it is not counted, and another way is tried.
fn within(
    rim: &[(&Curve, Extent1d)],
    (flat, p): (&Plane, Point3),
    hull: &Extent3d,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, GeomError> {
    /// The ways tried, a radian apart.
    const WAYS: u32 = 5;
    let frame = flat.frame();
    let (x, y) = (Vec3::from(frame.x()), Vec3::from(frame.y()));
    let Some(over) = Extent1d::new(0.0, 2.0 * hull.max_distance_to_point(p)) else {
        return Ok(false);
    };
    'ways: for way in 0..WAYS {
        let (s, c) = fmath::sin_cos(f64::from(way));
        let Ok(ray) = Line::new(p, x * c + y * s) else {
            return Ok(false);
        };
        let ray = Curve::Line(ray);
        let mut count = 0_usize;
        for &(c, on) in rim {
            let met = match ray.meetings(over, c, on, tol, budget, stop) {
                Ok(met) => met,
                Err(e) => return unread(e).map(|()| false),
            };
            for meeting in &met.meets {
                match *meeting {
                    Meeting::Point { t: [_, t], .. } if on.min() < t && t < on.max() => count += 1,
                    _ => continue 'ways,
                }
            }
        }
        return Ok(count % 2 == 1);
    }
    Ok(false)
}
