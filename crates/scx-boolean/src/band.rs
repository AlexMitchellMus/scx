// Written for solidcorex. Apache-2.0.
//! The two bands between the circles a cone and a ball centred on its axis cross in (PF4383:
//! the pin's `wall_strips::band_witness` and `rings`, #29896).
//!
//! A ball that stands out of a cone by a hair past the contact tolerance crosses its wall in
//! two circles close together, and between them a band of each surface lies within the
//! intersection tolerance of the other. A section's sides there read nothing (the surfaces
//! agree to the tolerance across it), and a point inside a band lies within the other
//! surface's tolerance, where a point query is sure of no side, or, read exactly, on the side
//! the band's middle happens to fall (with the ball a hair off the axis, the far side, and the
//! cone's band was read out of the ball while the ball's was in the cone: the difference was
//! not a closed solid). So each band takes the class of the region the other operand has beside
//! its own band there: inside the ball for the cone's band, on the cone's side away from the
//! ball's centre for the ball's. No other face of that operand may pass between the two bands'
//! middles; one that is not proved to stay clear leaves a region whose place is not told, and the
//! pair is refused.
//!
//! **The proof**, as the pin reads it, for a ball whose centre lies on the cone's axis; `t` is the
//! intersection tolerance. The band's piece is bounded by two circles about the axis
//! (each closed, with at most one run of other edges, a seam, from one to the other), and the
//! other operand has a piece bounded by the same two circles, each within half the sagitta of
//! the other's; every circle lies within half the sagitta of both surfaces. The sagitta of the
//! ball's arc between the circles is at most `2t`, and the band's middle lies more than half
//! the ball's radius from its centre. The cone's band then lies inside the ball and the ball's
//! outside the chord the cone's band is, each beside the other's face all along it.
//!
//! The pin asks for the region of a point a hundred intersection tolerances, 2e-3 mm, past the
//! band. Where the other operand has another wall nearer than that, the point is past it (PF11324).
//!
//! Deviations from the pin, both where scx builds a ball off the axis as the pin reads it
//! (`scx_ssi`'s coaxial pairs, PF4383) and the pin classifies the bands by its radial sectors
//! instead (it finds them coincident and drops one). The circles are then those of the ball with its
//! centre moved, onto the axis or to where it stands in the plane of the axis and the cone's seam,
//! and the proof holds of that ball: the bands are on one side of each other all round it. It says
//! nothing of the ball as stored, which off the axis by more than the sagitta stands the other way
//! on a part of the circle. So the move is held to the resolution, and both circles have to be on
//! one ball moved by no more than that: the class is right for operands the resolution or less from
//! those given, and no wall or gap it closes or opens is thicker. And the
//! seam may be split in two by the touch point where the ball's own seam circle meets the
//! cone at the band's middle.

use scx_brep::{EdgeShape, FaceId, FaceSide, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use crate::classify::{Class, class_of};
use crate::error::{BooleanDefect, BooleanError, BooleanRefusal};
use crate::geom::{Operands, Side};
use crate::imprint::Imprint;
use crate::plane_strip::Between;

/// The length of the cross product of two unit axes within which they are parallel (the
/// pin's `PARALLEL`).
const PARALLEL: f64 = 1.0e-9;

/// A circle about the cone's axis: its distance from the axis, its height over the ball's
/// centre, and a point of it.
#[derive(Clone, Copy)]
struct Ring {
    radius: f64,
    height: f64,
    point: Point3,
}

/// Where the draft face `f` of `side` and a piece of the other operand are the two bands (the
/// module's proof): the class `f` takes, by the region the other operand has beside its band;
/// `None` where they are not proved to be.
///
/// # Errors
///
/// [`BooleanRefusal::ThinnerThanResolution`] on the two faces where another face of the other
/// operand is not proved to stay clear of the space between the bands; those of the feet.
// perf: a surface-kind check per face of the other operand; the rings read only where a cone
// meets a ball centred on its axis; for a band, one walk of the other's face boxes about a point.
pub(crate) fn band_class(
    between: &mut Between<'_>,
    m: &Imprint,
    side: Side,
    f: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Class>, BooleanError> {
    let ops = between.ops;
    let Some(Beside {
        faces: [mine, g],
        middle,
        away,
    }) = beside(ops, m, side, f)
    else {
        return Ok(None);
    };
    let (other, defect) = (side.other(), || BooleanError::Defect(BooleanDefect::Draft));
    let across = ops.of(other).face(g).ok_or_else(defect)?;
    let faces = match side {
        Side::A => [mine, g],
        Side::B => [g, mine],
    };
    let refused = || BooleanError::Refused(BooleanRefusal::ThinnerThanResolution { faces });
    let Some(foot) = between.foot(other, across, middle, budget, stop)? else {
        return Err(refused());
    };
    if !between.clear(other, g, [foot.point, middle], budget, stop)? {
        return Err(refused());
    }
    let normal = across
        .surface()
        .normal(foot.uv, [Approach::Above; 2])
        .ok_or_else(refused)?;
    let on = if normal.dot(away) > 0.0 {
        FaceSide::Front
    } else {
        FaceSide::Back
    };
    let region = across.shell(on).region().id();
    Ok(Some(class_of(ops.of(other), region)))
}

/// A band by its pair.
struct Beside {
    /// The operand's face the band is a piece of, then the other operand's it lies beside.
    faces: [FaceId; 2],
    /// The band's middle on its own surface, over a point of its low circle.
    middle: Point3,
    /// The direction off the other face the band lies in there.
    away: Vec3,
}

/// The pair the module's proof gives the draft face `f` of `side`; `None` where the proof does not
/// hold.
fn beside(ops: Operands<'_>, m: &Imprint, side: Side, f: FaceId) -> Option<Beside> {
    let zone = ops.a.resolution().zone().mm();
    // the pin's `xsect_tol_3d` at normal size: twice the zone tolerance
    let reach = 2.0 * zone;
    let &(_, mine) = m
        .pieces
        .iter()
        .find_map(|(k, ps)| (k.0 == side && ps.contains(&f)).then_some(k))?;
    let own = ops.of(side).face(mine)?;
    for (&(s, g), pieces) in &m.pieces {
        if s == side {
            continue;
        }
        let Some(wall) = ops.of(s).face(g) else {
            continue;
        };
        let (cone, ball, towards) = match (own.surface(), wall.surface()) {
            (Surface::Cone(c), Surface::Sphere(b)) => (c, b, -1.0),
            (Surface::Sphere(b), Surface::Cone(c)) => (c, b, 1.0),
            _ => continue,
        };
        let axis = cone.frame().z().as_vec() * cone.sense().sign();
        let centre = ball.frame().origin();
        let radius = ball.radius().mm();
        let over = centre - cone.frame().origin();
        let up = over.dot(axis);
        let off = (over - axis * up).length();
        if off > zone {
            continue;
        }
        let Some([low, high]) = rings(m, f, centre, axis, reach) else {
            continue;
        };
        let half = 0.5 * fmath::hypot(low.radius - high.radius, low.height - high.height);
        let middle = (
            0.5 * (low.radius + high.radius),
            0.5 * (low.height + high.height),
        );
        let length = fmath::hypot(middle.0, middle.1);
        // half² / (R + √(R² − half²)), the sagitta
        let apart = half * half / (radius + (radius * radius - half * half).sqrt());
        // (a NaN sagitta is none)
        if apart.is_nan() || apart > 2.0 * reach || length <= 0.5 * radius {
            continue;
        }
        let same = |a: &Ring, b: &Ring| {
            fmath::hypot(a.radius - b.radius, a.height - b.height) <= 0.5 * apart
        };
        // Both circles on one ball, its centre moved square to the axis by no more than it stands
        // off it (the module docs): a move by `s` changes a circle's distance from the centre by
        // `s` times the slope of the ray to it.
        let over_ball = |r: &Ring| {
            let far = fmath::hypot(r.radius, r.height);
            (far - radius, r.radius / far)
        };
        let [(e, c), (h, d)] = [over_ball(&low), over_ball(&high)];
        let moved = ((e * c + h * d) / (c * c + d * d)).clamp(-off, off);
        let on_both = |r: &Ring| {
            let (e, c) = over_ball(r);
            (e - moved * c).abs() <= 0.5 * apart
                && (cone.radius().mm() + cone.slope() * (up + r.height) - r.radius).abs()
                    <= 0.5 * apart
        };
        if !(on_both(&low) && on_both(&high)) {
            continue;
        }
        // the same circles bound a piece of the other surface
        let matched = pieces.iter().any(|&p| {
            rings(m, p, centre, axis, reach).is_some_and(|[a, b]| same(&low, &a) && same(&high, &b))
        });
        if !matched {
            continue;
        }
        let from = if towards > 0.0 { radius } else { length };
        let out = low.point - centre;
        let out = (out - axis * out.dot(axis)) / low.radius;
        let along = out * (middle.0 / length) + axis * (middle.1 / length);
        return Some(Beside {
            faces: [mine, g],
            middle: centre + along * from,
            away: along * towards,
        });
    }
    None
}

/// The two circles about `axis` through `centre` that bound the draft face `f`, the lower
/// first, where its edges are those, each closed (one edge, or arcs that meet end to end all
/// round), and at most one run of edges from one to the other, a seam ([`seam_across`]);
/// `None` otherwise (the pin's `rings`).
fn rings(m: &Imprint, f: FaceId, centre: Point3, axis: Vec3, reach: f64) -> Option<[Ring; 2]> {
    let face = m.draft.face(f)?;
    let mut found: Vec<(Ring, Vec<VertexId>)> = Vec::new();
    let mut seams: Vec<[VertexId; 2]> = Vec::new();
    let mut edges = Vec::new();
    for u in face.uses() {
        let e = u.edge()?;
        if edges.contains(&e.id()) {
            continue;
        }
        edges.push(e.id());
        let ends = e.ends();
        let EdgeShape::Curve { curve, interval } = e.shape()? else {
            return None;
        };
        let ring = match curve {
            Curve::Circle(c) => {
                let off = c.frame().origin() - centre;
                let height = off.dot(axis);
                let about = axis.cross(c.frame().z().as_vec()).length() <= PARALLEL
                    && (off - axis * height).length() <= reach;
                about.then_some((c.radius().mm(), height))
            }
            _ => None,
        };
        let Some((radius, height)) = ring else {
            seams.push(ends);
            continue;
        };
        let point = curve.point(0.5 * (interval.min() + interval.max()));
        match found
            .iter_mut()
            .find(|(r, _)| fmath::hypot(r.radius - radius, r.height - height) <= reach)
        {
            Some((_, vs)) => vs.extend(ends),
            None => found.push((
                Ring {
                    radius,
                    height,
                    point,
                },
                ends.to_vec(),
            )),
        }
    }
    found.sort_by(|a, b| a.0.height.total_cmp(&b.0.height));
    let [(low, low_ends), (high, high_ends)] = found.as_slice() else {
        return None;
    };
    let closed = |ends: &[VertexId]| {
        ends.iter()
            .all(|v| ends.iter().filter(|w| *w == v).count() == 2)
    };
    let whole = closed(low_ends)
        && closed(high_ends)
        && seam_across(&seams, low_ends, high_ends)
        && low.radius > 0.0
        && high.radius > 0.0;
    whole.then_some([*low, *high])
}

/// Whether `seams` is no edge, or one run of edges end to end from a vertex of the low circle
/// to one of the high circle through vertices of neither. The pin's seam is one edge; here a
/// curve-surface contact on the seam (the ball's seam circle touching the cone at the band's
/// middle, a tangent point) splits it in two.
fn seam_across(seams: &[[VertexId; 2]], low: &[VertexId], high: &[VertexId]) -> bool {
    if seams.is_empty() {
        return true;
    }
    let count = |v: &VertexId| seams.iter().flatten().filter(|w| *w == v).count();
    let (mut lows, mut highs) = (0, 0);
    for v in seams.iter().flatten() {
        match (count(v), low.contains(v), high.contains(v)) {
            (1, true, false) => lows += 1,
            (1, false, true) => highs += 1,
            (2, false, false) => {}
            _ => return false,
        }
    }
    lows == 1 && highs == 1
}
