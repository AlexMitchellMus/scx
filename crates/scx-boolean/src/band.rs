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
//! instead (it finds them coincident and drops one). The two circles are then not on the ball as
//! stored, nor, in general, on any ball: `scx_ssi` turns one meridian, the ball's circle with its
//! centre `moved` off the axis in the plane of the cone's seam, about the axis. The proof is of the
//! surface that turning gives, [`Turned`]: about the axis it is the same all round, so the order of
//! the two bands in one half plane is their order in each, and the witness is taken on it. With
//! `moved` 0 it is a ball on the axis. In every half plane its circle's centre is `moved` from the
//! axis and the ball's own `off` from it, so no point of the one is farther than `|moved| + off`
//! from the other. That sum is held to the resolution: the class is right for operands that near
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
/// centre, a point of it, and how far a place of the edge may stand off the circle about the axis with
/// that radius and height: its own centre's distance from the axis, and its plane's tilt over its
/// radius.
#[derive(Debug, Clone, Copy)]
struct Ring {
    radius: f64,
    height: f64,
    point: Point3,
    loose: f64,
}

/// The surface the ball's meridian circle, of the ball's radius, sweeps about the cone's axis with
/// its centre `moved` from the axis, outward positive, at the height of the ball's own.
#[derive(Debug, Clone, Copy)]
struct Turned {
    radius: f64,
    moved: f64,
}

impl Turned {
    /// The height of a place at `radius` from the axis and `height` over the centre, out of the circle.
    fn over(&self, radius: f64, height: f64) -> f64 {
        fmath::hypot(radius - self.moved, height) - self.radius
    }

    /// The farthest a place of it stands from the ball, whose centre is `off` the axis; or the other
    /// way about.
    fn off_ball(&self, off: f64) -> f64 {
        self.moved.abs() + off
    }

    /// The surface both of `rings` lie on within `within`, their own looseness counted, and no farther
    /// than `zone` from the ball of `radius` whose centre is `off` the axis: the ball moved onto the
    /// axis where that is one, else the circle about the axis fitted to the rings.
    fn through(rings: [&Ring; 2], radius: f64, off: f64, within: f64, zone: f64) -> Option<Self> {
        let on_axis = Self { radius, moved: 0.0 };
        // moving the centre by `s` takes `s` times the slope of the ray off a circle's distance
        let slope = |r: &Ring| r.radius / fmath::hypot(r.radius, r.height);
        let [c, d] = rings.map(slope);
        let [e, h] = rings.map(|r| on_axis.over(r.radius, r.height));
        let moved = (e * c + h * d) / (c * c + d * d);
        [on_axis, Self { radius, moved }].into_iter().find(|t| {
            t.off_ball(off) <= zone
                && rings
                    .iter()
                    .all(|r| t.over(r.radius, r.height).abs() + r.loose <= within)
        })
    }
}

/// The two bands between `rings`, in a half plane of the axis.
#[derive(Debug, Clone, Copy)]
struct Bands {
    on: Turned,
    /// The middle of the chord between the rings, from the axis and over the ball's centre: a place
    /// of the cone's band.
    chord: [f64; 2],
    /// The direction out of the surface's circle through it.
    out: [f64; 2],
    /// The arc's height over the chord there.
    apart: f64,
}

impl Bands {
    /// The place of the surface's band straight out from the chord's middle.
    fn arc(&self) -> [f64; 2] {
        let Turned { radius, moved } = self.on;
        [moved + self.out[0] * radius, self.out[1] * radius]
    }
}

/// The bands of the module's proof between `low` and `high`: of a ball of `radius`, its centre `off` the
/// axis, and of the cone, whose radius at a height over that centre is `wall`. `None` where the proof
/// does not hold.
fn bands(
    [low, high]: [&Ring; 2],
    radius: f64,
    off: f64,
    wall: impl Fn(f64) -> f64,
    zone: f64,
) -> Option<Bands> {
    let half = 0.5 * fmath::hypot(low.radius - high.radius, low.height - high.height);
    // half² / (R + √(R² − half²)), the sagitta
    let apart = half * half / (radius + (radius * radius - half * half).sqrt());
    // (a NaN sagitta is none)
    if apart.is_nan() || apart > 4.0 * zone {
        return None;
    }
    let within = 0.5 * apart;
    let on = Turned::through([low, high], radius, off, within, zone)?;
    let on_wall = |r: &&Ring| (wall(r.height) - r.radius).abs() + r.loose <= within;
    if ![low, high].iter().all(on_wall) {
        return None;
    }
    let chord = [
        0.5 * (low.radius + high.radius),
        0.5 * (low.height + high.height),
    ];
    // from the circle's own centre
    let far = fmath::hypot(chord[0] - on.moved, chord[1]);
    if far <= 0.5 * radius {
        return None;
    }
    let out = [(chord[0] - on.moved) / far, chord[1] / far];
    Some(Bands {
        on,
        chord,
        out,
        apart,
    })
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
        let axis_off = over - axis * up;
        let off = axis_off.length();
        if off > zone {
            continue;
        }
        // the ball's centre laid on the axis, which the rings are read about
        let on_axis = centre - axis_off;
        let Some([low, high]) = rings(m, f, on_axis, axis, reach) else {
            continue;
        };
        let wall_at = |h: f64| cone.radius().mm() + cone.slope() * (up + h);
        let Some(found) = bands([&low, &high], radius, off, wall_at, zone) else {
            continue;
        };
        let same = |a: &Ring, b: &Ring| {
            fmath::hypot(a.radius - b.radius, a.height - b.height) + a.loose + b.loose
                <= 0.5 * found.apart
        };
        // the same circles bound a piece of the other surface
        let matched = pieces.iter().any(|&p| {
            rings(m, p, on_axis, axis, reach)
                .is_some_and(|[a, b]| same(&low, &a) && same(&high, &b))
        });
        if !matched {
            continue;
        }
        let across = low.point - on_axis;
        let across = (across - axis * across.dot(axis)) / low.radius;
        let place = |[r, h]: [f64; 2]| across * r + axis * h;
        // the ball's band is out of the cone's, on the surface the proof is of
        let on = if towards > 0.0 {
            found.arc()
        } else {
            found.chord
        };
        return Some(Beside {
            faces: [mine, g],
            middle: on_axis + place(on),
            away: place(found.out) * towards,
        });
    }
    None
}

/// The two circles about `axis` through its point `centre` that bound the draft face `f`, the lower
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
                let tilt = axis.cross(c.frame().z().as_vec()).length();
                let beside = (off - axis * height).length();
                (tilt <= PARALLEL && beside <= reach).then_some((
                    c.radius().mm(),
                    height,
                    beside + tilt * c.radius().mm(),
                ))
            }
            _ => None,
        };
        let Some((radius, height, loose)) = ring else {
            seams.push(ends);
            continue;
        };
        let point = curve.point(0.5 * (interval.min() + interval.max()));
        match found
            .iter_mut()
            .find(|(r, _)| fmath::hypot(r.radius - radius, r.height - height) <= reach)
        {
            // an arc of the same circle, which may stand off the first read of it
            Some((r, vs)) => {
                let from = fmath::hypot(r.radius - radius, r.height - height);
                r.loose = r.loose.max(from + loose);
                vs.extend(ends);
            }
            None => found.push((
                Ring {
                    radius,
                    height,
                    point,
                    loose,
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

#[cfg(test)]
mod tests {
    use super::*;

    const ZONE: f64 = 1e-5;

    fn ring([radius, height]: [f64; 2], loose: f64) -> Ring {
        Ring {
            radius,
            height,
            point: Point3::ORIGIN,
            loose,
        }
    }

    /// A ball of 10, its centre `off` the axis towards the seam, and the cone that cuts its circle there
    /// `s` inside its top: the two rings, the cone's radius by height, and the ball's radius.
    fn cut(off: f64, s: f64) -> ([[f64; 2]; 2], impl Fn(f64) -> f64) {
        let (radius, q) = (10.0, 0.01_f64);
        let l = radius - s;
        let h = (s * (2.0 * radius - s)).sqrt();
        let c = (1.0 - q * q).sqrt();
        let at = |t: f64| [off + c * l + t * h * q, -q * l + t * h * c];
        ([at(-1.0), at(1.0)], move |z: f64| off + l / c + q / c * z)
    }

    /// The review's body (1374L): a ball 4e-6 off the axis towards the seam, cut 2e-6 inside its top
    /// there. No ball within the resolution of it holds both circles all round. The surface its
    /// meridian sweeps does, in every half plane alike, and is nowhere farther than 8e-6 from it.
    #[test]
    fn the_bands_of_a_ball_off_the_axis_are_of_its_meridian_turned() {
        let (off, s) = (4e-6, 2e-6);
        let (rings, wall) = cut(off, s);
        let [low, high] = rings.map(|r| ring(r, 1e-15));
        // as the review finds: the ring's farthest place from any centre so near
        for [r, z] in rings {
            assert!(fmath::hypot(r, z.abs() - ZONE) - 10.0 > 3.89e-6);
        }
        let b = bands([&low, &high], 10.0, off, &wall, ZONE).unwrap();
        assert!((b.on.moved - off).abs() < 1e-11, "{b:?}");
        assert!((b.apart - s).abs() < 1e-11, "{b:?}");
        // the witnesses: on the cone inside the circle by the sagitta, and on the circle outside the cone
        assert!((b.on.over(b.chord[0], b.chord[1]) + s).abs() < 1e-11);
        assert!((wall(b.chord[1]) - b.chord[0]).abs() < 1e-11);
        let arc = b.arc();
        assert!(b.on.over(arc[0], arc[1]).abs() < 1e-11);
        assert!(arc[0] - wall(arc[1]) > 0.9 * s);
        // all round, what is told of the surface, and how far the ball as stored is from it
        let mut most = 0.0_f64;
        for i in 0..360 {
            let (sin, cos) = fmath::sin_cos(f64::from(i).to_radians());
            for k in -50..=50 {
                let (y, x) = fmath::sin_cos(f64::from(k) * 0.03);
                let [r, z] = [b.on.moved + 10.0 * x, 10.0 * y];
                let d = Point3::new(r * cos, r * sin, z).distance(Point3::new(off, 0.0, 0.0));
                most = most.max((d - 10.0).abs());
            }
        }
        assert!(
            most > 7.9e-6 && most <= b.on.off_ball(off) + 1e-13,
            "{most:e}"
        );
    }

    /// Off by more than half the resolution the turned surface may stand past the resolution from the
    /// ball, and nothing is told; nor where the rings' own places are as loose as their distance. A ball
    /// off across the seam, whose rings are of the ball on the axis, is told up to the resolution.
    #[test]
    fn bands_past_what_is_proved_are_none() {
        let read = |off: f64, seam: f64, loose: [f64; 2]| {
            let (rings, wall) = cut(seam, 2e-6);
            let [low, high] = [ring(rings[0], loose[0]), ring(rings[1], loose[1])];
            bands([&low, &high], 10.0, off, &wall, ZONE)
        };
        assert!(read(4.9e-6, 4.9e-6, [0.0; 2]).is_some());
        assert!(read(5.1e-6, 5.1e-6, [0.0; 2]).is_none());
        assert!(read(4e-6, -4e-6, [0.0; 2]).is_some());
        assert!(read(4e-6, 4e-6, [9e-7; 2]).is_some());
        assert!(read(4e-6, 4e-6, [1.1e-6, 0.0]).is_none());
        assert!(read(4e-6, 4e-6, [0.0, 1.1e-6]).is_none());
        assert_eq!(read(9e-6, 0.0, [0.0; 2]).unwrap().on.moved, 0.0);
        assert!(read(1.1e-5, 0.0, [0.0; 2]).is_none());
    }
}
