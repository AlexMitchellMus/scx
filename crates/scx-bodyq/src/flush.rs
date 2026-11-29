// Written for solidcorex. Apache-2.0. Ported in idea from solidcore's `query/flush_contact.rs`
// and the ops layer's `flush_contact_points` and `meets_each`; the method is new (research 74
// §6, §48b).
//! [`flush_contact`]: where two bodies lie face to face.
//!
//! Two faces are flush where their surfaces are one surface turned over (the outward
//! normals opposite) within the coincidence, and their regions overlap with area. The query
//! answers every such overlap, not a sample of points:
//!
//! 1. **Candidates.** The two face trees are walked together ([`faces_within`], on BW3's
//!    bounds) for the pairs of faces whose certified boxes come within the coincidence.
//! 2. **One surface.** Each candidate pair is tested in closed form: two planes by
//!    [`plane_bound`] with the second turned over; two cylinders by their axes' distance and
//!    tilt and their radii; two spheres by their centres and radii. One convex and one
//!    concave is required of round faces (a peg in a hole, a ball in a seat); two convex
//!    faces of one radius on one axis cannot both be boundary there.
//! 3. **Overlap.** Both faces are drawn in a chart of the first face's surface: its plane's
//!    frame; `(r phi, h)` about a cylinder's axis; `(r phi, r lat)` on a sphere, all in
//!    millimetres. A round face's loops must be made of uses whose pcurves run along one uv
//!    direction (circles about the axis, rulings, meridians, poles), which the chart takes
//!    to straight lines. The second face is repeated a turn either way where its angles
//!    could meet the first's, and the regions are intersected by `scx_planar::boolean`.
//! 4. **Area.** A plane's and a cylinder's charts keep area; a sphere's area is
//!    `-r * sum of the integral of sin(y / r) dx` round the overlap's loops.
//!
//! A pair the closed forms do not reach (cones, tori, NURBS, a slanted pcurve on a round
//! face, an overlay the certified crossings cannot settle) is answered as [`Unsettled`],
//! never guessed.

use core::f64::consts::{PI, TAU};

use scx_brep::{Brep, EdgeShape, Face, FaceId, UseGeom};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, RegionBooleanError, RegionOp, Segment, boolean};
use scx_surface::{CREASE, Plane, Surface, plane_bound};

use crate::contact::faces_within;
use crate::error::{BodyqDefect, BodyqError};
use crate::geom::coincidence;
use crate::reads::outward_normal;

/// Where two bodies lie face to face.
#[derive(Debug, Clone, Default)]
pub struct FlushContact {
    /// The flush pairs, in order of face ids.
    pub flush: Vec<Flush>,
    /// The pairs that may be flush but the closed forms cannot settle, in order of face ids.
    pub unsettled: Vec<Unsettled>,
}

/// Two faces flush over an overlap.
#[derive(Debug, Clone)]
pub struct Flush {
    /// The face of the first body.
    pub a: FaceId,
    /// The face of the second body.
    pub b: FaceId,
    /// The chart the overlap is drawn in: of `a`'s surface.
    pub chart: Chart,
    /// The overlap's regions in the chart, at the first body's resolution.
    pub overlap: Vec<Region>,
    /// The overlap's area on the surface, in square millimetres.
    pub area: f64,
}

/// A chart of one surface, in millimetres.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Chart {
    /// A plane: `(x, y)` in the frame's plane.
    Plane {
        /// The plane's frame.
        frame: Frame,
    },
    /// A cylinder: `(r phi, h)`, `phi` counter-clockwise about the frame's z from its x, `h`
    /// along z.
    Cylinder {
        /// The axis frame.
        frame: Frame,
        /// The radius, in millimetres.
        radius: f64,
    },
    /// A sphere: `(r phi, r lat)`, `phi` as a cylinder's, `lat` from the equator toward z.
    Sphere {
        /// The frame at the centre.
        frame: Frame,
        /// The radius, in millimetres.
        radius: f64,
    },
}

impl Chart {
    /// The point of the surface at chart point `p`.
    #[must_use]
    pub fn place(&self, p: Point2) -> Point3 {
        match *self {
            Self::Plane { frame } => {
                frame.origin() + (frame.x().as_vec() * p.x + frame.y().as_vec() * p.y)
            }
            Self::Cylinder { frame, radius } => {
                let phi = p.x / radius;
                frame.origin()
                    + (frame.x().as_vec() * (radius * fmath::cos(phi))
                        + frame.y().as_vec() * (radius * fmath::sin(phi))
                        + frame.z().as_vec() * p.y)
            }
            Self::Sphere { frame, radius } => {
                let (phi, lat) = (p.x / radius, p.y / radius);
                let c = radius * fmath::cos(lat);
                frame.origin()
                    + (frame.x().as_vec() * (c * fmath::cos(phi))
                        + frame.y().as_vec() * (c * fmath::sin(phi))
                        + frame.z().as_vec() * (radius * fmath::sin(lat)))
            }
        }
    }
}

/// A pair of faces that may be flush, unsettled.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Unsettled {
    /// The face of the first body.
    pub a: FaceId,
    /// The face of the second body.
    pub b: FaceId,
    /// Why.
    pub why: FlushDoubt,
}

/// Why a pair of faces is [`Unsettled`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum FlushDoubt {
    /// The surfaces are not two planes, two cylinders or two spheres (cones, tori, NURBS,
    /// or a NURBS face beside an analytic one), so no closed form says they are one.
    Surface,
    /// A face's boundary has an edge the chart does not take to a line or an arc: on a
    /// plane, an edge that is neither a line nor a circle; on a round face, a pcurve that
    /// does not run along one uv direction.
    Edge,
    /// A face's loops are no region in the chart (a round face bounded by two whole
    /// circles with no seam between them, say).
    Loops,
    /// The certified crossings cannot settle the overlay within the resolution (two
    /// boundaries tangent within it, say).
    Overlay,
}

/// Where `a` and `b` lie face to face: every pair of a face of `a` and a face of `b` whose
/// surfaces are one surface turned over within the coincidence, with the regions where the
/// faces overlap (research 74 §6, the port of `flush_contact`; it replaces the centroid
/// test, which compared a face's centroid with the other's plane and never asked whether
/// the faces overlap).
///
/// The coincidence is the coarser of the two bodies'. Work is [`faces_within`]'s walk, a
/// unit per pair of atoms the overlays cross, and nothing for a pair the closed forms reject.
///
/// # Errors
///
/// [`BodyqError::Exhausted`] and [`BodyqError::Cancelled`] from the budget and `stop`;
/// [`BodyqRefusal::EmptyBody`](crate::BodyqRefusal::EmptyBody) for a body with no face;
/// [`BodyqDefect::Overlay`] for an overlay whose pieces do not close; a face's outward
/// normal's own errors.
pub fn flush_contact(
    a: &Brep,
    b: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<FlushContact, BodyqError> {
    let within = coincidence(a, None).max(coincidence(b, None));
    let res = a.resolution();
    let mut out = FlushContact::default();
    for (ia, ib) in faces_within(a, b, within, budget, stop)? {
        stop.check()?;
        let (Some(fa), Some(fb)) = (a.face(ia), b.face(ib)) else {
            continue;
        };
        let doubt = |why| Unsettled { a: ia, b: ib, why };
        let chart = match one_surface(a, fa, b, fb, within)? {
            Same::No => continue,
            Same::Doubt(why) => {
                out.unsettled.push(doubt(why));
                continue;
            }
            Same::Yes(chart) => chart,
        };
        match overlap(&chart, fa, fb, within, res, budget, stop)? {
            Ok(overlap) if overlap.is_empty() => {}
            Ok(overlap) => {
                let area = overlap.iter().map(|r| area(&chart, r)).sum();
                out.flush.push(Flush {
                    a: ia,
                    b: ib,
                    chart,
                    overlap,
                    area,
                });
            }
            Err(why) => out.unsettled.push(doubt(why)),
        }
    }
    Ok(out)
}

/// Whether two faces' surfaces are one surface turned over.
enum Same {
    No,
    Doubt(FlushDoubt),
    Yes(Chart),
}

/// A point of `face`'s surface (at its uv box's middle) and the outward normal there.
fn sample(body: &Brep, face: Face<'_>) -> Result<Option<(Point3, Vec3)>, BodyqError> {
    let uv = face
        .uv_box()
        .ok_or_else(|| BodyqError::Defect(BodyqDefect::NoUvBox { face: face.id() }))?
        .mid();
    Ok(outward_normal(body, face.id(), uv)?.map(|n| (face.surface().point(uv), n)))
}

/// `frame` turned so its z is along `n`.
fn along(frame: &Frame, n: Vec3) -> Option<Frame> {
    let z = frame.z().as_vec();
    if z.dot(n) >= 0.0 {
        Some(*frame)
    } else {
        Frame::new(frame.origin(), -z, frame.x().as_vec())
    }
}

/// Whether `fa` of `a` and `fb` of `b` lie on one surface with opposite outward normals.
fn one_surface(
    a: &Brep,
    fa: Face<'_>,
    b: &Brep,
    fb: Face<'_>,
    within: f64,
) -> Result<Same, BodyqError> {
    let (sa, sb) = (fa.surface(), fb.surface());
    let analytic = |s: &Surface| {
        matches!(
            s,
            Surface::Plane(_) | Surface::Cylinder(_) | Surface::Sphere(_)
        )
    };
    if analytic(sa) && analytic(sb) && core::mem::discriminant(sa) != core::mem::discriminant(sb) {
        return Ok(Same::No);
    }
    if !analytic(sa) || !analytic(sb) {
        return Ok(Same::Doubt(FlushDoubt::Surface));
    }
    let (Some((pa, na)), Some((pb, nb))) = (sample(a, fa)?, sample(b, fb)?) else {
        return Ok(Same::Doubt(FlushDoubt::Surface));
    };
    Ok(match (sa, sb) {
        (Surface::Plane(qa), Surface::Plane(qb)) => {
            let turned = along(qb.frame(), nb).and_then(|f| along(&f, -nb));
            let (Some(fa_out), Some(fb_in), Some(bx)) =
                (along(qa.frame(), na), turned, fa.bounding_box())
            else {
                return Ok(Same::Doubt(FlushDoubt::Surface));
            };
            match plane_bound(&Plane::new(fa_out), &Plane::new(fb_in), &bx) {
                Ok(d) if d <= within => Same::Yes(Chart::Plane { frame: *qa.frame() }),
                _ => Same::No,
            }
        }
        (Surface::Cylinder(ca), Surface::Cylinder(cb)) => {
            let (fra, frb) = (ca.frame(), cb.frame());
            let (za, zb) = (fra.z().as_vec(), frb.z().as_vec());
            let sin = za.cross(zb).length();
            let Some(bx) = fa.bounding_box() else {
                return Ok(Same::Doubt(FlushDoubt::Surface));
            };
            let d = frb.origin() - fra.origin();
            let off = (d - za * d.dot(za)).length();
            let reach = (bx.max() - bx.min()).length() + (bx.mid() - fra.origin()).length();
            let (ra, rb) = (ca.radius().mm(), cb.radius().mm());
            let gap = off + sin * (reach + d.length()) + (ra - rb).abs();
            let convex = |p: Point3, n: Vec3, f: &Frame| {
                let v = p - f.origin();
                let z = f.z().as_vec();
                n.dot(v - z * v.dot(z)) > 0.0
            };
            if sin > CREASE || gap > within || convex(pa, na, fra) == convex(pb, nb, frb) {
                Same::No
            } else {
                Same::Yes(Chart::Cylinder {
                    frame: *fra,
                    radius: ra,
                })
            }
        }
        (Surface::Sphere(ka), Surface::Sphere(kb)) => {
            let (fra, frb) = (ka.frame(), kb.frame());
            let (ra, rb) = (ka.radius().mm(), kb.radius().mm());
            let gap = (frb.origin() - fra.origin()).length() + (ra - rb).abs();
            let convex = |p: Point3, n: Vec3, f: &Frame| n.dot(p - f.origin()) > 0.0;
            if gap > within || convex(pa, na, fra) == convex(pb, nb, frb) {
                Same::No
            } else {
                Same::Yes(Chart::Sphere {
                    frame: *fra,
                    radius: ra,
                })
            }
        }
        _ => Same::No,
    })
}

/// The overlap of `fa` and `fb` in `chart`: `Ok(Err(_))` for a pair the chart or the
/// overlay cannot settle.
fn overlap(
    chart: &Chart,
    fa: Face<'_>,
    fb: Face<'_>,
    within: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<Vec<Region>, FlushDoubt>, BodyqError> {
    let drawn = |face| match chart {
        Chart::Plane { frame } => plane_loops(face, frame, within),
        _ => round_loops(chart, face, within),
    };
    let (la, lb) = match (drawn(fa), drawn(fb)) {
        (Ok(la), Ok(lb)) => (la, lb),
        (Err(why), _) | (_, Err(why)) => return Ok(Err(why)),
    };
    let shifts = match *chart {
        Chart::Plane { .. } => vec![0.0],
        Chart::Cylinder { radius, .. } | Chart::Sphere { radius, .. } => {
            turns(&la, &lb, TAU * radius)
        }
    };
    let Some(ra) = region(la, 0.0, res) else {
        return Ok(Err(FlushDoubt::Loops));
    };
    let mut rb = Vec::with_capacity(shifts.len());
    for dx in shifts {
        let Some(r) = region(lb.clone(), dx, res) else {
            return Ok(Err(FlushDoubt::Loops));
        };
        rb.push(r);
    }
    let rb: Vec<&Region> = rb.iter().collect();
    match boolean(&[&ra], &rb, RegionOp::Intersect, res, budget, stop) {
        Ok(pieces) => Ok(Ok(pieces.into_iter().map(|p| p.region).collect())),
        Err(RegionBooleanError::Exhausted(e)) => Err(e.into()),
        Err(RegionBooleanError::Stopped) => Err(BodyqError::Cancelled),
        Err(RegionBooleanError::Undecided) => Ok(Err(FlushDoubt::Overlay)),
        Err(_) => Err(BodyqError::Defect(BodyqDefect::Overlay { face: fa.id() })),
    }
}

/// The shifts by whole turns (`period` long in the chart) that bring `b`'s loops over
/// `a`'s along x.
fn turns(a: &[Vec<Segment>], b: &[Vec<Segment>], period: f64) -> Vec<f64> {
    let span = |loops: &[Vec<Segment>]| {
        loops
            .iter()
            .flatten()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), s| {
                let (p, q) = (s.start(), s.end());
                (lo.min(p.x).min(q.x), hi.max(p.x).max(q.x))
            })
    };
    let ((alo, ahi), (blo, bhi)) = (span(a), span(b));
    if !(alo <= ahi && blo <= bhi) || period <= 0.0 {
        return Vec::new();
    }
    let first = ((alo - bhi) / period).floor() as i64;
    let last = ((ahi - blo) / period).ceil() as i64;
    (first..=last)
        .map(|k| k as f64 * period)
        .filter(|dx| blo + dx < ahi && bhi + dx > alo)
        .collect()
}

/// `loops` moved `dx` along x as a region: the loop of greatest area outside, the rest
/// holes; `None` when they are no region.
fn region(loops: Vec<Vec<Segment>>, dx: f64, res: Resolution) -> Option<Region> {
    let moved: Vec<Vec<Segment>> = if dx == 0.0 {
        loops
    } else {
        loops
            .into_iter()
            .map(|l| l.iter().map(|s| shifted(s, dx)).collect())
            .collect()
    };
    let size =
        |l: &Vec<Segment>| Region::new(l.clone(), Vec::new(), res).map_or(0.0, |r| r.area().abs());
    let mut moved = moved;
    let sizes: Vec<f64> = moved.iter().map(size).collect();
    let at = sizes
        .iter()
        .enumerate()
        .max_by(|x, y| x.1.total_cmp(y.1))
        .map(|(i, _)| i)?;
    let outer = moved.swap_remove(at);
    Region::new(outer, moved, res).ok()
}

/// `s` moved `dx` along x.
fn shifted(s: &Segment, dx: f64) -> Segment {
    let m = |p: Point2| Point2::new(p.x + dx, p.y);
    match *s {
        Segment::Line { start, end } => Segment::line(m(start), m(end)),
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => Segment::arc(m(centre), m(start), m(end), sense),
        Segment::Circle {
            centre,
            radius,
            sense,
        } => Segment::circle(m(centre), radius, sense),
        _ => *s,
    }
}

/// `p` in the plane `frame`: its coordinates and its height above.
fn local(frame: &Frame, p: Point3) -> (Point2, f64) {
    let d = p - frame.origin();
    (
        Point2::new(d.dot(frame.x().as_vec()), d.dot(frame.y().as_vec())),
        d.dot(frame.z().as_vec()),
    )
}

/// A planar face's loops in the plane `frame`, from its edges' lines and circles.
fn plane_loops(
    face: Face<'_>,
    frame: &Frame,
    within: f64,
) -> Result<Vec<Vec<Segment>>, FlushDoubt> {
    let mut loops = Vec::new();
    for lp in face.loops() {
        let mut segs = Vec::with_capacity(lp.len());
        for u in lp.uses() {
            let (s, h) = local(frame, u.start().point());
            let (e, he) = local(frame, u.end().point());
            if h.abs() > within || he.abs() > within {
                return Err(FlushDoubt::Loops);
            }
            let edge = u.edge();
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                continue;
            };
            match curve {
                Curve::Line(_) => segs.push(Segment::line(s, e)),
                Curve::Circle(c) => {
                    let f = c.frame();
                    let (centre, hc) = local(frame, f.origin());
                    if hc.abs() > within
                        || f.z().as_vec().cross(frame.z().as_vec()).length() > CREASE
                    {
                        return Err(FlushDoubt::Edge);
                    }
                    // Counter-clockwise about the chart's z along the use.
                    let flips = [
                        c.sense() == Sense::Reversed,
                        u.sense() == Sense::Reversed,
                        f.z().as_vec().dot(frame.z().as_vec()) < 0.0,
                    ];
                    let ccw = flips.into_iter().filter(|&b| b).count() % 2 == 0;
                    let sense = if ccw { Sense::Forward } else { Sense::Reversed };
                    let [e0, e1] = edge.ends();
                    let whole = e0 == e1 && interval.max() - interval.min() > TAU - 1e-9;
                    segs.push(if whole {
                        Segment::circle(centre, c.radius().mm(), sense)
                    } else {
                        Segment::arc(centre, s, e, sense)
                    });
                }
                _ => return Err(FlushDoubt::Edge),
            }
        }
        if !segs.is_empty() {
            loops.push(segs);
        }
    }
    if loops.is_empty() {
        return Err(FlushDoubt::Loops);
    }
    Ok(loops)
}

/// A round face's angles and heights (or latitudes) in its own surface's terms.
fn step_of(surface: &Surface, uv: Point2) -> Option<Point2> {
    match surface {
        Surface::Cylinder(c) => Some(c.to_step(uv)),
        Surface::Sphere(s) => Some(s.to_step(uv)),
        _ => None,
    }
}

/// The surface's point at its own angle and height (or latitude).
fn of_step(surface: &Surface, step: Point2) -> Option<Point3> {
    match surface {
        Surface::Cylinder(c) => Some(c.point(c.from_step(step))),
        Surface::Sphere(s) => Some(s.point(s.from_step(step))),
        _ => None,
    }
}

/// A point's angle and height (or latitude) in a round chart, before scaling.
fn angles(chart: &Chart, p: Point3) -> Point2 {
    let (Chart::Cylinder { frame, .. } | Chart::Sphere { frame, .. } | Chart::Plane { frame }) =
        chart;
    let v = p - frame.origin();
    let (x, y, z) = (
        v.dot(frame.x().as_vec()),
        v.dot(frame.y().as_vec()),
        v.dot(frame.z().as_vec()),
    );
    let phi = fmath::atan2(y, x);
    match chart {
        Chart::Sphere { .. } => {
            let r = v.length();
            let s = if r > 0.0 {
                (z / r).clamp(-1.0, 1.0)
            } else {
                0.0
            };
            Point2::new(phi, fmath::asin(s))
        }
        _ => Point2::new(phi, z),
    }
}

/// `x` brought into `(-pi, pi]`.
fn wrap(x: f64) -> f64 {
    let w = (x + PI).rem_euclid(TAU) - PI;
    if w <= -PI { w + TAU } else { w }
}

/// The map from a round face's own angle and height (or latitude) to the chart: an angle
/// turned and maybe reversed, a height moved and maybe reversed, found by placing three
/// points of the face's surface in the chart (the surfaces share an axis, so the map is
/// exact up to the coincidence).
fn step_map(chart: &Chart, surface: &Surface) -> Option<impl Fn(Point2) -> Point2> {
    let (radius, sphere) = match *chart {
        Chart::Cylinder { radius, .. } => (radius, false),
        Chart::Sphere { radius, .. } => (radius, true),
        Chart::Plane { .. } => return None,
    };
    let rise = if sphere { 0.5 } else { 1.0 };
    let at = |s: Point2| of_step(surface, s).map(|p| angles(chart, p));
    let base = at(Point2::new(0.0, 0.0))?;
    let turned = at(Point2::new(1.0, 0.0))?;
    let raised = at(Point2::new(0.0, rise))?;
    let sigma = if wrap(turned.x - base.x) >= 0.0 {
        1.0
    } else {
        -1.0
    };
    let tau = if raised.y >= base.y { 1.0 } else { -1.0 };
    let (delta, eps) = (base.x, if sphere { 0.0 } else { base.y });
    let scale = if sphere { radius } else { 1.0 };
    Some(move |s: Point2| Point2::new(radius * (delta + sigma * s.x), scale * (eps + tau * s.y)))
}

/// A round face's loops in `chart`: each use's pcurve must be a uv line along one
/// direction, which the chart takes to a horizontal or vertical line.
fn round_loops(
    chart: &Chart,
    face: Face<'_>,
    within: f64,
) -> Result<Vec<Vec<Segment>>, FlushDoubt> {
    let surface = face.surface();
    let map = step_map(chart, surface).ok_or(FlushDoubt::Surface)?;
    let to_chart = |uv: Point2| step_of(surface, uv).map(&map).ok_or(FlushDoubt::Surface);
    let mut loops = Vec::new();
    for lp in face.loops() {
        let mut pts: Vec<Point2> = Vec::new();
        for u in lp.uses() {
            let ends = match u.geom() {
                UseGeom::Pcurve { curve, interval } => {
                    if !matches!(curve, Curve2::Line(_) | Curve2::AngleLine(_)) {
                        return Err(FlushDoubt::Edge);
                    }
                    let (p, q) = (curve.point(interval.min()), curve.point(interval.max()));
                    if u.sense() == Sense::Reversed {
                        [q, p]
                    } else {
                        [p, q]
                    }
                }
                UseGeom::Point(p) => [*p, *p],
            };
            for e in ends {
                let c = to_chart(e)?;
                if pts.last().is_none_or(|l| far(*l, c, within)) {
                    pts.push(c);
                }
            }
        }
        if pts.len() > 1
            && pts
                .first()
                .zip(pts.last())
                .is_some_and(|(f, l)| !far(*f, *l, within))
        {
            pts.pop();
        }
        if pts.len() < 3 {
            return Err(FlushDoubt::Loops);
        }
        // Each step along one chart axis, snapped so it is exactly along it; the closing
        // step must already be.
        let first = *pts.first().ok_or(FlushDoubt::Loops)?;
        let mut prev = first;
        for q in pts.iter_mut().skip(1) {
            if (q.x - prev.x).abs() <= within {
                q.x = prev.x;
            } else if (q.y - prev.y).abs() <= within {
                q.y = prev.y;
            } else {
                return Err(FlushDoubt::Edge);
            }
            prev = *q;
        }
        if prev.x != first.x && prev.y != first.y {
            return Err(FlushDoubt::Loops);
        }
        let segs = pts
            .iter()
            .zip(pts.iter().cycle().skip(1))
            .map(|(p, q)| Segment::line(*p, *q))
            .collect();
        loops.push(segs);
    }
    if loops.is_empty() {
        return Err(FlushDoubt::Loops);
    }
    Ok(loops)
}

/// Whether two chart points are more than `within` apart along either axis.
fn far(p: Point2, q: Point2, within: f64) -> bool {
    (p.x - q.x).abs() > within || (p.y - q.y).abs() > within
}

/// The area on the surface of a region in `chart`.
fn area(chart: &Chart, r: &Region) -> f64 {
    let Chart::Sphere { radius, .. } = *chart else {
        return r.area();
    };
    // Green: the area element r^2 cos(lat) dphi dlat is cos(y / r) dx dy, the curl of
    // (-r sin(y / r), 0).
    let loops = core::iter::once(r.outer()).chain(r.holes());
    let mut sum = 0.0;
    for l in loops {
        for s in l.segments() {
            let (p, q) = (s.start(), s.end());
            let (dx, dy) = (q.x - p.x, q.y - p.y);
            sum += if dy.abs() <= f64::EPSILON * radius {
                -radius * fmath::sin(p.y / radius) * dx
            } else {
                -radius * radius * dx / dy * (fmath::cos(p.y / radius) - fmath::cos(q.y / radius))
            };
        }
    }
    sum
}
