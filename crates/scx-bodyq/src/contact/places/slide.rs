// Written for solidcorex. Apache-2.0.
//! Whether two points can slide along their boundaries and come nearer.
//!
//! A least distance along an edge need not be one of the faces beside it: from the edge of a block,
//! a step into a face may lead towards the other body. A pair found on an edge or a vertex is no
//! place where such a step is proved, first by the slope of the distance into each face
//! ([`Lie::climb`]), and where that is 0 by its curvature.

use scx_brep::{Brep, EdgeShape, Entity, Face, FaceId, Use, UseGeom, Vertex, VertexId};
use scx_curve::Curve;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Cone, Surface};

use super::least::lowest;
use super::shape::Shape;
use super::{Work, is_collapsed};
use crate::error::BodyqError;
use crate::geom::{ABOVE, edge_foot, surface_foot};

/// The slope below which a distance is not told to fall, and the angle below which two directions
/// are one: some 1e4 times the rounding of a unit vector.
const LEVEL: f64 = 1e-9;

/// The share of the curvatures below which their sum is not told to be negative.
const FLAT: f64 = 1e-9;

const TURN: f64 = core::f64::consts::TAU;

/// How a boundary lies at a point of it: the ways a point can move from there.
struct Lie {
    /// Unit vectors square to each other that span the moves, as many as `dims`.
    basis: [Vec3; 2],
    dims: usize,
    /// How far the boundary bends out of them, along the direction to the other point: the second
    /// derivative of its distance along that direction by the length moved.
    bend: [[f64; 2]; 2],
    /// The moves that stay in a face: from the first of `basis` through this angle towards the
    /// second. `None` for all. Of one dimension with a sector there is one way only.
    sector: Option<f64>,
}

/// A side of a pair of points.
pub(super) struct Stand<'s> {
    pub(super) body: &'s Brep,
    /// The faces searched, in order.
    pub(super) faces: &'s [FaceId],
    pub(super) entity: Entity,
    pub(super) point: Point3,
    /// The parameter of the point on an edge that bends sharply there.
    pub(super) kink: Option<f64>,
}

/// A way out of a point along an edge: the unit direction, and how the edge bends off it, its
/// second derivative by the length.
#[derive(Clone, Copy)]
struct Ray {
    run: Vec3,
    bend: Vec3,
}

/// How a face lies at a corner of it: between two edges, counter-clockwise about its natural normal
/// from the first through the angle `by`.
struct Corner<'a> {
    face: Face<'a>,
    rays: [Ray; 2],
    by: f64,
}

impl Ray {
    /// The way out of the point of `curve` at `t`, on along it or `back`. `None` where it has no
    /// direction.
    fn of(curve: &Curve, t: f64, back: bool) -> Option<Self> {
        let side = if back {
            Approach::Below
        } else {
            Approach::Above
        };
        let [d, dd] = curve.jet::<2>(t, side).d;
        let (speed, run) = d.length_and_unit()?;
        let run = run.as_vec();
        let bend = (dd - run * dd.dot(run)) / (speed * speed);
        Some(Self {
            run: if back { -run } else { run },
            bend,
        })
    }

    /// The moves along it, seen along `n`.
    fn lie(&self, n: Vec3) -> Lie {
        Lie {
            basis: [self.run, Vec3::ZERO],
            dims: 1,
            bend: [[self.bend.dot(n), 0.0], [0.0; 2]],
            sector: Some(0.0),
        }
    }
}

impl Lie {
    /// The most a unit move gains along `m`.
    fn climb(&self, m: Vec3) -> f64 {
        let [x, y] = self.basis.map(|b| b.dot(m));
        if self.dims == 1 && self.sector.is_some() {
            return x;
        }
        let Some(sector) = self.sector else {
            return if self.dims == 0 {
                0.0
            } else if self.dims == 1 {
                x.abs()
            } else {
                fmath::hypot(x, y)
            };
        };
        if angle(x, y) <= sector {
            return fmath::hypot(x, y);
        }
        let (s, c) = fmath::sin_cos(sector);
        x.max(x * c + y * s)
    }

    /// Whether the face holds the move `x`, `y`.
    fn holds(&self, x: f64, y: f64) -> bool {
        self.sector.is_none_or(|s| {
            let one_way = self.dims == 1 && x > 0.0;
            one_way || x.abs().max(y.abs()) <= LEVEL || (self.dims == 2 && angle(x, y) <= s)
        })
    }
}

/// The angle of `(x, y)` from the first axis, in the first turn.
fn angle(x: f64, y: f64) -> f64 {
    let t = fmath::atan2(y, x);
    if t < 0.0 { t + TURN } else { t }
}

/// What the faces beside a pair of points say of it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Slide {
    /// No step is proved to bring the points nearer.
    Holds,
    /// One is.
    Falls,
}

/// Whether the points of `a` and `b`, `d` apart along the unit `n` from the first to the second,
/// can move nearer; a side of `None` stays where it is. At a `d` of `touch` or less only slopes are
/// read. The points are off by no more than `off`, so `n` is turned by that over `d`.
pub(super) fn slide(
    a: Option<&Stand<'_>>,
    b: Option<&Stand<'_>>,
    n: Vec3,
    [d, off]: [f64; 2],
    touch: f64,
    work: &mut Work<'_>,
) -> Result<Slide, BodyqError> {
    let steep = LEVEL + if d > touch { off / d } else { 0.0 };
    let mut of = |s: Option<&Stand<'_>>| s.map_or(Ok(Some(Vec::new())), |s| lies(s, n, work));
    let (la, lb) = (of(a)?, of(b)?);
    let (Some(la), Some(lb)) = (la, lb) else {
        // an apex alone: its spokes are read by their slopes
        return Ok(Slide::Holds);
    };
    if a.map_or(0.0, |a| spokes(a, n)) > steep || b.map_or(0.0, |b| spokes(b, -n)) > steep {
        return Ok(Slide::Falls);
    }
    let falls = la.iter().skip(1).any(|l| l.climb(n) > steep)
        || lb.iter().skip(1).any(|l| l.climb(-n) > steep);
    if falls {
        return Ok(Slide::Falls);
    }
    if d <= touch {
        return Ok(Slide::Holds);
    }
    let level = |l: &&Lie| {
        let [x, y] = l.basis.map(|b| b.dot(n).abs());
        x.max(y) <= LEVEL
    };
    for x in la.iter().filter(level) {
        for y in lb.iter().filter(level) {
            if bends_nearer(x, y, d) {
                return Ok(Slide::Falls);
            }
        }
    }
    Ok(Slide::Holds)
}

/// Whether the distance `d` curves down along some move of the two points, each square to the line
/// between them.
fn bends_nearer(a: &Lie, b: &Lie, d: f64) -> bool {
    let mut m = [[0.0; 4]; 4];
    let used = |i: usize| if i < 2 { i < a.dims } else { i - 2 < b.dims };
    let way = |i: usize| {
        let (l, k) = if i < 2 { (a, i) } else { (b, i - 2) };
        l.basis.get(k).copied().unwrap_or(Vec3::ZERO)
    };
    let bend =
        |l: &Lie, i: usize, j: usize| l.bend.get(i).and_then(|r| r.get(j)).copied().unwrap_or(0.0);
    let mut size = 1.0 / d;
    for (i, row) in m.iter_mut().enumerate() {
        for (j, x) in row.iter_mut().enumerate() {
            *x = if !(used(i) && used(j)) {
                // a move that is not there costs as much as the stiffest
                if i == j { 1.0 / d } else { 0.0 }
            } else if (i < 2) == (j < 2) {
                let same = if i == j { 1.0 / d } else { 0.0 };
                same + if i < 2 {
                    -bend(a, i, j)
                } else {
                    bend(b, i - 2, j - 2)
                }
            } else {
                -way(i).dot(way(j)) / d
            };
            size = size.max(x.abs());
        }
    }
    let (low, [p, q, r, s]) = lowest(&m);
    if low.is_nan() || low >= -FLAT * size {
        return false;
    }
    // the move or its opposite, both sides together
    (a.holds(p, q) && b.holds(r, s)) || (a.holds(-p, -q) && b.holds(-r, -s))
}

/// The moves of a side: the first along the face, edge or vertex itself, then into each face beside
/// it. `None` where one of them has no tangent plane.
fn lies(s: &Stand<'_>, n: Vec3, work: &mut Work<'_>) -> Result<Option<Vec<Lie>>, BodyqError> {
    let mut out = vec![Lie {
        basis: [Vec3::ZERO; 2],
        dims: 0,
        bend: [[0.0; 2]; 2],
        sector: None,
    }];
    match s.entity {
        Entity::Face(id) => {
            if let Some(f) = s.body.face(id)
                && let Some(l) = in_face(f, s.point, None, n, work)?
            {
                out = vec![l];
            }
        }
        Entity::Edge(id) => {
            let Some(e) = s.body.edge(id) else {
                return Ok(Some(out));
            };
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return Ok(Some(out));
            };
            let uses = || {
                e.uses()
                    .filter(|u| s.faces.binary_search(&u.face().id()).is_ok())
            };
            if let Some(t) = s.kink {
                // a corner of each face beside it, as a vertex is
                let (Some(back), Some(on)) = (Ray::of(curve, t, true), Ray::of(curve, t, false))
                else {
                    return Ok(Some(out));
                };
                for u in uses() {
                    let rays = if u.sense() == Sense::Forward {
                        [on, back]
                    } else {
                        [back, on]
                    };
                    if let Some(c) = Corner::of(u.face(), s.point, rays, false, work)? {
                        out.extend(c.lies(s.point, n, work)?);
                    }
                }
                return Ok(Some(out));
            }
            let ends = [interval.min(), interval.max()];
            let [from, to] = ends.map(|t| curve.point(t).distance(s.point));
            let end = if from <= to {
                interval.min()
            } else {
                interval.max()
            };
            let foot = edge_foot(e, s.point, work.budget, work.stop)?;
            let Some(ray) = Ray::of(curve, foot.map_or(end, |(t, _, _)| t), false) else {
                return Ok(Some(out));
            };
            out = vec![Lie {
                sector: None,
                ..ray.lie(n)
            }];
            for u in uses() {
                let run = if u.sense() == Sense::Forward {
                    ray.run
                } else {
                    -ray.run
                };
                let half = core::f64::consts::PI;
                match in_face(u.face(), s.point, Some((run, half)), n, work)? {
                    Some(l) => out.push(l),
                    None => return Ok(None),
                }
            }
        }
        Entity::Vertex(id) => {
            let Some(v) = s.body.vertex(id) else {
                return Ok(Some(out));
            };
            for c in corners(s, v, work)? {
                out.extend(c.lies(s.point, n, work)?);
            }
        }
        _ => {}
    }
    Ok(Some(out))
}

/// How `face` lies at its point `p`: over the sector from the direction `run`, or all round. `None`
/// where it has no normal there.
fn in_face(
    face: Face<'_>,
    p: Point3,
    sector: Option<(Vec3, f64)>,
    n: Vec3,
    work: &mut Work<'_>,
) -> Result<Option<Lie>, BodyqError> {
    let (uv, _, _) = surface_foot(face, p, work.budget, work.stop)?;
    let Some(normal) = face.surface().normal(uv, ABOVE) else {
        return Ok(None);
    };
    let normal = normal.as_vec();
    let first = match sector {
        Some((run, _)) => match (run - normal * run.dot(normal)).normalized() {
            Some(r) => r.as_vec(),
            None => return Ok(None),
        },
        None => normal.any_perp().as_vec(),
    };
    let basis = [first, normal.cross(first)];
    let bend = if let Some(shape) = Shape::of_surface(face.surface()) {
        let near = shape.near(p.to_vec().map(Ivl::from));
        let Some(b) = near.bend else { return Ok(None) };
        // a surface bends against the gradient of its distance by that distance's second
        // derivative
        let up = b.n.map(Ivl::mid).dot(n);
        basis.map(|u| basis.map(|v| -b.form(u.map(Ivl::from), v.map(Ivl::from)).mid() * up))
    } else {
        let j = face.surface().jet::<2>(uv, ABOVE);
        let part = |i, k| j.get(i, k).unwrap_or(Vec3::ZERO);
        let (su, sv) = (part(1, 0), part(0, 1));
        let (e, f, g) = (su.dot(su), su.dot(sv), sv.dot(sv));
        let det = e * g - f * f;
        if det.is_nan() || det <= 0.0 {
            return Ok(None);
        }
        // the parameters that move along each of `basis`
        let by = basis.map(|w| {
            let (a, b) = (w.dot(su), w.dot(sv));
            [(g * a - f * b) / det, (e * b - f * a) / det]
        });
        let up = normal.dot(n);
        let (l, m, k) = (
            part(2, 0).dot(normal),
            part(1, 1).dot(normal),
            part(0, 2).dot(normal),
        );
        by.map(|[a, b]| by.map(|[c, d]| (a * c * l + (a * d + b * c) * m + b * d * k) * up))
    };
    Ok(Some(Lie {
        basis,
        dims: 2,
        bend,
        sector: sector.map(|(_, by)| by),
    }))
}

impl<'a> Corner<'a> {
    /// The corner of `face` at its point `p` between the ways `start` and `end`; `whole` where they
    /// are one edge's two sides and the face is all round. `None` where the face has no normal.
    ///
    /// An angle that is 0 or a whole turn but for rounding is read as 0: no step into the face is
    /// known then, so a corner may be listed where the face is all round it but for a cut of no
    /// width, and none is left out.
    ///
    /// # Errors
    ///
    /// Those of [`normal_at`].
    fn of(
        face: Face<'a>,
        p: Point3,
        rays: [Ray; 2],
        whole: bool,
        work: &mut Work<'_>,
    ) -> Result<Option<Self>, BodyqError> {
        let Some(normal) = normal_at(face, p, work)? else {
            return Ok(None);
        };
        let [start, end] = rays.map(|r| r.run);
        let by = angle(end.dot(start), end.dot(normal.cross(start)));
        let by = if whole {
            TURN
        } else if by >= TURN - LEVEL {
            0.0
        } else {
            by
        };
        Ok(Some(Self { face, rays, by }))
    }

    /// The moves from its point `p`: into the face, and along the two edges, which may bend nearer
    /// where the face does not.
    fn lies(&self, p: Point3, n: Vec3, work: &mut Work<'_>) -> Result<Vec<Lie>, BodyqError> {
        let [start, _] = self.rays;
        let into = in_face(self.face, p, Some((start.run, self.by)), n, work)?;
        let mut out: Vec<Lie> = into.into_iter().collect();
        out.extend(self.rays.map(|r| r.lie(n)));
        Ok(out)
    }
}

/// The way from its vertex along the use `u`, which starts there, or ends there for `end`.
fn leaves(u: Use<'_>, end: bool) -> Option<Ray> {
    let e = u.edge();
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return None;
    };
    // a use that starts at the vertex leaves it along its run, and one that ends there against it
    let forward = u.sense() == Sense::Forward;
    if forward == end {
        Ray::of(curve, interval.max(), true)
    } else {
        Ray::of(curve, interval.min(), false)
    }
}

/// The corners of the faces searched at the vertex `v`.
///
/// # Errors
///
/// Those of [`normal_at`].
fn corners<'a>(
    s: &Stand<'a>,
    v: Vertex<'a>,
    work: &mut Work<'_>,
) -> Result<Vec<Corner<'a>>, BodyqError> {
    let mut out = Vec::new();
    for &id in s.faces {
        let Some(f) = s.body.face(id) else { continue };
        if has_apex(f, v.id()) {
            // no tangent plane: its straight lines are read by [`spokes`]
            continue;
        }
        for u in f.uses() {
            if u.start().id() != v.id() || is_collapsed(u) {
                continue;
            }
            // the use before, past one that stays at the vertex: the pole of a sphere
            let mut before = u.prev();
            let pole = is_collapsed(before);
            if pole {
                before = before.prev();
            }
            let (Some(start), Some(end)) = (leaves(u, false), leaves(before, true)) else {
                continue;
            };
            // back along the edge it came by: a seam or a slit, with the face all round. (One
            // closed edge alone is before itself, and has its corner where it closes.)
            let back = before.edge().id() == u.edge().id() && before.sense() != u.sense();
            let round = pole && end.run.dot(start.run) > 0.0 && {
                end.run.cross(start.run).length() <= LEVEL
            };
            out.extend(Corner::of(f, s.point, [start, end], back || round, work)?);
        }
    }
    Ok(out)
}

/// Whether the vertex `id` is the apex of the cone the face `f` lies on.
fn has_apex(f: Face<'_>, id: VertexId) -> bool {
    matches!(Shape::of_surface(f.surface()), Some(Shape::Cone { .. }))
        && f.uses().any(|u| u.start().id() == id && is_collapsed(u))
}

/// The natural normal of `f` at its point `p`; `None` where it has none, or its foot is not found.
///
/// # Errors
///
/// [`BodyqError::Exhausted`] and [`BodyqError::Cancelled`]: a search cut short says nothing of the
/// face.
// perf: a closed form for the kinds a face is mostly on; once a sector of a vertex
fn normal_at(f: Face<'_>, p: Point3, work: &mut Work<'_>) -> Result<Option<Vec3>, BodyqError> {
    let uv = match surface_foot(f, p, work.budget, work.stop) {
        Ok((uv, _, _)) => uv,
        Err(e @ (BodyqError::Exhausted { .. } | BodyqError::Cancelled)) => return Err(e),
        Err(_) => return Ok(None),
    };
    Ok(f.surface().normal(uv, ABOVE).map(UnitVec3::as_vec))
}

/// The most a unit move gains along `m` on the straight lines that leave a vertex at the apex of a
/// cone; 0 at any other point, and where none of them gains.
fn spokes(s: &Stand<'_>, m: Vec3) -> f64 {
    let Entity::Vertex(id) = s.entity else {
        return 0.0;
    };
    let faces = s.faces.iter().filter_map(|&f| s.body.face(f));
    faces
        .filter(|&f| has_apex(f, id))
        .filter_map(|f| lines_gain(f, id, m))
        .fold(0.0, f64::max)
}

/// The most a unit move gains along `m` on the straight lines of the cone `f` lies on that leave its
/// apex, the vertex `id`, into the face. `None` where it has none.
///
/// The unit directions of the lines run round a circle about the axis, so what one gains is
/// `level + x cos + y sin` of the angle about it: at most `level + hypot(x, y)`, or what it is at an end
/// of the lines the face has, where the best is none of them. The collapsed edge at the apex runs over
/// just those the face has.
///
/// The circle is read from the cone's axes and slope, never from points of it: far from the origin
/// the rounding of a point is far more than a slope that counts, over the length of a short cone.
fn lines_gain(f: Face<'_>, id: VertexId, m: Vec3) -> Option<f64> {
    let Surface::Cone(cone) = f.surface() else {
        return None;
    };
    // u is the arcs' parameter of the angle about the axis, not the angle
    let arcs = Cone::arcs();
    // a cone has the one nappe that opens from its apex: along its axis where the slope is positive,
    // against it where it is negative
    let (frame, k) = (cone.frame(), cone.slope());
    let long = fmath::hypot(1.0, k);
    let level = k.signum() * cone.sense().sign() * frame.z().dot(m) / long;
    let [x, y] = [frame.x(), frame.y()].map(|e| k.abs() * e.dot(m) / long);
    let top = fmath::atan2(y, x);
    let most_over = |u: Use<'_>| {
        let (from, to) = match u.geom() {
            UseGeom::Pcurve { curve, interval } => {
                let [a, b] = [interval.min(), interval.max()].map(|t| arcs.angle(curve.point(t).x));
                (a.min(b), a.max(b))
            }
            // the apex inside the face, which is all round it
            UseGeom::Point(_) => (0.0, TURN),
        };
        if (top - from).rem_euclid(TURN) <= to - from {
            return level + fmath::hypot(x, y);
        }
        let at = |angle: f64| {
            let (sin, cos) = fmath::sin_cos(angle);
            level + x * cos + y * sin
        };
        at(from).max(at(to))
    };
    let apexes = f
        .uses()
        .filter(|&u| u.start().id() == id && is_collapsed(u));
    apexes.map(most_over).reduce(f64::max)
}

#[cfg(test)]
mod tests {
    use scx_brep::{Document, Draft, EdgeGeom, FaceRecord, RegionId, ShellRecord, VertexRecord};
    use scx_curve::{Circle, Line};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_testkit::bodies::made::{block, cone};

    use super::*;

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    /// The vertex of `b` at `p`.
    fn vertex_at(b: &Brep, p: Point3) -> VertexId {
        let near = |v: &Vertex<'_>| v.point().distance(p) < 1e-9;
        b.vertices().find(near).unwrap().id()
    }

    /// The normal of a face is read twice at each corner, for the angle between its edges and for how
    /// it bends, and both are the caller's work: at a vertex of a block, with three faces, and at a
    /// bend inside an edge, with two.
    #[test]
    fn the_normal_at_a_corner_is_the_callers_work() {
        let b = block(
            &Frame::WORLD,
            [mm(1.0), mm(2.0), mm(3.0)],
            &Document::default(),
        );
        let b = b.unwrap().body;
        let faces: Vec<FaceId> = b.faces().map(Face::id).collect();
        let at_vertex = Stand {
            body: &b,
            faces: &faces,
            entity: Entity::Vertex(vertex_at(&b, Point3::ORIGIN)),
            point: Point3::ORIGIN,
            kink: None,
        };
        let edge = b.edges().next().unwrap();
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            panic!("a collapsed edge");
        };
        let mid = 0.5 * (interval.min() + interval.max());
        let in_edge = Stand {
            entity: Entity::Edge(edge.id()),
            point: curve.point(mid),
            kink: Some(mid),
            ..at_vertex
        };
        for (what, stand, faces) in [("a vertex", &at_vertex, 3), ("an edge", &in_edge, 2)] {
            let run = |limit: u64| {
                let (mut budget, stop) = (Budget::new(limit), Stop::new());
                let mut work = Work {
                    budget: &mut budget,
                    stop: &stop,
                };
                let n = Vec3::new(-0.6, -0.6, -0.52);
                let got = slide(Some(stand), None, n, [1.0, 0.0], 1e-5, &mut work);
                (got, budget.used())
            };
            let (got, used) = run(1000);
            assert!(got.is_ok(), "{what}: {got:?}");
            assert_eq!(used, 2 * faces, "{what}");
            for limit in 0..used {
                let (got, _) = run(limit);
                assert_eq!(got, Err(BodyqError::Exhausted { limit }), "{what}");
            }
        }
    }

    /// The sheet of a cone of 45 degrees to a side about `z`, its apex at the origin and open
    /// upwards, between its lines at the angles `from` and `to`, 1 along the axis.
    fn sector(from: f64, to: f64) -> Brep {
        let doc = Document::default();
        let rim = Frame::new(Point3::new(0.0, 0.0, 1.0), Vec3::Z, Vec3::X).unwrap();
        let half = core::f64::consts::FRAC_PI_4;
        let wall = Surface::Cone(Cone::new(rim, mm(1.0), half, Sense::Forward).unwrap());
        let on = |u: f64| Point3::new(fmath::cos(u), fmath::sin(u), 1.0);
        let mut draft = Draft::new();
        let outside = draft
            .add_shell(ShellRecord::new(RegionId::OUTSIDE))
            .unwrap();
        let [apex, a, b] = [Point3::ORIGIN, on(from), on(to)]
            .map(|p| draft.add_vertex(VertexRecord::new(p)).unwrap());
        let along = |curve: Curve, from: f64, to: f64| EdgeShape::Curve {
            curve,
            interval: Extent1d::new(from, to).unwrap(),
        };
        let line = |u: f64| Curve::Line(Line::new(Point3::ORIGIN, on(u) - Point3::ORIGIN).unwrap());
        let arc = Curve::Circle(Circle::new(rim, mm(1.0), Sense::Forward).unwrap());
        // up one line, round the rim, down the other line and back round the apex; the face lies
        // below the rim
        let uses = [
            (along(line(to), 0.0, 1.0), [apex, b], Sense::Forward),
            (along(arc, from, to), [a, b], Sense::Reversed),
            (along(line(from), 0.0, 1.0), [apex, a], Sense::Reversed),
            (EdgeShape::Collapsed, [apex, apex], Sense::Forward),
        ]
        .map(|(shape, ends, sense)| {
            let edge = draft.add_edge(EdgeGeom::new(shape, ends)).unwrap();
            (edge, sense)
        });
        let loops = draft.exact_loops(&wall, &[uses.to_vec()], &doc).unwrap();
        draft
            .add_face(FaceRecord::new(wall, [outside, outside], loops))
            .unwrap();
        draft.finish(&doc).map_err(|u| u.cause).unwrap().0
    }

    /// What the best line of `b` out of the origin gains along `m`.
    fn gains(b: &Brep, m: Vec3) -> f64 {
        let faces: Vec<FaceId> = b.faces().map(Face::id).collect();
        let stand = Stand {
            body: b,
            faces: &faces,
            entity: Entity::Vertex(vertex_at(b, Point3::ORIGIN)),
            point: Point3::ORIGIN,
            kink: None,
        };
        spokes(&stand, m)
    }

    /// The best line out of an apex is found wherever it lies, not at one of so many steps round it. On
    /// a full cone of 45 degrees to a side the direction leans by 0.0003 off the normal of one line
    /// towards that line, and gains 0.0003 along it. A line at an angle to it about the axis gains less
    /// by half of `1 - cos`: 0.0006 less at a 128th of a turn, half way between two of 64 steps.
    #[test]
    fn the_best_line_out_of_an_apex_is_found_between_any_steps() {
        let down = Frame::new(Point3::new(0.0, 0.0, 2.0), -Vec3::Z, Vec3::X).unwrap();
        let b = cone(&down, [mm(2.0), mm(0.0)], mm(2.0), &Document::default());
        let b = b.unwrap().body;
        let lean: f64 = 3e-4;
        for k in 0..=256 {
            let u = f64::from(k) * TURN / 256.0;
            let (sin, cos) = fmath::sin_cos(u);
            let line = Vec3::new(cos, sin, 1.0) * core::f64::consts::FRAC_1_SQRT_2;
            let out = Vec3::new(cos, sin, -1.0) * core::f64::consts::FRAC_1_SQRT_2;
            let m = out * (1.0 - lean * lean).sqrt() + line * lean;
            let got = gains(&b, m);
            assert!((got - lean).abs() < 1e-12, "{k}: {got}");
        }
        // away from all of them: no line gains
        assert!(gains(&b, -Vec3::Z).abs() < 1e-15);
    }

    /// Of a part of a cone the best line is its own best: the cone's where the part has it, else the
    /// nearer end.
    #[test]
    fn the_best_line_of_a_part_of_a_cone_is_one_of_its_own() {
        for [from, to] in [[0.3, 1.0], [2.0, 5.5], [5.0, 7.5]] {
            let b = sector(from, to);
            for k in 0..64 {
                let u = f64::from(k) * TURN / 64.0;
                let m = Vec3::new(fmath::cos(u), fmath::sin(u), 0.0);
                // the angle from `u` to the nearest line of the part
                let off = |x: f64| {
                    let d = (x - u).rem_euclid(TURN);
                    d.min(TURN - d)
                };
                let has = (u - from).rem_euclid(TURN) <= to - from;
                let near = if has { 0.0 } else { off(from).min(off(to)) };
                let want = (fmath::cos(near) * core::f64::consts::FRAC_1_SQRT_2).max(0.0);
                let got = gains(&b, m);
                assert!((got - want).abs() < 1e-12, "{from} {to} {k}: {got} {want}");
            }
        }
    }
}
