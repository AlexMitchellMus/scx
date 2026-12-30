// Written for solidcorex. Apache-2.0.
//! Which of the places where a curve meets a surface is the corner moved (rows `PF12122`,
//! `PF12126`): the one the curve passes the surface at the way it did.
//!
//! A wall run on under a ball meets it in two circles, one where it goes in and one where it comes
//! out again. As the ball moves or grows, the corner between them goes along with it, and the way
//! the wall's line passes the ball there, `t . n` for the line's direction `t` and the ball's normal
//! `n`, changes only where the two touch. There the corner meets the other place and both end. So a
//! place passed the other way is never the corner moved, however near the old one it lies: past the
//! height of the ball's centre over its rim the other circle of a round pin is the nearer one, and
//! on a tapered wall it lies on the wall's old edge from the first step.
//!
//! Of an edge that has a new curve the same is read from the three faces that cross at the corner,
//! the sign of `(a x b) . n`, which needs no direction of the curve. Where two of them are one (a
//! seam) or touch, it is read along the face's own parameter line, which the move keeps.
//!
//! How square the two stand says nothing of how far apart the places are: on a ball of radius 1000 a
//! pin that meets it at a sine of 0.0009 has them 1.8 apart. So where the surface crossed has a closed
//! form the side of it is read just before the place and just after, enclosed and by more than the
//! place and the surface may be off ([`turned_sides`]), and no angle is asked. The sine tells, past
//! [`SQUARE`], only where there is no such form: on a net.
//!
//! Between places passed alike (a line through a ring) the choice is as before. Nothing is told where
//! the old corner was a touch, and nothing in an inward shell, whose edges may have shrunk past
//! nothing. Where the old corner is told and none of several new places apart from each other is, the
//! corner is refused ([`GapCause::NearTouch`]).
//!
//! The pin has the same rule (solidcore #39009): `n1 x n2 . n3` at a corner, `t . n3` at a seam.

use scx_brep::{EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::domain::ParamDomain;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::analytic::{Contact, IntersectionCurve};
use scx_ssi::general::Implicit;
use scx_surface::Surface;

use super::{Crossing, GapCause, HitContact, SIDES, SQUARE, Work, absent, gap, shared_corner};
use crate::error::LocalError;

/// The corner a curve is asked at: the vertex, the two faces of the curve's edge (one twice for a
/// seam) and the face it crosses, and the edge.
pub(super) type Corner = (VertexId, [FaceId; 3], EdgeId);

/// What gives the curve's direction at a place.
#[derive(Clone, Copy)]
enum Way {
    /// The curve is the old edge's own.
    Own,
    /// Its two faces' normals.
    Cross,
    /// The first face's own line, along `u` or along `v`.
    Line(bool),
}

/// The sign of `way . n`, `None` where the two are within [`SQUARE`] of square: a touch.
fn sign(way: Vec3, n: Vec3) -> Option<bool> {
    let sine = way.dot(n) / (way.length() * n.length());
    (sine.abs() > SQUARE).then_some(sine > 0.0)
}

fn normal(s: &Surface, at: Point2) -> Option<Vec3> {
    Some(s.normal(at, SIDES)?.as_vec())
}

fn line(s: &Surface, at: Point2, along_u: bool) -> Option<Vec3> {
    let j = s.jet::<1>(at, SIDES);
    if along_u { j.get(1, 0) } else { j.get(0, 1) }
}

/// The side of a surface with a closed form that points are on.
struct Sides {
    form: Implicit,
    /// Whether the form grows the way the surface's normal points.
    out: bool,
    /// How far off a point and the surface may be together, mm.
    pad: f64,
}

impl Sides {
    /// Of `s` about `p`, a point known to within `off` of it, its normal there `up`.
    fn of(s: &Surface, p: Point3, (up, off): (Vec3, f64)) -> Option<Self> {
        let form = Implicit::of(s)?;
        let n = {
            let g = form.grad(p.to_vec().map(Ivl::from));
            Vec3::new(g.x.mid(), g.y.mid(), g.z.mid())
        };
        let shift = form.shift(form.reach(&Extent3d::from_corners(p, p)?));
        let size = p.max_dimension().max(1.0);
        Some(Self {
            form,
            out: n.dot(up) > 0.0,
            pad: 2.0 * (off + shift) + 8.0 * f64::EPSILON * size,
        })
    }

    /// Whether every point within the pad of `x` is on the side the normal points to; `None` where
    /// they are not proved all on one side.
    fn beyond(&self, x: Point3<Ivl>) -> Option<bool> {
        let wide = |c: Ivl| c + Ivl::new(-self.pad, self.pad);
        let f = self.form.value(Vec3::new(wide(x.x), wide(x.y), wide(x.z)));
        if f.lo > 0.0 {
            Some(self.out)
        } else if f.hi < 0.0 {
            Some(!self.out)
        } else {
            None
        }
    }
}

/// Whether a path passes to the normal's side of a surface at its place 0: the side a little before
/// it and the side a little after, proved to differ. `path` gives the enclosed point a length along,
/// `None` past its end. The step is doubled from the pad on while a side is not proved, up to `most`.
///
/// The place is within the pad of the surface, so a step proved on both sides holds that crossing
/// and, being the first, no other. Both sides alike is a touch, or two places the pad does not tell
/// apart: `None`.
fn turned_sides(
    sides: &Sides,
    path: impl Fn(f64) -> Option<Point3<Ivl>>,
    most: f64,
    mut pay: impl FnMut() -> Result<(), LocalError>,
) -> Result<Option<bool>, LocalError> {
    let mut step = sides.pad;
    while step <= most {
        pay()?;
        let (Some(before), Some(after)) = (path(-step), path(step)) else {
            return Ok(None);
        };
        if let (Some(before), Some(after)) = (sides.beyond(before), sides.beyond(after)) {
            return Ok((before != after).then_some(after));
        }
        step *= 2.0;
    }
    Ok(None)
}

/// The points of `c` by their length along it from `t`, enclosed; `None` past the ends of its domain.
fn along_curve(c: &Curve, t: f64) -> Option<impl Fn(f64) -> Option<Point3<Ivl>> + '_> {
    let speed = c.jet::<1>(t, Approach::Above).d[0].length();
    (speed > 0.0).then_some(move |l: f64| {
        let at = t + l / speed;
        if let ParamDomain::Bounded(d) = c.domain()
            && !(d.min() <= at && at <= d.max())
        {
            return None;
        }
        Some(c.point_over(Ivl::from(at)))
    })
}

/// The points of `s` by their length from `uv` along the tangent direction `d`, enclosed.
fn along_surface(
    s: &Surface,
    uv: Point2,
    d: Vec3,
) -> Option<impl Fn(f64) -> Option<Point3<Ivl>> + '_> {
    let j = s.jet::<1>(uv, SIDES);
    let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
    let d = d.normalized()?.as_vec();
    let (e, f, g) = (su.dot(su), su.dot(sv), sv.dot(sv));
    let det = e * g - f * f;
    let (a, b) = (su.dot(d), sv.dot(d));
    let (du, dv) = ((a * g - b * f) / det, (b * e - a * f) / det);
    (du.is_finite() && dv.is_finite()).then_some(move |l: f64| {
        let (u, v) = (uv.x + l * du, uv.y + l * dv);
        let b = s.box_over(Extent2d::from_bounds(u, v, u, v)?)?;
        let (lo, hi) = (b.min(), b.max());
        Some(Point3::new(
            Ivl::new(lo.x, hi.x),
            Ivl::new(lo.y, hi.y),
            Ivl::new(lo.z, hi.z),
        ))
    })
}

/// Whether a face keeps its parameter lines from `was` to `now`: one kind of surface on axes that
/// point one way, or nets over one domain.
fn keeps_lines(was: &Surface, now: &Surface) -> bool {
    let axes = match (was, now) {
        (Surface::Cylinder(a), Surface::Cylinder(b)) => Some((a.frame().z(), b.frame().z())),
        (Surface::Cone(a), Surface::Cone(b)) => Some((a.frame().z(), b.frame().z())),
        (Surface::Sphere(a), Surface::Sphere(b)) => Some((a.frame().z(), b.frame().z())),
        (Surface::Torus(a), Surface::Torus(b)) => Some((a.frame().z(), b.frame().z())),
        (Surface::Nurbs(_), Surface::Nurbs(_)) => return was.domain() == now.domain(),
        _ => None,
    };
    axes.is_some_and(|(a, b)| a.as_vec().dot(b.as_vec()) > 0.0)
}

/// A place on a surface: its foot, the normal there, and how far off the surface it may be.
#[derive(Clone, Copy)]
struct On {
    uv: Point2,
    normal: Vec3,
    off: f64,
}

/// The sign of `way . t` for two directions that run nearly along each other.
fn runs_with(way: Vec3, t: Vec3) -> Option<bool> {
    let cos = way.dot(t) / (way.length() * t.length());
    (cos.abs() > ALONG).then_some(cos > 0.0)
}

impl<'a> Work<'a, '_> {
    /// Where the old corner `v` is on its face `f`; `None` where it has no foot or normal there.
    fn corner_on(&mut self, f: FaceId, v: VertexId) -> Result<Option<On>, LocalError> {
        let Some(uv) = self.uv_at_corner(f, v)? else {
            return Ok(None);
        };
        let body = self.body;
        let (Some(face), Some(vertex)) = (body.face(f), body.vertex(v)) else {
            return Ok(None);
        };
        let s = face.surface();
        let own = vertex.accuracy().map_or(0.0, |r| r.acc.length().mm());
        Ok(normal(s, uv).map(|normal| On {
            uv,
            normal,
            off: own.max(s.point(uv).distance(vertex.point())),
        }))
    }

    /// Where the new place `p` is on `s`.
    fn place_on(&mut self, s: &Surface, p: Point3) -> Result<Option<On>, LocalError> {
        let (uv, off) = self.foot(s, p)?;
        Ok(normal(s, uv).map(|normal| On { uv, normal, off }))
    }

    /// Whether `c` passes to the normal's side of `s` at its parameter `t`, where it is at `at`:
    /// read on both sides of the place within `most` ([`turned_sides`]), else from the sine.
    fn passes(
        &mut self,
        (c, t): (&Curve, f64),
        (s, at): (&Surface, On),
        most: f64,
    ) -> Result<Option<bool>, LocalError> {
        if let Some(sides) = Sides::of(s, c.point(t), (at.normal, at.off))
            && let Some(path) = along_curve(c, t)
            && let Some(told) = turned_sides(&sides, path, most, || {
                shared_corner::pay(self.budget, self.stop)
            })?
        {
            return Ok(Some(told));
        }
        Ok(sign(c.jet::<1>(t, Approach::Above).d[0], at.normal))
    }

    /// The sign of `(a x b) . t` for the normals of two surfaces at a place `p` of both, `t` the way
    /// their section runs there. Where they nearly touch it is the side of the one that the other
    /// goes to across the section ([`turned_sides`]).
    fn handed(
        &mut self,
        [(a, on_a), (b, on_b)]: [(&Surface, On); 2],
        (p, t): (Point3, Vec3),
        most: f64,
    ) -> Result<Option<bool>, LocalError> {
        let cross = on_a.normal.cross(on_b.normal);
        if cross.length() > SQUARE {
            return Ok(runs_with(cross, t));
        }
        let off = on_a.off + on_b.off;
        for (s, on, other, met, same) in [(a, on_a, b, on_b, true), (b, on_b, a, on_a, false)] {
            if let Some(sides) = Sides::of(other, p, (met.normal, off))
                && let Some(path) = along_surface(s, on.uv, t.cross(on.normal))
                && let Some(told) = turned_sides(&sides, path, most, || {
                    shared_corner::pay(self.budget, self.stop)
                })?
            {
                return Ok(Some(told == same));
            }
        }
        Ok(None)
    }

    /// Which of the places `hits`, where `c` meets the face crossed at `corner`, `c` passes it at as
    /// it did at the old corner `old` ([module](self)); `None` where nothing is told. A touch is no
    /// other place: it stays. Two places or more that lie apart and are not told do not stay.
    ///
    /// # Errors
    ///
    /// Those of the feet, or where the budget runs out or the stop is set.
    pub(super) fn passed_alike(
        &mut self,
        c: &Curve,
        hits: &[Crossing],
        old: Point3,
        (v, [a, b, t], e): Corner,
    ) -> Result<Option<Vec<bool>>, LocalError> {
        let body = self.body;
        let own = |f: FaceId| body.face(f).map(scx_brep::Face::surface);
        let (Some(of_a), Some(of_b), Some(of_t)) = (own(a), own(b), own(t)) else {
            return Ok(None);
        };
        // A line meets a plane once.
        if self.inverts
            || (c.as_line().is_some() && matches!(self.surface_of(t)?, Surface::Plane(_)))
        {
            return Ok(None);
        }
        let changed = [a, b].iter().any(|f| self.new.contains_key(f));
        shared_corner::pay(self.budget, self.stop)?;
        let (Some(on_t), Some(on_a), Some(on_b), Some((was_on, from, most))) = (
            self.corner_on(t, v)?,
            self.corner_on(a, v)?,
            self.corner_on(b, v)?,
            self.old_end(e, v)?,
        ) else {
            return Ok(None);
        };
        let (way, was) = if changed {
            let ran = was_on.jet::<1>(from, Approach::Above).d[0];
            let line_of = if a != b && on_a.normal.cross(on_b.normal).length() > SQUARE {
                None
            } else {
                self.runs_on_line(e, (v, of_a, on_a.uv))?
            };
            let (way, with) = if let Some(along_u) = line_of {
                if self.new.contains_key(&a) && !keeps_lines(of_a, self.surface_of(a)?) {
                    return Ok(None);
                }
                let with = line(of_a, on_a.uv, along_u).and_then(|l| runs_with(l, ran));
                (Way::Line(along_u), with)
            } else if a == b {
                return Ok(None);
            } else {
                let pair = [(of_a, on_a), (of_b, on_b)];
                (Way::Cross, self.handed(pair, (old, ran), most)?)
            };
            let Some(with) = with else { return Ok(None) };
            let passed = self.passes((was_on, from), (of_t, on_t), most)?;
            (way, passed.map(|passed| passed == with))
        } else {
            let foot = self.feet.invert(c, old, None, self.budget, self.stop)?;
            let from = foot.foot().at;
            (Way::Own, self.passes((c, from), (of_t, on_t), most)?)
        };
        let Some(was) = was else {
            return Ok(None);
        };
        let [new_a, new_b, new_t] = [
            self.surface_of(a)?,
            self.surface_of(b)?,
            self.surface_of(t)?,
        ]
        .map(Clone::clone);
        let mut told = Vec::with_capacity(hits.len());
        // the crossings whose side is not told
        let mut unsure: Vec<Point3> = Vec::new();
        for &(u, p, contact) in hits {
            shared_corner::pay(self.budget, self.stop)?;
            if contact == HitContact::Tangent {
                told.push(Some(true));
                continue;
            }
            let runs = c.jet::<1>(u, Approach::Above).d[0];
            let with = match way {
                Way::Own => Some(true),
                Way::Cross => match (self.place_on(&new_a, p)?, self.place_on(&new_b, p)?) {
                    (Some(on_a), Some(on_b)) => {
                        self.handed([(&new_a, on_a), (&new_b, on_b)], (p, runs), most)?
                    }
                    _ => None,
                },
                Way::Line(along_u) => {
                    line(&new_a, self.foot(&new_a, p)?.0, along_u).and_then(|l| runs_with(l, runs))
                }
            };
            let passed = match self.place_on(&new_t, p)? {
                Some(on) => self.passes((c, u), (&new_t, on), most)?,
                None => None,
            };
            if with.is_some() && passed.is_none() {
                unsure.push(p);
            }
            let alike = |(with, passed)| (with == passed) == was;
            told.push(with.zip(passed).map(alike));
        }
        let apart = |p: &Point3| unsure.iter().any(|q| p.distance(*q) > self.tol);
        let near = Implicit::of(&new_t).is_some() && unsure.first().is_some_and(apart);
        if near {
            self.unplaced = Some(GapCause::NearTouch { vertex: v });
        }
        let kept = |(told, (_, p, _)): (Option<bool>, &Crossing)| {
            told.unwrap_or_else(|| !(near && unsure.contains(p)))
        };
        Ok(Some(told.into_iter().zip(hits).map(kept).collect()))
    }

    /// The old edge's curve, its parameter at the end `v`, and the edge's length by its speed there.
    fn old_end(&self, e: EdgeId, v: VertexId) -> Result<Option<(&'a Curve, f64, f64)>, LocalError> {
        let body = self.body;
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            return Ok(None);
        };
        let at = if edge.start().id() == v {
            interval.min()
        } else {
            interval.max()
        };
        let speed = curve.jet::<1>(at, Approach::Above).d[0].length();
        Ok(Some((curve, at, speed * interval.length())))
    }

    /// Whether the edge `e` runs along the `u` lines of a face on `s` at its end `v`, which is at `at`
    /// there, or along its `v` lines; `None` where it runs along neither.
    fn runs_on_line(
        &self,
        e: EdgeId,
        (v, s, at): (VertexId, &Surface, Point2),
    ) -> Result<Option<bool>, LocalError> {
        let Some(ran) = self.leaves(e, v)? else {
            return Ok(None);
        };
        let slant = |along_u: bool| {
            line(s, at, along_u)
                .is_some_and(|l| l.cross(ran).length() <= SQUARE * l.length() * ran.length())
        };
        Ok(match (slant(true), slant(false)) {
            (true, false) => Some(true),
            (false, true) => Some(false),
            _ => None,
        })
    }

    /// The direction of the old edge `e` at its end `v`, as its curve runs; `None` for a pole.
    fn leaves(&self, e: EdgeId, v: VertexId) -> Result<Option<Vec3>, LocalError> {
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(None);
        };
        let d = if edge.start().id() == v {
            curve.jet::<1>(interval.min(), Approach::Above).d[0]
        } else {
            curve.jet::<1>(interval.max(), Approach::Below).d[0]
        };
        Ok(Some(d))
    }

    /// The sign of `(a x b) . t` along the section `piece` of `a` and `b`, `t` its own direction, read
    /// at a few places on it: it changes only where the two touch. `None` where it is told at none of
    /// them, or not alike (a piece through such a place).
    fn along_piece(
        &mut self,
        [a, b]: [&Surface; 2],
        piece: &IntersectionCurve,
    ) -> Result<Option<bool>, LocalError> {
        let (lo, long) = (piece.span.min(), piece.span.length());
        let mut told = None;
        for i in 1..PLACES {
            shared_corner::pay(self.budget, self.stop)?;
            let t = lo + long * f64::from(i) / f64::from(PLACES);
            let p = piece.curve.point(t);
            let (Some(on_a), Some(on_b)) = (self.place_on(a, p)?, self.place_on(b, p)?) else {
                continue;
            };
            let cross = on_a.normal.cross(on_b.normal);
            let runs = piece.curve.jet::<1>(t, Approach::Above).d[0];
            if cross.length() > SQUARE * on_a.normal.length() * on_b.normal.length()
                && let Some(with) = runs_with(cross, runs)
                && *told.get_or_insert(with) != with
            {
                return Ok(None);
            }
        }
        Ok(told)
    }

    /// Of the sections `ps` of the two new faces `fins` of the edge `e`, which had its end `v` at
    /// `old`, those along which the faces cross the way they did ([module](self)): the sign of
    /// `(a x b) . t`, `t` turned the way the old edge ran, read where each passes nearest `old`.
    /// `None` where that is all of them or none. A section may join both places in one piece, over
    /// where a wall runs on past its ends (half an elliptical pin's), and passes the old edge one way
    /// and then the other: so a piece only gives way to another, and which place of it is the corner
    /// is [`Self::passed_alike`]'s to say.
    ///
    /// # Errors
    ///
    /// Those of the feet, or where the budget runs out or the stop is set.
    pub(super) fn crossed_alike(
        &mut self,
        ps: &[IntersectionCurve],
        fins: &[FaceId],
        (e, v, old): (EdgeId, VertexId, Point3),
    ) -> Result<Option<Vec<IntersectionCurve>>, LocalError> {
        let &[a, b] = fins else { return Ok(None) };
        if ps.len() < 2 || a == b || self.inverts {
            return Ok(None);
        }
        let body = self.body;
        let own = |f: FaceId| body.face(f).map(scx_brep::Face::surface);
        let (Some(of_a), Some(of_b), Some(ran), Some((.., most))) =
            (own(a), own(b), self.leaves(e, v)?, self.old_end(e, v)?)
        else {
            return Ok(None);
        };
        shared_corner::pay(self.budget, self.stop)?;
        let (Some(on_a), Some(on_b)) = (self.corner_on(a, v)?, self.corner_on(b, v)?) else {
            return Ok(None);
        };
        let was = self.handed([(of_a, on_a), (of_b, on_b)], (old, ran), most)?;
        let Some(was) = was else { return Ok(None) };
        let [new_a, new_b] = [self.surface_of(a)?, self.surface_of(b)?].map(Clone::clone);
        let formed = [&new_a, &new_b].iter().any(|s| Implicit::of(s).is_some());
        let mut kept = Vec::with_capacity(ps.len());
        let mut unsure: Option<Point3> = None;
        for piece in ps {
            shared_corner::pay(self.budget, self.stop)?;
            let inv = self
                .feet
                .invert(&piece.curve, old, None, self.budget, self.stop)?;
            let (at, p) = (inv.foot().at, inv.foot().point);
            let runs = piece.curve.jet::<1>(at, Approach::Above).d[0];
            // which way it runs along the old edge, where the two run nearly along each other
            let places = (self.place_on(&new_a, p)?, self.place_on(&new_b, p)?);
            let now = match (runs_with(runs, ran), places) {
                (Some(with), (Some(on_a), Some(on_b))) => {
                    let turned = if with { runs } else { -runs };
                    let mut now =
                        self.handed([(&new_a, on_a), (&new_b, on_b)], (p, turned), most)?;
                    if now.is_none() && piece.contact == Contact::Transversal {
                        now = self
                            .along_piece([&new_a, &new_b], piece)?
                            .map(|now| now == with);
                    }
                    if now.is_none() && formed && piece.contact == Contact::Transversal {
                        if unsure.is_some_and(|q| q.distance(p) > self.tol) {
                            let cause = GapCause::NearTouch { vertex: v };
                            return Err(gap(fins.to_vec(), cause).into());
                        }
                        unsure = Some(p);
                    }
                    now
                }
                _ => None,
            };
            if now.is_none_or(|now| now == was) {
                kept.push(piece.clone());
            }
        }
        Ok((!kept.is_empty() && kept.len() < ps.len()).then_some(kept))
    }
}

/// A section is read at the ends of its first `PLACES - 1` parts of this many.
const PLACES: u32 = 8;

/// Above this cosine a section runs along the old edge, one way or the other.
const ALONG: f64 = 0.5;
