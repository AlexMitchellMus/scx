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
//! Between places passed alike (a line through a ring) the choice is as before. Nothing is told where
//! the old corner was a touch, and nothing in an inward shell, whose edges may have shrunk past
//! nothing.
//!
//! The pin has the same rule (solidcore #39009): `n1 x n2 . n3` at a corner, `t . n3` at a seam.

use scx_brep::{EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::analytic::IntersectionCurve;
use scx_surface::Surface;

use super::{Crossing, HitContact, SIDES, SQUARE, Work, absent, shared_corner};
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

impl Work<'_, '_> {
    /// Which of the places `hits`, where `c` meets the face crossed at `corner`, `c` passes it at as
    /// it did at the old corner `old` ([module](self)); `None` where nothing is told. A touch is no
    /// other place: it stays.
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
        let (Some(at), Some(on_a), Some(on_b)) = (
            self.uv_at_corner(t, v)?,
            self.uv_at_corner(a, v)?,
            self.uv_at_corner(b, v)?,
        ) else {
            return Ok(None);
        };
        let Some(n) = normal(of_t, at) else {
            return Ok(None);
        };
        let (way, ran) = if changed {
            let (Some(na), Some(nb)) = (normal(of_a, on_a), normal(of_b, on_b)) else {
                return Ok(None);
            };
            let cross = na.cross(nb);
            if a != b && cross.length() > SQUARE {
                (Way::Cross, Some(cross))
            } else {
                let Some(along_u) = self.runs_on_line(e, (v, of_a, on_a))? else {
                    return Ok(None);
                };
                if self.new.contains_key(&a) && !keeps_lines(of_a, self.surface_of(a)?) {
                    return Ok(None);
                }
                (Way::Line(along_u), line(of_a, on_a, along_u))
            }
        } else {
            let foot = self.feet.invert(c, old, None, self.budget, self.stop)?;
            let from = foot.foot().at;
            (Way::Own, Some(c.jet::<1>(from, Approach::Above).d[0]))
        };
        let Some(was) = ran.and_then(|ran| sign(ran, n)) else {
            return Ok(None);
        };
        let [new_a, new_b, new_t] = [
            self.surface_of(a)?,
            self.surface_of(b)?,
            self.surface_of(t)?,
        ]
        .map(Clone::clone);
        let mut kept = Vec::with_capacity(hits.len());
        for &(u, p, contact) in hits {
            shared_corner::pay(self.budget, self.stop)?;
            if contact == HitContact::Tangent {
                kept.push(true);
                continue;
            }
            let n = normal(&new_t, self.foot(&new_t, p)?.0);
            let runs = match way {
                Way::Own => Some(c.jet::<1>(u, Approach::Above).d[0]),
                Way::Cross => {
                    let na = normal(&new_a, self.foot(&new_a, p)?.0);
                    let nb = normal(&new_b, self.foot(&new_b, p)?.0);
                    na.zip(nb).map(|(a, b)| a.cross(b))
                }
                Way::Line(along_u) => line(&new_a, self.foot(&new_a, p)?.0, along_u),
            };
            let now = runs.zip(n).and_then(|(runs, n)| sign(runs, n));
            kept.push(now.is_none_or(|now| now == was));
        }
        Ok(Some(kept))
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
        let (Some(of_a), Some(of_b), Some(ran)) = (own(a), own(b), self.leaves(e, v)?) else {
            return Ok(None);
        };
        shared_corner::pay(self.budget, self.stop)?;
        let (Some(on_a), Some(on_b)) = (self.uv_at_corner(a, v)?, self.uv_at_corner(b, v)?) else {
            return Ok(None);
        };
        let across = |a: Option<Vec3>, b: Option<Vec3>| {
            a.zip(b)
                .map(|(a, b)| a.cross(b))
                .filter(|c| c.length() > SQUARE)
        };
        let was = across(normal(of_a, on_a), normal(of_b, on_b)).and_then(|c| sign(ran, c));
        let Some(was) = was else { return Ok(None) };
        let [new_a, new_b] = [self.surface_of(a)?, self.surface_of(b)?].map(Clone::clone);
        let mut kept = Vec::with_capacity(ps.len());
        for piece in ps {
            shared_corner::pay(self.budget, self.stop)?;
            let inv = self
                .feet
                .invert(&piece.curve, old, None, self.budget, self.stop)?;
            let (at, p) = (inv.foot().at, inv.foot().point);
            let runs = piece.curve.jet::<1>(at, Approach::Above).d[0];
            // which way it runs along the old edge, where the two run nearly along each other
            let along = runs.dot(ran) / (runs.length() * ran.length());
            let now = (along.abs() > ALONG)
                .then(|| if along > 0.0 { runs } else { -runs })
                .zip(across(
                    normal(&new_a, self.foot(&new_a, p)?.0),
                    normal(&new_b, self.foot(&new_b, p)?.0),
                ))
                .and_then(|(runs, c)| sign(runs, c));
            if now.is_none_or(|now| now == was) {
                kept.push(piece.clone());
            }
        }
        Ok((!kept.is_empty() && kept.len() < ps.len()).then_some(kept))
    }
}

/// Above this cosine a section runs along the old edge, one way or the other.
const ALONG: f64 = 0.5;
