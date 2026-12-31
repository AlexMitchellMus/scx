// Written for solidcorex. Apache-2.0.
//! Whether a hollow stays in the material (scx issue 3411): an inward dome is right only where
//! the space it takes away was all material, so where no other face of the body comes into it or
//! nearer to its cap than the resolution.
//!
//! **The hollow in closed form.** With `C` the outline's centroid and `n` the outward normal, the
//! hollow's section at a depth `0 < y < h` is the face scaled about `C` by the meridian's
//! `x(y)`: `sqrt(1 - (y / h)^2)` for the elliptical one, and for the spherical one, on a circle of
//! radius `r`, `sqrt(R^2 - (y - h + R)^2) / r` with `R = (r^2 + h^2) / (2 h)`. So a point is in the
//! hollow exactly where, scaled back by `1 / x(y)`, it is in the face ([`Hollow::holds`]).
//!
//! **The proof.** A face that meets neither the cap nor the domed face is wholly in the hollow or
//! wholly out of it, so one point of it tells which. That is asked first, on the body as it was
//! ([`swallowed`]): a point in the hollow refuses, whatever else is so. Then, on the body made
//! ([`reached`]):
//! - a face with no vertex of the outline is asked how near it comes to the cap
//!   ([`faces_contact`]): it refuses nearer than the resolution, and what is exactly that far
//!   stays ([`Least`]). A flat floor is told from the cap's depth alone;
//! - a face at the outline touches the cap there, so it is asked first whether the two cross
//!   ([`scx_check::faces_cross_of`]), then how near it comes to the cap less a strip along the
//!   outline ([`returns`]): a waist in a wall may touch the cap far below the face and not cross it.
//!
//! **Upright walls.** Every section of an elliptical hollow, and of a spherical one no deeper than
//! its radius, is the outline made smaller about its centroid, which sees all of it (the star
//! proof). So at every depth but none it lies strictly inside the outline, and what stands right
//! under the outline is met at the outline alone:
//! - a wall square to the face that goes straight down from one edge of it, no wider than the edge:
//!   flat, round or ruled over a spline;
//! - where the outline is convex, any flat wall square to the face under an edge of it;
//! - a round wall square to the face whose circle holds the whole outline, however far round it
//!   goes: a shaft end with a flat has one.
//!
//! Such a wall is asked nothing more ([`Rim::keeps_inside`]). The cap is tangent to it, where a
//! search is slow and leaves a deep hollow undecided.
//!
//! **The strip.** At the depth `t h` an elliptical cap is `a t^2 / 2` from an upright line, `a` the
//! outline's distance from its centroid. The strip ends where that is [`CLEAR`] resolutions: for a
//! radius of 10 at the default resolution, 2 % of the depth. A gap within the resolution past
//! the strip is owed while the wall leaves the cap at a small angle, and refuses where it is still
//! so [`PAST`] strips on (a half ball hollowed as deep as it is round). In the strip itself
//! nearness is not told from the faces' own meeting, and only a crossing is asked. Of a face that
//! has an edge of the outline that is all, and a touch there that is no crossing is not found; a
//! face that has only a corner of it makes the body owe the question.
//!
//! What is not decided is owed on the body ([`Owed::EditPairs`](scx_num::cert::Owed)), never
//! passed over. Faces are asked, and with them their edges, and then the loose edges and vertices in
//! the material, those no face uses ([`loose`]).

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{
    BodyqError, BoundaryGap, ContactError, closest_to_point, curve_contact, faces_contact,
};
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, Face, FaceId, UvSide, VertexId};
use scx_check::{CheckError, Finding};
use scx_curve::{Curve, CurveError};
use scx_make::Bound;
use scx_num::budget::{Budget, Exhausted};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Aim, Bracket, Cylinder, Definition, Short, Surface};

use super::outline::{Outline, Piece};
use super::{DomeRefusal, Profile};
use crate::error::{LocalDefect, LocalError};
use crate::least_gap::largest_places;

/// The lean of a wall that is still square to the face, as a share of the resolution over the
/// hollow's depth.
const WIDTH: f64 = 1e-3;

/// How many roundings of the body's largest place a gap may be short of the resolution and still
/// be the resolution: that wide, it stays (D190).
const SHORT: f64 = 64.0;

/// The rounding of an angle or a length read here, in radians or millimetres.
const ROUND: f64 = 1e-9;

/// How many resolutions an upright line is from the cap where the strip along the outline ends.
const CLEAR: f64 = 100.0;

/// The most work one part of the cap may take of the search for a wall that comes back to it. Past
/// it the question is owed: a cap that stands off its wall by little all the way down (an
/// ellipsoid nearly as deep as a half ball is round) takes many times this to prove.
const MOST: u64 = 100_000;

/// The most work the search for the nearest face away from the outline may take, for the same reason:
/// a round face whose gap is the resolution to a rounding is told from it only in boxes so small that
/// there are millions. The dearest answer seen took 1.4 million.
const MOST_APART: u64 = 2_000_000;

/// How many strips from the outline a gap within the resolution is no longer the wall leaving it.
const PAST: f64 = 4.0;

/// The space an inward dome takes away.
pub(super) struct Hollow<'a> {
    /// The domed face.
    pub face: FaceId,
    pub outline: &'a Outline,
    pub profile: Profile,
    /// Its depth, above zero.
    pub depth: f64,
}

impl Hollow<'_> {
    /// Whether `p` is in the hollow of `body`; `None` where it is too near its boundary to tell.
    fn holds(&self, body: &Brep, p: Point3) -> Option<bool> {
        let face = body.face(self.face)?;
        let Surface::Plane(plane) = face.surface() else {
            return None;
        };
        let (c, n) = (self.outline.centre, self.outline.normal);
        let from = [p.x - c[0], p.y - c[1], p.z - c[2]];
        let y = self.below(p);
        if y <= 0.0 || y >= self.depth {
            return Some(false);
        }
        let scale = self.section(y)?;
        // back onto the face: off the normal, and out from the centroid by 1 / scale
        let back =
            |i: usize| -> Option<f64> { Some(c.get(i)? + (from.get(i)? + y * n.get(i)?) / scale) };
        let on = plane
            .frame()
            .to_local(Point3::new(back(0)?, back(1)?, back(2)?));
        match face.contains_uv(Point2::new(on.x, on.y))? {
            UvSide::Inside => Some(true),
            UvSide::Outside => Some(false),
            UvSide::Near => None,
        }
    }

    /// A box the hollow is in; `None` where the numbers give none.
    fn space(&self) -> Option<Extent3d> {
        let n = Vec3::from_array(self.outline.normal);
        let rim = (self.outline.pieces.iter())
            .flat_map(|p| p.run.points())
            .map(|p| Point3::from_array(*p));
        match self.profile {
            // every section is the outline made smaller about its centroid, moved down
            Profile::Elliptical => Extent3d::hull(rim.flat_map(|p| [p, p - n * self.depth])),
            // in its ball, whose lowest point is the apex
            Profile::Spherical => {
                let r = self.outline.circle_radius?;
                let big = (r * r + self.depth * self.depth) / (2.0 * self.depth);
                let mid = Point3::from_array(self.outline.centre) - n * (self.depth - big);
                let out = Vec3::new(big, big, big);
                Extent3d::hull([mid - out, mid + out])
            }
        }
    }

    /// Whether the outline is convex, by its control polygon: it goes round the centroid once (the
    /// star proof), and never turns right.
    fn is_convex(&self) -> bool {
        let n = Vec3::from_array(self.outline.normal);
        let points: Vec<Vec3> = self
            .outline
            .pieces
            .iter()
            .flat_map(|p| p.run.points())
            .map(|p| Vec3::from_array(*p))
            .collect();
        let steps: Vec<Vec3> = points
            .iter()
            .zip(points.iter().cycle().skip(1))
            .map(|(a, b)| *b - *a)
            .filter(|s| s.length() > ROUND)
            .collect();
        steps
            .iter()
            .zip(steps.iter().cycle().skip(1))
            .all(|(a, b)| a.cross(*b).dot(n) >= -ROUND * a.length() * b.length())
    }

    /// Whether the cap bends tighter than the resolution somewhere on the meridian of a corner of
    /// the outline or of an edge's middle, `a` from the centroid: the ellipse's least radii are
    /// `h^2 / a` at the outline and `a^2 / h` at the apex. One of exactly the resolution stays.
    pub(super) fn is_too_tight(&self, zone: f64) -> bool {
        let c = Point3::from_array(self.outline.centre);
        let (h, least) = (self.depth, zone * (1.0 - ROUND));
        let tight = |p: Point3| {
            let a = (p - c).length();
            h * h / a < least || a * a / h < least
        };
        let middle = |p: &Piece| {
            let over = p.run.domain();
            let at = over.min() + over.length() / 2.0;
            (p.run.point(at, Approach::Above).ok()).map(Point3::from_array)
        };
        self.profile == Profile::Elliptical
            && (self.outline.pieces.iter()).any(|p| {
                let start = p.run.points().first();
                start.is_some_and(|s| tight(Point3::from_array(*s))) || middle(p).is_some_and(tight)
            })
    }

    /// A length the cap stays off the whole plane of `floor` by, where it is a plane below it:
    /// no point of the cap is deeper than `h` or further from the axis than `far`, so with the
    /// plane's unit normal `m` on the side away from the hollow, its origin `o` and `s` the sine
    /// between `m` and the axis, the cap is at least `(o - C) . m - h - far s` off it.
    fn above(&self, floor: Face<'_>) -> Option<f64> {
        let Surface::Plane(plane) = floor.surface() else {
            return None;
        };
        let down = -Vec3::from_array(self.outline.normal);
        let m = plane.normal(Point2::new(0.0, 0.0)).as_vec();
        let m = if m.dot(down) < 0.0 { -m } else { m };
        let c = Point3::from_array(self.outline.centre);
        let rim = (self.outline.pieces.iter())
            .flat_map(|p| p.run.points())
            .map(|p| (Point3::from_array(*p) - c).length())
            .fold(0.0, f64::max);
        let far = match self.profile {
            Profile::Spherical if self.depth > rim => {
                (rim * rim + self.depth * self.depth) / (2.0 * self.depth)
            }
            _ => rim,
        };
        let o = plane.frame().origin();
        // the origin may lie further out than any place of the body
        let rounding = 8.0 * f64::EPSILON * (o - Point3::ORIGIN).length();
        Some((o - c).dot(m) - self.depth - far * m.cross(down).length() - rounding)
    }

    /// How far `p` is below the domed face.
    fn below(&self, p: Point3) -> f64 {
        let (c, n) = (self.outline.centre, self.outline.normal);
        -((p.x - c[0]) * n[0] + (p.y - c[1]) * n[1] + (p.z - c[2]) * n[2])
    }

    /// The share of the meridian's parameter the strip along the outline takes: where an upright
    /// wall is [`CLEAR`] times `zone` from an elliptical cap; `None` for an outline too small for
    /// one.
    fn strip(&self, zone: f64) -> Option<f64> {
        let c = Point3::from_array(self.outline.centre);
        let near = self
            .outline
            .pieces
            .iter()
            .flat_map(|p| p.run.points())
            .map(|p| (Point3::from_array(*p) - c).length())
            .fold(f64::INFINITY, f64::min);
        let share = (2.0 * CLEAR * zone / near).sqrt();
        (share < 0.1).then_some(share)
    }

    /// The section's scale at the depth `y`, above zero and below the hollow's; `None` where it
    /// is zero to rounding.
    fn section(&self, y: f64) -> Option<f64> {
        let h = self.depth;
        let scale = match self.profile {
            Profile::Elliptical => {
                let t = y / h;
                ((1.0 - t) * (1.0 + t)).sqrt()
            }
            Profile::Spherical => {
                let r = self.outline.circle_radius?;
                // R^2 - (y - h + R)^2 = (h - y) (2 R - h + y), and 2 R - h = r^2 / h
                ((h - y) * (r * r / h + y)).sqrt() / r
            }
        };
        (scale > 0.0 && scale.is_finite()).then_some(scale)
    }
}

/// The outline as the faces beside it are asked against it, read once.
struct Rim<'h, 'a> {
    hollow: &'h Hollow<'a>,
    /// Its pieces by their edges.
    on: BTreeMap<EdgeId, &'a Piece>,
    from: BTreeSet<VertexId>,
    /// How many control points it has.
    points: u64,
    /// Whether every section of the hollow is no wider than it.
    narrows: bool,
    convex: bool,
}

impl<'h, 'a> Rim<'h, 'a> {
    fn of(hollow: &'h Hollow<'a>) -> Self {
        let pieces = &hollow.outline.pieces;
        let narrows = match hollow.profile {
            Profile::Elliptical => true,
            Profile::Spherical => (hollow.outline.circle_radius).is_some_and(|r| hollow.depth <= r),
        };
        Self {
            hollow,
            on: pieces.iter().map(|p| (p.edge, p)).collect(),
            from: pieces.iter().map(|p| p.from).collect(),
            points: pieces.iter().map(|p| p.run.points().len() as u64).sum(),
            narrows,
            convex: hollow.is_convex(),
        }
    }

    /// Whether `wall` is one of the module notes' upright walls, which the hollow meets at the
    /// outline alone.
    fn keeps_inside(
        &self,
        wall: Face<'_>,
        zone: f64,
        pay: impl FnOnce(u64) -> Result<(), LocalError>,
    ) -> Result<bool, LocalError> {
        let n = Vec3::from_array(self.hollow.outline.normal);
        // what a lean of the wall comes to over the whole depth
        let small = WIDTH * zone / self.hollow.depth;
        if !self.narrows {
            return Ok(false);
        }
        let mut on = wall.uses().filter_map(|u| self.on.get(&u.edge().id()));
        match wall.surface() {
            Surface::Plane(p) => {
                let m = p.normal(Point2::new(0.0, 0.0)).as_vec();
                let one = on.next();
                let Some(piece) = one.filter(|_| m.dot(n).abs() <= small) else {
                    return Ok(false);
                };
                Ok(self.convex || (on.next().is_none() && Self::under(wall, piece, n, pay)?))
            }
            Surface::Cylinder(c) => {
                if c.frame().z().as_vec().cross(n).length() > small {
                    return Ok(false);
                }
                // no wider round than the edge it goes down from: its u is the arc's length
                let straight = matches!((on.next(), on.next()), (Some(piece), None)
                    if wall
                        .uv_box()
                        .is_some_and(|b| b.x_interval().length() <= piece.length + ROUND));
                if straight || !self.convex {
                    return Ok(straight);
                }
                pay(self.points)?;
                Ok(self.in_circle(wall, c))
            }
            Surface::Nurbs(net) => {
                let (Some(piece), None) = (on.next(), on.next()) else {
                    return Ok(false);
                };
                pay(net.points().points().len() as u64)?;
                Ok(ruled_along(net, n, small).is_some_and(|u| Self::over(wall, piece, u, n, zone)))
            }
            Surface::Procedural(swept) => {
                let (Some(piece), None, Definition::Extrusion(e)) =
                    (on.next(), on.next(), swept.definition())
                else {
                    return Ok(false);
                };
                let along = e.along();
                Ok(along.cross(n).length() <= small * along.length()
                    && Self::over(wall, piece, ParamAxis::U, n, zone))
            }
            _ => Ok(false),
        }
    }

    /// Whether `wall`, ruled along `n` and with `across` its other parameter, is no wider than its
    /// edge `piece` of the outline: seen along `n` it is one curve, and the wall's ends of it are
    /// the edge's.
    fn over(wall: Face<'_>, piece: &Piece, across: ParamAxis, n: Vec3, zone: f64) -> bool {
        let Some(b) = wall.uv_box() else {
            return false;
        };
        let (min, max) = (b.min(), b.max());
        let far = match across {
            ParamAxis::U => Point2::new(max.x, min.y),
            ParamAxis::V => Point2::new(min.x, max.y),
        };
        let ends = [piece.run.points().first(), piece.run.points().last()];
        let [Some(a), Some(b)] = ends.map(|p| p.map(|p| Point3::from_array(*p))) else {
            return false;
        };
        let [p, q] = [min, far].map(|uv| wall.surface().point(uv));
        let same = |p: Point3, q: Point3| (p - q).cross(n).length() <= WIDTH * zone;
        (same(p, a) && same(q, b)) || (same(p, b) && same(q, a))
    }

    /// Whether `wall`, flat and square to the face, is no wider than its edge `piece` of the
    /// outline, by its corners: all its edges are straight.
    fn under(
        wall: Face<'_>,
        piece: &Piece,
        n: Vec3,
        pay: impl FnOnce(u64) -> Result<(), LocalError>,
    ) -> Result<bool, LocalError> {
        pay(wall.uses().count() as u64)?;
        let ends = [piece.run.points().first(), piece.run.points().last()];
        let [Some(a), Some(b)] = ends.map(|p| p.map(|p| Point3::from_array(*p))) else {
            return Ok(false);
        };
        let along = (b - a) - n * (b - a).dot(n);
        let long = along.length();
        Ok(wall.uses().all(|u| {
            let e = u.edge();
            let straight = matches!(
                &e.geometry().shape,
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            );
            let at = (e.start().point() - a).dot(along) / long;
            let to = (e.end().point() - a).dot(along) / long;
            straight && at.min(to) >= -ROUND && at.max(to) <= long + ROUND
        }))
    }

    /// Whether the whole outline is in the circle of `wall`, a cylinder on `c` square to the face:
    /// its edges on the wall lie on that circle, and the others' control polygons are in it.
    fn in_circle(&self, wall: Face<'_>, c: &Cylinder) -> bool {
        let own: BTreeSet<EdgeId> = wall.uses().map(|u| u.edge().id()).collect();
        (self.hollow.outline.pieces.iter())
            .filter(|p| !own.contains(&p.edge))
            .flat_map(|p| p.run.points())
            .all(|p| {
                let at = c.frame().to_local(Point3::from_array(*p));
                fmath::hypot(at.x, at.y) <= c.radius().mm() + ROUND
            })
    }
}

/// The parameter across the rulings of `net` where it is ruled along `n`: of degree one with two
/// rows of points that lean by no more than `small`, each pair of one weight.
fn ruled_along(net: &NurbsSurface<3>, n: Vec3, small: f64) -> Option<ParamAxis> {
    let points = net.points();
    let up = |p: &[f64; 3], q: &[f64; 3]| {
        let d = Point3::from_array(*q) - Point3::from_array(*p);
        d.cross(n).length() <= small * d.length()
    };
    let level = |a: &f64, b: &f64| (a - b).abs() <= ROUND * a.abs();
    if points.nrows() == 2 && net.degree(ParamAxis::U) == 1 {
        let (a, b) = (points.row(0)?, points.row(1)?);
        let weighed = net.weights().is_none_or(|w| {
            let rows = w.row(0).zip(w.row(1));
            rows.is_some_and(|(a, b)| a.iter().zip(b).all(|(a, b)| level(a, b)))
        });
        return (weighed && a.iter().zip(b).all(|(p, q)| up(p, q))).then_some(ParamAxis::V);
    }
    if points.ncols() == 2 && net.degree(ParamAxis::V) == 1 {
        let weighed = net
            .weights()
            .is_none_or(|w| w.rows().all(|r| matches!(r, [a, b] if level(a, b))));
        let up = points.rows().all(|r| matches!(r, [p, q] if up(p, q)));
        return (weighed && up).then_some(ParamAxis::U);
    }
    None
}

/// The least gap that stays, the resolution less the rounding of the places it is drawn in, as an
/// aim: a gap is settled as wider than the allowance or as thinner. What a search leaves on both
/// sides of it, [`WIDTH`] of the resolution wide, is owed: the body is made. The flat floor under
/// a hollow, where a gap is most often drawn as the resolution, needs no search
/// ([`Hollow::above`]).
struct Least {
    aim: Aim,
    /// What is no wider goes.
    gap: f64,
}

impl Least {
    fn of(made: &Brep, budget: &mut Budget, cx: &Cx<'_>) -> Result<Self, LocalError> {
        let places = largest_places(made, &mut |work| look(work, budget, cx))?;
        let far = places.into_iter().fold(1.0_f64, f64::max);
        let zone = made.resolution().zone().mm();
        // never more than half of it, however far out the body lies
        let short = (SHORT * f64::EPSILON * far).min(zone / 2.0);
        let gap = zone - short;
        Ok(Self {
            // closer to the resolution than this a search costs far more than the answer is worth
            aim: Aim::Decide {
                allowance: gap,
                width: WIDTH * zone,
            },
            gap,
        })
    }

    fn is_wider(&self, near: Bracket) -> bool {
        near.lower() > self.gap
    }

    fn is_thinner(&self, near: Bracket) -> bool {
        near.upper() <= self.gap
    }
}

/// Pays for `work` before it is done, and looks at the stop.
fn look(work: u64, budget: &mut Budget, cx: &Cx<'_>) -> Result<(), LocalError> {
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    Ok(budget.charge(work).map_err(CurveError::Exhausted)?)
}

/// The faces of `body` but the domed one, each asked by a point of it whether it lies in the
/// hollow; one whose box is clear of the hollow's is not. Answers whether every one was decided.
///
/// # Errors
///
/// [`DomeRefusal::HollowReaches`] for a face with a point in the hollow, a spent budget and the
/// stop.
pub(super) fn swallowed(
    body: &Brep,
    hollow: &Hollow<'_>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, LocalError> {
    let zone = body.resolution().zone().mm();
    let space = hollow.space();
    let mut decided = true;
    for f in body.faces().filter(|f| f.id() != hollow.face) {
        look(1, budget, cx)?;
        let own = f.bounding_box();
        if let (Some(space), Some(own)) = (&space, &own)
            && space.are_disjoint(own, zone)
        {
            continue;
        }
        let point = f.inner_point_by(|work| look(work, budget, cx))?;
        match point.and_then(|p| hollow.holds(body, p)) {
            Some(true) => return Err(DomeRefusal::HollowReaches { face: f.id() }.into()),
            Some(false) => {}
            None => decided = false,
        }
    }
    Ok(decided)
}

/// The faces of `made`, the dome of `body`, beside the cap's own, `caps`, asked how near they come
/// to it. Answers whether every one was decided.
///
/// # Errors
///
/// [`DomeRefusal::HollowReaches`] for a face the cap crosses or comes within the resolution of,
/// a spent budget and the stop.
pub(super) fn reached(
    [body, made]: [&Brep; 2],
    caps: &[FaceId],
    hollow: &Hollow<'_>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, LocalError> {
    let zone = made.resolution().zone().mm();
    let least = Least::of(made, budget, cx)?;
    let rim = Rim::of(hollow);
    look(rim.points, budget, cx)?;
    let boxes: Vec<(FaceId, Option<Extent3d>)> = caps
        .iter()
        .map(|&c| (c, made.face(c).and_then(Face::bounding_box)))
        .collect();
    let whole: Option<Vec<Extent3d>> = boxes.iter().map(|(_, b)| *b).collect();
    let whole = whole.and_then(|b| b.into_iter().reduce(Extent3d::union));
    let clear = |cap: &Option<Extent3d>, own: &Option<Extent3d>| matches!((cap, own), (Some(cap), Some(own)) if cap.are_disjoint(own, zone));
    let own: BTreeSet<FaceId> = caps.iter().copied().collect();
    let mut beside = BTreeSet::new();
    let mut at_outline: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
    let mut others = Vec::new();
    let mut told = true;
    for f in made.faces().filter(|f| !own.contains(&f.id())) {
        look(1, budget, cx)?;
        let own = f.bounding_box();
        if clear(&whole, &own) {
            continue;
        }
        look(boxes.len() as u64, budget, cx)?;
        let mut near = (boxes.iter()).filter_map(|(c, b)| (!clear(b, &own)).then_some(*c));
        let at_rim = f.uses().any(|u| {
            let e = u.edge();
            rim.from.contains(&e.start().id()) || rim.from.contains(&e.end().id())
        });
        if !at_rim {
            if near.next().is_some() {
                look(rim.points, budget, cx)?;
                if hollow.above(f).is_none_or(|gap| gap <= least.gap) {
                    others.push(f.id());
                }
            }
            continue;
        }
        let near: Vec<FaceId> = near.collect();
        // read as it was: the edge's new form gives the wall a wider box
        let inside = match body.face(f.id()) {
            Some(was) => rim.keeps_inside(was, zone, |work| look(work, budget, cx))?,
            None => false,
        };
        if !inside {
            beside.extend(near.iter().map(|&c| (c.min(f.id()), c.max(f.id()))));
            // what has only a corner there may touch the cap beside it in the strip
            told &= near.is_empty() || f.uses().any(|u| rim.on.contains_key(&u.edge().id()));
            for c in near {
                at_outline.entry(c).or_default().push(f.id());
            }
        }
    }
    let apart = others.is_empty() || apart(made, caps, &others, &least, budget, cx)?;
    let uncrossed = beside.is_empty() || uncrossed(made, caps, &beside, budget, cx)?;
    let returned = returns(made, &at_outline, hollow, &least, budget, cx)?;
    let free = loose([body, made], caps, &rim, &least, budget, cx)?;
    Ok(told && apart && uncrossed && returned && free)
}

/// Whether the loose edges and vertices in the material of `body`, those no face uses, are proved
/// outside the hollow and further than the resolution from the cap.
///
/// # Errors
///
/// [`DomeRefusal::HollowReachesEdge`] and [`DomeRefusal::HollowReachesVertex`] for one that is not,
/// a spent budget and the stop.
fn loose(
    [body, made]: [&Brep; 2],
    caps: &[FaceId],
    rim: &Rim<'_, '_>,
    least: &Least,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, LocalError> {
    let hollow = rim.hollow;
    let mut clear = true;
    for shell in body.shells() {
        look(1, budget, cx)?;
        if !shell.region().is_solid() {
            continue;
        }
        for edge in shell.wires() {
            look(1, budget, cx)?;
            let refused = || LocalError::from(DomeRefusal::HollowReachesEdge { edge: edge.id() });
            let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
                clear = false;
                continue;
            };
            // one that starts at the outline meets the cap there, so its nearness tells nothing
            let ends = [edge.start().id(), edge.end().id()];
            if ends.iter().any(|v| rim.from.contains(v)) {
                clear = false;
                continue;
            }
            let mid = curve.point(interval.min() + interval.length() / 2.0);
            match hollow.holds(body, mid) {
                Some(true) => return Err(refused()),
                Some(false) => {}
                None => clear = false,
            }
            let near = curve_contact(
                curve,
                *interval,
                made,
                caps,
                &[],
                least.aim,
                budget,
                cx.stop,
            );
            let gap = match near {
                Ok(near) => near.gap,
                Err(ContactError::Short { reached, why }) => reached_by(why, reached.gap)?,
                Err(ContactError::Query(e)) => return Err(query(e)),
            };
            if least.is_thinner(gap) {
                return Err(refused());
            }
            clear &= least.is_wider(gap);
        }
        for vertex in shell.lone_vertices() {
            look(1, budget, cx)?;
            let p = vertex.point();
            let near = closest_to_point(made, caps, &[], p, budget, cx.stop).map_err(query)?;
            let near = near.map(|n| (n.distance.mm(), n.exact));
            let held = hollow.holds(body, p);
            if held == Some(true) || near.is_some_and(|(d, _)| d <= least.gap) {
                let vertex = vertex.id();
                return Err(DomeRefusal::HollowReachesVertex { vertex }.into());
            }
            clear &= held == Some(false) && near.is_some_and(|(_, exact)| exact);
        }
    }
    Ok(clear)
}

/// The bracket a search that ended for `why` leaves: the stop and a spent budget are the
/// operation's.
fn reached_by(why: Short, gap: Bracket) -> Result<Bracket, LocalError> {
    match why {
        Short::Stopped => Err(LocalError::Stopped),
        Short::Exhausted(e) => Err(CurveError::Exhausted(e).into()),
        // as near as the numbers tell: the bracket stands
        _ => Ok(gap),
    }
}

/// Whether the faces `others` are proved no nearer to the cap than the resolution.
fn apart(
    made: &Brep,
    caps: &[FaceId],
    others: &[FaceId],
    least: &Least,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, LocalError> {
    let share = budget.remaining() / 2;
    let mut own = Budget::new(MOST_APART.min(share));
    let near = faces_contact(made, caps, made, others, least.aim, &mut own, cx.stop);
    budget.record(own.used());
    let near = match near {
        Ok(near) => near,
        Err(ContactError::Short {
            reached,
            why: Short::Exhausted(_),
        }) if share >= MOST_APART => reached,
        Err(ContactError::Query(BodyqError::Exhausted { .. })) if share >= MOST_APART => {
            return Ok(false);
        }
        Err(ContactError::Short { reached, why }) => BoundaryGap {
            gap: reached_by(why, reached.gap)?,
            ..reached
        },
        Err(ContactError::Query(e)) => return Err(query(e)),
    };
    if least.is_wider(near.gap) {
        return Ok(true);
    }
    if !least.is_thinner(near.gap) {
        return Ok(false);
    }
    // a witness always names one; without it any of them would be a guess, so it is owed
    let face = near.witness.and_then(|w| face_at(made, w.b.entity, others));
    face.map_or(Ok(false), |face| {
        Err(DomeRefusal::HollowReaches { face }.into())
    })
}

/// The face of `among` that `on`, a place of `made`, is or lies on.
fn face_at(made: &Brep, on: Entity, among: &[FaceId]) -> Option<FaceId> {
    match on {
        Entity::Face(f) => Some(f),
        Entity::Edge(e) => made.edge_faces(e).into_iter().find(|f| among.contains(f)),
        Entity::Vertex(v) => made
            .vertex(v)
            .into_iter()
            .flat_map(scx_brep::Vertex::edges)
            .flat_map(|e| made.edge_faces(e.id()))
            .find(|f| among.contains(f)),
        _ => None,
    }
}

/// Whether the faces at the outline are proved further than the resolution from the cap past its
/// strip along the outline: `walls` has those that come near it by the cap face they come near.
///
/// # Errors
///
/// [`DomeRefusal::HollowReaches`] for a wall within the resolution of the cap further than
/// [`PAST`] strips from the outline, and the stop. A search that runs out of its share of the
/// budget leaves the question open.
fn returns(
    made: &Brep,
    walls: &BTreeMap<FaceId, Vec<FaceId>>,
    hollow: &Hollow<'_>,
    least: &Least,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, LocalError> {
    if walls.is_empty() {
        return Ok(true);
    }
    let Some(strip) = hollow.strip(made.resolution().zone().mm()) else {
        return Ok(false);
    };
    let mut clear = true;
    for (&cap, walls) in walls {
        for half in [[0.0, 0.5], [0.5, 1.0]] {
            let near = beyond(made, (cap, half, strip), walls, least, budget, cx)?;
            if near.is_some_and(|n| least.is_wider(n.gap)) {
                continue;
            }
            clear = false;
            let within = |n: &BoundaryGap| least.is_thinner(n.gap);
            if !near.as_ref().is_some_and(within) {
                continue;
            }
            // near the outline that is the wall leaving at a small angle; is it so further on?
            let near = beyond(made, (cap, half, PAST * strip), walls, least, budget, cx)?;
            let Some(near) = near.filter(within) else {
                continue;
            };
            if let Some(face) = near.witness.and_then(|w| face_at(made, w.b.entity, walls)) {
                return Err(DomeRefusal::HollowReaches { face }.into());
            }
        }
    }
    Ok(clear)
}

/// How near the faces `walls` come to the cap face `cap` over the share `half` of its outline
/// (a closed cap face is made in two: one round a seam is not made as a sheet), from the share
/// `from` of its meridian on to the apex. `None` where the part is not made or the search ran
/// out of its share of the budget.
fn beyond(
    made: &Brep,
    (cap, half, from): (FaceId, [f64; 2], f64),
    walls: &[FaceId],
    least: &Least,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<BoundaryGap>, LocalError> {
    let Some(Surface::Nurbs(net)) = made.face(cap).map(|f| f.surface().clone()) else {
        return Ok(None);
    };
    let all = net.domain();
    let (u, v) = (all.x_interval(), all.y_interval());
    let at = |i: Extent1d, share: f64| i.min() + i.length() * share;
    let [Some(u), Some(v)] = [
        Extent1d::new(at(u, half[0]), at(u, half[1])),
        Extent1d::new(at(v, from), v.max()),
    ] else {
        return Ok(None);
    };
    let bound = Bound::Box(Extent2d::from_intervals(u, v));
    let part = cx.metered(budget, |cx| {
        scx_make::face(&Surface::Nurbs(net), &bound, cx)
    });
    let part = match part {
        Ok(part) => part,
        Err(e) if e.kind() == ErrorKind::Cancelled => return Err(LocalError::Stopped),
        Err(e) if e.kind() == ErrorKind::Exhausted => return Err(spent(budget)),
        Err(_) => return Ok(None),
    };
    let share = budget.remaining() / 2;
    let mut own = Budget::new(MOST.min(share));
    let near = faces_contact(
        &part.body,
        &[part.faces],
        made,
        walls,
        least.aim,
        &mut own,
        cx.stop,
    );
    budget.record(own.used());
    // its own share spent leaves the question open; a caller's budget that gives no whole share is
    // what ran out, and says so
    let short = share < MOST;
    match near {
        Ok(near) => Ok(Some(near)),
        Err(ContactError::Short {
            why: Short::Stopped,
            ..
        }) => Err(LocalError::Stopped),
        Err(
            ContactError::Short {
                why: Short::Exhausted(_),
                ..
            }
            | ContactError::Query(BodyqError::Exhausted { .. }),
        ) if short => Err(spent(budget)),
        Err(ContactError::Short { reached, .. }) => Ok(Some(reached)),
        Err(ContactError::Query(BodyqError::Exhausted { .. })) => Ok(None),
        Err(ContactError::Query(e)) => Err(query(e)),
    }
}

/// `budget` ran out.
fn spent(budget: &Budget) -> LocalError {
    let limit = budget.limit();
    CurveError::Exhausted(Exhausted { limit }).into()
}

/// Whether the pairs `beside`, a cap face and a face at the outline each, are proved not to
/// cross.
fn uncrossed(
    made: &Brep,
    caps: &[FaceId],
    beside: &BTreeSet<(FaceId, FaceId)>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, LocalError> {
    let limit = budget.limit();
    let found = cx
        .metered(budget, |cx| scx_check::faces_cross_of(made, beside, cx))
        .map_err(|e| match e {
            CheckError::Exhausted { .. } => spent(budget),
            _ => LocalError::Stopped,
        })?;
    for f in &found.list {
        if let Finding::FacesCross { a, b, .. } = *f {
            let face = if caps.contains(&a) { b } else { a };
            return Err(DomeRefusal::HollowReaches { face }.into());
        }
    }
    if found.ran_short() || budget.used() > limit {
        return Err(spent(budget));
    }
    // Any open answer is owed, of whatever kind, and a pair taken on samples too. An open touch
    // (`ShellsTouch`) isn't given here, as `faces_cross_of` doesn't ask for touches; were it
    // given, it would be what `returns` is to rule out.
    Ok(found.is_proved())
}

/// A body query's error as the operation's.
fn query(e: BodyqError) -> LocalError {
    match e {
        BodyqError::Cancelled => LocalError::Stopped,
        BodyqError::Exhausted { limit } => CurveError::Exhausted(Exhausted { limit }).into(),
        e => LocalDefect::Query(e).into(),
    }
}
