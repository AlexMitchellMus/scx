// Written for solidcorex. Apache-2.0.
//! Three-support tracing for an open full round (issue 669).
//!
//! A station is the intersection of two signed-distance bisectors and a plane
//! across the run. The two distances are relative to the third, so the unknowns
//! are the centre coordinates alone. The common signed distance gives both the
//! radius and the material side. A change of sign cannot be a continuation.
//!
//! [`trace`] reads the same [`FullAsk`] as [`crate::blend_full`]. It returns the
//! contacts at the reported stations. Chord tests choose where to look next.
//! They give no bound between stations and cannot certify a fitted envelope.
//! [`bounded`] also encloses the radial error of the interpolated ball at every
//! parameter, including between stations, on plane and cylinder supports.
//! A translated section can be recognized independently from the stored supports: how far each
//! leaves the first ball moved along, and how far that can move the ball between them. Only in that case
//! are there constant-radius edge asks for [`crate::blend`].

mod contact;

pub(crate) use contact::envelope;
pub use contact::{BoundedTrace, bounded};

use core::fmt;
use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, Tangency, closest_to_point, on_face_within, tangent_all_along};
use scx_brep::{Brep, EdgeId, Entity, FaceId, Locus};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::error::ErrorKind;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::Section;
use scx_surface::{Surface, SurfaceError};

use crate::between::material;
use crate::full::STRAY;
use crate::{Bend, BlendAsk, FullAsk, Size, radius_supported};

/// A failure never returns a partial trace.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Failure {
    /// Not one open strip with two plane ends.
    Ends,
    /// Missing, disconnected, repeated or not on the same solid.
    Face(FaceId),
    /// The next wall fails the tangency check over the common edge.
    Kink(FaceId),
    /// The contact has left its wall inside the part.
    Short(FaceId),
    /// Singular section, competing feet or a change of material side.
    Ambiguous,
    /// The corrector did not converge.
    NoConvergence,
    /// The radial error could not be bounded on this support.
    Unproved(FaceId),
    /// The caller stopped the operation.
    Stopped,
    /// The common work limit was reached.
    Exhausted(Exhausted),
    /// A surface evaluation failed.
    Surface(SurfaceError),
    /// A face or edge query failed.
    Query(BodyqError),
}

impl Failure {
    /// What kind of failure.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Face(_) | Self::Kink(_) | Self::Short(_) => ErrorKind::Refused,
            Self::Ends | Self::Ambiguous | Self::NoConvergence | Self::Unproved(_) => {
                ErrorKind::Unsupported
            }
            Self::Stopped => ErrorKind::Cancelled,
            Self::Exhausted(_) => ErrorKind::Exhausted,
            Self::Surface(e) => e.kind(),
            Self::Query(e) => e.kind(),
        }
    }
}

impl fmt::Display for Failure {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Ends => f.write_str("the round needs an open strip with two parallel plane ends"),
            Self::Face(_) => {
                f.write_str("the faces do not form three distinct supports on one solid")
            }
            Self::Kink(_) => f.write_str("the wall is not proved smooth across a split"),
            Self::Short(_) => f.write_str("the ball leaves a face before the end of the strip"),
            Self::Ambiguous => f.write_str("no regular continuation of the three contacts"),
            Self::NoConvergence => f.write_str("the full round trace did not converge"),
            Self::Unproved(_) => {
                f.write_str("the full round contact could not be bounded over the face")
            }
            Self::Stopped => f.write_str("the full round trace was stopped"),
            Self::Exhausted(e) => e.fmt(f),
            Self::Surface(e) => e.fmt(f),
            Self::Query(e) => e.fmt(f),
        }
    }
}

impl std::error::Error for Failure {}

impl scx_brep::Located for Failure {
    fn loci(&self) -> Vec<Locus> {
        match self {
            Self::Face(id) | Self::Kink(id) | Self::Short(id) | Self::Unproved(id) => id.loci(),
            Self::Query(e) => e.loci(),
            _ => Vec::new(),
        }
    }
}

impl From<BodyqError> for Failure {
    fn from(e: BodyqError) -> Self {
        match e {
            BodyqError::Cancelled => Self::Stopped,
            BodyqError::Exhausted { limit } => Self::Exhausted(Exhausted { limit }),
            _ => Self::Query(e),
        }
    }
}

impl From<SurfaceError> for Failure {
    fn from(e: SurfaceError) -> Self {
        match e {
            SurfaceError::Stopped => Self::Stopped,
            SurfaceError::Exhausted(x) => Self::Exhausted(x),
            _ => Self::Surface(e),
        }
    }
}

/// A ball on the three original supports.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Station {
    /// Position between the end planes, from zero to one.
    pub t: f64,
    /// Centre in body coordinates.
    pub centre: Point3,
    /// Common unsigned distance to the three supports.
    pub radius: Length,
    /// Convex removes material, concave adds it.
    pub bend: Bend,
    /// Feet in side A, side B, middle order.
    pub contacts: [Point3; 3],
    /// The individual face underneath each contact.
    pub faces: [FaceId; 3],
    /// A foot on an extended support beyond an end is not a point of the trimmed face.
    pub beyond_end: [bool; 3],
}

/// Stations in order, and a request for rounds of one radius where a geometric bound with an estimated
/// floating-point allowance allows it.
#[derive(Debug, Clone)]
pub struct Trace {
    /// End stations included. The two cuts bound the centres, not the wall feet.
    pub stations: Vec<Station>,
    /// An edge ask for a translated section: over the whole strip the ball's centre, radius
    /// and feet stay within the resolution of the first station's, by a geometric bound that uses
    /// an estimated floating-point allowance, and not by the stations. It is no interval
    /// certificate. `None` also where the bound is too weak to tell, as between supports that
    /// are nearly tangent and not quite straight, or a ball that a cylinder nearly fits. This
    /// describes the supports only.
    /// The builder must still check wall reach, trim the ends and consume the middle.
    pub rounds: Option<Vec<BlendAsk>>,
}

struct Work<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
}

impl Work<'_> {
    fn step(&mut self) -> Result<(), Failure> {
        self.stop.check().map_err(|_| Failure::Stopped)?;
        self.budget.charge(1).map_err(Failure::Exhausted)
    }
}

// Prove each join, including the last join in a closed group. A set of faces
// touching only at a vertex is not a wall.
fn group(body: &Brep, faces: &[FaceId], work: &mut Work<'_>) -> Result<(), Failure> {
    let &first = faces.first().ok_or(Failure::Ends)?;
    let members: BTreeSet<_> = faces.iter().copied().collect();
    let mut seen = BTreeSet::from([first]);
    let mut todo = vec![first];
    let mut checked = BTreeSet::new();
    while let Some(id) = todo.pop() {
        for u in body.face(id).ok_or(Failure::Face(id))?.uses() {
            work.step()?;
            let e = u.edge();
            let Some(other) = e
                .fins()
                .map(|f| f.face)
                .find(|&f| f != id && members.contains(&f))
            else {
                continue;
            };
            if checked.insert(e.id())
                && !matches!(
                    tangent_all_along(body, e.id(), 1e-7, work.budget, work.stop)?,
                    Tangency::Tangent { .. }
                )
            {
                return Err(Failure::Kink(other));
            }
            if seen.insert(other) {
                todo.push(other);
            }
        }
    }
    if let Some(&id) = members.difference(&seen).next() {
        return Err(Failure::Face(id));
    }
    Ok(())
}

#[derive(Clone, Copy)]
struct Foot {
    id: FaceId,
    point: Point3,
    normal: Vec3,
    distance: f64,
}

fn foot(body: &Brep, faces: &[FaceId], p: Point3, work: &mut Work<'_>) -> Result<Foot, Failure> {
    let id = if let &[id] = faces {
        id
    } else {
        let near = closest_to_point(body, faces, &[], p, work.budget, work.stop)?
            .ok_or(Failure::Ambiguous)?;
        let Entity::Face(id) = near.member else {
            return Err(Failure::Ambiguous);
        };
        // A trimmed curved face can yield only an upper bound. An
        // unproved choice between different supports is ambiguous. Splits
        // of a single surface have the same normal foot on the support.
        if !near.exact {
            let chosen = body.face(id).ok_or(Failure::Face(id))?.surface();
            for &other in faces {
                work.step()?;
                if body.face(other).ok_or(Failure::Face(other))?.surface() != chosen {
                    return Err(Failure::Ambiguous);
                }
            }
        }
        id
    };
    let s = body.face(id).ok_or(Failure::Face(id))?.surface();
    let hit = s.invert(p, None, None, work.budget, work.stop)?.into_foot();
    let n = s
        .normal(hit.at, [Approach::Above; 2])
        .ok_or(Failure::Ambiguous)?;
    let (front, _) = material(body, id).ok_or(Failure::Face(id))?;
    let normal = if front { -Vec3::from(n) } else { Vec3::from(n) };
    let distance = (p - hit.point).dot(normal);
    Ok(Foot {
        id,
        point: hit.point,
        normal,
        distance,
    })
}

struct Strip<'a> {
    body: &'a Brep,
    sides: [&'a [FaceId]; 3],
    rims: [Vec<EdgeId>; 2],
    ends: [Point3; 2],
    breaks: Vec<f64>,
    along: Vec3,
    zone: f64,
}

impl<'a> Strip<'a> {
    fn read(
        body: &'a Brep,
        sides: [&'a [FaceId]; 3],
        work: &mut Work<'_>,
    ) -> Result<Self, Failure> {
        let zone = body.resolution().zone().mm();
        // which of the three each face is in
        let mut of = BTreeMap::new();
        let mut solid = None;
        for (side, group_faces) in sides.into_iter().enumerate() {
            for &id in group_faces {
                work.step()?;
                let (_, region) = material(body, id).ok_or(Failure::Face(id))?;
                if of.insert(id, side).is_some() || *solid.get_or_insert(region) != region {
                    return Err(Failure::Face(id));
                }
            }
            group(body, group_faces, work)?;
        }
        let mut rims = [Vec::new(), Vec::new()];
        let mut ends = Vec::new();
        let mut met = BTreeSet::new();
        for &id in sides[2] {
            for u in body.face(id).ok_or(Failure::Face(id))?.uses() {
                work.step()?;
                let edge = u.edge();
                if edge.fins().len() != 2 {
                    return Err(Failure::Ends);
                }
                let other = edge
                    .fins()
                    .find(|f| f.face != id)
                    .ok_or(Failure::Ends)?
                    .face;
                if let Some(&side) = of.get(&other) {
                    // none for the middle's own splits
                    if let Some(rim) = rims.get_mut(side) {
                        rim.push(edge.id());
                        met.insert(other);
                    }
                    continue;
                }
                let Some(Surface::Plane(plane)) = body.face(other).map(scx_brep::Face::surface)
                else {
                    return Err(Failure::Ends);
                };
                let n = Vec3::from(plane.normal(Point2::new(0.0, 0.0)));
                let mid = edge.middle().ok_or(Failure::Ends)?;
                ends.push((edge.id(), mid, n, edge.ends()));
            }
        }
        for &wall in sides[0].iter().chain(sides[1]) {
            work.step()?;
            if !met.contains(&wall) {
                return Err(Failure::Face(wall));
            }
        }
        ends.sort_by_key(|e| e.0);
        let &[(_, p, n, first), (_, q, m, last)] = ends.as_slice() else {
            return Err(Failure::Ends);
        };
        let d = (q - p).dot(n);
        if !d.is_finite() || d.abs() <= zone || n.cross(m).length() * (q - p).length() > zone {
            return Err(Failure::Ends);
        }
        let along = if d < 0.0 { -n } else { n };
        let mut breaks = Vec::new();
        // Each rim must be a single chain from one end to the other. In
        // particular a missing panel must not be mistaken for another end.
        for rim in &mut rims {
            rim.sort_unstable();
            let mut links = BTreeMap::new();
            for &id in rim.iter() {
                work.step()?;
                let [a, b] = body.edge(id).ok_or(Failure::Ends)?.ends();
                links.entry(a).or_insert_with(Vec::new).push(b);
                links.entry(b).or_insert_with(Vec::new).push(a);
            }
            let mut at = first.into_iter().filter(|v| links.contains_key(v));
            let (Some(mut here), None) = (at.next(), at.next()) else {
                return Err(Failure::Ends);
            };
            let mut prev = None;
            while let Some(next) = links.remove(&here) {
                work.step()?;
                let mut next = next.into_iter().filter(|v| Some(*v) != prev);
                match (next.next(), next.next()) {
                    (Some(v), None) if !last.contains(&here) && links.contains_key(&v) => {
                        // Look on both sides of each interior split, even
                        // when the width and all three normals are constant.
                        // Exclude the end vertices by topology, so rounding
                        // cannot create a sliver at the last station.
                        if prev.is_some() {
                            let point = body.vertex(here).ok_or(Failure::Ends)?.point();
                            let t = (point - p).dot(n) / d;
                            if t > 0.0 && t < 1.0 {
                                breaks.push(t);
                            }
                        }
                        prev = Some(here);
                        here = v;
                    }
                    (None, None) if last.contains(&here) && links.is_empty() => break,
                    _ => return Err(Failure::Ends),
                }
            }
        }
        breaks.sort_by(f64::total_cmp);
        breaks.dedup();
        Ok(Self {
            body,
            breaks,
            sides,
            rims,
            ends: [p, q],
            along,
            zone,
        })
    }

    fn station(&self, t: f64, seed: Point3, work: &mut Work<'_>) -> Result<Station, Failure> {
        let [start, end] = self.ends;
        let axis = self.along;
        let at = start + (end - start) * t;
        let mut p = seed + axis * (at - seed).dot(axis);
        let [a, b, c] = self.sides;
        // The last step is short but not nothing, and the radius is asked of the edge builder:
        // it is taken too, and the feet are read once more there.
        // perf: one more reading of the three feet at each station
        let mut last = false;
        for _ in 0..32 {
            work.step()?;
            let feet = [
                foot(self.body, a, p, work)?,
                foot(self.body, b, p, work)?,
                foot(self.body, c, p, work)?,
            ];
            let [x, y, z] = feet;
            // Each signed distance has the outward normal as its derivative.
            let (u, v) = (x.normal - z.normal, y.normal - z.normal);
            let det = u.dot(v.cross(axis));
            if det.abs() <= 1e-10 {
                return Err(Failure::Ambiguous);
            }
            let step = (v.cross(axis) * (z.distance - x.distance)
                + axis.cross(u) * (z.distance - y.distance)
                + u.cross(v) * (at - p).dot(axis))
                * (1.0 / det);
            if !step.is_finite() {
                return Err(Failure::Ambiguous);
            }
            let short = step.length() <= self.zone * 0.01;
            if short && (last || step == Vec3::ZERO) {
                let r = z.distance.abs();
                if !r.is_finite() || !radius_supported(r, self.zone) {
                    return Err(Failure::Ambiguous);
                }
                let mut beyond_end = [false; 3];
                for (f, beyond) in feet.iter().zip(&mut beyond_end) {
                    // Inversion at a trim or pole may give a nearest point that is not
                    // normal to the surface. It cannot be used as a ball contact.
                    let residual = (p - f.point - f.normal * z.distance).length();
                    if !residual.is_finite() || residual > self.zone * 0.05 {
                        return Err(Failure::Ambiguous);
                    }
                    *beyond = (f.point - start).dot(axis) < -self.zone
                        || (f.point - end).dot(axis) > self.zone;
                    if !*beyond
                        && on_face_within(
                            self.body,
                            f.id,
                            f.point,
                            self.zone,
                            work.budget,
                            work.stop,
                        )?
                        .is_none()
                    {
                        return Err(Failure::Short(f.id));
                    }
                }
                return Ok(Station {
                    t,
                    centre: p,
                    radius: Length::from_mm(r),
                    bend: if z.distance < 0.0 {
                        Bend::Convex
                    } else {
                        Bend::Concave
                    },
                    contacts: feet.map(|f| f.point),
                    faces: feet.map(|f| f.id),
                    beyond_end,
                });
            }
            last = short;
            p += step;
            if !p.is_finite() {
                return Err(Failure::Ambiguous);
            }
        }
        Err(Failure::NoConvergence)
    }

    // A common translation carries the section, its centre and its contacts.
    // Equal radii at a few stations cannot establish this. In particular the
    // radius law and the extra construction range of a wedge belong to its
    // own builder. The numbers of a turned part are rounded, so a support may
    // leave the translation by a tenth of the resolution over the strip. What that
    // does to the ball is for [`Strip::stays`].
    fn translated(&self, work: &mut Work<'_>) -> Result<bool, Failure> {
        let [p, q] = self.ends;
        let long = (q - p).length();
        let stray = STRAY * self.zone;
        for group in self.sides {
            let mut first = None;
            for &id in group {
                work.step()?;
                let face = self.body.face(id).ok_or(Failure::Face(id))?;
                let surface = face.surface();
                let runs = match surface {
                    Surface::Plane(s) => s.frame().z().as_vec().dot(self.along).abs(),
                    Surface::Cylinder(c) => c.frame().z().as_vec().cross(self.along).length(),
                    _ => return Ok(false),
                };
                if runs * long > stray
                    || !on_support(first.get_or_insert(surface), face, stray, work)?
                {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// Whether the ball of the first station `from`, moved straight along the strip, keeps its
    /// centre, its radius and its feet within the resolution of the ball between the supports,
    /// whichever stored support of each side is under it. Read off the supports alone: trims
    /// and their accuracy do not enter. No where that is not shown.
    ///
    /// Let `c` be the moved centre, `s` the signed radius and `n` the normals at the first
    /// station. Every support's signed distance at `c` is `s` to within `e` (`Support::off`).
    /// The centre sought solves `d1 - d3 = 0`, `d2 - d3 = 0` in the plane across, with the rows
    /// `n1 - n3`, `n2 - n3` and the run. `k` bounds the inverse of these, so the first step of
    /// the simplified Newton iteration is at most `2 k e`. Over the ball of twice that about
    /// `c`, at any place of the run, no normal differs from `n` by more than `t`
    /// (`Support::turn`). So the iteration contracts by `q = 2 k t`, and for `q` up to a half
    /// it stays in that ball: the centre is within the first step over `1 - q`.
    fn stays(&self, from: &Station, work: &mut Work<'_>) -> Result<bool, Failure> {
        let [p, q] = self.ends;
        let centre = from.centre;
        let run = self.along * (q - p).dot(self.along);
        let radius = from.radius.mm();
        let signed = if from.bend == Bend::Convex {
            -radius
        } else {
            radius
        };
        let mut firsts = [Vec3::ZERO; 3];
        // what the station's own feet are off by
        let mut feet = 0.0_f64;
        for ((first, id), foot) in firsts.iter_mut().zip(from.faces).zip(from.contacts) {
            work.step()?;
            let Some(normal) = Support::read(self.body, id).and_then(|s| s.normal(centre)) else {
                return Ok(false);
            };
            *first = normal;
            feet = feet.max((centre - normal * signed - foot).length());
        }
        let [x, y, z] = firsts;
        let (u, v) = (x - z, y - z);
        let det = u.dot(v.cross(self.along)).abs() - ROUNDS;
        let k = (u.length() + v.length() + ROUNDS) / det;
        // not a number is no, here and below
        if !(det > 0.0 && k.is_finite()) {
            return Ok(false);
        }
        let mut off = 0.0_f64;
        for &id in self.sides.into_iter().flatten() {
            work.step()?;
            let Some(support) = Support::read(self.body, id) else {
                return Ok(false);
            };
            off = off.max(support.off(centre, run, signed));
        }
        let step = 2.0 * k * off;
        let mut turn = 0.0_f64;
        for (group, normal) in self.sides.into_iter().zip(firsts) {
            for &id in group {
                work.step()?;
                let Some(own) = Support::read(self.body, id)
                    .and_then(|s| s.turn(centre, run, 2.0 * step, normal))
                else {
                    return Ok(false);
                };
                turn = turn.max(own);
            }
        }
        let q = 2.0 * k * turn;
        let moved = step / (1.0 - q);
        // each distance changes by no more than the centre moves
        let grown = off + moved;
        let foot = feet + moved + grown + radius * turn;
        Ok(q <= 0.5 && foot <= self.zone)
    }
}

/// What rounding can make of a few products and sums of numbers of size one. An estimate with
/// room to spare, sixty-four units in the last place, and no enclosure.
const ROUNDS: f64 = 64.0 * f64::EPSILON;

/// The part of `v` square to `axis`.
fn across(v: Vec3, axis: Vec3) -> Vec3 {
    v - axis * v.dot(axis)
}

/// The most the direction of a vector of length `long` turns, as the length of the difference
/// of the unit vectors, where the vector changes by up to `by`: `2 by / (|v| + |w|)`. `None`
/// where it can vanish.
fn unit_turn(long: f64, by: f64) -> Option<f64> {
    (by < long).then(|| 2.0 * by / (2.0 * long - by))
}

/// A stored support, whole and untrimmed, with its side: `out` is out of the material.
#[derive(Debug, Clone, Copy)]
enum Support {
    Flat {
        at: Point3,
        out: Vec3,
    },
    /// `out` is one where the material is inside the cylinder, and minus one outside it.
    Round {
        at: Point3,
        axis: Vec3,
        radius: f64,
        out: f64,
    },
}

impl Support {
    /// The support of `id` with its normal out of the material, where it is flat or round.
    fn read(body: &Brep, id: FaceId) -> Option<Self> {
        let (front, _) = material(body, id)?;
        let out = if front { -1.0 } else { 1.0 };
        match body.face(id)?.surface() {
            Surface::Plane(s) => Some(Support::Flat {
                at: s.frame().origin(),
                out: Vec3::from(s.normal(Point2::new(0.0, 0.0))) * out,
            }),
            Surface::Cylinder(c) => {
                let (at, axis) = (c.frame().origin(), c.frame().z().as_vec());
                let uv = Point2::new(0.0, 0.0);
                let radial = across(c.point(uv) - at, axis);
                let turned = Vec3::from(c.normal(uv)).dot(radial) < 0.0;
                Some(Support::Round {
                    at,
                    axis,
                    radius: c.radius().mm(),
                    out: if turned { -out } else { out },
                })
            }
            _ => None,
        }
    }

    /// The normal out of the material at the place under `p`.
    fn normal(&self, p: Point3) -> Option<Vec3> {
        match *self {
            Self::Flat { out, .. } => Some(out),
            Self::Round { at, axis, out, .. } => across(p - at, axis)
                .normalized()
                .map(|n| Vec3::from(n) * out),
        }
    }

    /// The most the signed distance leaves `signed` on the way from `p` along `run`, with what
    /// rounding adds.
    fn off(&self, p: Point3, run: Vec3, signed: f64) -> f64 {
        match *self {
            // affine along the way: the ends have the most
            Self::Flat { at, out } => {
                let d = |c: Point3| ((c - at).dot(out) - signed).abs();
                let size = (p - Point3::ORIGIN).length() + (at - Point3::ORIGIN).length();
                d(p).max(d(p + run)) + ROUNDS * (size + run.length() + signed.abs())
            }
            // the vector from the axis is affine, so its length leaves that at `p` by no more
            // than the vector does at the far end
            Self::Round {
                at,
                axis,
                radius,
                out,
            } => {
                let long = across(p - at, axis).length();
                let size = (p - Point3::ORIGIN).length() + (at - Point3::ORIGIN).length();
                ((long - radius) * out - signed).abs()
                    + across(run, axis).length()
                    + ROUNDS * (size + run.length() + radius + signed.abs())
            }
        }
    }

    /// The most the normal differs from `normal` over the balls of radius `ball` about the way
    /// from `p` along `run`. `None` where such a ball can reach the axis.
    fn turn(&self, p: Point3, run: Vec3, ball: f64, normal: Vec3) -> Option<f64> {
        let own = (self.normal(p)? - normal).length() + ROUNDS;
        match *self {
            Self::Flat { .. } => Some(own),
            Self::Round { at, axis, .. } => {
                let size = (p - at).length() + run.length();
                let by = ball + across(run, axis).length() + ROUNDS * size;
                Some(own + unit_turn(across(p - at, axis).length(), by)?)
            }
        }
    }
}

/// The greatest of `measure` over `items`, each paid for and polled at before it is measured.
fn furthest<T>(
    items: impl Iterator<Item = T>,
    work: &mut Work<'_>,
    measure: impl Fn(T) -> f64,
) -> Result<f64, Failure> {
    let mut most = 0.0_f64;
    for item in items {
        work.step()?;
        most = most.max(measure(item));
    }
    Ok(most)
}

/// Whether the corners of `face` lie on `support` within `stray`, and for a cylinder its axis
/// beside them and its radius. The accuracy of the corners is in this, and a curved trim can
/// reach farther than they do: it tells where a face belongs, and is no bound on its surface.
fn on_support(
    support: &Surface,
    face: scx_brep::Face<'_>,
    stray: f64,
    work: &mut Work<'_>,
) -> Result<bool, Failure> {
    let corners = |e: scx_brep::Edge<'_>| [e.start().point(), e.end().point()];
    let edges = face.uses().map(scx_brep::Use::edge);
    match (support, face.surface()) {
        (Surface::Plane(s), Surface::Plane(_)) => {
            let (at, n) = (s.frame().origin(), s.frame().z().as_vec());
            let height = |p: Point3| (p - at).dot(n).abs();
            let off = furthest(edges, work, |e| {
                let [a, b] = corners(e).map(height);
                a.max(b)
            })?;
            Ok(off <= stray)
        }
        (Surface::Cylinder(s), Surface::Cylinder(c)) => {
            let (at, axis) = (s.frame().origin(), s.frame().z().as_vec());
            let (from, own) = (c.frame().origin(), c.frame().z().as_vec());
            // over the face's own stretch of its axis
            let beside = |p: Point3| {
                let on = from + own * (p - from).dot(own);
                (on - at).cross(axis).length()
            };
            let apart = furthest(edges, work, |e| {
                let [a, b] = corners(e).map(beside);
                a.max(b)
            })?;
            Ok(apart <= stray && (s.radius().mm() - c.radius().mm()).abs() <= stray)
        }
        _ => Ok(false),
    }
}

/// Whether the strip of `ask` is one section carried along straight: what [`trace`] checks of
/// the strip and its joins, without a station. What a stray does to the ball depends on how
/// the three contacts lie: that is the caller's to know.
pub(crate) fn one_section(
    body: &Brep,
    ask: &FullAsk,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Failure> {
    let [a, b] = &ask.sides;
    let mut work = Work { budget, stop };
    let faces = [a.as_slice(), b.as_slice(), ask.middle.as_slice()];
    Strip::read(body, faces, &mut work)?.translated(&mut work)
}

/// Trace the ball between the two sides and the middle of [`FullAsk`].
/// The open strip has two parallel plane ends. Smooth joins are checked
/// along the entire shared edge before tracing. Each station reports its
/// supporting faces, including contacts beyond an end on extended supports.
///
/// # Errors
///
/// [`Failure`] for an invalid strip, a lost or ambiguous contact, an
/// unresolved station, a failed query, a stop or a spent budget.
pub fn trace(
    body: &Brep,
    ask: &FullAsk,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Trace, Failure> {
    let [a, b] = &ask.sides;
    let faces = [a.as_slice(), b.as_slice(), ask.middle.as_slice()];
    let mut work = Work { budget, stop };
    let strip = Strip::read(body, faces, &mut work)?;
    follow(&strip, &mut work)
}

fn follow(strip: &Strip<'_>, work: &mut Work<'_>) -> Result<Trace, Failure> {
    let [p, q] = strip.ends;
    let a = strip.station(0.0, p, work)?;
    let b = strip.station(1.0, q, work)?;
    if a.bend != b.bend {
        return Err(Failure::Ambiguous);
    }
    let translated = strip.translated(work)? && strip.stays(&a, work)?;
    let rounds = translated.then(|| {
        vec![BlendAsk {
            edges: strip.rims.iter().flatten().copied().collect(),
            size: Size::Radius(a.radius),
            section: Section::Circle,
        }]
    });
    let mut stations = vec![a];
    let mut spans = Vec::new();
    let mut previous = a;
    for &t in &strip.breaks {
        let next = strip.station(t, a.centre + (b.centre - a.centre) * t, work)?;
        if next.bend != a.bend {
            return Err(Failure::Ambiguous);
        }
        spans.push((previous, next));
        previous = next;
    }
    spans.push((previous, b));
    spans.reverse();
    while let Some((lo, hi)) = spans.pop() {
        let mid = lo.centre + (hi.centre - lo.centre) * 0.5;
        let t = (lo.t + hi.t) * 0.5;
        if t <= lo.t || t >= hi.t {
            return Err(Failure::NoConvergence);
        }
        let m = strip.station(t, mid, work)?;
        if m.bend != a.bend {
            return Err(Failure::Ambiguous);
        }
        let mut error = (m.centre - mid)
            .length()
            .max((m.radius.mm() - (lo.radius.mm() + hi.radius.mm()) * 0.5).abs());
        for ((p, q), found) in lo.contacts.into_iter().zip(hi.contacts).zip(m.contacts) {
            error = error.max((found - (p + (q - p) * 0.5)).length());
        }
        if translated && error > strip.zone {
            return Err(Failure::Ambiguous);
        }
        if error > strip.zone || (!translated && hi.t - lo.t > 0.25) {
            if stations.len() + spans.len() >= 65536 {
                return Err(Failure::NoConvergence);
            }
            spans.extend([(m, hi), (lo, m)]);
        } else {
            stations.extend([m, hi]);
        }
    }
    Ok(Trace { stations, rounds })
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use scx_num::fmath;

    /// A stop set while a long outline is read ends the reading before the next edge is measured,
    /// and a grant that covers part of it is spent there.
    #[test]
    fn a_long_outline_is_polled_and_paid_edge_by_edge() {
        let stop = Stop::new();
        let mut budget = Budget::unlimited();
        let mut work = Work {
            budget: &mut budget,
            stop: &stop,
        };
        let got = furthest(0..100_000, &mut work, |n| {
            assert!(n <= 1000, "measured after the stop");
            if n == 1000 {
                stop.set();
            }
            f64::from(n)
        });
        assert_eq!(got, Err(Failure::Stopped));
        assert_eq!(budget.used(), 1001);

        let free = Stop::new();
        for (limit, full) in [(99, false), (100, true)] {
            let mut budget = Budget::new(limit);
            let mut work = Work {
                budget: &mut budget,
                stop: &free,
            };
            let got = furthest(0..100, &mut work, |n| {
                assert!(u64::try_from(n).unwrap() < limit, "measured unpaid");
                f64::from(n)
            });
            assert_eq!(got.is_ok(), full, "{got:?}");
        }
    }

    /// A unit vector moved by a fifth across turns by more than a fifth, as it gets shorter, and
    /// one that can vanish has no bound.
    #[test]
    fn a_direction_turns_by_more_than_its_first_curvature_says() {
        let bound = unit_turn(1.0, 0.2).unwrap();
        for i in 0..360 {
            let t = f64::from(i).to_radians();
            let (x, y) = (1.0 + 0.2 * fmath::cos(t), 0.2 * fmath::sin(t));
            let long = (x * x + y * y).sqrt();
            let turned = ((x / long - 1.0) * (x / long - 1.0) + y * y / (long * long)).sqrt();
            assert!(turned <= bound, "{i}: {turned} over {bound}");
        }
        assert!(bound > 0.201_02 && bound < 0.23);
        assert_eq!(unit_turn(1.0, 1.0), None);
        assert_eq!(unit_turn(0.0, 0.0), None);
    }

    /// Along a cylinder that stands square to the run its normal has no bound near the axis,
    /// and beside it one that holds at both ends of the run.
    #[test]
    fn a_leaning_axis_counts_at_both_ends_of_the_run() {
        let lean = 1e-3;
        let axis = Vec3::from(Vec3::new(lean, 0.0, 1.0).normalized().unwrap());
        let s = Support::Round {
            at: Point3::ORIGIN,
            axis,
            radius: 3.0,
            out: 1.0,
        };
        let run = Vec3::new(0.0, 0.0, 50.0);
        let p = Point3::new(2.0, 0.0, 0.0);
        let n = s.normal(p).unwrap();
        let bound = s.turn(p, run, 0.1, n).unwrap();
        let off = s.off(p, run, -1.0);
        for i in 0..=50 {
            let c = p + run * (f64::from(i) / 50.0);
            for side in [Vec3::X, Vec3::Y, -Vec3::X, -Vec3::Y] {
                let turned = (s.normal(c + side * 0.1).unwrap() - n).length();
                assert!(turned <= bound, "{i}: {turned} over {bound}");
            }
            let distance = across(c - Point3::ORIGIN, axis).length() - 3.0;
            assert!((distance + 1.0).abs() <= off, "{i}: {distance}");
        }
        assert_eq!(s.turn(p, run, 1.96, n), None);
    }
}
