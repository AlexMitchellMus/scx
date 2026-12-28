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
//! A translated section can be recognized independently from the supports.
//! Only in that case are there constant-radius edge asks for [`crate::blend`].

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
            Self::Ends | Self::Ambiguous | Self::NoConvergence => ErrorKind::Unsupported,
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
            Self::Face(id) | Self::Kink(id) | Self::Short(id) => id.loci(),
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

/// Stations in order and the exact reduction where one is proved.
#[derive(Debug, Clone)]
pub struct Trace {
    /// End stations included. The two cuts bound the centres, not the wall feet.
    pub stations: Vec<Station>,
    /// An edge ask for a translated section. This describes the supports only.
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
        let mut solid = None;
        let mut seen = BTreeSet::new();
        for group_faces in sides {
            for &id in group_faces {
                work.step()?;
                let (_, region) = material(body, id).ok_or(Failure::Face(id))?;
                if !seen.insert(id) || *solid.get_or_insert(region) != region {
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
                if sides[2].contains(&other) {
                    continue;
                }
                if let Some(rim) = sides[..2]
                    .iter()
                    .position(|g| g.contains(&other))
                    .and_then(|i| rims.get_mut(i))
                {
                    rim.push(edge.id());
                    met.insert(other);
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
            if step.length() <= self.zone * 0.01 {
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
    // leave the translation by a tenth of the resolution over the strip.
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
                if runs * long > stray || !on_support(first.get_or_insert(surface), face, stray) {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }
}

/// Whether `face` lies on `support` within `stray`. A flat face does where its corners do.
/// Corners do not settle a cylinder, so there the axes and the radii are compared.
fn on_support(support: &Surface, face: scx_brep::Face<'_>, stray: f64) -> bool {
    match (support, face.surface()) {
        (Surface::Plane(s), Surface::Plane(_)) => {
            let (at, n) = (s.frame().origin(), s.frame().z().as_vec());
            face.uses().all(|u| {
                let e = u.edge();
                [e.start(), e.end()]
                    .iter()
                    .all(|v| (v.point() - at).dot(n).abs() <= stray)
            })
        }
        (Surface::Cylinder(s), Surface::Cylinder(c)) => {
            let axis = s.frame().z().as_vec();
            let near = |p: Point3| (p - s.frame().origin()).cross(axis).length() <= stray;
            // both ends of the face's own stretch of its axis
            (s.radius().mm() - c.radius().mm()).abs() <= stray
                && face.uses().all(|u| {
                    let e = u.edge();
                    [e.start(), e.end()].iter().all(|v| {
                        let own = c.frame().z().as_vec();
                        let from = c.frame().origin();
                        near(from + own * (v.point() - from).dot(own))
                    })
                })
        }
        _ => false,
    }
}

/// Whether the strip of `ask` is one section carried along straight: what [`trace`] checks of
/// the strip and its joins, without a station.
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
    let [p, q] = strip.ends;
    let a = strip.station(0.0, p, &mut work)?;
    let b = strip.station(1.0, q, &mut work)?;
    if a.bend != b.bend {
        return Err(Failure::Ambiguous);
    }
    let translated = strip.translated(&mut work)?;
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
        let next = strip.station(t, a.centre + (b.centre - a.centre) * t, &mut work)?;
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
        let m = strip.station(t, mid, &mut work)?;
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
