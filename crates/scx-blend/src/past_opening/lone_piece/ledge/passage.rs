// Written for solidcorex. Apache-2.0.
//! Whether a blend ran on under the end face it was to end at: past the plane of that face, over a side of
//! its edge that goes on there (row `PF12084`).
//!
//! Every edge of the blend's faces is held against both sides over its whole stretch past the plane, a
//! piece at a time. A piece is settled where the ball about its enclosure holds no point of the side
//! ([`Side::clear`]), or where it runs straight along a straight edge of the side ([`Side::along`]); a
//! piece whose middle stands inside the side is a passage; any other is halved. Nothing is taken from a
//! point alone: what is not settled in [`PIECES`] pieces, or down to the size of the body's resolution
//! zone, counts as a passage. So where none is told, no point of those edges past the plane stands
//! inside a side by more than a few of those zones.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};

use super::super::super::{Quadric, Stands, closest_to_point, face_contains, pay, stands};
use super::Open;
use crate::carry_on::{stopped, stops};
use crate::insert::{Blended, InsertError};

/// The pieces one edge is held in at the most.
const PIECES: u32 = 512;

/// The first end of `open` at which the blend `made` of `body` may run on under the end face
/// ([module docs](self)).
pub(super) fn runs_under(
    body: &Brep,
    made: &Blended,
    open: &[Open],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<VertexId>, InsertError> {
    let mut faces: BTreeMap<EdgeId, Vec<FaceId>> = BTreeMap::new();
    let mut of: BTreeMap<FaceId, EdgeId> = BTreeMap::new();
    for m in &made.made {
        pay(1, budget, cx)?;
        of.insert(m.face, m.edge);
        faces.entry(m.edge).or_default().push(m.face);
    }
    for end in open {
        let mut sides = Vec::with_capacity(2);
        for (f, form) in end.faces.into_iter().zip(end.forms) {
            sides.push(Side::of(body, f, form, budget, cx)?);
        }
        let mut seen: BTreeSet<EdgeId> = BTreeSet::new();
        let ran = |f: &FaceId| made.done.body.face(*f);
        for face in faces.get(&end.edge).into_iter().flatten().filter_map(ran) {
            for u in face.loops().flat_map(scx_brep::Loop::uses) {
                pay(1, budget, cx)?;
                // where two blends meet, the other one has taken the side
                let blend = |f: FaceId| of.get(&f).is_some_and(|e| *e != end.edge);
                if !seen.insert(u.edge().id()) || u.edge().fins().any(|x| blend(x.face)) {
                    continue;
                }
                let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
                    continue;
                };
                if passes(body, (curve, *interval), end, &sides, budget, cx)? {
                    return Ok(Some(end.v));
                }
            }
        }
    }
    Ok(None)
}

/// Whether the edge `curve` over `over` may stand inside one of `sides` past the plane of `end`.
fn passes(
    body: &Brep,
    (curve, over): (&Curve, Extent1d),
    end: &Open,
    sides: &[Side],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let zone = body.resolution().zone().mm();
    // on the frame of the plane, where the height past it is one coordinate, enclosed by itself
    let poles = match curve {
        Curve::Nurbs(n) => n.points().len() as u64,
        _ => 0,
    };
    pay(1 + poles.div_ceil(16), budget, cx)?;
    let out = end.out;
    let least = if out.x.abs() <= out.y.abs() && out.x.abs() <= out.z.abs() {
        Vec3::new(1.0, 0.0, 0.0)
    } else if out.y.abs() <= out.z.abs() {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    let x = least.cross(out);
    let level = Affine::into_plane_frame(end.at, x, out.cross(x))
        .ok()
        .and_then(|a| curve.transformed_within(&a).ok());
    let straight = curve
        .line_within_paid(over, zone, || pay(1, budget, cx))?
        .is_some();
    let units = 2 * scx_curve::enclosure_units(curve);
    let mut left = vec![(0.0, 1.0)];
    let mut pieces = 0;
    while let Some((a, b)) = left.pop() {
        if pieces == PIECES {
            return Ok(true);
        }
        pieces += 1;
        pay(units, budget, cx)?;
        let (from, to) = (over.evaluate(a), over.evaluate(b));
        let high = level.as_ref().map_or(f64::INFINITY, |(c, s, moved)| {
            c.enclose_over(s.apply(from), s.apply(to)).z.hi + moved
        });
        if high <= zone {
            continue;
        }
        let held = curve.enclose_over(from, to);
        let half = 0.5
            * Vec3::new(
                held.x.hi - held.x.lo,
                held.y.hi - held.y.lo,
                held.z.hi - held.z.lo,
            )
            .length();
        let centre = Point3::new(held.x.mid(), held.y.mid(), held.z.mid());
        let mid = 0.5 * (a + b);
        let on = curve.point(over.evaluate(mid));
        let ends = [from, to].map(|t| curve.point(t));
        let small = half <= zone;
        let mut unsure = false;
        for side in sides {
            if side.clear(body, centre, half + zone, budget, cx)?
                || (straight && side.along(body, on, ends, zone, budget, cx)?)
            {
                continue;
            }
            let there = stands(body, side.face, on, zone, budget, cx.stop)
                .map_err(|kind| stopped(kind, cx))?;
            let past = (on - end.at).dot(out) > zone;
            if past && (there == Stands::In || (small && there == Stands::Unread)) {
                return Ok(true);
            }
            unsure = true;
        }
        if unsure && !small {
            left.extend([(mid, b), (a, mid)]);
        }
    }
    Ok(false)
}

/// A side of the picked edge, with all its boundary, holes too.
struct Side {
    face: FaceId,
    form: Option<Quadric>,
    rim: Vec<EdgeId>,
}

impl Side {
    fn of(
        body: &Brep,
        face: FaceId,
        form: Option<Quadric>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Self, InsertError> {
        let mut rim = Vec::new();
        for u in body
            .face(face)
            .into_iter()
            .flat_map(scx_brep::Face::loops)
            .flat_map(scx_brep::Loop::uses)
        {
            pay(1, budget, cx)?;
            rim.push(u.edge().id());
        }
        Ok(Self { face, form, rim })
    }

    /// Whether no point of the face stands within `reach` of `p`. A ball about any point cuts a plane or a
    /// cylinder in one piece, a disc or a patch: where no boundary of the face is in the ball, the face
    /// holds all of the piece or nothing, and the point of it nearest `p` tells which. Of another surface
    /// the distance to the face tells, where it is exact.
    fn clear(
        &self,
        body: &Brep,
        p: Point3,
        reach: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        let foot = match self.form {
            Some(Quadric::Plane { origin, normal }) => Some(p - normal * (p - origin).dot(normal)),
            Some(Quadric::Cone {
                origin,
                axis,
                radius,
                tan: 0.0,
            }) => {
                let on = origin + axis * (p - origin).dot(axis);
                (p - on)
                    .normalized()
                    .map(|way| on + Vec3::from(way) * radius)
            }
            _ => None,
        };
        let faces = [self.face];
        let of: (&[FaceId], &[EdgeId]) = match foot {
            Some(foot) if foot.distance(p) > reach => return Ok(true),
            Some(_) => (&[], &self.rim),
            None => (&faces, &[]),
        };
        let near = match closest_to_point(body, of.0, of.1, p, budget, cx.stop) {
            Ok(near) => near,
            Err(x) if stops(x.kind()) => return Err(stopped(x.kind(), cx)),
            Err(_) => return Ok(false),
        };
        if !near.is_none_or(|n| n.exact && n.distance.mm() > reach) {
            return Ok(false);
        }
        let Some(foot) = foot else {
            return Ok(near.is_some());
        };
        match face_contains(body, self.face, foot, budget, cx.stop) {
            Ok(within) => Ok(!within),
            Err(x) if stops(x.kind()) => Err(stopped(x.kind(), cx)),
            Err(_) => Ok(false),
        }
    }

    /// Whether a straight piece with these `ends` and the middle `on` runs along one straight edge of the
    /// boundary, within `zone`: both ends stand on it, and so all between them.
    fn along(
        &self,
        body: &Brep,
        on: Point3,
        ends: [Point3; 2],
        zone: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        let near = match closest_to_point(body, &[], &self.rim, on, budget, cx.stop) {
            Ok(Some(near)) if near.distance.mm() <= zone => near,
            Err(x) if stops(x.kind()) => return Err(stopped(x.kind(), cx)),
            Ok(_) | Err(_) => return Ok(false),
        };
        let Entity::Edge(x) = near.member else {
            return Ok(false);
        };
        let Some(EdgeShape::Curve { curve, interval }) = body.edge(x).map(scx_brep::Edge::shape)
        else {
            return Ok(false);
        };
        let line = curve.line_within_paid(*interval, zone, || pay(1, budget, cx))?;
        if line.is_none() {
            return Ok(false);
        }
        let [a, b] = [interval.min(), interval.max()].map(|t| curve.point(t));
        let run = b - a;
        Ok(ends.iter().all(|p| {
            let t = ((*p - a).dot(run) / run.dot(run)).clamp(0.0, 1.0);
            p.distance(a + run * t) <= zone
        }))
    }
}
