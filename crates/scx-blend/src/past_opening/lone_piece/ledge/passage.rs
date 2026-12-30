// Written for solidcorex. Apache-2.0.
//! Whether a blend ran on under the end face it was to end at: past the plane of that face, over a side of
//! its edge that goes on there (row `PF12084`).
//!
//! Every edge of the blend's faces is held against both sides over its whole stretch past the plane, a
//! piece at a time. A piece is settled where all of it is proved to be
//! - less than the body's resolution past the plane;
//! - off the side ([`Side::clear`]);
//! - or less than the resolution from the side's boundary ([`Side::near_rim`], [`Side::along`]).
//!
//! A piece whose middle stands inside the side past the plane is a passage; any other is halved, and one
//! not settled in [`PIECES`] pieces counts as a passage. So where none is told, no point of those edges is
//! inside a side by the resolution or more, both past the plane and from the boundary. What is that deep
//! exactly is told: only what is thinner may be left.
//!
//! This is of the edges alone. A blend's face could meet a small part of a side in its own interior and
//! have no edge there: that is not looked for.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};

use super::super::super::{
    Quadric, ROUNDING, Stands, closest_to_point, face_contains, pay, stands,
};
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
    for m in &made.made {
        pay(1, budget, cx)?;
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
                // one shared with another pick's blend too: that it is shared does not say that the
                // other one took this side here
                if !seen.insert(u.edge().id()) {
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
    let line = strays(curve, over, zone, budget, cx)?;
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
        if from >= to {
            return Ok(true);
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
        // what is thinner than the resolution, the rounding of the coordinates there counted against it
        let far = end.at.to_vec().length() + centre.to_vec().length() + half;
        let thin = zone - ROUNDING * far;
        let high = level.as_ref().map_or(f64::INFINITY, |(c, s, moved)| {
            c.enclose_over(s.apply(from), s.apply(to)).z.hi + moved
        });
        if high < thin {
            continue;
        }
        let mid = 0.5 * (a + b);
        let on = curve.point(over.evaluate(mid));
        let ends = [from, to].map(|t| curve.point(t));
        let mut unsure = false;
        for side in sides {
            if side.clear(body, (centre, half), zone, budget, cx)?
                || side.near_rim(body, (centre, half), thin, budget, cx)?
            {
                continue;
            }
            if let Some(off) = line
                && side.along(body, on, (ends, off), (zone, thin), budget, cx)?
            {
                continue;
            }
            let past = (on - end.at).dot(out) >= zone;
            if past
                && stands(body, side.face, on, zone, budget, cx.stop)
                    .map_err(|kind| stopped(kind, cx))?
                    == Stands::In
            {
                return Ok(true);
            }
            unsure = true;
        }
        if unsure {
            left.extend([(mid, b), (a, mid)]);
        }
    }
    Ok(false)
}

/// How far at the most `curve` over `over` stands from the segment between its ends, where that is no more
/// than a quarter of `zone`: a line not at all.
fn strays(
    curve: &Curve,
    over: Extent1d,
    zone: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<f64>, InsertError> {
    let off = if matches!(curve, Curve::Line(_)) {
        0.0
    } else {
        0.25 * zone
    };
    let line = curve.line_within_paid(over, off, || pay(1, budget, cx))?;
    Ok(line.map(|_| off))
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

    /// Whether nothing of a piece in the ball of radius `half` about `p` stands on the face, over it or
    /// under it as near as `zone`.
    ///
    /// Of a plane or a cylinder: its surface is farther, or the points of it nearest the piece's are all
    /// off the face. Those lie in a ball about the one nearest `p`, for a cylinder a wider one (going to
    /// the surface spreads what is nearer the axis), and such a ball cuts the surface in one patch. Where
    /// no boundary of the face, holes too, is in it, the face holds all of the patch or nothing, which its
    /// middle tells. Of another surface the distance to the face tells, where it is exact.
    fn clear(
        &self,
        body: &Brep,
        (p, half): (Point3, f64),
        zone: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        // what a distance read may be out by is well inside half a zone
        let room = 0.5 * zone;
        let foot = match self.form {
            Some(Quadric::Plane { origin, normal }) => {
                Some((p - normal * (p - origin).dot(normal), half))
            }
            Some(Quadric::Cone {
                origin,
                axis,
                radius,
                tan: 0.0,
            }) => {
                let on = origin + axis * (p - origin).dot(axis);
                let least = (p - on).length() - half;
                (p - on).normalized().filter(|_| least > 0.0).map(|way| {
                    (
                        on + Vec3::from(way) * radius,
                        half * (radius / least).max(1.0),
                    )
                })
            }
            _ => None,
        };
        if let Some((foot, spread)) = foot {
            if foot.distance(p) > half + zone + room {
                return Ok(true);
            }
            if self
                .rim_from(body, foot, budget, cx)?
                .is_none_or(|(d, _)| d <= spread + room)
            {
                return Ok(false);
            }
            return match face_contains(body, self.face, foot, budget, cx.stop) {
                Ok(within) => Ok(!within),
                Err(x) if stops(x.kind()) => Err(stopped(x.kind(), cx)),
                Err(_) => Ok(false),
            };
        }
        match closest_to_point(body, &[self.face], &[], p, budget, cx.stop) {
            Ok(Some(n)) => Ok(n.exact && n.distance.mm() > half + zone + room),
            Err(x) if stops(x.kind()) => Err(stopped(x.kind(), cx)),
            Ok(None) | Err(_) => Ok(false),
        }
    }

    /// The distance of `p` from the face's boundary and the edge there; `None` where it is not read.
    fn rim_from(
        &self,
        body: &Brep,
        p: Point3,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<(f64, EdgeId)>, InsertError> {
        match closest_to_point(body, &[], &self.rim, p, budget, cx.stop) {
            Ok(Some(n)) => Ok(match n.member {
                Entity::Edge(x) if n.exact => Some((n.distance.mm(), x)),
                _ => None,
            }),
            Err(x) if stops(x.kind()) => Err(stopped(x.kind(), cx)),
            Ok(None) | Err(_) => Ok(None),
        }
    }

    /// Whether all of the ball of radius `half` about `p` is nearer than `thin` to one point of the
    /// boundary: what stands inside the face there is no deeper.
    fn near_rim(
        &self,
        body: &Brep,
        (p, half): (Point3, f64),
        thin: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        if half >= thin {
            return Ok(false);
        }
        let rim = self.rim_from(body, p, budget, cx)?;
        Ok(rim.is_some_and(|(d, _)| d + half < thin))
    }

    /// Whether every point of a piece with these `ends` and the middle `on`, no more than `off` from the
    /// segment between them, is nearer than `thin` to one straight edge of the boundary: how far the ends
    /// are from that edge's own segment, and how far either curve strays from its segment, are added.
    fn along(
        &self,
        body: &Brep,
        on: Point3,
        (ends, off): ([Point3; 2], f64),
        (zone, thin): (f64, f64),
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        let x = match self.rim_from(body, on, budget, cx)? {
            Some((d, x)) if d < thin => x,
            _ => return Ok(false),
        };
        let Some(EdgeShape::Curve { curve, interval }) = body.edge(x).map(scx_brep::Edge::shape)
        else {
            return Ok(false);
        };
        let Some(own) = strays(curve, *interval, zone, budget, cx)? else {
            return Ok(false);
        };
        let [a, b] = [interval.min(), interval.max()].map(|t| curve.point(t));
        let run = b - a;
        Ok(ends.iter().all(|p| {
            let t = ((*p - a).dot(run) / run.dot(run)).clamp(0.0, 1.0);
            p.distance(a + run * t) + off + own < thin
        }))
    }
}
