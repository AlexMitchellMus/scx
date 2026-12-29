// Written for solidcorex. Apache-2.0.
//! What a flat chamfer leaves of the wall behind it (row `PF11637`).
//!
//! Two chamfers of opposite edges of a bar take all there is where they meet on its diagonal: two
//! faces back to back, with less than the resolution between them or nothing. The room check
//! refuses that, and only what is proved so ([`wall`]):
//!
//! - the other face is turned against the chamfer's, and **the whole of it** lies within the
//!   resolution of the chamfer's plane, by enclosures of its edges (a plane is furthest from
//!   another on its rim) and, of a net, of its poles;
//! - **one point is proved inside both faces**, trims read. That two outlines' boxes meet says
//!   nothing: an island in the hole of a ring that faces it has no part in common with the ring.
//!
//! A wall of exactly the resolution stays (ruling D190), and so does one the rounding of the
//! two planes leaves undecided at it. Two faces proved near, not proved apart and with no common point
//! found are in doubt: the body is built and owes
//! [`Owed::ChamferWall`](scx_num::cert::Owed::ChamferWall).

use std::collections::BTreeMap;

use scx_brep::{Brep, EdgeShape, Face, FaceId, UvSide};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Surface, SurfaceError};

use crate::InsertError;
use crate::edge_reach::Framed;

/// Numbers read for one unit of work.
const READ: usize = 16;

/// What is left behind a chamfer's face.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Wall {
    /// The resolution or more, or no face behind it.
    Stands,
    /// Less than the resolution, at a point proved inside both faces.
    Gone,
    /// Neither is proved.
    Doubt,
}

/// The plane a face lies on.
#[derive(Debug, Clone, Copy)]
struct Flat {
    at: Point3,
    /// Its unit normal, away from the material.
    out: Vec3,
    /// How far the face's own surface lies off it at most.
    off: f64,
}

/// The faces read so far: what two chamfers have behind them is read once.
#[derive(Debug, Default)]
pub(super) struct Flats(BTreeMap<FaceId, Option<Flat>>);

impl Flats {
    /// The plane of `face`, a net's where all its poles lie within `zone` of one.
    fn of(
        &mut self,
        body: &Brep,
        face: Face<'_>,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Flat>, InsertError> {
        if let Some(known) = self.0.get(&face.id()) {
            return Ok(*known);
        }
        let flat = match face.surface() {
            Surface::Plane(p) => Some((p.frame().origin(), p.frame().z().as_vec(), 0.0)),
            s => match s.net() {
                Some(net) => {
                    let poles = net.points().points();
                    walk(poles.len(), budget, stop)?;
                    net_plane(s, poles, zone)
                }
                None => None,
            },
        };
        let flat = flat.and_then(|(at, n, off)| {
            let out = crate::chain::outward(body, face.id(), n)?;
            Some(Flat { at, out, off })
        });
        self.0.insert(face.id(), flat);
        Ok(flat)
    }
}

/// Pays for reading `n` numbers, before they are.
fn walk(n: usize, budget: &mut Budget, stop: &Stop) -> Result<(), InsertError> {
    crate::insert::spend(budget, stop)?;
    Ok(budget.charge((n / READ) as u64)?)
}

/// The plane through `poles` at the middle of the net `s`, and how far they lie off it, under `zone`.
fn net_plane(s: &Surface, poles: &[[f64; 3]], zone: f64) -> Option<(Point3, Vec3, f64)> {
    let domain = s.domain();
    let mid = |d: &ParamDomain| match d {
        ParamDomain::Bounded(e) => Some(e.mid()),
        _ => None,
    };
    let uv = Point2::new(mid(&domain.u)?, mid(&domain.v)?);
    let n = s.normal(uv, [Approach::Above; 2])?.as_vec();
    let at = Point3::from_array(*poles.first()?);
    let off = poles.iter().fold(0.0_f64, |most, q| {
        let q = Point3::from_array(*q);
        most.max((q - at).dot(n).abs() + rounding(q, at))
    });
    (off < zone).then_some((at, n, off))
}

/// What the distance of `p` from a plane through `at` is off by rounding, at most.
fn rounding(p: Point3, at: Point3) -> f64 {
    let size = (p - Point3::ORIGIN).length() + (at - Point3::ORIGIN).length();
    16.0 * f64::EPSILON * size
}

/// The spans of `face`'s edges in `frame`; `None` where one can't be read, or one's middle is `past` the
/// frame's plane or further.
fn spans(
    body: &Brep,
    face: Face<'_>,
    frame: &Frame,
    past: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[[f64; 2]; 3]>, InsertError> {
    let mut all = [[f64::INFINITY, f64::NEG_INFINITY]; 3];
    for u in face.loops().flat_map(scx_brep::Loop::uses) {
        crate::insert::spend(budget, stop)?;
        let edge = u.edge();
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        let mid = frame.to_local(curve.point(interval.mid()));
        // one that is no number is past it too
        let near = mid.z.abs() < past;
        if !near {
            return Ok(None);
        }
        let Some(framed) = Framed::new(body, edge.id(), frame) else {
            return Ok(None);
        };
        for (span, along) in all.iter_mut().zip([Vec3::X, Vec3::Y, Vec3::Z]) {
            let [lo, hi] = framed.along([interval.min(), interval.max()], along);
            *span = [span[0].min(lo), span[1].max(hi)];
        }
    }
    Ok((all.iter().flatten().all(|x| x.is_finite())).then_some(all))
}

/// The direction of the longest chord of `face`'s edges, for a frame its outline lies along.
fn longest(face: Face<'_>) -> Option<Vec3> {
    face.loops()
        .flat_map(scx_brep::Loop::uses)
        .filter_map(|u| match u.edge().shape() {
            EdgeShape::Curve { curve, interval } => {
                Some(curve.point(interval.max()) - curve.point(interval.min()))
            }
            EdgeShape::Collapsed => None,
        })
        .max_by(|a, b| a.length().total_cmp(&b.length()))
}

/// Whether a point of `face` is proved inside `other` too: `face`'s own point first, then those on
/// lines across it.
fn shares(
    face: Face<'_>,
    other: Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let uses = |f: Face<'_>| f.loops().map(|l| l.uses().len()).sum::<usize>();
    let inside = |uv: Point2, budget: &mut Budget| -> Result<bool, InsertError> {
        walk(uses(other), budget, stop)?;
        let p = face.surface().point(uv);
        let on = match other.surface().invert(p, None, None, budget, stop) {
            Ok(found) => found.foot().at,
            Err(SurfaceError::Exhausted(e)) => return Err(InsertError::Exhausted(e)),
            Err(SurfaceError::Stopped) => return Err(InsertError::Stopped),
            Err(_) => return Ok(false),
        };
        Ok(other.contains_uv(on) == Some(UvSide::Inside))
    };
    // the lines across a face read each of its edges at up to some hundred places
    walk(READ * uses(face), budget, stop)?;
    if let Some(uv) = face.inner_uv()
        && inside(uv, budget)?
    {
        return Ok(true);
    }
    walk(READ * uses(face), budget, stop)?;
    for uv in face.record().line_uvs() {
        if inside(uv, budget)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// What is left between the flat face `face` of a chamfer and the flat faces turned against it (module
/// docs).
///
/// # Errors
///
/// A spent budget and a stop: each face, edge, pole and point is paid for before it is read.
// perf: PF11637: for a flat chamfer's face alone: the plane of each face its box meets, the edges of
// one turned against it as far as the first off its plane, and points only of one that lies on it
pub(super) fn wall(
    out: &Brep,
    face: Face<'_>,
    zone: f64,
    flats: &mut Flats,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Wall, InsertError> {
    let Some(own) = flats.of(out, face, zone, budget, stop)? else {
        return Ok(Wall::Stands);
    };
    walk(face.loops().map(|l| l.uses().len()).sum(), budget, stop)?;
    let Some(reach) = face.bounding_box() else {
        return Ok(Wall::Stands);
    };
    let along = longest(face).unwrap_or(Vec3::X);
    let Some(frame) = Frame::toward_first(own.at, own.out, &[along, Vec3::X, Vec3::Y]) else {
        return Ok(Wall::Stands);
    };
    let mut mine = None;
    let mut doubt = false;
    for other in out.faces_meeting(reach).filter(|g| g.id() != face.id()) {
        crate::insert::spend(budget, stop)?;
        let Some(theirs) = flats.of(out, other, zone, budget, stop)? else {
            continue;
        };
        if own.out.dot(theirs.out) >= -1.0 + 1e-6 {
            continue;
        }
        let Some(there) = spans(out, other, &frame, zone, budget, stop)? else {
            continue;
        };
        let far = there[2][0].abs().max(there[2][1].abs());
        let round = rounding(theirs.at, own.at) + rounding(face_corner(&reach), own.at);
        // not proved under the resolution: a wall of exactly that stays
        if far + own.off + theirs.off + round >= zone {
            continue;
        }
        if mine.is_none() {
            mine = spans(out, face, &frame, zone, budget, stop)?;
        }
        // side by side along one of the frame's directions, no more than an edge in common
        let apart = mine.is_some_and(|mine| {
            (mine.iter().zip(&there).take(2)).any(|(a, b)| a[1].min(b[1]) - a[0].max(b[0]) <= zone)
        });
        if apart {
            continue;
        }
        if shares(face, other, budget, stop)? || shares(other, face, budget, stop)? {
            return Ok(Wall::Gone);
        }
        doubt = true;
    }
    Ok(if doubt { Wall::Doubt } else { Wall::Stands })
}

/// The corner of `b` the coordinates of which are the largest there are in it.
fn face_corner(b: &scx_num::extent3d::Extent3d) -> Point3 {
    let (lo, hi) = (b.min(), b.max());
    Point3::new(
        lo.x.abs().max(hi.x.abs()),
        lo.y.abs().max(hi.y.abs()),
        lo.z.abs().max(hi.z.abs()),
    )
}

#[cfg(test)]
mod tests;
