// Written for solidcorex. Apache-2.0.
//! The end of a notch, or of a rib, moved on to where its neighbours close it (row `PF10599`).
//!
//! Some of its edges are convex and some concave. The walls of the notch lean to the side that the end runs
//! out at, so on its way in the end gets narrower and is used up. Wound round, an end moved on past that
//! comes back turned over, and leaves a wedge outside the block. The space it goes through is the
//! tip's ([`super`]), each neighbour's half-space the one that the end stands in:
//!
//! ```text
//! T = { x : n . x >= n . f,  s_i (m_i . x - c_i) <= 0 },   s_i = 1 at a convex edge, -1 at a concave
//! ```
//!
//! with `n` the way it goes. It is cut from the body where the end goes in, and joined to it where it goes out.
//!
//! A face that the end meets in a corner alone bounds it too, where the end draws back from that one as well: the side of
//! the block, at a notch whose end starts exactly at the block's corner and leans back from there.
//!
//! **No lip (Brett's D188).** Past the corner of a face beside it an end runs on, and that is said. It is not made here:
//! at such a corner the side that the end draws back along turns away from it, so the space is not covered (below),
//! and the routes that make a lip have the move.
//!
//! **When.** The end alone moves, all its neighbours are flat, and they close it whole by the end of the move: the
//! furthest place of the space is shown to stand no further than the end is sent ([`furthest`]), or past that by
//! less than the resolution, which is then all that would be left of the end (with a net
//! among the faces that rest stays, but for a thousandth of the resolution). In doubt the other routes have the move. An end that only loses a side is left to the other routes: that
//! is a corner of four faces coming apart, beside which the end goes on. A move that closes no side pays for the
//! end's outline alone. The sides that the end draws back along bound the space and are no part of it, so each must
//! be there already over all of the space: past an edge that bends as its edge with the end does lies the open (or,
//! for a rib, the stock), and the space does no more there. At one that bends the other way another part of the
//! body stands in the end's way, and the other routes have it.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::BooleanOp;
use scx_brep::op::{Closure, Cx, Done, Mm, UsedUp};
use scx_brep::{Brep, Edge, EdgeShape, Face, FaceId};
use scx_local::{LocalError, Meter};
use scx_num::interval::Ivl;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::predicates::orient3d;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::NurbsSurface;
use scx_surface::Surface;

#[cfg(test)]
mod tests;

use super::Tip;
use crate::error::OffsetError;
use crate::join::{Offset, settled};
use crate::lens::{apart, dot, enclosed, length, refused};

/// `body` with the one face `asks` moves gone through its space, where it is an end that is used up on
/// the way (module docs); `None` elsewhere. Chosen before anything is built: the body made, or the error met on
/// the way, is the answer.
///
/// # Errors
///
/// [`crate::OffsetUnsupported::TopologyChanges`] naming the face where the Boolean refuses, or where the
/// end ran on into another part of the body along a side it draws back from; [`OffsetError::Boolean`] for
/// its defect; [`OffsetError::Stopped`]; [`OffsetError::Exhausted`].
// perf: each move of a single flat face reads its outline once. The space is worked out only
// where an edge closes: the cube of the sides.
pub(crate) fn closed(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    cx.own_budget(|budget, cx| {
        let space = Space::of(body, asks, &mut Meter::new(budget, cx.stop));
        cx.scratch.note_charged(budget.used());
        let Some(space) = space.map_err(OffsetError::of_read)? else {
            return Ok(None);
        };
        let mut done = crate::direct::stage(
            cx,
            budget,
            |cx| space.gone_through(body, cx),
            |d| Some(&d.report),
        )?;
        let before = budget.used();
        let tol = body.resolution().xsect().mm();
        let closing = space.closing(&done.body, tol, &mut Meter::new(budget, cx.stop));
        cx.scratch.note_charged(budget.used() - before);
        done.report.closed = closing.map_err(OffsetError::of_read)?.into_iter().collect();
        settled(done, budget).map(Some)
    })
}

/// The one flat face that `asks` moves, and how far. A list that moves two at its start, or a round face, costs
/// nothing to turn away.
fn one_flat<'a>(
    body: &'a Brep,
    asks: &[(FaceId, Length)],
    meter: &mut Meter<'_>,
) -> Result<Option<(Face<'a>, f64)>, LocalError> {
    let mut one = None;
    for (i, &(id, d)) in asks.iter().enumerate() {
        if i > 1 {
            meter.spend(1)?;
        }
        if d.mm() != 0.0 && one.replace((id, d.mm())).is_some() {
            return Ok(None);
        }
    }
    let may = |f: &Face<'_>| matches!(f.surface(), Surface::Plane(_) | Surface::Nurbs(_));
    Ok(one.and_then(|(id, d)| Some((body.face(id).filter(may)?, d))))
}

/// What an end goes through.
struct Space {
    tip: Tip,
    end: FaceId,
    /// Out of the material.
    out: bool,
    /// How far it was sent.
    goes: f64,
    /// The neighbours that it draws back along.
    held: BTreeSet<FaceId>,
}

/// A neighbour of the end: its plane, the normal out of the space, and whether the end draws back along it.
struct Side {
    wall: FaceId,
    plane: (Point3, Vec3),
    /// How far the face runs on past its net ([`Flat`]).
    past: f64,
    held: bool,
}

impl Space {
    fn of(
        body: &Brep,
        asks: &[(FaceId, Length)],
        meter: &mut Meter<'_>,
    ) -> Result<Option<Self>, LocalError> {
        let Some((face, d)) = one_flat(body, asks, meter)? else {
            return Ok(None);
        };
        let id = face.id();
        if face.loops().len() != 1 {
            return Ok(None);
        }
        let Some(((at, n), past)) = flat(face, meter)? else {
            return Ok(None);
        };
        let n = n * d.signum();
        let Some((corners, walls)) = outline(face, meter)? else {
            return Ok(None);
        };
        let zone = body.resolution().zone().mm();
        let mut sides = Vec::with_capacity(walls.len());
        for wall in walls {
            let Some(side) = side(body, wall, &corners, d > 0.0, zone, meter)? else {
                return Ok(None);
            };
            sides.push(side);
        }
        if sides.iter().all(|s| s.held) || !sides.iter().any(|s| s.held) {
            return Ok(None);
        }
        let beside = sides.len();
        for wall in at_corners(face, &sides, meter)? {
            match side(body, wall, &corners, d > 0.0, zone, meter)? {
                Some(side) if side.held => sides.push(side),
                _ => return Ok(None),
            }
        }
        let tol = body.resolution().xsect().mm();
        meter.spend(corners.len())?;
        // What is left of it by less than the resolution is none (below), so the sides are asked that much later.
        let zone_on = n * (d.abs() + zone);
        if sides.len() == beside && !closes(&corners, &sides, zone_on, tol) {
            return Ok(None);
        }
        let held = sides.iter().filter(|s| s.held).map(|s| s.wall).collect();
        let (walls, planes): (Vec<_>, Vec<_>) = sides.iter().map(|s| (s.wall, s.plane)).unzip();
        let pasts: BTreeMap<FaceId, f64> = sides.iter().map(|s| (s.wall, s.past)).collect();
        let Some(tip) = Tip::among(corners, (at, n), walls, planes, tol, meter)? else {
            return Ok(None);
        };
        if !tip.closes_up(meter)? {
            return Ok(None);
        }
        // Used up is only an end of which nothing is left, or that is shown to be thinner than the resolution
        // (Brett's D190: what is as thick as that stays, rounding allowed for). The tolerance that corners are found by
        // has no say in it. With a net among them the thin rest is taken for gone up to that rounding alone: the cut
        // along nets may be refused.
        let plane = |f: &FaceId| {
            let f = body.face(*f);
            f.is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
        };
        meter.spend(tip.walls.len())?;
        let gone = if plane(&id) && tip.walls.iter().all(plane) {
            zone * (1.0 - LEVEL)
        } else {
            zone * LEVEL
        };
        let mut off = Vec::with_capacity(tip.walls.len());
        for (&f, &on) in tip.walls.iter().zip(&tip.planes) {
            let Some((wall, &past)) = body.face(f).zip(pasts.get(&f)) else {
                return Ok(None);
            };
            let Some(o) = face_off(wall.surface(), (on, past), meter)? else {
                return Ok(None);
            };
            off.push(o);
        }
        let Some(own) = face_off(face.surface(), ((at, n), past), meter)? else {
            return Ok(None);
        };
        if !ends_by(&tip, (&off, own), (d.abs(), gone), zone, meter)? {
            return Ok(None);
        }
        let space = Self {
            tip,
            end: id,
            out: d > 0.0,
            goes: d.abs(),
            held,
        };
        Ok(space.covered(body, tol, meter)?.then_some(space))
    }

    /// Whether every side the end draws back along is there already, over all of the space's side on its plane, its
    /// trims and holes counted (module docs).
    fn covered(&self, body: &Brep, tol: f64, meter: &mut Meter<'_>) -> Result<bool, LocalError> {
        let rings = self.tip.rings.iter().skip(1);
        for ((&f, ring), &(_, m)) in self.tip.walls.iter().zip(rings).zip(&self.tip.planes) {
            let Some(wall) = body.face(f).filter(|_| self.held.contains(&f)) else {
                continue;
            };
            meter.spend(ring.len())?;
            let at: Vec<Point3> = ring
                .iter()
                .filter_map(|&k| self.tip.corners.get(k).copied())
                .collect();
            for u in wall.uses() {
                let e = u.edge();
                meter.spend(1 + e.fins().len() + at.len())?;
                let own = e.fins().any(|x| x.face == self.end);
                if !own && crosses(e, &at, m, tol, meter)? && !self.opens(body, e, f, meter)? {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// Whether the edge `e` of the held face `wall` bends as that face's edge with the end does, or the wall
    /// goes on in its own plane across it.
    fn opens(
        &self,
        body: &Brep,
        e: Edge<'_>,
        wall: FaceId,
        meter: &mut Meter<'_>,
    ) -> Result<bool, LocalError> {
        // The end draws back along a convex edge going in, along a concave one going out.
        match scx_bodyq::convex_mid(body, e.id(), EFF_ZERO_RAD) {
            Ok(scx_bodyq::Convexity::Convex) => return Ok(!self.out),
            Ok(scx_bodyq::Convexity::Concave) => return Ok(self.out),
            _ => {}
        }
        let mut normals = Vec::new();
        for f in std::iter::once(wall).chain(e.fins().map(|x| x.face)) {
            let plane = match body.face(f) {
                Some(f) => flat(f, meter)?,
                None => None,
            };
            let Some(((_, n), _)) = plane else {
                return Ok(false);
            };
            normals.push(n);
        }
        Ok(normals.first().is_some_and(|a| {
            normals
                .iter()
                .all(|b| a.cross(*b).length() <= EFF_ZERO_RAD && a.dot(*b) > 0.0)
        }))
    }

    /// Where the end is used up, and how far it has gone then: the furthest corners of the space. Which faces met
    /// there is told only where that place stands in the body `made`, and not out in the open.
    fn closing(
        &self,
        made: &Brep,
        tol: f64,
        meter: &mut Meter<'_>,
    ) -> Result<Option<Closure>, LocalError> {
        let (from, n) = self.tip.plane;
        let far = |p: &Point3| n.dot(*p - from);
        meter.spend(2 * self.tip.corners.len())?;
        let Some(after) = self.tip.corners.iter().map(far).reduce(f64::max) else {
            return Ok(None);
        };
        let (mut at, mut ends, mut count) = (Vec3::ZERO, BTreeSet::new(), 0.0);
        for (k, p) in self.tip.corners.iter().enumerate() {
            if far(p) >= after - tol * LEVEL {
                at += p.to_vec();
                ends.insert(k);
                count += 1.0;
            }
        }
        let at = (at * (1.0 / count)).to_point();
        let mut met = Vec::new();
        for (&f, ring) in self.tip.walls.iter().zip(self.tip.rings.iter().skip(1)) {
            meter.spend(ring.len())?;
            if ring.iter().filter(|k| ends.contains(k)).count() == ends.len() {
                met.push(f);
            }
        }
        if met.len() > 2 {
            let mut stands = false;
            for v in made.vertices() {
                meter.spend(1)?;
                if (v.point() - at).length() <= tol {
                    stands = true;
                    break;
                }
            }
            if !stands {
                met.clear();
            }
        }
        Ok(Some(Closure {
            faces: vec![UsedUp {
                face: self.end,
                at: [at.x, at.y, at.z].map(Mm::new),
                met,
                asked: Some(Mm::new(if self.out { self.goes } else { -self.goes })),
            }],
            after: Some(Mm::new(after.min(self.goes))),
        }))
    }

    /// `body` with the space cut from it or joined to it.
    fn gone_through(&self, body: &Brep, cx: &mut Cx<'_>) -> Result<Done<Offset>, OffsetError> {
        let op = if self.out {
            BooleanOp::Union
        } else {
            BooleanOp::Subtract
        };
        let (done, new) = self.tip.with(body, self.end, op, cx)?;
        // [`Space::covered`] held against the body made: no side that was there already got a new face.
        if new.iter().any(|f| self.held.contains(f)) {
            return Err(refused(self.end));
        }
        Ok(done)
    }
}

/// A flat face's outward plane, and how far the face runs on past its net ([`Face::outward_flat_past`]).
type Flat = ((Point3, Vec3), f64);

/// The outward plane of `f`, a net paid for by its points.
fn flat(f: Face<'_>, meter: &mut Meter<'_>) -> Result<Option<Flat>, LocalError> {
    let points = match f.surface() {
        Surface::Nurbs(net) => net.points().points().len(),
        _ => 0,
    };
    meter.spend(1 + points)?;
    Ok(f.outward_flat_past().map(|(at, n, past)| ((at, n), past)))
}

/// Corners, and beside each the neighbour of the side from there to the next.
type Outline = (Vec<Point3>, Vec<FaceId>);

/// The corners of the one loop of `face`, and the neighbour that each of its sides runs along from there; edges in line
/// on one neighbour are one side. `None` where the body touches itself along one, or a neighbour bounds it twice.
fn outline(face: Face<'_>, meter: &mut Meter<'_>) -> Result<Option<Outline>, LocalError> {
    let (mut corners, mut walls): (Vec<Point3>, Vec<FaceId>) = (Vec::new(), Vec::new());
    for u in face.uses() {
        meter.spend(1 + u.edge().fins().len())?;
        let mut others = u.edge().fins().map(|x| x.face).filter(|&f| f != face.id());
        let (Some(wall), None) = (others.next(), others.next()) else {
            return Ok(None);
        };
        if walls.last() != Some(&wall) {
            walls.push(wall);
            corners.push(u.start().point());
        }
    }
    // The loop may start within a side.
    if walls.len() > 1 && walls.first() == walls.last() {
        walls.pop();
        if let (Some(start), Some(first)) = (corners.pop(), corners.first_mut()) {
            *first = start;
        }
    }
    let once = walls.iter().collect::<BTreeSet<_>>().len() == walls.len();
    Ok((walls.len() > 2 && once).then_some((corners, walls)))
}

/// The faces that meet `face` at its corners and are none of its `sides`.
fn at_corners(
    face: Face<'_>,
    sides: &[Side],
    meter: &mut Meter<'_>,
) -> Result<BTreeSet<FaceId>, LocalError> {
    let known: BTreeSet<FaceId> = sides.iter().map(|s| s.wall).collect();
    let mut out = BTreeSet::new();
    for u in face.uses() {
        // The third edge at a corner of three is between two of the sides.
        let mut near = Vec::new();
        for e in u.start().edges() {
            meter.spend(1)?;
            near.push(e);
        }
        for e in near.iter().skip(if near.len() > 3 { 0 } else { 3 }) {
            meter.spend(e.fins().len())?;
            let fs = e.fins().map(|x| x.face);
            out.extend(fs.filter(|&f| f != face.id() && !known.contains(&f)));
        }
    }
    Ok(out)
}

/// The neighbour `wall` of an end with `corners` that goes out of the material or, not `out`, into it. `None` where
/// it is not flat, or the corners are not all on one side of it.
fn side(
    body: &Brep,
    wall: FaceId,
    corners: &[Point3],
    out: bool,
    zone: f64,
    meter: &mut Meter<'_>,
) -> Result<Option<Side>, LocalError> {
    let plane = match body.face(wall) {
        Some(f) => flat(f, meter)?,
        None => None,
    };
    let Some(((q, m), past)) = plane else {
        return Ok(None);
    };
    meter.spend(corners.len())?;
    let (mut under, mut over) = (false, false);
    for p in corners {
        let h = m.dot(*p - q);
        under |= h < -zone;
        over |= h > zone;
    }
    Ok((under != over).then(|| Side {
        wall,
        plane: (q, if under { m } else { -m }),
        past,
        // Under its neighbour the edge is convex, and an end going out runs that neighbour on.
        held: over == out,
    }))
}

/// Whether one of the end's sides is no longer than `tol` once it has gone `way`: each corner runs along the
/// line of its two neighbours. Not where one of those lines runs along the end.
fn closes(corners: &[Point3], sides: &[Side], way: Vec3, tol: f64) -> bool {
    let n = sides.len();
    let to = |k: usize| {
        let (a, b) = (sides.get((k + n - 1) % n)?, sides.get(k)?);
        let u = a.plane.1.cross(b.plane.1);
        let far = way.dot(way);
        let speed = u.dot(way);
        (speed.abs() > EFF_ZERO_RAD * u.length() * way.length())
            .then(|| corners.get(k).map(|p| *p + u * (far / speed)))?
    };
    let Some(to) = (0..n).map(to).collect::<Option<Vec<_>>>() else {
        return false;
    };
    let edge = |at: &[Point3], k: usize| Some(*at.get((k + 1) % n)? - *at.get(k)?);
    (0..n).any(|k| {
        edge(corners, k)
            .zip(edge(&to, k))
            .is_some_and(|(was, is)| is.dot(was) <= tol * was.length())
    })
}

/// The part of a tolerance that is left to rounding: corners whose heights are no further apart are one place where an
/// end closes, and a bound this near the furthest corner found is as good as any.
const LEVEL: f64 = 1e-3;

/// How far a flat face on `surface` may stand off the plane read of it, over its own parameters and where it runs on
/// past them: the furthest of a net's control points, in intervals. `None` where that is not known.
///
/// How far it runs on is taken from the first reading: to ask the face again walks its loops, unpaid.
fn face_off(
    surface: &Surface,
    (on, past): Flat,
    meter: &mut Meter<'_>,
) -> Result<Option<f64>, LocalError> {
    let net = match surface {
        Surface::Plane(_) => return Ok(Some(0.0)),
        Surface::Nurbs(net) => net,
        _ => return Ok(None),
    };
    let off = net_off(net, on, meter)?;
    // The points' heights are twice this apart at most.
    let off = Ivl::from(off) * (Ivl::from(1.0) + Ivl::from(2.0) * Ivl::from(past));
    Ok(off.hi.is_finite().then_some(off.hi))
}

/// The furthest that a control point of `net` stands off the plane `(at, n)`.
fn net_off(
    net: &NurbsSurface<3>,
    (at, n): (Point3, Vec3),
    meter: &mut Meter<'_>,
) -> Result<f64, LocalError> {
    let n = enclosed(n);
    let height = |[x, y, z]: [f64; 3], w: f64| {
        let w = Ivl::from(w);
        let from = [(x, at.x), (y, at.y), (z, at.z)].map(|(p, q)| Ivl::from(p) - Ivl::from(q) * w);
        let h = dot(from, n) / w;
        h.hi.max(-h.lo)
    };
    let (points, weights) = match (net.weighted_points(), net.weights()) {
        (Some(p), Some(w)) => (p.points(), w.points()),
        _ => (net.points().points(), &[][..]),
    };
    let mut off = 0.0_f64;
    for (k, &p) in points.iter().enumerate() {
        meter.spend(1)?;
        off = off.max(height(p, weights.get(k).copied().unwrap_or(1.0)));
    }
    Ok(off)
}

/// Whether the space `tip` is shown to end within `gone` past the end sent `goes` far. Its sides stand no further
/// than `off` off their planes, and the end itself `own`.
fn ends_by(
    tip: &Tip,
    (off, own): (&[f64], f64),
    (goes, gone): (f64, f64),
    zone: f64,
    meter: &mut Meter<'_>,
) -> Result<bool, LocalError> {
    let sent = length(enclosed(tip.plane.1)) * Ivl::from(goes);
    let left = furthest(tip, off, zone, meter)?.map(|far| far + Ivl::from(own) - sent);
    Ok(left.is_some_and(|left| left.hi < gone))
}

/// A side of the space: its plane, and how far the face may stand off it.
type Support = ((Point3, Vec3), f64);

/// No point of the space `tip` stands further along the way of its end than this, from the end's plane; `None` where
/// that is not shown. Each side is within `off` of its plane.
///
/// With `n` the way and `m_i . x <= c_i + e_i` the sides of the space, `n = sum k_i m_i` over three of them with every
/// `k_i >= 0` gives `n . x <= sum k_i (c_i + e_i)`: what a side is off its plane counts as often as its share, thousands of
/// times between sides that are nearly parallel. The corners found only choose the three; the bound owes nothing to
/// them.
fn furthest(
    tip: &Tip,
    off: &[f64],
    zone: f64,
    meter: &mut Meter<'_>,
) -> Result<Option<Ivl>, LocalError> {
    let (from, n) = tip.plane;
    let far = |p: Point3| n.dot(p - from);
    meter.spend(2 * tip.corners.len())?;
    let Some(top) = tip.corners.iter().map(|p| far(*p)).reduce(f64::max) else {
        return Ok(None);
    };
    let near = top - 4.0 * zone;
    let mut at: Vec<Support> = Vec::new();
    for ((&plane, &off), ring) in tip.planes.iter().zip(off).zip(tip.rings.iter().skip(1)) {
        meter.spend(ring.len())?;
        if ring
            .iter()
            .filter_map(|&k| tip.corners.get(k))
            .any(|p| far(*p) >= near)
        {
            at.push((plane, off));
        }
    }
    let mut best: Option<Ivl> = None;
    for (i, a) in at.iter().enumerate() {
        for (j, b) in at.iter().enumerate().skip(i + 1) {
            for c in at.iter().skip(j + 1) {
                meter.spend(1)?;
                let bound = bounded((from, n), [*a, *b, *c]);
                if let Some(bound) = bound.filter(|x| best.is_none_or(|y| x.hi < y.hi)) {
                    best = Some(bound);
                    if bound.hi <= top + zone * LEVEL {
                        return Ok(best);
                    }
                }
            }
        }
    }
    Ok(best)
}

/// The bound of [`furthest`] from three sides; `None` where they do not close the way. The shares are Cramer's, their
/// signs exact and their sizes enclosed.
fn bounded((from, n): (Point3, Vec3), sides: [Support; 3]) -> Option<Ivl> {
    let whole = sides.map(|s| s.0.1);
    let (turn, size) = (turns(whole), det(whole));
    if turn == Ordering::Equal || (size.lo <= 0.0 && size.hi >= 0.0) {
        return None;
    }
    let mut height = Ivl::from(0.0);
    for (i, ((q, m), off)) in sides.into_iter().enumerate() {
        let mut part = whole;
        *part.get_mut(i)? = n;
        let turned = turns(part);
        if turned == Ordering::Equal {
            continue;
        }
        if turned != turn {
            return None;
        }
        let share = det(part) / size;
        let share = Ivl::new(share.lo.max(0.0), share.hi);
        height = height + share * (dot(apart(q, from), enclosed(m)) + Ivl::from(off));
    }
    height.hi.is_finite().then_some(height)
}

/// The sign of the determinant with these rows, exact.
fn turns([a, b, c]: [Vec3; 3]) -> Ordering {
    orient3d(a.to_point(), b.to_point(), c.to_point(), Point3::ORIGIN)
}

/// That determinant, enclosed.
fn det([a, b, c]: [Vec3; 3]) -> Ivl {
    let ([ax, ay, az], [bx, by, bz], [cx, cy, cz]) = (enclosed(a), enclosed(b), enclosed(c));
    ax * (by * cz - bz * cy) + ay * (bz * cx - bx * cz) + az * (bx * cy - by * cx)
}

/// Whether the edge `e` in the plane of the convex ring `at` (in order, counter-clockwise seen against `m`)
/// runs through its inside by more than `tol`. One that is no line counts where its hull is not clear of the ring.
/// The ring is paid for by the caller, and the hull here, piece by piece for each side of the ring that it is held
/// against.
fn crosses(
    e: Edge<'_>,
    at: &[Point3],
    m: Vec3,
    tol: f64,
    meter: &mut Meter<'_>,
) -> Result<bool, LocalError> {
    let sides = at
        .iter()
        .zip(at.iter().cycle().skip(1))
        .filter_map(|(&a, &b)| Some((a, m.cross((b - a).normalized()?.as_vec()))));
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Ok(false);
    };
    if curve.as_line().is_none() {
        for (a, inward) in sides {
            let outside = |hull: &[Point3], off: f64| {
                let off = tol - off * 3.0_f64.sqrt();
                hull.iter().all(|&p| inward.dot(p - a) <= off)
            };
            let walked = meter.walk(|budget, stop| {
                curve.walk_hull(interval.min(), interval.max(), budget, stop, outside)
            })?;
            match walked {
                Some(true) => return Ok(false),
                Some(false) => {}
                None => return Ok(true),
            }
        }
        return Ok(true);
    }
    let (p, q) = (e.start().point(), e.end().point());
    let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
    for (a, inward) in sides {
        let (i, j) = (inward.dot(p - a) - tol, inward.dot(q - a) - tol);
        if i <= 0.0 && j <= 0.0 {
            return Ok(false);
        }
        if i < 0.0 {
            lo = lo.max(i / (i - j));
        } else if j < 0.0 {
            hi = hi.min(i / (i - j));
        }
    }
    Ok((hi - lo) * (q - p).length() > tol)
}
