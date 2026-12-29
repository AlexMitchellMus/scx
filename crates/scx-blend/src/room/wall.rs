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
//! A wall of exactly the resolution stays (ruling D190). **What is kept at it is not all proved
//! that thick**: the two planes are read with a rounding (some 1e-14 of the part's size), and a wall
//! that comes within that of the resolution is kept by the ruling, not by a proof. The two faces are
//! said apart only where their outlines are proved side by side along one of two directions, by
//! enclosures; an overlap of any width is none. Two faces proved near, not proved apart and with no
//! common point found are in doubt: the body is built and owes
//! [`Owed::ChamferWall`](scx_num::cert::Owed::ChamferWall).

use std::collections::BTreeMap;
use std::collections::btree_map::Entry;

use scx_brep::{Brep, EdgeShape, Face, FaceId, PaidRegion, UvSide};
use scx_curve::CurveError;
use scx_num::domain::ParamDomain;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Surface, SurfaceError};

use super::rings::Meter;
use crate::InsertError;
use crate::edge_reach::{Framed, parts, poles, spans_met};
use crate::insert::each_meeting;
use crate::keep_features::stored;

/// Numbers read for one unit of work.
const READ: usize = 16;

/// The knot spans of an edge enclosed between two looks at the stop.
const SPANS: usize = 32;

/// The places an edge is read at for the lines across a face, at first and, where no line finds a
/// common point, once more: a strip narrower than an arc's chord stands off it.
const PLACES: [usize; 2] = [16, 256];

/// The lines across what the boxes of two faces have in common, each way: off the middle, so that one
/// seldom runs through a corner, then nearer the sides.
const LINES: [f64; 9] = [
    0.513_791, 0.381_966, 0.618_034, 0.257_135, 0.742_865, 0.097_014, 0.902_986, 0.031_623,
    0.968_377,
];

/// The widest stretches of a line the middles of which are tried.
const TRIED: usize = 2;

/// What is left behind a chamfer's face.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Wall {
    /// Nothing to refuse: no face behind it, or one proved beside it, or one not proved nearer than the
    /// resolution (that thick, or within the planes' rounding of it).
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
pub(super) struct Flats {
    planes: BTreeMap<FaceId, Option<Flat>>,
    regions: BTreeMap<FaceId, PaidRegion>,
    /// Whether the boxes of the body's faces are paid for.
    boxed: bool,
}

impl Flats {
    /// The plane of `face`, a net's where all its poles lie within `zone` of one.
    fn of(
        &mut self,
        body: &Brep,
        face: Face<'_>,
        zone: f64,
        meter: &mut Meter<'_>,
    ) -> Result<Option<Flat>, InsertError> {
        if let Some(known) = self.planes.get(&face.id()) {
            return Ok(*known);
        }
        let flat = match face.surface() {
            Surface::Plane(p) => Some((p.frame().origin(), p.frame().z().as_vec(), 0.0)),
            s => match s.net() {
                Some(net) => {
                    let poles = net.points().points();
                    meter.pay(1 + units(poles.len()))?;
                    net_plane(s, poles, zone)
                }
                None => None,
            },
        };
        let flat = flat.and_then(|(at, n, off)| {
            let out = crate::chain::outward(body, face.id(), n)?;
            Some(Flat { at, out, off })
        });
        self.planes.insert(face.id(), flat);
        Ok(flat)
    }

    /// Whether `p` is proved inside `face`, its trims read. The region is read once.
    fn holds(
        &mut self,
        face: Face<'_>,
        p: Point3,
        meter: &mut Meter<'_>,
    ) -> Result<bool, InsertError> {
        let region = match self.regions.entry(face.id()) {
            Entry::Occupied(known) => known.into_mut(),
            Entry::Vacant(slot) => {
                read_uses(face, meter)?;
                slot.insert(meter.region(face.record().clone())?)
            }
        };
        meter.pay(1)?;
        let (budget, stop) = meter.purse();
        let at = match face.surface().invert(p, None, None, budget, stop) {
            Ok(found) => found.foot().at,
            Err(SurfaceError::Exhausted(e)) => return Err(InsertError::Exhausted(e)),
            Err(SurfaceError::Stopped) => return Err(InsertError::Stopped),
            Err(_) => return Ok(false),
        };
        let Some(cell) = Extent2d::from_point(at) else {
            return Ok(false);
        };
        Ok(meter.side(region, cell)? == Some(UvSide::Inside))
    }
}

/// The most units taken between two looks at the stop, for what one read takes.
const AT_ONCE: u64 = 1024;

/// Pays for `n` units, [`AT_ONCE`] at a time.
fn in_blocks(mut n: u64, meter: &mut Meter<'_>) -> Result<(), InsertError> {
    while n > 0 {
        let some = n.min(AT_ONCE);
        meter.pay(some)?;
        n -= some;
    }
    Ok(())
}

/// What a read made for what it keeps gives, not looked at.
const fn filled<T>(_: &T) {}

/// Pays for the box of each face, edge and vertex of `body` and for the tree over them, and fills what is
/// kept of each, so that the walks after it are short. The sum is the same whether or not an earlier read
/// has filled them: a face's outline, whose pieces' boxes are put on its surface, its region, and its net
/// where the box is read off that; an edge's poles.
fn boxes(body: &Brep, meter: &mut Meter<'_>) -> Result<(), InsertError> {
    for f in body.faces() {
        meter.pay(1)?;
        for u in f.loops().flat_map(scx_brep::Loop::uses) {
            in_blocks(1 + stored(u.record()) as u64, meter)?;
        }
        let (budget, stop) = meter.purse();
        f.read_region_within(budget, stop).map_err(halted)?;
        let net = f.uv_box().map_or(0, |uv| f.surface().box_work(uv));
        in_blocks(units(net), meter)?;
        filled(&f.bounding_box());
    }
    for e in body.edges() {
        let held = match e.shape() {
            EdgeShape::Curve { curve, .. } => poles(curve),
            EdgeShape::Collapsed => 0,
        };
        in_blocks(1 + units(held), meter)?;
        filled(&e.bounding_box());
    }
    in_blocks(body.vertices().len() as u64, meter)?;
    // each face once a level
    let faces = body.faces().len() as u64;
    let levels = faces.checked_ilog2().unwrap_or(0);
    in_blocks(faces * (1 + u64::from(levels)), meter)?;
    filled(&body.face_tree());
    Ok(())
}

/// The units of reading `n` numbers.
const fn units(n: usize) -> u64 {
    n.div_ceil(READ) as u64
}

/// Pays for one read of what `face`'s uses store, before it is.
fn read_uses(face: Face<'_>, meter: &mut Meter<'_>) -> Result<(), InsertError> {
    for u in face.loops().flat_map(scx_brep::Loop::uses) {
        meter.walk(1)?;
        let on_edge = match u.edge().shape() {
            EdgeShape::Curve { curve, .. } => poles(curve),
            EdgeShape::Collapsed => 0,
        };
        meter.walk(stored(u.record()) + on_edge)?;
    }
    Ok(())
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
/// frame's plane or further. An edge's poles are paid for before it is put in the frame, and its spans
/// before they are enclosed.
fn spans(
    body: &Brep,
    face: Face<'_>,
    frame: &Frame,
    past: f64,
    meter: &mut Meter<'_>,
) -> Result<Option<[[f64; 2]; 3]>, InsertError> {
    let mut all = [[f64::INFINITY, f64::NEG_INFINITY]; 3];
    for u in face.loops().flat_map(scx_brep::Loop::uses) {
        meter.pay(1)?;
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
        meter.pay(units(poles(curve)))?;
        let Some(framed) = Framed::new(body, edge.id(), frame) else {
            return Ok(None);
        };
        for [a, b] in parts(curve, [interval.min(), interval.max()], SPANS) {
            meter.pay(spans_met(curve, a, b))?;
            for (span, along) in all.iter_mut().zip([Vec3::X, Vec3::Y, Vec3::Z]) {
                let [lo, hi] = framed.along([a, b], along);
                *span = [span[0].min(lo), span[1].max(hi)];
            }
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

/// The edges of `face` in the plane of `frame`, each as `places` chords.
fn chords(
    face: Face<'_>,
    frame: &Frame,
    places: usize,
    meter: &mut Meter<'_>,
) -> Result<Vec<[Point2; 2]>, InsertError> {
    let mut out = Vec::new();
    for u in face.loops().flat_map(scx_brep::Loop::uses) {
        meter.pay(units(places))?;
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            continue;
        };
        let at = |k: usize| {
            let t = interval.min() + interval.length() * k as f64 / places as f64;
            let p = frame.to_local(curve.point(t));
            Point2::new(p.x, p.y)
        };
        let mut from = at(0);
        for k in 1..=places {
            let to = at(k);
            out.push([from, to]);
            from = to;
        }
    }
    Ok(out)
}

/// Where the line at `at` crosses `chords`, in order along it: along the frame's `x`, or `across` it.
fn hits(
    chords: &[[Point2; 2]],
    at: f64,
    across: bool,
    meter: &mut Meter<'_>,
) -> Result<Vec<f64>, InsertError> {
    let mut out = Vec::new();
    for some in chords.chunks(READ * READ) {
        meter.pay(units(some.len()))?;
        for [a, b] in some {
            let ([a0, a1], [b0, b1]) = if across {
                ([a.x, a.y], [b.x, b.y])
            } else {
                ([a.y, a.x], [b.y, b.x])
            };
            if (a0 > at) != (b0 > at) {
                out.push(a1 + (at - a0) / (b0 - a0) * (b1 - a1));
            }
        }
    }
    meter.pay(units(out.len()))?;
    out.sort_by(f64::total_cmp);
    Ok(out)
}

/// The [`TRIED`] widest stretches in both the runs of `a` and those of `b`, each a line's crossings in
/// order: the middles, the widest's first.
fn common(a: &[f64], b: &[f64]) -> Vec<f64> {
    let (mut a, mut b) = (a.as_chunks::<2>().0.iter(), b.as_chunks::<2>().0.iter());
    let (mut own, mut other) = (a.next(), b.next());
    let mut best: Vec<[f64; 2]> = Vec::new();
    while let (Some(&[a0, a1]), Some(&[b0, b1])) = (own, other) {
        let (lo, hi) = (a0.max(b0), a1.min(b1));
        if lo < hi {
            best.push([hi - lo, 0.5 * (lo + hi)]);
            best.sort_by(|p, q| q[0].total_cmp(&p[0]));
            best.truncate(TRIED);
        }
        if a1 < b1 {
            own = a.next();
        } else {
            other = b.next();
        }
    }
    best.into_iter().map(|[_, mid]| mid).collect()
}

/// Whether a point is proved inside both `faces`, which lie in the plane of `frame`: the middles of the
/// widest stretches in both of lines across `over`, what their boxes have in common there.
fn shares(
    faces: [Face<'_>; 2],
    frame: &Frame,
    over: [[f64; 2]; 2],
    flats: &mut Flats,
    meter: &mut Meter<'_>,
) -> Result<bool, InsertError> {
    let [[x0, x1], [y0, y1]] = over;
    for places in PLACES {
        let own = chords(faces[0], frame, places, meter)?;
        let other = chords(faces[1], frame, places, meter)?;
        for across in [false, true] {
            let [lo, hi] = if across { [x0, x1] } else { [y0, y1] };
            for share in LINES {
                let at = lo + share * (hi - lo);
                let (a, b) = (
                    hits(&own, at, across, meter)?,
                    hits(&other, at, across, meter)?,
                );
                meter.pay(units(a.len() + b.len()))?;
                for mid in common(&a, &b) {
                    let (x, y) = if across { (at, mid) } else { (mid, at) };
                    let p = frame.to_world(Point3::new(x, y, 0.0));
                    if flats.holds(faces[0], p, meter)? && flats.holds(faces[1], p, meter)? {
                        return Ok(true);
                    }
                }
            }
        }
    }
    Ok(false)
}

/// What is left between the flat face `face` of a chamfer and the flat faces turned against it (module
/// docs).
///
/// # Errors
///
/// A spent budget and a stop: the boxes of the whole body, once, and each face, node of the box tree,
/// edge, span, pole, chord and point is paid for before it is read, and the stop is asked each time.
// perf: PF11637: for a flat chamfer's face alone: the faces its box meets and the plane of each, the
// edges of one turned against it as far as the first off its plane, and points only of one that lies on it
pub(super) fn wall(
    out: &Brep,
    face: Face<'_>,
    zone: f64,
    flats: &mut Flats,
    meter: &mut Meter<'_>,
) -> Result<Wall, InsertError> {
    let Some(own) = flats.of(out, face, zone, meter)? else {
        return Ok(Wall::Stands);
    };
    if !flats.boxed {
        boxes(out, meter)?;
        flats.boxed = true;
    }
    read_uses(face, meter)?;
    let Some(reach) = face.bounding_box() else {
        return Ok(Wall::Stands);
    };
    let along = longest(face).unwrap_or(Vec3::X);
    let Some(frame) = Frame::toward_first(own.at, own.out, &[along, Vec3::X, Vec3::Y]) else {
        return Ok(Wall::Stands);
    };
    let mut near = Vec::new();
    each_meeting(out, Some(reach), &mut || meter.pay(1), |g, _| {
        near.push(g.id());
        Ok(())
    })?;
    near.sort_unstable();
    let mut mine = None;
    let mut doubt = false;
    for other in near.into_iter().filter(|&g| g != face.id()) {
        let Some(other) = out.face(other) else {
            continue;
        };
        meter.pay(1)?;
        let Some(theirs) = flats.of(out, other, zone, meter)? else {
            continue;
        };
        if own.out.dot(theirs.out) >= -1.0 + 1e-6 {
            continue;
        }
        let Some(there) = spans(out, other, &frame, zone, meter)? else {
            continue;
        };
        let far = there[2][0].abs().max(there[2][1].abs());
        let round = rounding(theirs.at, own.at) + rounding(face_corner(&reach), own.at);
        // not proved under the resolution: a wall of exactly that stays, and with it one the rounding
        // does not tell from it (kept by the ruling, not proved that thick)
        if far + own.off + theirs.off + round >= zone {
            continue;
        }
        if mine.is_none() {
            mine = spans(out, face, &frame, zone, meter)?;
        }
        let Some([x, y, _]) = mine else {
            doubt = true;
            continue;
        };
        let both = |a: [f64; 2], b: [f64; 2]| [a[0].max(b[0]), a[1].min(b[1])];
        let over = [both(x, there[0]), both(y, there[1])];
        // proved side by side along one of the frame's directions
        if over.iter().any(|[lo, hi]| lo - hi > round) {
            continue;
        }
        if shares([face, other], &frame, over, flats, meter)? {
            return Ok(Wall::Gone);
        }
        doubt = true;
    }
    Ok(if doubt { Wall::Doubt } else { Wall::Stands })
}

/// The refusal of a region's reading, which ends the call.
const fn halted(e: CurveError) -> InsertError {
    match e {
        CurveError::Exhausted(e) => InsertError::Exhausted(e),
        _ => InsertError::Stopped,
    }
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
