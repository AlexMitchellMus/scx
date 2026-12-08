// Written for solidcorex. Apache-2.0.
// A port of solidcore `solidcore/crates/solidcore-blend/src/blend/weld_bead.rs`
// (`carried_toe`, `round_toe`, `chord_clear`, `carried_beads`, #27217 and T201).
//! A flat bead whose leg runs past its flat face where the face runs on over a round (an
//! edge break, a sheet's bend): the leg goes on over the round, its toe on it at the leg's
//! straight distance from the root (what a leg gauge measures), and the bead lies on the face
//! and the round up to it (the pin's `carried_beads`).
//!
//! Where the face ends along the leg is the closed-form room ([`crate::room`]); the round is
//! a cylinder face of the part tangent to the face's plane there, its axis along the joint
//! and turning away from the bead, read from its surface exactly; the toe is where the
//! circle meets the leg's circle about the root, in closed form (the pin halves for both).
//! That the round's face holds the arc from the face's end to the toe all along the joint is
//! read at the pin's stations (its `ROUND_STEPS` steps of the arc at each of its
//! `TOE_PIECES + 1` roots), recorded sampled, owed [`Owed::CarriedRoundSampled`]. The bead's
//! face is the chord between the toes, proved clear of each face and round over its whole
//! length ([`chord_clear`], exact: a line against a half-plane and a circle). The bead is
//! the section extruded along the joint: its walls on the round are exact cylinders. A weld
//! in spans (intermittent) is read over its spans only and built one extrusion per span, the
//! spans apart along the joint, joined as one body ([`scx_brep::compound`]; the pin unions
//! its per-span bodies).

use scx_bodyq::face_contains;
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, FaceId, PartError, compound};
use scx_curve::Curve;
use scx_make::{Defect, MakeError, Span, extrude};
use scx_num::budget::Budget;
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::EFF_ZERO_RAD;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

use crate::bead::{Bead, BeadFaces};
use crate::error::{BeadDefect, BeadError};
use crate::onward::of_bodyq;
use crate::room::{Strip, room};

/// How many steps of its angle the round under a carried toe is read at, at each root (the
/// pin's `ROUND_STEPS`): a check's density, not derived from the faces.
const ROUND_STEPS: u32 = 8;

/// How many pieces the joint is read in, its ends included as roots (the pin's
/// `TOE_PIECES`).
const TOE_PIECES: u32 = 32;

/// The round a carried toe lies on, in the section's plane, as offsets from the root.
#[derive(Debug, Clone, Copy)]
struct Round {
    /// Where the round leaves the flat face.
    from: Vec3,
    /// The round's centre.
    centre: Vec3,
    /// Its radius.
    radius: f64,
}

/// One toe of a carried bead: its offset from the root in the section's plane, and the round
/// it lies on where it runs over one.
#[derive(Debug, Clone, Copy)]
struct Toe {
    at: Vec3,
    round: Option<Round>,
}

/// One side of a carried bead: its part and flat face, the unit way into the face from the
/// root square to the joint (`into`), its leg and the room on the face along `into`
/// ([`crate::room`]).
#[derive(Debug, Clone, Copy)]
pub(crate) struct CarrySide<'a> {
    pub body: &'a Brep,
    pub face: FaceId,
    pub into: Vec3,
    pub leg: f64,
    pub room: f64,
}

/// The flat bead along the straight joint from `start` along the unit `along` over `len`
/// between `sides`, over `spans` (each `[from, to]`, lengths from `start` along the joint,
/// in order and apart; `[[0, len]]` for the whole joint), a toe carried over the round its
/// flat face runs on into where its leg is past the face (the pin's `carried_beads`). Each
/// side's room is read over the spans ([`side_room`]). The round may not be the other side's
/// face on one part. `None` where the carry does not apply: a toe past its face
/// with no round tangent to it there, a leg past the round's reach, a round that does not hold
/// the arc to the toe at every station read, no toe carried, or a chord that cuts into a
/// face or a round. The parts are only read.
///
/// # Errors
///
/// [`BeadError::Exhausted`], [`BeadError::Stopped`]; [`BeadError::Defect`] for a section
/// or an extrusion that fails.
pub(crate) fn carried(
    sides: [CarrySide<'_>; 2],
    start: Point3,
    along: Vec3,
    len: f64,
    spans: &[[f64; 2]],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Bead>, BeadError> {
    let zone = cx.doc.resolution().zone().mm();
    if spans.is_empty() {
        return Ok(None);
    }
    let [s0, s1] = sides;
    // each face's way toward the bead, square to its own way in
    let toward = |u: Vec3, v: Vec3| (v - u * u.dot(v)).normalized().map(UnitVec3::as_vec);
    let (Some(m0), Some(m1)) = (toward(s0.into, s1.into), toward(s1.into, s0.into)) else {
        return Ok(None);
    };
    // the pin's roots: each span's ends and `TOE_PIECES - 1` between
    let roots: Vec<Point3> = spans
        .iter()
        .flat_map(|&[a, b]| {
            (0..=TOE_PIECES)
                .map(move |j| start + along * (a + (b - a) * f64::from(j) / f64::from(TOE_PIECES)))
        })
        .collect();
    let others = [s1.face, s0.face];
    let mut toes = Vec::with_capacity(2);
    let (mut rounds, mut sampled) = (false, false);
    for ((side, m), other) in [(s0, m0), (s1, m1)].into_iter().zip(others) {
        cx.stop.check()?;
        let one_part = core::ptr::eq(s0.body, s1.body);
        let skip: &[FaceId] = if one_part { &[other] } else { &[] };
        let road = Road {
            start,
            along,
            len,
            spans,
            zone,
        };
        let Some((t, read)) = toe(side, m, &road, skip, &roots, budget, cx)? else {
            return Ok(None);
        };
        rounds |= t.round.is_some();
        sampled |= read == Held::Sampled;
        toes.push((t, [side.into, m]));
    }
    let [(t0, frame0), (t1, frame1)] =
        <[_; 2]>::try_from(toes).map_err(|_| BeadError::Defect(BeadDefect::Frame))?;
    if !rounds {
        return Ok(None);
    }
    // the bead's face, the chord between the toes, clear of each face and round over its
    // whole length (exactly: the chord is a line, the round a circle)
    if !chord_clear([t0.at, t1.at], &t0, frame0, zone)
        || !chord_clear([t0.at, t1.at], &t1, frame1, zone)
    {
        return Ok(None);
    }
    if sampled {
        // a round's face held the arc to the toe only at the stations read
        cx.scratch.owe(Owed::CarriedRoundSampled, None);
    }
    build([t0, t1], start, along, s0.into, spans, cx, budget).map(Some)
}

/// The room on `face` of `body` for the leg `leg` along the unit `into` from the straight
/// joint from `start` along the unit `along` over `spans` (as [`carried`]'s: the least of each span's strip; the pin
/// finds where the face ends at its roots in the spans only) (the planar bead's,
/// [`crate::room`] over the face and, where the leg is past it, the faces a toe runs on onto
/// past a split, [`crate::onward`]): the face's edges along the joint (within the zone of
/// its line at both ends) are the joint's own.
///
/// # Errors
///
/// Those of [`crate::room::room`] and [`crate::onward::onward`].
pub(crate) fn side_room(
    body: &Brep,
    face: FaceId,
    (start, along): (Point3, Vec3),
    spans: &[[f64; 2]],
    (into, leg): (Vec3, f64),
    legs: [Length; 2],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<f64, BeadError> {
    let res = cx.doc.resolution();
    let zone = res.zone().mm();
    let Some(f) = body.face(face) else {
        return Err(BeadError::Defect(BeadDefect::Frame));
    };
    let off = |p: Point3| {
        let rel = p - start;
        (rel - along * rel.dot(along)).length()
    };
    let chain: Vec<EdgeId> = f
        .uses()
        .filter_map(|u| match u.edge().shape() {
            EdgeShape::Curve { curve, interval } => {
                let [p, q] = [interval.min(), interval.max()].map(|t| curve.point(t));
                (curve.line_within(*interval, res.approx().mm()).is_some()
                    && off(p) <= zone
                    && off(q) <= zone)
                    .then(|| u.edge().id())
            }
            EdgeShape::Collapsed => None,
        })
        .collect();
    let strips: Vec<Strip> = spans
        .iter()
        .map(|&[a, b]| Strip {
            start: start + along * a,
            along,
            into,
            len: b - a,
            zone,
            slack: crate::corner::slack(legs.map(Length::mm)),
            approx: res.approx().mm(),
        })
        .collect();
    let least = |faces: &[scx_brep::Face<'_>], budget: &mut Budget| {
        strips.iter().try_fold(f64::INFINITY, |most, strip| {
            room(faces, &chain, strip, &[], budget).map(|r| most.min(r))
        })
    };
    let mut space = least(&[f], budget)?;
    if leg > space + zone {
        let onward = crate::onward::onward(body, face, budget, cx.stop)?;
        if !onward.is_empty() {
            let faces: Vec<_> = core::iter::once(f)
                .chain(onward.iter().filter_map(|&g| body.face(g)))
                .collect();
            space = least(&faces, budget)?;
        }
    }
    Ok(space)
}

/// The joint a carried bead runs along: from `start` along the unit `along` over `len`,
/// the bead over `spans` of it ([`carried`]'s), read to the resolution's `zone`.
#[derive(Debug, Clone, Copy)]
struct Road<'a> {
    start: Point3,
    along: Vec3,
    len: f64,
    spans: &'a [[f64; 2]],
    zone: f64,
}

/// How a round's face was found to hold the band a carried toe's leg lies on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Held {
    /// No round: the toe is on its flat face.
    Flat,
    /// In closed form ([`band_held`]).
    Proved,
    /// At the pin's stations, owed [`Owed::CarriedRoundSampled`].
    Sampled,
}

/// The toe of `side` (its face leaving the root along `side.into` with the bead toward the
/// unit `m`): on the face at the leg where the leg is within the room, else carried over the
/// round the face runs on into where it ends (the pin's `carried_toe` and `round_toe`): a
/// cylinder face of the part, none of `skip`, its axis along the joint, tangent to the
/// face's plane where the face ends and turning away from the bead, holding the band of its
/// surface from there to the toe along the whole joint ([`band_held`] in closed form; else
/// read at the pin's stations). With how the band was found held; `None` where it is
/// neither.
fn toe(
    side: CarrySide<'_>,
    m: Vec3,
    road: &Road<'_>,
    skip: &[FaceId],
    roots: &[Point3],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<(Toe, Held)>, BeadError> {
    let (u, leg, a) = (side.into, side.leg, side.room);
    let Road { along, zone, .. } = *road;
    if leg <= a + zone {
        let toe = Toe {
            at: u * leg,
            round: None,
        };
        return Ok(Some((toe, Held::Flat)));
    }
    // the face must run some way before it ends (the pin's `is_radius_supported`)
    if a <= zone {
        return Ok(None);
    }
    let end = road.start + along * (0.5 * road.len) + u * a;
    for g in side.body.faces() {
        budget.charge(1)?;
        if g.id() == side.face || skip.contains(&g.id()) {
            continue;
        }
        let Surface::Cylinder(c) = g.surface() else {
            continue;
        };
        let axis = c.frame().z().as_vec();
        let radius = c.radius().mm();
        if axis.cross(along).length() > EFF_ZERO_RAD {
            continue;
        }
        // the axis's offset from the face's end, square to the joint: along -m by the
        // radius (tangent to the face, turning away from the bead)
        let d = c.frame().origin() - end;
        let off = d - along * d.dot(along);
        if off.dot(u).abs() > zone || (off.dot(m) + radius).abs() > zone {
            continue;
        }
        let round = Round {
            from: u * a,
            centre: u * a - m * radius,
            radius,
        };
        let Some(turn) = turn_at(a, radius, leg) else {
            return Ok(None);
        };
        let at = |phi: f64| {
            let (s, co) = fmath::sin_cos(phi);
            u * a + (m * (co - 1.0) + u * s) * radius
        };
        let held = match band_held(side.body, g.id(), &round, [u, m], turn, road, budget, cx)? {
            Some(true) => Held::Proved,
            Some(false) => continue,
            None => {
                // the round's trim is not one closed form reads: the arc from the face's end
                // to the toe read at the pin's stations (`round_toe`'s ROUND_STEPS at each of
                // its roots), recorded owed by the caller
                let mut on = true;
                'read: for step in 0..=ROUND_STEPS {
                    let phi = turn * f64::from(step) / f64::from(ROUND_STEPS);
                    for &root in roots {
                        cx.stop.check()?;
                        let p = root + at(phi);
                        if !face_contains(side.body, g.id(), p, budget, cx.stop)
                            .map_err(of_bodyq)?
                        {
                            on = false;
                            break 'read;
                        }
                    }
                }
                if !on {
                    continue;
                }
                Held::Sampled
            }
        };
        let toe = Toe {
            at: at(turn),
            round: Some(round),
        };
        return Ok(Some((toe, held)));
    }
    Ok(None)
}

/// Whether face `g` of `body` (a cylinder about `round`'s centre along the joint) holds the
/// band of its surface from where the flat face leaves it (angle 0) round to `turn`, over
/// each of the road's spans, in closed form: `Some` where every edge of `g` is a line along
/// the axis or a circle square to it (a round's trim), so a span's band is crossed by an
/// edge exactly when a line's angle lies inside `(0, turn)` over the span, or a circle's
/// plane inside the span's length; with no edge crossing it, a span's band lies wholly in or
/// wholly out of the face, read at its middle (`face_contains`). An edge on a band's own rim
/// (the tangent line at angle 0, a circle at a span's ends) does not cross it, nor does one
/// between spans. `None` where an edge is of another kind, or a circle lies inside a span's
/// length (its arc's angles not read here): the caller reads the band at stations.
#[allow(clippy::too_many_arguments)]
fn band_held(
    body: &Brep,
    g: FaceId,
    round: &Round,
    [u, m]: [Vec3; 2],
    turn: f64,
    road: &Road<'_>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<bool>, BeadError> {
    let Road {
        start,
        along,
        spans,
        zone,
        ..
    } = *road;
    let Some(face) = body.face(g) else {
        return Ok(None);
    };
    // the angle about the round's centre from the face's end, and the place along the joint
    let angle = |p: Point3| {
        let rel = p - start;
        let w = rel - along * rel.dot(along) - round.centre;
        fmath::atan2(w.dot(u), w.dot(m))
    };
    let place = |p: Point3| (p - start).dot(along);
    let slack = zone / round.radius;
    for e in face.uses() {
        budget.charge(1)?;
        let edge = e.edge();
        // a seam is no trim
        if edge.uses().filter(|o| o.face().id() == g).count() > 1 {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        let [p, q] = [interval.min(), interval.max()].map(|t| curve.point(t));
        match curve {
            Curve::Line(l)
                if l.direction().cross(along).length() <= EFF_ZERO_RAD * l.direction().length() =>
            {
                let theta = angle(p);
                let (lo, hi) = (place(p).min(place(q)), place(p).max(place(q)));
                let over = spans.iter().any(|&[a, b]| hi > a + zone && lo < b - zone);
                if theta > slack && theta < turn - slack && over {
                    return Ok(Some(false));
                }
            }
            Curve::Circle(c) if c.frame().z().as_vec().cross(along).length() <= EFF_ZERO_RAD => {
                let at = place(c.frame().origin());
                if spans.iter().any(|&[a, b]| at > a + zone && at < b - zone) {
                    return Ok(None);
                }
            }
            _ => return Ok(None),
        }
    }
    let (s, co) = fmath::sin_cos(0.5 * turn);
    let across = round.from + (m * (co - 1.0) + u * s) * round.radius;
    for &[a, b] in spans {
        let middle = start + along * (0.5 * (a + b)) + across;
        if !face_contains(body, g, middle, budget, cx.stop).map_err(of_bodyq)? {
            return Ok(Some(false));
        }
    }
    Ok(Some(true))
}

/// The angle round a circle of `radius`, tangent at its start to a face `a` from the root
/// and turning away from the bead, at which the point lies `leg` from the root (closed form
/// of the pin's 100 halvings): `|P(phi)|^2 = a^2 + 2 a r sin(phi) + 2 r^2 (1 - cos(phi))`,
/// which grows with `phi` up to the circle's far side from the root,
/// `pi - atan2(a, r)`. `None` where `leg` is past that reach or not past `a`.
fn turn_at(a: f64, radius: f64, leg: f64) -> Option<f64> {
    if !(leg > a && radius > 0.0) {
        return None;
    }
    // 2 a r sin(phi) - 2 r^2 cos(phi) = leg^2 - a^2 - 2 r^2: R sin(phi - delta) = k
    let reach = 2.0 * radius * fmath::hypot(a, radius);
    let delta = fmath::atan2(radius, a);
    let k = leg * leg - a * a - 2.0 * radius * radius;
    let s = k / reach;
    if s.is_nan() || s.abs() > 1.0 {
        return None;
    }
    let turn = delta + fmath::asin(s);
    (turn > 0.0).then_some(turn)
}

/// Whether the chord `[p0, p1]` (offsets from the root in the section's plane) stays clear
/// of the part under `toe`, its face leaving the root along `u` with the bead on the side of
/// `m`: on the bead's side of the flat strip (within `tol`) wherever it is over the strip,
/// and outside the round's circle (by `tol`) wherever it is past where the round leaves the
/// face (the pin's `chord_clear`). Exact over the whole chord: the strip's side is linear
/// along it, the circle's inside quadratic.
fn chord_clear([p0, p1]: [Vec3; 2], toe: &Toe, [u, m]: [Vec3; 2], tol: f64) -> bool {
    let chord = p1 - p0;
    // how far past where the round leaves the face a point of the chord is, along u:
    // `past_start + past_rate * t` at `t` (0 at p0, 1 at p1); over the strip where <= 0
    let (past_start, past_rate) = match toe.round {
        Some(round) => (p0.dot(u) - round.from.dot(u), chord.dot(u)),
        None => (-1.0, 0.0),
    };
    // where it crosses from strip to round inside the chord (a rate of 0 crosses nowhere)
    let cross = Some(-past_start / past_rate).filter(|&t| t > 0.0 && t < 1.0);
    // the strip's side is linear along the chord: its least over the strip is at an end
    for t in [0.0, 1.0].into_iter().chain(cross) {
        if past_start + past_rate * t <= 0.0 && (p0 + chord * t).dot(m) < -tol {
            return false;
        }
    }
    let Some(round) = toe.round else {
        return true;
    };
    // inside the circle shrunk by tol where |p0 - centre + t chord|^2 < (radius - tol)^2: a
    // quadratic in t, below 0 between its two roots
    let inner = round.radius - tol;
    let offset = p0 - round.centre;
    let square = chord.dot(chord);
    if inner <= 0.0 || square <= 0.0 {
        return true;
    }
    let linear = 2.0 * offset.dot(chord);
    let constant = offset.dot(offset) - inner * inner;
    let discriminant = linear * linear - 4.0 * square * constant;
    if discriminant <= 0.0 {
        return true;
    }
    let spread = discriminant.sqrt();
    let mut lo = ((-linear - spread) / (2.0 * square)).max(0.0);
    let mut hi = ((-linear + spread) / (2.0 * square)).min(1.0);
    // and past where the round leaves the face
    if past_rate > 0.0 {
        lo = lo.max(-past_start / past_rate);
    } else if past_rate < 0.0 {
        hi = hi.min(-past_start / past_rate);
    } else if past_start <= 0.0 {
        return true;
    }
    lo >= hi
}

/// The carried bead's section (the root, each leg's strip and round, the chord between the
/// toes) extruded along the joint from `start` over each of `spans` ([`carried`]'s), in the
/// frame of the first side's way in `x`, as the planar bead's ([`crate::bead`]'s `build`).
/// Several spans are apart along the joint (those that meet were merged,
/// [`crate::BeadRun::new`]), so their extrusions are joined as they are
/// ([`scx_brep::compound`]), each span's faces in order: its sides and crown, its two ends.
fn build(
    toes: [Toe; 2],
    start: Point3,
    along: Vec3,
    x: Vec3,
    spans: &[[f64; 2]],
    cx: &mut Cx<'_>,
    budget: &Budget,
) -> Result<Bead, BeadError> {
    let defect = BeadError::Defect;
    let frame = Frame::new(start, along, x).ok_or_else(|| defect(BeadDefect::Frame))?;
    let (fx, fy) = (frame.x().as_vec(), frame.y().as_vec());
    let flat = |v: Vec3| Point2::new(v.dot(fx), v.dot(fy));
    let p0 = Point2::new(0.0, 0.0);
    // the arc's sense from its start at the face's end, where it leaves along `u`
    let sense = |round: &Round, u: Vec3| {
        let (c, s) = (flat(round.centre), flat(round.from));
        let r = s - c;
        let w = flat(u);
        if r.x * w.y - r.y * w.x > 0.0 {
            Sense::Forward
        } else {
            Sense::Reversed
        }
    };
    let [t0, t1] = toes;
    let mut outer = Vec::with_capacity(5);
    let mut first = 0;
    if let Some(r) = t0.round {
        outer.push(Segment::line(p0, flat(r.from)));
        outer.push(Segment::arc(
            flat(r.centre),
            flat(r.from),
            flat(t0.at),
            sense(&r, r.from),
        ));
        first += 2;
    } else {
        outer.push(Segment::line(p0, flat(t0.at)));
        first += 1;
    }
    outer.push(Segment::line(flat(t0.at), flat(t1.at)));
    match t1.round {
        Some(r) => {
            let back = match sense(&r, r.from) {
                Sense::Forward => Sense::Reversed,
                Sense::Reversed => Sense::Forward,
            };
            outer.push(Segment::arc(
                flat(r.centre),
                flat(t1.at),
                flat(r.from),
                back,
            ));
            outer.push(Segment::line(flat(r.from), p0));
        }
        None => outer.push(Segment::line(flat(t1.at), p0)),
    }
    let count = outer.len();
    let region = Region::new(outer, Vec::new(), cx.doc.resolution())
        .map_err(|e| defect(BeadDefect::Section(e)))?;
    let mut bodies = Vec::with_capacity(spans.len());
    let mut faces = BeadFaces {
        crowns: Vec::new(),
        sides: [Vec::new(), Vec::new()],
        ends: Vec::new(),
    };
    for &[a, b] in spans {
        let made = extrude(
            &region,
            &frame,
            Span::new(Length::from_mm(a), Length::from_mm(b)),
            cx,
        )
        .map_err(|e| defect(BeadDefect::Build(e)))?;
        let walls = made
            .faces
            .walls
            .first()
            .filter(|w| w.len() == count)
            .ok_or_else(|| defect(BeadDefect::Frame))?;
        let own = BeadFaces {
            crowns: walls.get(first).into_iter().copied().collect(),
            sides: [
                walls.get(..first).unwrap_or_default().to_vec(),
                walls.get(first + 1..).unwrap_or_default().to_vec(),
            ],
            ends: vec![made.faces.start, made.faces.end],
        };
        bodies.push((made.body, own));
    }
    let body = if bodies.len() == 1 {
        let (body, own) = bodies.pop().ok_or_else(|| defect(BeadDefect::Frame))?;
        faces = own;
        body
    } else {
        let refs: Vec<&Brep> = bodies.iter().map(|(b, _)| b).collect();
        let (joined, maps) = compound(&refs, cx.doc).map_err(|e| defect(joined_defect(e)))?;
        for ((_, own), map) in bodies.iter().zip(&maps) {
            let moved = |ids: &[FaceId]| -> Result<Vec<FaceId>, BeadError> {
                ids.iter()
                    .map(|&f| map.face(f).ok_or_else(|| defect(BeadDefect::Frame)))
                    .collect()
            };
            faces.crowns.extend(moved(&own.crowns)?);
            for (all, mine) in faces.sides.iter_mut().zip(&own.sides) {
                all.extend(moved(mine)?);
            }
            faces.ends.extend(moved(&own.ends)?);
        }
        joined
    };
    Ok(Bead {
        done: Done::new(body, Changes::default(), Report::empty(budget.used())),
        faces,
        section: None,
    })
}

/// The defect of joining a carried bead's spans ([`scx_brep::compound`]): a table run out,
/// or the joined body not finishing (the spans are apart, so it finishes).
fn joined_defect(e: PartError) -> BeadDefect {
    BeadDefect::Build(match e {
        PartError::TableFull(t) => MakeError::Full(t),
        PartError::Unfinished(u) => MakeError::Defect(Defect::Finish(u.cause)),
        // compound neither picks a region nor removes material around one
        _ => MakeError::Defect(Defect::NoSolid),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The toe's angle puts it the leg from the root, and on the circle's rising side.
    #[test]
    fn the_turn_puts_the_toe_the_leg_from_the_root() {
        let (a, r) = (5.0, 3.0);
        for leg in [5.5, 6.0, 7.0, 8.0] {
            let turn = turn_at(a, r, leg).unwrap();
            let (s, c) = fmath::sin_cos(turn);
            let (x, y) = (a + r * s, r * (c - 1.0));
            assert!((fmath::hypot(x, y) - leg).abs() <= 1e-12, "{leg}: {turn}");
            assert!(turn > 0.0 && turn <= core::f64::consts::PI - fmath::atan2(a, r));
        }
        // past the circle's far side from the root: the reach there
        let (s, c) = fmath::sin_cos(core::f64::consts::PI - fmath::atan2(a, r));
        let most = fmath::hypot(a + r * s, r * (c - 1.0));
        assert!(turn_at(a, r, most + 1e-6).is_none());
        assert!(turn_at(a, r, 4.0).is_none());
    }
}
