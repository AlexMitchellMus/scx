// Written for solidcorex. Apache-2.0.
//! Blends that end where two rounds touch, the wall between them narrowed to nothing (row
//! `PF10807`): the line they touch along opened to a strip of the wall of no width, the blend
//! run once on that body, and the strip sewn up again.
//!
//! Two shelves stand out of a column, the inner edges on both sides of the gap between them
//! rounded until the two rounds touch: along the **touch line** they run smoothly into each
//! other, and the column's wall `W`, which each is tangent to, has no width between them. Each
//! shelf's side wall `S` closes to a cusp at the line's end `P`: its edge with the round (the
//! rim) leaves `P` along its edge with `W` (the upright). At `P` meet the two rims, the two
//! uprights, the touch line and, where `W` is two faces there (one a level), the smooth edge
//! between them: six edges, or five.
//!
//! Where the rounds stay apart, however little, each upright ends at a vertex of its own of
//! three edges, and a blend along the rim ends on `W` carried on past the upright. The body
//! with the rounds touching is the limit of those, and here it is written as one: the touch
//! line becomes an edge a round and, between the two faces of `W`, a middle one, all on one
//! curve, and `P` a vertex a side. The strips of `W` between them are slits of its faces, out
//! along one edge and back along the next. So each chain ends as it does beside a strip of any
//! width, both in one pass, and neither goes first.
//!
//! **What is planned** ([`line`]), from the topology alone and before any blend: the edges at
//! `P` are these and no others, the touch line and the edge between `W`'s faces are smooth,
//! the rims convex, the uprights concave, one of the rims asked, and at `P` itself the wall and the
//! rounds have one tangent plane that both shelves' sides cross, each rim leaving `P` the way its
//! upright does ([`closes`]; the edges' characters are read at their middles, which says nothing
//! of `P`). No width or size is compared. The line's other end
//! is opened too where it is such a point, and stays one vertex, a slit's tip, where it is not.
//!
//! **Nothing is read off the strip.** It holds no point or number of its own: its edges are
//! the touch line, its vertices `P`, and its images on `W` are the touch line's, fitted there
//! under the operation's proofs. The blend is told one thing of it, the pairs of vertices the
//! opening made of one ([`crate::BlendOptions`]'s `opened`): the new ones made at a pair stay
//! two, where the blend takes new vertices at one point for one elsewhere, and are refused where a
//! third vertex's comes within reach of either. The mark goes with the options
//! through every step; one that lost it would make the two one, the wall's loops would meet in it,
//! and the body would not finish.
//!
//! **Sewing** ([`sew`]). What the blend leaves of the edges are parts of the one curve. Between
//! any two of the ends, the edges still there are zipped, two neighbours to one, which takes
//! the strip between them; where a chain has taken its round's edge, what is left lies between
//! `W` and what stands on the other side. The opened body never leaves this module's callers:
//! a refusal that would name a part of the strip, or a strip that cannot be opened or sewn, is
//! [`InsertError::TouchLine`] with `P` as the caller has it.
//!
//! perf: every blend counts the edges at its asked edges' ends; only at five or six is their
//! order read, only in that order their convexity, and only with that the faces at `P`. A body opened fits the line's image on
//! `W`, two or four times.

use std::sync::Arc;

use scx_brep::op::{Cx, Done};
use scx_brep::pcurve::{FitCause, Given, PcurveWriteError};
use scx_brep::{
    Brep, Changes, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, Entity, FaceId, FaceRecord,
    Located, Locus, LoopRecord, Origin, UseGeom, VertexId, VertexRecord,
};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Recorded;
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::SurfaceError;

use crate::plan::{Bend, BlendAsk, Character, character};
use crate::{Blended, InsertError, PlanError};

/// What stands on one side of the touch line at its end `P` (module docs).
#[derive(Debug, Clone, Copy)]
struct Side {
    rim: EdgeId,
    upright: EdgeId,
    /// The shelf's side, between the two.
    side: FaceId,
    /// `W`'s face there.
    wall: FaceId,
    round: FaceId,
}

/// An end `P` of a touch line.
#[derive(Debug, Clone, Copy)]
struct Cusp {
    at: VertexId,
    touch: EdgeId,
    /// The edge between `W`'s two faces, where it is two.
    seam: Option<EdgeId>,
    sides: [Side; 2],
}

/// A touch line to open: its ends at the line's start and end, one at least a cusp.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Line {
    /// The cusp it was found at, and its point.
    at: (VertexId, Point3),
    touch: EdgeId,
    ends: [Option<Cusp>; 2],
}

/// A body with a touch line opened.
#[derive(Debug)]
pub(crate) struct Opened {
    pub(crate) body: Brep,
    changes: Changes,
    curve: Curve,
    /// The line's edges, from one round across `W` to the other.
    layers: Vec<EdgeId>,
    /// Every edge and vertex the opening made.
    split: Vec<Entity>,
    /// The vertices at each end opened, two by two: their new ones stay two.
    pub(crate) pairs: Vec<[VertexId; 2]>,
    refused: InsertError,
}

/// The two faces of an open edge between two; `None` for any other edge.
fn faces(body: &Brep, e: EdgeId) -> Option<[FaceId; 2]> {
    let edge = body.edge(e)?;
    if edge.start().id() == edge.end().id() {
        return None;
    }
    let on: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
    match on[..] {
        [f, g] if f != g => Some([f, g]),
        _ => None,
    }
}

fn across([a, b]: [FaceId; 2], from: FaceId) -> Option<FaceId> {
    if a == from {
        Some(b)
    } else if b == from {
        Some(a)
    } else {
        None
    }
}

/// The first touch line an asked edge ends on in a cusp (module docs, "What is planned").
///
/// # Errors
///
/// A spent budget and a stop.
pub(crate) fn line(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Line>, InsertError> {
    for ask in asks {
        for &rim in &ask.edges {
            let Some(edge) = body.edge(rim) else {
                continue;
            };
            for v in [edge.start().id(), edge.end().id()] {
                let size = ask.size.scale().mm();
                let Some(point) = body.vertex(v).map(scx_brep::Vertex::point) else {
                    continue;
                };
                let Some(near) = cusp(body, v, rim, size, budget, stop)? else {
                    continue;
                };
                let Some(touch) = body.edge(near.touch) else {
                    continue;
                };
                let from_start = touch.start().id() == v;
                let far = if from_start {
                    touch.end()
                } else {
                    touch.start()
                }
                .id();
                // the other end, from the rim there of the same round, opened where it is a
                // cusp of the same faces
                let [Side { round, .. }, _] = near.sides;
                let mut other = None;
                for x in body
                    .vertex(far)
                    .into_iter()
                    .flat_map(scx_brep::Vertex::edges)
                {
                    if x.id() != near.touch
                        && x.fins().any(|f| f.face == round)
                        && let Some(c) = cusp(body, far, x.id(), size, budget, stop)?
                        && c.touch == near.touch
                        && c.seam.is_some() == near.seam.is_some()
                        && (c.sides.iter().zip(&near.sides))
                            .all(|(a, b)| a.wall == b.wall && a.round == b.round)
                    {
                        other = Some(c);
                    }
                }
                let ends = if from_start {
                    [Some(near), other]
                } else {
                    [other, Some(near)]
                };
                return Ok(Some(Line {
                    at: (v, point),
                    touch: near.touch,
                    ends,
                }));
            }
        }
    }
    Ok(None)
}

/// The cusp at `v` of the rim `rim`, a blend of `size` asked.
fn cusp(
    body: &Brep,
    v: VertexId,
    rim: EdgeId,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Cusp>, InsertError> {
    let is = |e: EdgeId, want: Character, budget: &mut Budget| match character(
        body, e, size, budget, stop,
    ) {
        Ok(c) => Ok(c == want),
        Err(PlanError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
        Err(PlanError::Stopped) => Err(InsertError::Stopped),
        // an edge whose convexity does not read is left as it is
        Err(_) => Ok(false),
    };
    // the ring of edges reads as a cusp's from either face of the rim, the shelf's side or the
    // round: what the edges are tells which
    'ring: for c in shapes(body, v, rim) {
        for s in c.sides {
            if !is(s.rim, Character::Sharp(Bend::Convex), budget)?
                || !is(s.upright, Character::Sharp(Bend::Concave), budget)?
            {
                continue 'ring;
            }
        }
        for e in [Some(c.touch), c.seam].into_iter().flatten() {
            if !is(e, Character::Smooth, budget)? {
                continue 'ring;
            }
        }
        // an edge's character is its middle's: at `v` the faces are read
        if closes(body, &c, budget, stop)? {
            return Ok(Some(c));
        }
    }
    Ok(None)
}

/// A face read at a point: its outward normal there, and how far that can be from its normal at a
/// point of the face `off` away, to first order, for the `off` it was read with.
#[derive(Debug, Clone, Copy)]
struct Facing {
    out: Vec3,
    swing: f64,
}

/// Face `f` at the vertex point `p`, which the body has within `reach` of it; `None` where it does
/// not read.
fn facing(
    body: &Brep,
    f: FaceId,
    p: Point3,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Facing>, InsertError> {
    const ABOVE: [Approach; 2] = [Approach::Above; 2];
    crate::insert::spend(budget, stop)?;
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    let s = face.surface();
    let foot = match s.invert(p, None, None, budget, stop) {
        Ok(i) => i.foot().at,
        Err(SurfaceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
        Err(SurfaceError::Stopped) => return Err(InsertError::Stopped),
        Err(_) => return Ok(None),
    };
    Ok((|| {
        let natural = s.normal(foot, ABOVE)?.as_vec();
        let [a, b] = s.principal_curvatures(foot, ABOVE)?;
        let off = reach + (s.point(foot) - p).length();
        let swing = off * a.abs().max(b.abs());
        swing.is_finite().then_some(Facing {
            out: crate::chain::outward(body, f, natural)?,
            swing,
        })
    })())
}

/// Whether both shelves' sides close to nothing at `c`'s vertex `P`, read there and not at the
/// middles of the edges: the wall and the two rounds have one tangent plane at `P` and each side
/// crosses it, so that a side's two edges, the cuts of that side with a round and with the wall,
/// leave `P` along one line, that in which the side cuts the plane; and they leave it one way.
///
/// The body has `P` within its record and the zone of the line the faces touch along, so their
/// normals read at `P` may differ by what each turns over that distance, and by rounding. More than
/// that is a corner, and a face or an edge that does not read there is no cusp.
fn closes(body: &Brep, c: &Cusp, budget: &mut Budget, stop: &Stop) -> Result<bool, InsertError> {
    let Some(vertex) = body.vertex(c.at) else {
        return Ok(false);
    };
    let p = vertex.point();
    let record = |r: Option<&Recorded>| r.map_or(0.0, |r| r.acc.length().mm());
    let on = body.edge(c.touch).and_then(scx_brep::Edge::accuracy);
    let reach = body.resolution().zone().mm() + record(vertex.accuracy()).max(record(on));
    let mut read = |f: FaceId| facing(body, f, p, reach, budget, stop);
    let [a, b] = c.sides;
    let (Some(ra), Some(rb)) = (read(a.round)?, read(b.round)?) else {
        return Ok(false);
    };
    let one = |x: Facing, y: Facing| {
        x.out.dot(y.out) > 0.0
            && x.out.cross(y.out).length() <= crate::chain::ROUNDING + x.swing + y.swing
    };
    if !one(ra, rb) {
        return Ok(false);
    }
    for (s, round) in [(a, ra), (b, rb)] {
        let (Some(wall), Some(side)) = (read(s.wall)?, read(s.side)?) else {
            return Ok(false);
        };
        let crosses = |x: Facing| {
            x.out.cross(side.out).length() > fmath::sin(PARALLEL_ANGLE_RAD) + x.swing + side.swing
        };
        let leaving = |e: EdgeId| crate::runout::leaving(body, e, c.at);
        let (Some(rim), Some(upright)) = (leaving(s.rim), leaving(s.upright)) else {
            return Ok(false);
        };
        if !(one(round, wall) && crosses(round) && crosses(wall) && rim.dot(upright) > 0.0) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The edges at `v` in the order of a cusp's, walked round it from `rim`, the shelf's side taken
/// for one face of the rim and for the other: both may fit.
fn shapes(body: &Brep, v: VertexId, rim: EdgeId) -> Vec<Cusp> {
    faces(body, rim).map_or_default(|[a, b]| {
        [(a, b), (b, a)]
            .into_iter()
            .filter_map(|from| shape(body, v, rim, from))
            .collect()
    })
}

/// [`shapes`] with `side` the shelf's side at the rim, `round` its round.
fn shape(body: &Brep, v: VertexId, rim: EdgeId, (side, round): (FaceId, FaceId)) -> Option<Cusp> {
    let vertex = body.vertex(v)?;
    let count = vertex.edges().count();
    if !(5..=6).contains(&count) {
        return None;
    }
    let star: Vec<(EdgeId, [FaceId; 2])> = vertex
        .edges()
        .map(|e| Some((e.id(), faces(body, e.id())?)))
        .collect::<Option<_>>()?;
    // the one other edge of `face` at the vertex, and the face past it
    let past = |face: FaceId, from: EdgeId| -> Option<(EdgeId, FaceId)> {
        let mut on = star.iter().filter(|(e, f)| *e != from && f.contains(&face));
        let &(e, f) = on.next()?;
        on.next().is_none().then_some((e, across(f, face)?))
    };
    let (upright, wall) = past(side, rim)?;
    let (touch, round2) = past(round, rim)?;
    let (rim2, side2) = past(round2, touch)?;
    let (upright2, wall2) = past(side2, rim2)?;
    let seam = if wall == wall2 {
        None
    } else {
        let (seam, to) = past(wall, upright)?;
        if to != wall2 {
            return None;
        }
        Some(seam)
    };
    let mut all = vec![rim, upright, touch, rim2, upright2];
    all.extend(seam);
    all.sort_unstable();
    all.dedup();
    (all.len() == count && side != side2).then_some(Cusp {
        at: v,
        touch,
        seam,
        sides: [
            Side {
                rim,
                upright,
                side,
                wall,
                round,
            },
            Side {
                rim: rim2,
                upright: upright2,
                side: side2,
                wall: wall2,
                round: round2,
            },
        ],
    })
}

/// `body` with `line` opened (module docs).
///
/// # Errors
///
/// [`InsertError::TouchLine`] where the line has no image on the wall, or the opened body
/// does not finish; a spent budget and a stop.
pub(crate) fn open(
    body: &Brep,
    line: &Line,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Opened, InsertError> {
    let (vertex, at) = line.at;
    let refused = InsertError::TouchLine { vertex, at };
    let Some((mut d, curve, layers, split, pairs)) = drafted(body, line) else {
        return Err(refused);
    };
    let mut walls: Vec<FaceId> = line
        .ends
        .iter()
        .flatten()
        .flat_map(|c| c.sides.map(|s| s.wall))
        .collect();
    walls.sort_unstable();
    walls.dedup();
    for wall in walls {
        // every use the wall had keeps its image and its record
        let given: Vec<Given> = body
            .face(wall)
            .into_iter()
            .flat_map(|f| f.record().loops.iter())
            .flat_map(|l| &l.uses)
            .filter_map(|u| match &u.geom {
                UseGeom::Pcurve { curve, interval } => Some(Given {
                    edge: u.edge,
                    sense: u.sense,
                    pcurve: curve.clone(),
                    interval: *interval,
                    bound: u.bound.clone(),
                }),
                UseGeom::Point(_) => None,
            })
            .collect();
        let proofs = cx.settings.proofs;
        match d.write_pcurves_fitting_given(wall, &given, cx.doc, proofs, budget, cx.stop) {
            // a line off the wall lies on no strip of it
            Ok(fits) if fits.iter().all(|f| f.raise.is_none()) => {}
            Err(PcurveWriteError::Fit {
                cause: FitCause::Exhausted(x),
                ..
            }) => return Err(InsertError::Exhausted(x)),
            Err(PcurveWriteError::Fit {
                cause: FitCause::Stopped,
                ..
            }) => return Err(InsertError::Stopped),
            Ok(_) | Err(_) => return Err(refused),
        }
    }
    match d.finish(cx.doc) {
        Ok((body, changes)) => Ok(Opened {
            body,
            changes,
            curve,
            layers,
            split,
            pairs,
            refused,
        }),
        Err(_) => Err(refused),
    }
}

/// [`open`]'s draft, its images on the wall still to write; the line's curve, its edges in
/// order across the wall, what is new, and the vertices at each end two by two.
#[allow(clippy::type_complexity)]
fn drafted(
    body: &Brep,
    line: &Line,
) -> Option<(Draft, Curve, Vec<EdgeId>, Vec<Entity>, Vec<[VertexId; 2]>)> {
    let touch = body.edge(line.touch)?;
    let EdgeShape::Curve { curve, .. } = touch.shape() else {
        return None;
    };
    let near = line.ends.iter().flatten().next()?;
    let mut d = body.edit();
    let mut split: Vec<Entity> = Vec::new();
    // the line's edge on the second round, and the one between the wall's two faces
    let wanted = if near.seam.is_some() { 2 } else { 1 };
    let record = body.edge(line.touch)?;
    let accuracy = record.accuracy().map(|r| Arc::new(*r));
    let mut twins = Vec::with_capacity(wanted);
    for _ in 0..wanted {
        let mut ends = [record.start().id(), record.end().id()];
        for (end, cusp) in ends.iter_mut().zip(&line.ends) {
            if cusp.is_some() {
                let old = body.vertex(*end)?;
                let mut v = VertexRecord::new(old.point());
                v.accuracy = old.accuracy().map(|r| Arc::new(*r));
                let new = d.add_vertex(v).ok()?;
                d.derive(new, Origin::Vertex(*end)).ok()?;
                split.push(new.into());
                *end = new;
            }
        }
        let mut geom = EdgeGeom::new(record.shape().clone(), ends);
        geom.accuracy.clone_from(&accuracy);
        let new = d.add_edge(geom).ok()?;
        d.derive(new, Origin::Edge(line.touch)).ok()?;
        split.push(new.into());
        twins.push((new, ends));
    }
    let &(twin, twin_ends) = twins.first()?;
    let middle = twins.get(1).copied();
    let mut pairs = Vec::new();
    for (k, cusp) in line.ends.iter().enumerate() {
        let Some(c) = cusp else { continue };
        let [_, second] = c.sides;
        let to = *twin_ends.get(k)?;
        pairs.push([c.at, to]);
        if let Some(mid) = middle.and_then(|(_, ends)| ends.get(k).copied()) {
            pairs.extend([[c.at, mid], [mid, to]]);
        }
        re_end(&mut d, second.rim, c.at, to)?;
        re_end(&mut d, second.upright, c.at, to)?;
        if let (Some(seam), Some((_, ends))) = (c.seam, middle) {
            re_end(&mut d, seam, c.at, *ends.get(k)?)?;
        }
    }
    let [first, second] = near.sides;
    rename(&mut d, second.round, line.touch, twin)?;
    // each face of the wall takes its two edges of the line, a strip between them
    let strips = match middle {
        Some((middle, _)) => vec![
            (first.wall, 0, [line.touch, middle]),
            (second.wall, 1, [twin, middle]),
        ],
        None => vec![(first.wall, 0, [line.touch, twin])],
    };
    for (wall, side, pair) in strips {
        // at each cusp the wall's two edges there, the one beside `pair`'s first edge first
        let turns = line.ends.map(|c| {
            c.map(|c| {
                let own = if side == 0 { c.sides[0] } else { c.sides[1] };
                [own.upright, c.seam.unwrap_or(c.sides[1].upright)]
            })
        });
        d.edit_face(wall, |f| slit(f, pair, turns))??;
    }
    Some((
        d,
        curve.clone(),
        [Some(line.touch), middle.map(|m| m.0), Some(twin)]
            .into_iter()
            .flatten()
            .collect(),
        split,
        pairs,
    ))
}

/// Puts the two edges `pair` of the line into the loops of a wall: at the line's start and end
/// (`turns`) between the wall's two edges there, the first of them beside `pair`'s first; at an
/// end with none, from one of the pair to the other.
fn slit(f: &mut FaceRecord, pair: [EdgeId; 2], turns: [Option<[EdgeId; 2]>; 2]) -> Option<()> {
    let mut ring = Ring::of(f);
    let none = || UseGeom::Point(Point2::new(0.0, 0.0));
    let mut run: Option<[usize; 2]> = None;
    // the way each of the pair runs is the way that leaves the wall's turn as it was
    for (k, turn) in turns.iter().enumerate() {
        let Some([own, far]) = *turn else { continue };
        let (at, own_first) = ring.turn(own, far)?;
        let leaves = if k == 0 {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        let comes = match leaves {
            Sense::Forward => Sense::Reversed,
            Sense::Reversed => Sense::Forward,
        };
        // the pair's edge the wall runs out along from this end, and the one it comes back on
        let [a, b] = pair;
        let new = run.is_none();
        let [ua, ub] = run.unwrap_or_else(|| {
            let [sa, sb] = if own_first {
                [leaves, comes]
            } else {
                [comes, leaves]
            };
            [(a, sa), (b, sb)].map(|(e, sense)| ring.push(EdgeUse::new(e, sense, none())))
        });
        run = Some([ua, ub]);
        let (out, back) = if own_first { (ua, ub) } else { (ub, ua) };
        if new {
            // a slit's tip, until the other end is read
            ring.link(out, back);
        }
        if ring.sense(out)? != leaves || ring.sense(back)? != comes {
            return None;
        }
        let then = ring.next(at)?;
        ring.link(at, out);
        ring.link(back, then);
    }
    run?;
    f.loops = ring.loops();
    Some(())
}

/// A face's uses, each with the one after it.
struct Ring {
    uses: Vec<EdgeUse>,
    next: Vec<usize>,
    live: Vec<bool>,
}

impl Ring {
    fn of(f: &FaceRecord) -> Self {
        let mut ring = Self {
            uses: Vec::new(),
            next: Vec::new(),
            live: Vec::new(),
        };
        for l in &f.loops {
            let (from, n) = (ring.uses.len(), l.uses.len());
            for (i, u) in l.uses.iter().enumerate() {
                ring.uses.push(u.clone());
                ring.next.push(from + (i + 1) % n);
                ring.live.push(true);
            }
        }
        ring
    }

    fn push(&mut self, u: EdgeUse) -> usize {
        self.uses.push(u);
        self.next.push(self.uses.len() - 1);
        self.live.push(true);
        self.uses.len() - 1
    }

    fn link(&mut self, from: usize, to: usize) {
        if let Some(n) = self.next.get_mut(from) {
            *n = to;
        }
    }

    fn next(&self, i: usize) -> Option<usize> {
        self.next.get(i).copied()
    }

    fn before(&self, i: usize) -> Option<usize> {
        (0..self.next.len()).find(|&j| self.live.get(j) == Some(&true) && self.next(j) == Some(i))
    }

    fn sense(&self, i: usize) -> Option<Sense> {
        self.uses.get(i).map(|u| u.sense)
    }

    fn edge(&self, i: usize) -> Option<EdgeId> {
        self.uses.get(i).map(|u| u.edge)
    }

    /// The use of `a` that `b`'s follows, or of `b` that `a`'s follows, and whether it is `a`'s:
    /// `None` where neither does, or more than one.
    fn turn(&self, a: EdgeId, b: EdgeId) -> Option<(usize, bool)> {
        let mut found =
            (0..self.uses.len()).filter_map(|i| match (self.edge(i)?, self.edge(self.next(i)?)?) {
                (x, y) if (x, y) == (a, b) => Some((i, true)),
                (x, y) if (x, y) == (b, a) => Some((i, false)),
                _ => None,
            });
        let one = found.next()?;
        found.next().is_none().then_some(one)
    }

    /// Takes the one use of `a` and the one of `b` out, what stood before each run on into
    /// what stood after the other.
    fn zip(&mut self, a: EdgeId, b: EdgeId) -> Option<()> {
        let one = |e: EdgeId| {
            let mut i = (0..self.uses.len())
                .filter(|&i| self.live.get(i) == Some(&true) && self.edge(i) == Some(e));
            let k = i.next()?;
            i.next().is_none().then_some(k)
        };
        let (i, j) = (one(a)?, one(b)?);
        if self.sense(i)? == self.sense(j)? {
            return None;
        }
        let (pi, pj) = (self.before(i)?, self.before(j)?);
        let (ni, nj) = (self.next(i)?, self.next(j)?);
        if pi != j {
            self.link(pi, nj);
        }
        if pj != i {
            self.link(pj, ni);
        }
        for k in [i, j] {
            if let Some(l) = self.live.get_mut(k) {
                *l = false;
            }
        }
        Some(())
    }

    /// The loops, each from its first use in the order they were given.
    fn loops(&self) -> Vec<LoopRecord> {
        let mut left = self.live.clone();
        let mut out = Vec::new();
        for first in 0..left.len() {
            let mut uses = Vec::new();
            let mut i = first;
            while left.get(i) == Some(&true) {
                if let Some(l) = left.get_mut(i) {
                    *l = false;
                }
                uses.extend(self.uses.get(i).cloned());
                i = self.next(i).unwrap_or(first);
            }
            if !uses.is_empty() {
                out.push(LoopRecord::new(uses));
            }
        }
        out
    }
}

/// `edge`'s ends at `from` moved to `to`.
fn re_end(d: &mut Draft, edge: EdgeId, from: VertexId, to: VertexId) -> Option<()> {
    for end in &mut d.edge_mut(edge)?.ends {
        if *end == from {
            *end = to;
        }
    }
    Some(())
}

/// `face`'s uses of `from` made uses of `to`, on the same curve over `to`'s interval.
fn rename(d: &mut Draft, face: FaceId, from: EdgeId, to: EdgeId) -> Option<()> {
    let over = match d.edge(to)?.shape()? {
        EdgeShape::Curve { interval, .. } => *interval,
        EdgeShape::Collapsed => return None,
    };
    d.edit_face(face, |f| {
        for u in f.loops.iter_mut().flat_map(|l| &mut l.uses) {
            if u.edge == from {
                u.edge = to;
                if let UseGeom::Pcurve { interval, .. } = &mut u.geom {
                    *interval = over;
                }
            }
        }
    })
}

impl Opened {
    /// The refusal of the blend on the opened body as the caller's body has it: one that names
    /// a part of the strip, or the wall's narrowing, is the touch line's.
    pub(crate) fn named(&self, refused: InsertError) -> InsertError {
        let ours = refused
            .loci()
            .iter()
            .any(|l| matches!(l, Locus::Entity(e) if self.split.contains(e)));
        if ours
            || matches!(
                refused,
                InsertError::FaceClosesToPoint { .. } | InsertError::TouchLine { .. }
            )
        {
            self.refused.clone()
        } else {
            refused
        }
    }

    /// The blend made on the opened body, the strip sewn up (module docs), its changes told
    /// from the caller's body.
    ///
    /// # Errors
    ///
    /// [`InsertError::TouchLine`] where the blend left an edge of the line that is no part of
    /// its curve, or the sewn body does not finish.
    pub(crate) fn sew(self, built: Blended, cx: &Cx<'_>) -> Result<Blended, InsertError> {
        let Blended {
            done,
            made,
            corners,
            ends: _,
        } = built;
        let sewn = self.sewn(&done.body).and_then(|d| d.finish(cx.doc).ok());
        let Some((body, more)) = sewn else {
            return Err(self.refused);
        };
        let report = crate::insert::reported(&body, done.report.work);
        let corners = crate::made_corner::traced(corners, &self.changes);
        let changes = done.changes.then(more, &body, |o| o);
        let changes = self.changes.then(changes, &body, |o| o);
        Ok(Blended::new(
            Done::new(body, changes, report),
            made,
            corners,
        ))
    }

    fn sewn(&self, body: &Brep) -> Option<Draft> {
        let within = body.resolution().approx().mm();
        let one = |s: f64, t: f64| (self.curve.point(s) - self.curve.point(t)).length() <= within;
        let mut over = Vec::with_capacity(self.layers.len());
        let mut breaks: Vec<f64> = Vec::new();
        for &e in &self.layers {
            let EdgeShape::Curve { curve, interval } = body.edge(e)?.shape() else {
                return None;
            };
            if *curve != self.curve {
                return None;
            }
            over.push(*interval);
            breaks.extend([interval.min(), interval.max()]);
        }
        breaks.sort_by(f64::total_cmp);
        // ends at one point are one end
        breaks.dedup_by(|b, a| one(*a, *b));
        let mut d = body.edit();
        // each layer's piece between two breaks that follow each other
        let mut pieces: Vec<Vec<Option<EdgeId>>> = Vec::with_capacity(over.len());
        for (&e, x) in self.layers.iter().zip(&over) {
            let mut row = Vec::with_capacity(breaks.len());
            let mut rest = e;
            for w in breaks.windows(2) {
                let &[lo, hi] = w else { return None };
                let inside = |t: f64| t > x.min() && t < x.max();
                let (starts, stops) = (one(lo, x.min()), one(hi, x.max()));
                if !(starts || inside(lo)) || !(stops || inside(hi)) {
                    row.push(None);
                    continue;
                }
                row.push(Some(rest));
                if !stops {
                    rest = d.split_edge(rest, hi).ok()?.1;
                }
            }
            pieces.push(row);
        }
        // the ends at one break are one vertex, the caller's own where one is there
        for k in 0..breaks.len() {
            let mut at: Vec<VertexId> = Vec::new();
            for row in &pieces {
                let after = row.get(k).copied().flatten();
                let before = k.checked_sub(1).and_then(|j| row.get(j).copied().flatten());
                for (e, end) in [(after, 0), (before, 1)] {
                    if let Some(e) = e {
                        at.push(*d.edge(e)?.ends().get(end)?);
                    }
                }
            }
            at.sort_unstable();
            at.dedup();
            let (&keep, drop) = at.split_first()?;
            for &v in drop {
                let on: Vec<EdgeId> = d.vertex(v)?.edges().map(scx_brep::Edge::id).collect();
                for e in on {
                    re_end(&mut d, e, v, keep)?;
                }
                d.merge_vertex(v, keep)?;
            }
        }
        for k in 0..breaks.len().saturating_sub(1) {
            let mut here = pieces
                .iter()
                .filter_map(|row| row.get(k).copied().flatten());
            let Some(keep) = here.next() else { continue };
            for drop in here {
                zip(&mut d, keep, drop)?;
            }
        }
        Some(d)
    }
}

/// `drop` sewn onto `keep`, the same piece of one curve, the strip between them gone.
fn zip(d: &mut Draft, keep: EdgeId, drop: EdgeId) -> Option<()> {
    let on = |d: &Draft, e: EdgeId| -> Option<Vec<FaceId>> {
        Some(d.edge(e)?.fins().map(|f| f.face).collect())
    };
    let (a, b) = (on(d, keep)?, on(d, drop)?);
    let mut shared = a.iter().filter(|f| b.contains(f));
    let (&strip, None) = (shared.next()?, shared.next()) else {
        return None;
    };
    let past = *b.iter().find(|&&f| f != strip)?;
    d.edit_face(strip, |f| {
        let mut ring = Ring::of(f);
        ring.zip(keep, drop)?;
        f.loops = ring.loops();
        Some(())
    })??;
    rename(d, past, drop, keep)?;
    d.merge_edge(drop, keep)?;
    Some(())
}

#[cfg(test)]
mod tests;
