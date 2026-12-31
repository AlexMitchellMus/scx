// Written for solidcorex. Apache-2.0.
//! Two flat walls that share no edge: a groove whose floor the ball takes, or a corner whose
//! chamfer or other narrow strip it takes.
//!
//! The walls' planes cross in a line, and a ball that touches both keeps its distance from it, so
//! the round is an exact cylinder along that line. Square to it the ball of radius `r` touches
//! each wall `r / tan(a / 2)` from the line, `a` the angle between the walls. Where each wall
//! faces the other the ball rolls in the open and the round adds material ([`Wedge::open`]); where
//! each faces away it rolls in the material and the round takes some off. There is one round, not
//! one in front and one behind, so a point near it has nothing to choose.
//!
//! **What the ball takes.** Between the walls lie the faces it does not reach: the floor of a
//! groove, a chamfer, an earlier round, or several in a row ([`Piece::between`]). They go whole.
//! A strip may lean against both walls, narrow along the round, and stop before the round does:
//! past its end the walls share an edge, which goes with it. But each runs along the round from
//! one end of it to the other or to where the strip stops, and lies between the walls' planes. A
//! floor with a hole in it, a pin on it, a notch beside it or one that reaches in under a wall is
//! in the way ([`BetweenError::InTheWay`]). A ball that reaches one of those faces is too small,
//! and the refusal names the least radius that is not.
//!
//! **How it is built.** The faces between the walls are deleted, the walls run on to the line they
//! cross in, and that edge is rounded as [`crate::blend`] rounds any, with all it does at an
//! edge's ends. Where the walls cannot run on that far (a thin plate under a groove, a bore beside
//! a corner) the round's own filling is made instead, along the faces between, and united with the
//! body or taken from it. It needs flat faces between that run along the line, and flat ends.
//!
//! **What is in the way.** The round may change the two walls, the faces between them and the
//! faces at its two ends. It must keep clear of every other face, and none may lie in what it
//! fills or takes off.

use core::f64::consts::{PI, TAU};
use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet, VecDeque};

use scx_bodyq::{PointClass, classify_point_under, face_range_along, faces_contact};
use scx_boolean::{BooleanOp, Tool, boolean, split};
use scx_brep::op::{Cx, Warning};
use scx_brep::{Brep, Changes, Edge, EdgeId, EdgeShape, Entity, Face, FaceId, Origin, Origins};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::blend::Section;
use scx_surface::{Aim, Surface};

use super::blocks::ends_along;
use super::lid::Work;
use super::section::Ball;
use super::wall::{STRAY, Seat, Wall};
use super::{
    Asked, BetweenAsk, BetweenError, Filled, LEAST_ZONES, MadeBetween, asked_face, definition,
    filling_faces, from_filling, metered, one, prism, radius, restated, touched,
};
use crate::keep_features::operand_origins;
use crate::{BlendAsk, BlendOptions, Blended, MadeBlend, Size, blend_with};

/// The sine of the angle within which two planes have no line they cross in but by rounding.
const PARALLEL: f64 = 1e-9;

/// How far past a face's box in its chart, in radians, a line of its cylinder still counts as its
/// own.
const ANGLE: f64 = 1e-9;

/// Halvings of the radius in the search for the least one that clears the faces between.
const HALVINGS: usize = 40;

/// Two planes that cross, read square to the line they cross in.
struct Wedge {
    /// Its `z` is the line's direction and its `x` out of the first wall.
    seat: Seat,
    /// Out of the material, from each wall.
    out: [Vec2; 2],
    /// Where the planes cross.
    apex: Point2,
    /// From there along each wall.
    along: [Vec2; 2],
    /// Whether the walls face each other: the ball is in the open.
    open: bool,
    /// How far along the walls the ball of radius 1 touches them.
    reach: f64,
}

/// An edge of a wall, by how far from the line the planes cross in it reaches.
struct Rim {
    edge: EdgeId,
    /// The face beyond it, where there is one.
    beyond: Option<FaceId>,
    /// Its least distance from the line and its greatest.
    over: [f64; 2],
    /// How far each of its ends lies.
    ends: [f64; 2],
    /// The height of the end nearer to the line.
    height: f64,
}

/// Where an edge of a wall lies.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Lies {
    /// On the line's side of the contact: it goes.
    Within,
    /// Across the contact: it ends the round.
    Across,
    /// Past the contact: it stays.
    Past,
}

/// The two walls' edges, by face.
type Rims = [BTreeMap<FaceId, Vec<Rim>>; 2];

/// One stretch of the walls the round runs along without a break.
#[derive(Default)]
struct Piece {
    /// The faces of each wall it runs on.
    on: [BTreeSet<FaceId>; 2],
    /// The faces between the walls, in the order they were found from the first.
    between: Vec<FaceId>,
    /// The edges across the contact on each wall, the lower first.
    ends: [Vec<End>; 2],
}

/// Where the round leaves a wall.
#[derive(Clone, Copy)]
struct End {
    /// The wall's edge.
    edge: EdgeId,
    /// The wall's face, and the one beyond the edge.
    on: FaceId,
    beyond: FaceId,
    height: f64,
}

fn flat(v: Vec3, seat: &Seat) -> Vec2 {
    Vec2::new(v.dot(seat.x), v.dot(seat.y))
}

impl Wedge {
    /// The two flat `walls`, or why no ball rounds them. `rims` gives how far each wall's faces
    /// reach along it, square to the line, for the seat.
    fn read(
        body: &Brep,
        walls: [&Wall<'_>; 2],
        rims: impl Fn(&Seat, &mut Budget) -> Result<[[f64; 2]; 2], BetweenError>,
        budget: &mut Budget,
    ) -> Result<Self, BetweenError> {
        let zone = body.resolution().zone().mm();
        let [first, second] = walls;
        let refused = || BetweenError::Wall {
            face: first.first(),
        };
        let (Some((pa, na)), Some((pb, nb))) = (first.flat(), second.flat()) else {
            return Err(refused());
        };
        let across = na.cross(nb);
        let sine = across.length();
        if sine.is_nan() || sine <= PARALLEL {
            return Err(refused());
        }
        let z = across / sine;
        // a point of the first wall's own faces, so the numbers are of the part's size
        let near = body
            .face(first.first())
            .and_then(|f| f.uses().next())
            .map_or(pa, |u| u.edge().start().point());
        let seat = Seat {
            origin: near - na * (near - pa).dot(na),
            x: na,
            y: z.cross(na),
            z,
        };
        let out = [Vec2::new(1.0, 0.0), flat(nb, &seat)];
        let [_, turned] = out;
        let to_second = nb.dot(pb - seat.origin);
        let apex = Point2::new(0.0, to_second / turned.y);
        // the walls' own sides of the line: along `y`, and along the second wall's plane
        let ways = [Vec2::new(0.0, 1.0), turned.perp()];
        let spans = rims(&seat, budget)?;
        let tol = LEAST_ZONES * zone;
        let mut along = ways;
        for ((way, over), wall) in along.iter_mut().zip(spans).zip(walls) {
            let from = way.dot(apex.to_vec());
            let [lo, hi] = over.map(|a| a - from);
            if !(lo > -tol || hi < tol) {
                return Err(BetweenError::Wall { face: wall.first() });
            }
            if lo + hi < 0.0 {
                *way = -*way;
            }
        }
        // whether each wall stands in front of the other's plane or behind it
        let [a, b] = along;
        let open = match (b.x > 0.0, a.dot(turned) > 0.0) {
            (true, true) => true,
            (false, false) => false,
            _ => return Err(BetweenError::NoBall),
        };
        let reach = (1.0 - na.dot(nb)) / sine;
        let far = spans
            .iter()
            .flatten()
            .fold(apex.max_dimension(), |m, a| m.max(a.abs()));
        // the line is as sure as the planes are, over their angle
        if !(reach > 0.0 && far * f64::EPSILON * 64.0 / sine <= zone * STRAY) {
            return Err(refused());
        }
        Ok(Self {
            seat,
            out,
            apex,
            along,
            open,
            reach,
        })
    }

    /// How far along the walls the ball of radius `r` touches them.
    fn contact(&self, r: f64) -> f64 {
        r * self.reach
    }

    /// The ball of radius `r`.
    fn ball(&self, r: f64) -> Ball {
        let t = self.contact(r);
        let feet = [0, 1].map(|i| self.apex + *one(&self.along, i) * t);
        let side = if self.open { r } else { -r };
        let [foot, _] = feet;
        Ball {
            radius: r,
            centre: foot + *one(&self.out, 0) * side,
            feet,
        }
    }

    /// `p`'s distance from the line along wall `i`.
    fn far(&self, i: usize, p: Point3) -> f64 {
        let q = flat(p - self.seat.origin, &self.seat);
        (q - self.apex.to_vec()).dot(*one(&self.along, i))
    }

    /// Whether `p` lies between the walls and the ball, within `tol`.
    fn holds(&self, ball: &Ball, p: Point3, tol: f64) -> bool {
        let q = flat(p - self.seat.origin, &self.seat).to_point();
        let side = if self.open { 1.0 } else { -1.0 };
        (0..2).all(|i| {
            let foot = *one(&ball.feet, i);
            let off = (q - foot).dot(*one(&self.out, i)) * side;
            off >= -tol && (q - foot).dot(*one(&self.along, i)) <= tol
        }) && q.distance(ball.centre) >= ball.radius - tol
    }
}

/// The extent of `edge` along `d` from the seat's origin.
fn extent(
    edge: &Edge<'_>,
    d: Vec3,
    seat: &Seat,
    work: &mut Work<'_>,
) -> Result<[f64; 2], BetweenError> {
    let at = |p: Point3| (p - seat.origin).dot(d);
    let vertex = at(edge.start().point());
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok([vertex; 2]);
    };
    let over = [interval.min(), interval.max()];
    Ok(ends_along(curve, over, d, work.budget, work.stop)?
        .map_or([f64::NEG_INFINITY, f64::INFINITY], |ends| ends.map(at)))
}

/// The face beyond `edge` of `face`, where two faces meet there.
fn beyond(edge: &Edge<'_>, face: FaceId) -> Option<FaceId> {
    let mut fins = edge.fins().map(|x| x.face);
    let two = edge.fins().len() == 2;
    fins.find(|f| *f != face).filter(|_| two)
}

/// The span of `faces`' edges along `d`.
fn span(
    body: &Brep,
    faces: &[FaceId],
    d: Vec3,
    seat: &Seat,
    work: &mut Work<'_>,
) -> Result<[f64; 2], BetweenError> {
    let mut all = [f64::INFINITY, f64::NEG_INFINITY];
    for f in faces.iter().filter_map(|&f| body.face(f)) {
        for u in f.uses() {
            work.pay(1)?;
            let [lo, hi] = extent(&u.edge(), d, seat, work)?;
            all = [all[0].min(lo), all[1].max(hi)];
        }
    }
    Ok(all)
}

/// Two flat walls and the ball asked for them.
pub(super) struct Flats<'a> {
    body: &'a Brep,
    sides: &'a [Vec<FaceId>; 2],
    wedge: Wedge,
    rims: Rims,
    ask: usize,
    /// Whether the first ask for the round names the sides the other way round.
    turned: bool,
}

/// The gap between two flat `walls` of `body` rounded as `gap` asks. `shared`: an edge they cross
/// in already.
pub(super) fn fill(
    body: &Brep,
    sides: &[Vec<FaceId>; 2],
    (walls, shared): ([&Wall<'_>; 2], Option<EdgeId>),
    gap: &[Asked],
    asks: &[BetweenAsk],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Filled, BetweenError> {
    let &Asked { ask, turned, .. } = gap.first().ok_or(BetweenError::NoAsks)?;
    let size = radius(asks, ask);
    if let Some(other) = gap
        .iter()
        .find(|g| radius(asks, g.ask).to_bits() != size.to_bits())
    {
        return Err(BetweenError::AskedTwice {
            asks: [ask, other.ask],
        });
    }
    let before = budget.used();
    let flats = Flats::read(body, sides, walls, (ask, turned), budget, cx.stop);
    let flats = flats.map_err(|e| match (e, shared) {
        (BetweenError::Wall { .. } | BetweenError::NoBall, Some(edge)) => {
            BetweenError::SharedEdge { edge }
        }
        (e, _) => e,
    })?;
    cx.scratch
        .note_charged(budget.used().saturating_sub(before));
    let pieces = match flats.pieces(size, budget, cx) {
        Ok(pieces) => pieces,
        Err(None) => return Err(flats.too_small(size, budget, cx)?),
        Err(Some(e)) => return Err(e),
    };
    let ends_it =
        |e: &BetweenError| matches!(e.kind(), ErrorKind::Cancelled | ErrorKind::Exhausted);
    // the walls run on to their line; where they cannot, the filling is made on its own
    let refusal = match flats.run_on(size, &pieces, budget, cx) {
        Err(e) if !ends_it(&e) => e,
        done => return done,
    };
    match flats.own(size, &pieces, budget, cx) {
        Err(e) if !ends_it(&e) => Err(match e {
            BetweenError::InTheWay { .. } => e,
            _ => refusal,
        }),
        done => done,
    }
}

impl<'a> Flats<'a> {
    fn read(
        body: &'a Brep,
        sides: &'a [Vec<FaceId>; 2],
        walls: [&Wall<'_>; 2],
        (ask, turned): (usize, bool),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, BetweenError> {
        let [a, b] = sides;
        let second = one(&walls, 1).flat();
        let spans = |seat: &Seat, budget: &mut Budget| {
            let mut work = Work { budget, stop };
            // along each wall's plane, square to the line
            let along = second.map_or(seat.y, |(_, n)| seat.z.cross(n));
            Ok([
                span(body, a, seat.y, seat, &mut work)?,
                span(body, b, along, seat, &mut work)?,
            ])
        };
        let wedge = Wedge::read(body, walls, spans, budget)?;
        let mut work = Work { budget, stop };
        let mut rims: Rims = [BTreeMap::new(), BTreeMap::new()];
        for (i, (side, out)) in sides.iter().zip(&mut rims).enumerate() {
            let way = *one(&wedge.along, i);
            let d = wedge.seat.x * way.x + wedge.seat.y * way.y;
            let from = way.dot(wedge.apex.to_vec());
            for &face in side {
                let Some(f) = body.face(face) else { continue };
                let mut edges = Vec::new();
                for u in f.uses() {
                    work.pay(1)?;
                    let edge = u.edge();
                    let over = extent(&edge, d, &wedge.seat, &mut work)?.map(|x| x - from);
                    let points = [edge.start().point(), edge.end().point()];
                    let ends = points.map(|p| wedge.far(i, p));
                    let [s, e] = points.map(|p| wedge.seat.height(p));
                    edges.push(Rim {
                        edge: edge.id(),
                        beyond: beyond(&edge, face),
                        over,
                        ends,
                        height: if ends[0] <= ends[1] { s } else { e },
                    });
                }
                out.insert(face, edges);
            }
        }
        Ok(Self {
            body,
            sides,
            wedge,
            rims,
            ask,
            turned,
        })
    }

    fn zone(&self) -> f64 {
        self.body.resolution().zone().mm()
    }

    /// The side `f` is on.
    fn side_of(&self, f: FaceId) -> Option<usize> {
        self.sides.iter().position(|s| s.binary_search(&f).is_ok())
    }

    /// Where `rim` lies for the ball that touches the walls `t` from the line. An edge that only
    /// just reaches the contact, or passes it and comes back, ends no round.
    fn lies(&self, rim: &Rim, t: f64) -> Result<Lies, BetweenError> {
        let tol = LEAST_ZONES * self.zone();
        let ([lo, hi], [s, e]) = (rim.over, rim.ends);
        if hi <= t - tol {
            Ok(Lies::Within)
        } else if lo >= t + tol {
            Ok(Lies::Past)
        } else if s.min(e) <= t - tol && s.max(e) >= t + tol {
            Ok(Lies::Across)
        } else if lo >= t - tol {
            Err(BetweenError::TooLarge { ask: self.ask })
        } else {
            Err(BetweenError::WallCut { edge: rim.edge })
        }
    }

    /// The stretches the ball of radius `r` rolls along, with the faces it takes. `Err(None)`
    /// where the ball is too small: it reaches one of those faces.
    fn pieces(
        &self,
        r: f64,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Vec<Piece>, Option<BetweenError>> {
        let before = budget.used();
        let found = self.found(self.wedge.contact(r), budget, cx.stop);
        cx.scratch
            .note_charged(budget.used().saturating_sub(before));
        let pieces = found?;
        for piece in &pieces {
            if !self.clears(r, piece, budget, cx)? {
                return Err(None);
            }
        }
        Ok(pieces)
    }

    /// [`Self::pieces`] by the edges alone.
    fn found(
        &self,
        t: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Piece>, Option<BetweenError>> {
        let mut work = Work { budget, stop };
        let tol = LEAST_ZONES * self.zone();
        for (i, rims) in self.rims.iter().enumerate() {
            let all = || rims.values().flatten();
            if all().all(|r| r.over[1] <= t + tol) {
                // a wall that goes on over a line on it is short only of the face not named
                let on = all().find_map(|r| {
                    let face = r.beyond.filter(|&f| self.side_of(f).is_none())?;
                    let edge = r.edge;
                    self.goes_on(i, face)
                        .then_some(BetweenError::RunsOn { edge, face })
                });
                let large = BetweenError::TooLarge { ask: self.ask };
                return Err(Some(on.unwrap_or(large)));
            }
            if all().all(|r| r.over[0] >= t - tol) {
                return Err(None);
            }
        }
        // every edge's place, and the faces the round ends on
        let mut place: BTreeMap<EdgeId, Lies> = BTreeMap::new();
        let mut last: BTreeSet<FaceId> = BTreeSet::new();
        for (i, rims) in self.rims.iter().enumerate() {
            for rim in rims.values().flatten() {
                work.pay(1)?;
                let lies = self.lies(rim, t)?;
                place.insert(rim.edge, lies);
                if lies == Lies::Past {
                    continue;
                }
                let edge = rim.edge;
                let face = rim.beyond.ok_or(BetweenError::WallCut { edge })?;
                if self.side_of(face).is_some() {
                    continue;
                }
                if self.goes_on(i, face) {
                    return Err(Some(BetweenError::RunsOn { edge, face }));
                }
                if lies == Lies::Across {
                    last.insert(face);
                }
            }
        }
        let mut seen: BTreeSet<FaceId> = BTreeSet::new();
        let mut out = Vec::new();
        for &start in one(self.sides, 0) {
            let within = |r: &Rim| place.get(&r.edge) == Some(&Lies::Within);
            let rims = one(&self.rims, 0).get(&start);
            if seen.contains(&start) || !rims.is_some_and(|r| r.iter().any(within)) {
                continue;
            }
            out.push(self.piece(start, &place, &last, (&mut seen, t), &mut work)?);
        }
        // a face named that no stretch has: the ball touches it and nothing across from it
        let [_, second] = self.sides;
        let alone = second.iter().any(|f| {
            let rims = one(&self.rims, 1).get(f);
            !seen.contains(f) && rims.is_some_and(|r| r.iter().any(|r| r.over[0] < t - tol))
        });
        if out.is_empty() || alone {
            return Err(Some(BetweenError::Apart));
        }
        Ok(out)
    }

    /// The stretch the first wall's face `start` is in.
    fn piece(
        &self,
        start: FaceId,
        place: &BTreeMap<EdgeId, Lies>,
        last: &BTreeSet<FaceId>,
        (seen, t): (&mut BTreeSet<FaceId>, f64),
        work: &mut Work<'_>,
    ) -> Result<Piece, Option<BetweenError>> {
        let mut out = Piece::default();
        let mut shared = None;
        // edges that go, on a face that ends the round
        let mut along_end = Vec::new();
        let mut next = VecDeque::from([start]);
        while let Some(face) = next.pop_front() {
            if !seen.insert(face) {
                continue;
            }
            let Some(i) = self.side_of(face) else {
                let f = self.body.face(face).ok_or(BetweenError::Definition)?;
                work.pay(f.uses().count() as u64)?;
                let free = self.runs_through(&f, last) && self.within(f, work)?;
                if !free || self.touched(face, t, work)? {
                    return Err(Some(BetweenError::InTheWay { face }));
                }
                out.between.push(face);
                for u in f.uses() {
                    let g = beyond(&u.edge(), face).ok_or(BetweenError::InTheWay { face })?;
                    if last.contains(&g) {
                        continue;
                    }
                    // the ball touches the wall on the far side of this face's edge
                    if self.side_of(g).is_some() && place.get(&u.edge().id()) != Some(&Lies::Within)
                    {
                        return Err(None);
                    }
                    next.push_back(g);
                }
                continue;
            };
            if i == 0 {
                &mut out.on[0]
            } else {
                &mut out.on[1]
            }
            .insert(face);
            for rim in one(&self.rims, i).get(&face).into_iter().flatten() {
                let Some(g) = rim.beyond else {
                    return Err(Some(BetweenError::WallCut { edge: rim.edge }));
                };
                match (place.get(&rim.edge), self.side_of(g)) {
                    (Some(Lies::Within | Lies::Across), Some(j)) => {
                        if i != j {
                            shared = Some(rim.edge);
                        }
                        next.push_back(g);
                    }
                    (Some(Lies::Within), None) if last.contains(&g) => {
                        along_end.push((i, rim.edge, g));
                    }
                    (Some(Lies::Within), None) => next.push_back(g),
                    (Some(Lies::Across), None) => {
                        let end = End {
                            edge: rim.edge,
                            on: face,
                            beyond: g,
                            height: rim.height,
                        };
                        if i == 0 {
                            &mut out.ends[0]
                        } else {
                            &mut out.ends[1]
                        }
                        .push(end);
                    }
                    _ => {}
                }
            }
        }
        let [_, second] = &out.on;
        match shared {
            // nothing between them anywhere: an edge's own round
            Some(edge) if out.between.is_empty() => {
                return Err(Some(BetweenError::SharedEdge { edge }));
            }
            _ if second.is_empty() => return Err(Some(BetweenError::Apart)),
            _ => {}
        }
        for ends in &mut out.ends {
            ends.sort_by(|a, b| a.height.total_cmp(&b.height));
            match ends[..] {
                [_, _] => {}
                [.., End { edge, .. }] => return Err(Some(BetweenError::WallCut { edge })),
                [] => return Err(Some(BetweenError::Apart)),
            }
        }
        for (i, edge, g) in along_end {
            // an end in several edges, its wall in several faces, is one end
            if !one(&out.ends, i).iter().any(|end| end.beyond == g) {
                return Err(Some(BetweenError::WallCut { edge }));
            }
        }
        Ok(out)
    }

    /// Whether the face `f` between the walls runs from the one end to the other: its one outline
    /// has two stretches on what ends it, with a side between them either way round. A strip that
    /// stops before the end of the round is ended by a face on both walls, or runs out in a point
    /// of the edge they share; such a face touches both.
    fn runs_through(&self, f: &Face<'_>, last: &BTreeSet<FaceId>) -> bool {
        let mut loops = f.loops();
        let (Some(outline), None) = (loops.next(), loops.next()) else {
            return false;
        };
        if self.on_both(f) {
            return true;
        }
        let at_end: Vec<bool> = outline
            .uses()
            .map(|u| {
                beyond(&u.edge(), f.id()).is_some_and(|g| {
                    last.contains(&g) || self.body.face(g).is_some_and(|g| self.on_both(&g))
                })
            })
            .collect();
        let turns = at_end.iter().zip(at_end.iter().cycle().skip(1));
        turns.filter(|(a, b)| a != b).count() == 4
    }

    /// Whether `f`, no wall, has an edge on each.
    fn on_both(&self, f: &Face<'_>) -> bool {
        let beside: BTreeSet<usize> = f
            .uses()
            .filter_map(|u| self.side_of(beyond(&u.edge(), f.id())?))
            .collect();
        self.side_of(f.id()).is_none() && beside.len() == 2
    }

    /// Whether the whole of the face `f` lies between the walls' planes, on the ball's side of
    /// both: what hangs over a floor's edge would be closed off, not filled.
    fn within(&self, f: Face<'_>, work: &mut Work<'_>) -> Result<bool, BetweenError> {
        let Wedge {
            seat, out, apex, ..
        } = &self.wedge;
        let tol = LEAST_ZONES * self.zone();
        for n in out {
            let d = seat.x * n.x + seat.y * n.y;
            let from = d.dot(seat.at(*apex, 0.0) - seat.origin);
            let [lo, hi] = self.reach_over(f, d, work)?.map(|x| x - from);
            let inside = if self.wedge.open {
                lo >= -tol
            } else {
                hi <= tol
            };
            if !inside {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// How far the face `f` reaches along the unit `d`, square to the walls' line, from the seat's
    /// origin: a flat one, or a cylinder along that line, exactly, by its edges and by the line of
    /// the cylinder farthest along `d` where the face has it; any other within its bounds.
    fn reach_over(
        &self,
        f: Face<'_>,
        d: Vec3,
        work: &mut Work<'_>,
    ) -> Result<[f64; 2], BetweenError> {
        let seat = &self.wedge.seat;
        let edges = |work: &mut Work<'_>| span(self.body, &[f.id()], d, seat, work);
        match f.surface() {
            Surface::Plane(_) => return edges(work),
            Surface::Cylinder(c)
                if Vec3::from(c.frame().z()).cross(seat.z).length() <= PARALLEL =>
            {
                let [mut lo, mut hi] = edges(work)?;
                let (axis, r) = ((c.frame().origin() - seat.origin).dot(d), c.radius().mm());
                let uv = f.uv_box().ok_or(BetweenError::Definition)?;
                let at = fmath::atan2(d.dot(c.frame().y().into()), d.dot(c.frame().x().into()));
                // whether the face may have the line at the angle `u`
                let has = |u: f64| {
                    let turns = ((uv.min().x - ANGLE - u) / TAU).ceil();
                    u + turns * TAU <= uv.max().x + ANGLE
                };
                if has(at) {
                    hi = hi.max(axis + r);
                }
                if has(at + PI) {
                    lo = lo.min(axis - r);
                }
                return Ok([lo, hi]);
            }
            _ => {}
        }
        let from = d.dot(seat.origin - Point3::ORIGIN);
        let over = face_range_along(f, d).map_err(|e| BetweenError::clearance(e.into(), f.id()))?;
        Ok([over.lo - from, over.hi - from])
    }

    /// Whether the ball that touches the walls `t` from their line touches `f`, a face in the
    /// plane of one that its side does not name.
    fn touched(&self, f: FaceId, t: f64, work: &mut Work<'_>) -> Result<bool, BetweenError> {
        for (i, along) in self.wedge.along.iter().enumerate() {
            if self.goes_on(i, f) {
                let seat = &self.wedge.seat;
                let d = seat.x * along.x + seat.y * along.y;
                let [_, far] = span(self.body, &[f], d, seat, work)?;
                let tol = LEAST_ZONES * self.zone();
                return Ok(far - along.dot(self.wedge.apex.to_vec()) > t - tol);
            }
        }
        Ok(false)
    }

    /// Whether `g` lies in the plane of wall `i`: the wall goes on there.
    fn goes_on(&self, i: usize, g: FaceId) -> bool {
        let Some(Surface::Plane(p)) = self.body.face(g).map(Face::surface) else {
            return false;
        };
        let (o, n) = (p.frame().origin(), Vec3::from(p.frame().z()));
        let Wedge {
            seat, out, apex, ..
        } = &self.wedge;
        let out = one(out, i);
        let d = seat.x * out.x + seat.y * out.y;
        n.cross(d).length() <= PARALLEL && (o - seat.at(*apex, 0.0)).dot(d).abs() <= self.zone()
    }

    /// The heights `faces` reach over.
    fn heights(
        &self,
        faces: &[FaceId],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<[f64; 2], BetweenError> {
        let seat = &self.wedge.seat;
        span(self.body, faces, seat.z, seat, &mut Work { budget, stop })
    }

    /// Whether the round of radius `r` keeps clear of the faces between the walls, all along.
    fn clears(
        &self,
        r: f64,
        piece: &Piece,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<bool, BetweenError> {
        let ball = self.wedge.ball(r);
        let [mut a, mut b] = ball.feet;
        if (a - ball.centre).cross(b - ball.centre) < 0.0 {
            (a, b) = (b, a);
        }
        let outline = vec![
            Segment::arc(ball.centre, a, b, Sense::Forward),
            Segment::line(b, a),
        ];
        let heights = self.heights(&piece.between, budget, cx.stop)?;
        let made = prism(&self.wedge.seat, outline, heights, budget, cx)?;
        let round = made.faces.walls.first().and_then(|w| w.first());
        let round = *round.ok_or(BetweenError::Definition)?;
        let gap = self.apart((&made.body, &[round]), &piece.between, budget, cx)?;
        Ok(gap.is_none())
    }

    /// The first of `others` found within [`LEAST_ZONES`] of the faces `of` a body, if any.
    fn apart(
        &self,
        of: (&Brep, &[FaceId]),
        others: &[FaceId],
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Option<FaceId>, BetweenError> {
        let Some(&first) = others.first() else {
            return Ok(None);
        };
        let zone = self.zone();
        let aim = Aim::Decide {
            allowance: LEAST_ZONES * zone,
            width: zone,
        };
        let before = budget.used();
        let near = faces_contact(of.0, of.1, self.body, others, aim, budget, cx.stop);
        cx.scratch
            .note_charged(budget.used().saturating_sub(before));
        let near = near.map_err(|e| BetweenError::clearance(e, first))?;
        let clear = near.gap.exceeds(LEAST_ZONES * zone) == Some(true);
        let at = |f: &&FaceId| {
            let on = near.witness.map(|w| w.b.entity);
            let uses = self.body.face(**f).into_iter().flat_map(Face::uses);
            match on {
                Some(Entity::Face(g)) => g == **f,
                Some(Entity::Edge(e)) => uses.into_iter().any(|u| u.edge().id() == e),
                Some(Entity::Vertex(v)) => uses.into_iter().any(|u| {
                    let e = u.edge();
                    e.start().id() == v || e.end().id() == v
                }),
                _ => false,
            }
        };
        Ok((!clear).then(|| others.iter().find(at).copied().unwrap_or(first)))
    }

    /// The refusal of a ball of radius `r` that reaches a face between the walls, with the least
    /// radius that reaches none, up to the largest the walls take.
    fn too_small(
        &self,
        r: f64,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<BetweenError, BetweenError> {
        let far = |rims: &BTreeMap<FaceId, Vec<Rim>>| {
            let all = rims.values().flatten().map(|r| r.over[1]);
            all.fold(f64::NEG_INFINITY, f64::max)
        };
        let [a, b] = &self.rims;
        let tol = 2.0 * LEAST_ZONES * self.zone();
        let most = (far(a).min(far(b)) - tol) / self.wedge.reach;
        let mut fits = |r: f64| match self.pieces(r, budget, cx) {
            Ok(_) => Ok(true),
            Err(Some(e)) if matches!(e.kind(), ErrorKind::Cancelled) => Err(e),
            Err(_) => Ok(false),
        };
        let mut found = None;
        if most > r && fits(most)? {
            let (mut lo, mut hi) = (r, most);
            for _ in 0..HALVINGS {
                let mid = 0.5 * (lo + hi);
                if hi - lo <= tol {
                    break;
                }
                if fits(mid)? {
                    hi = mid;
                } else {
                    lo = mid;
                }
            }
            found = Some(Length::from_mm(hi));
        }
        let [a, b] = self.sides;
        let first = a.first().copied().ok_or(BetweenError::NoFaces)?;
        let aim = Aim::Width(self.zone());
        let before = budget.used();
        let near = faces_contact(self.body, a, self.body, b, aim, budget, cx.stop);
        cx.scratch
            .note_charged(budget.used().saturating_sub(before));
        let near = near.map_err(|e| BetweenError::clearance(e, first))?;
        Ok(BetweenError::TooSmall {
            ask: self.ask,
            gap: Length::from_mm(near.gap.upper()),
            fits: found,
        })
    }

    /// The round on the edge the two walls meet in once the faces between them are deleted.
    fn run_on(
        &self,
        r: f64,
        pieces: &[Piece],
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Filled, BetweenError> {
        let between: Vec<FaceId> = pieces.iter().flat_map(|p| p.between.clone()).collect();
        let deleted = cx
            .metered(budget, |cx| {
                scx_local::delete_picks_alone(self.body, &between, cx)
            })
            .map_err(BetweenError::sharp)?;
        let sharp = deleted.body;
        let sides = self.sides.each_ref().map(|side| {
            let kept = side.iter().flat_map(|&f| deleted.changes.faces.kept(f));
            kept.collect::<BTreeSet<FaceId>>()
        });
        let meets = |e: &Edge<'_>| {
            sides
                .iter()
                .all(|side| e.fins().any(|x| side.contains(&x.face)))
        };
        let edges: Vec<EdgeId> = sharp.edges().filter(meets).map(Edge::id).collect();
        if edges.is_empty() {
            return Err(BetweenError::NotPlaced);
        }
        let ask = BlendAsk {
            edges,
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        };
        let Blended { done, made, .. } = cx
            .metered(budget, |cx| {
                blend_with(&sharp, &[ask], &BlendOptions::default(), cx)
            })
            .map_err(BetweenError::round)?;
        let rounds: Vec<FaceId> = made.iter().map(crate::MadeFace::face).collect();
        let mut changes = deleted.changes.then(done.changes, &done.body, |o| o);
        for (f, from) in &mut changes.faces.created {
            if rounds.contains(f) {
                // as a filling's faces, it stands for nothing of the body
                *from = Origins::new(vec![Origin::Free]);
            }
        }
        let mut warnings = deleted.report.warnings;
        warnings.extend(done.report.warnings);
        self.finished(
            r,
            pieces,
            (done.body, changes, warnings),
            &rounds,
            (budget, cx),
        )
    }

    /// The round's own filling, united with the body or taken from it.
    fn own(
        &self,
        r: f64,
        pieces: &[Piece],
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Filled, BetweenError> {
        let ball = self.wedge.ball(r);
        let op = if self.wedge.open {
            BooleanOp::Union
        } else {
            BooleanOp::Subtract
        };
        let mut body = Cow::Borrowed(self.body);
        let mut changes: Option<Changes> = None;
        let mut rounds: Vec<FaceId> = Vec::new();
        let mut warnings = Vec::new();
        for piece in pieces {
            let (tool, round) = self.tool(&ball, piece, budget, cx)?;
            let run = |cx: &mut Cx<'_>| boolean(&body, &tool, op, cx);
            let done = metered(budget, cx, run, |d| d.report.work)?;
            let filling = filling_faces(&done.changes);
            for f in touched([&body, &done.body], &done.changes, &filling) {
                let was = match &changes {
                    None => Some(f),
                    Some(c) => asked_face(self.body, c, f),
                };
                let own = was.is_some_and(|f| self.changes(pieces, f));
                if let (Some(face), false) = (was, own) {
                    return Err(BetweenError::InTheWay { face });
                }
            }
            let [made] = from_filling(&done.changes, round)[..] else {
                return Err(BetweenError::NotPlaced);
            };
            rounds = rounds
                .iter()
                .flat_map(|&f| done.changes.faces.kept(f))
                .collect();
            rounds.push(made);
            warnings.extend(done.report.warnings);
            let step = operand_origins(done.changes, |_| vec![Origin::Free]);
            changes = Some(match changes {
                None => step,
                Some(before) => before.then(step, &done.body, |o| o),
            });
            body = Cow::Owned(done.body);
        }
        let made = (body.into_owned(), changes.unwrap_or_default(), warnings);
        self.finished(r, pieces, made, &rounds, (budget, cx))
    }

    /// Whether the round of `pieces` may change the face `f`.
    fn changes(&self, pieces: &[Piece], f: FaceId) -> bool {
        self.side_of(f).is_some()
            || pieces.iter().any(|p| {
                p.between.contains(&f) || p.ends.iter().flatten().any(|end| end.beyond == f)
            })
    }

    /// The filling of `piece` as a body of its own, along the faces between the walls, and its
    /// round.
    fn tool(
        &self,
        ball: &Ball,
        piece: &Piece,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<(Brep, FaceId), BetweenError> {
        let Wedge { seat, apex, .. } = &self.wedge;
        let zone = self.zone();
        let between = self.corners(piece)?;
        let [a, b] = ball.feet;
        let mut corners = vec![a];
        corners.extend(&between);
        corners.push(b);
        let twice: f64 = corners
            .iter()
            .zip(corners.iter().cycle().skip(1))
            .map(|(p, q)| p.to_vec().cross(q.to_vec()))
            .sum();
        if twice < 0.0 {
            corners.reverse();
        }
        let mut outline: Vec<Segment> = corners
            .iter()
            .zip(corners.iter().skip(1))
            .map(|(&p, &q)| Segment::line(p, q))
            .collect();
        let (Some(&first), Some(&last)) = (corners.first(), corners.last()) else {
            return Err(BetweenError::Definition);
        };
        outline.push(Segment::arc(ball.centre, last, first, Sense::Reversed));
        let open = corners.clone();
        // the ends, over the walls' whole corner
        corners.push(*apex);
        let low = self.end_over(piece, 0, &corners)?;
        let high = self.end_over(piece, 1, &corners)?;
        let refused = |at: usize| {
            let end = one(&piece.ends, 0).get(at);
            end.map_or(BetweenError::Definition, |end| BetweenError::EndNotSquare {
                edge: end.edge,
                face: end.beyond,
            })
        };
        if high.over[0] - low.over[1] <= LEAST_ZONES * zone {
            return Err(refused(0));
        }
        let level = |over: [f64; 2]| over[1] - over[0] <= zone * STRAY;
        let past = |over: [f64; 2]| if level(over) { 0.0 } else { over[1] - over[0] };
        let heights = [low.over[0] - past(low.over), high.over[1] + past(high.over)];
        let made = prism(seat, outline, heights, budget, cx)?;
        let walls = made.faces.walls.first().ok_or(BetweenError::Definition)?;
        let round = *walls.last().ok_or(BetweenError::Definition)?;
        let mut body = restated(made.body, &[(round, ball.radius)], cx)?;
        let surface = body.face(round).map(|f| f.surface().clone());
        // a point of the filling half way up, half way between the ball and what it takes
        let inside = {
            let to = (*apex - ball.centre).normalized().map(Vec2::from);
            let to = to.ok_or(BetweenError::Definition)?;
            let near = ball.centre + to * ball.radius;
            let room = hit(near, to, &open).unwrap_or(0.0);
            seat.at(near + to * (0.5 * room), 0.5 * (low.over[1] + high.over[0]))
        };
        for (at, end) in [(0, &low), (1, &high)] {
            if level(end.over) {
                continue;
            }
            let by = Tool::Surface(&end.by);
            let sides = metered(
                budget,
                cx,
                |cx| split(&body, &by, cx),
                |s| s.done.report.work,
            )?;
            let whole = &sides.done.body;
            let proofs = cx.settings.proofs;
            let Ok(PointClass::In(lump)) =
                classify_point_under(whole, inside, proofs, budget, cx.stop)
            else {
                return Err(refused(at));
            };
            let part = whole.part(&[lump], cx.doc);
            body = part.map_err(|_| refused(at))?.0;
        }
        let same = body
            .faces()
            .filter(|f| Some(f.surface()) == surface.as_ref());
        let same: Vec<FaceId> = same.map(Face::id).collect();
        match same[..] {
            [round] => Ok((body, round)),
            _ => Err(BetweenError::NotPlaced),
        }
    }

    /// The corners of the section through the faces between the walls, from the first wall to
    /// the second: flat faces, each beside the next along the line.
    fn corners(&self, piece: &Piece) -> Result<Vec<Point2>, BetweenError> {
        let (zone, seat) = (self.zone(), &self.wedge.seat);
        let [first, second] = &piece.on;
        // the corner between the faces `from` and the face `to`
        let corner = |from: &dyn Fn(FaceId) -> bool, to: FaceId| {
            let f = self.body.face(to)?;
            let mut all = f
                .uses()
                .map(scx_brep::Use::edge)
                .filter(|e| beyond(e, to).is_some_and(from))
                .flat_map(|e| [e.start().point(), e.end().point()])
                .map(|p| flat(p - seat.origin, seat).to_point());
            let at = all.next()?;
            all.all(|p| p.distance(at) <= zone).then_some(at)
        };
        let mut out = Vec::new();
        let mut left: Vec<FaceId> = piece.between.clone();
        let mut last: Option<FaceId> = None;
        while !left.is_empty() {
            let from = |f: FaceId| last.map_or_else(|| first.contains(&f), |l| l == f);
            let found = left.iter().enumerate().find_map(|(i, &f)| {
                let plane = matches!(self.body.face(f)?.surface(), Surface::Plane(_));
                plane.then_some((i, corner(&from, f)?))
            });
            let refused =
                left.first()
                    .map_or(BetweenError::Definition, |&face| BetweenError::InTheWay {
                        face,
                    });
            let (i, at) = found.ok_or(refused)?;
            out.push(at);
            last = Some(left.remove(i));
        }
        let last = last.ok_or(BetweenError::Definition)?;
        let end = corner(&|f| second.contains(&f), last);
        out.push(end.ok_or(BetweenError::InTheWay { face: last })?);
        Ok(out)
    }

    /// The lower end of `piece` (`at` 0) or the upper one, over `corners`: one flat surface.
    fn end_over(
        &self,
        piece: &Piece,
        at: usize,
        corners: &[Point2],
    ) -> Result<EndOver, BetweenError> {
        let seat = &self.wedge.seat;
        let mut found: Option<(Surface, Vec<f64>)> = None;
        for end in piece.ends.iter().filter_map(|ends| ends.get(at)) {
            let refused = BetweenError::EndNotSquare {
                edge: end.edge,
                face: end.beyond,
            };
            let surface = self.body.face(end.beyond).map(Face::surface);
            let Some(by @ Surface::Plane(plane)) = surface else {
                return Err(refused);
            };
            let (o, n) = (plane.frame().origin(), Vec3::from(plane.frame().z()));
            let rise = n.dot(seat.z);
            let heights: Vec<f64> = corners
                .iter()
                .map(|&q| (o - seat.at(q, 0.0)).dot(n) / rise)
                .collect();
            let near = |all: &[f64]| {
                let mut pairs = all.iter().zip(&heights);
                pairs.all(|(a, b)| (a - b).abs() <= self.zone())
            };
            if !heights.iter().all(|h| h.is_finite()) {
                return Err(refused);
            }
            match &found {
                None => found = Some((by.clone(), heights)),
                Some((_, all)) if !near(all) => return Err(refused),
                Some(_) => {}
            }
        }
        let (by, heights) = found.ok_or(BetweenError::Definition)?;
        let over = [
            heights.iter().copied().fold(f64::INFINITY, f64::min),
            heights.iter().copied().fold(f64::NEG_INFINITY, f64::max),
        ];
        Ok(EndOver { by, over })
    }

    /// The rounds named, once nothing but what the ball may change is changed (module docs,
    /// "What is in the way").
    fn finished(
        &self,
        r: f64,
        pieces: &[Piece],
        (body, changes, warnings): (Brep, Changes, Vec<Warning>),
        rounds: &[FaceId],
        (budget, cx): (&mut Budget, &mut Cx<'_>),
    ) -> Result<Filled, BetweenError> {
        let ball = self.wedge.ball(r);
        let seat = &self.wedge.seat;
        let zone = self.zone();
        let ids = self.body.faces().map(Face::id);
        let others: Vec<FaceId> = ids.filter(|&f| !self.changes(pieces, f)).collect();
        if let Some(&face) = others.iter().find(|&&f| changes.faces.kept(f).is_empty()) {
            return Err(BetweenError::InTheWay { face });
        }
        if let Some(face) = self.apart((&body, rounds), &others, budget, cx)? {
            return Err(BetweenError::InTheWay { face });
        }
        let mut work = Work {
            budget,
            stop: cx.stop,
        };
        let mut made = Vec::with_capacity(rounds.len());
        let mut heights = Vec::with_capacity(rounds.len());
        for &face in rounds {
            let radius = match body.face(face).map(Face::surface) {
                Some(Surface::Cylinder(c)) => c.radius().mm(),
                _ => return Err(BetweenError::NotPlaced),
            };
            if (radius - r).abs() > zone * STRAY {
                return Err(BetweenError::NotPlaced);
            }
            let over = span(&body, &[face], seat.z, seat, &mut work)?;
            heights.push(over);
            // the stretch it is of: the lowest places each wall's face
            let mid = 0.5 * (over[0] + over[1]);
            let piece = pieces.iter().find(|p| {
                let [a, b] = [0, 1].map(|at| p.ends[0].get(at).map(|e| e.height));
                a.is_some_and(|a| a <= mid) && b.is_some_and(|b| mid <= b)
            });
            let piece = piece.ok_or(BetweenError::NotPlaced)?;
            let mut feet = Vec::with_capacity(2);
            for (ends, foot) in piece.ends.iter().zip(ball.feet) {
                feet.push((ends.first().ok_or(BetweenError::Definition)?.on, foot));
            }
            let mut feet: [(FaceId, Point2); 2] =
                feet.try_into().map_err(|_| BetweenError::Definition)?;
            if self.turned {
                feet.reverse();
            }
            let blend = definition(self.body, seat, &ball, feet, over, self.wedge.open, cx)
                .ok_or(BetweenError::Definition)?;
            made.push(MadeBetween {
                face,
                between: feet.map(|(on, _)| on),
                ask: self.ask,
                blend: MadeBlend::Rolled(blend),
                contact: None,
            });
        }
        if made.len() < pieces.len() {
            return Err(BetweenError::NotPlaced);
        }
        // none of the others may lie in what was filled or taken off
        for &face in &others {
            work.pay(1)?;
            let at = self.body.face(face).and_then(|f| f.uses().next());
            let Some(p) = at.map(|u| u.edge().start().point()) else {
                continue;
            };
            let h = seat.height(p);
            let along = heights.iter().any(|o| h >= o[0] - zone && h <= o[1] + zone);
            if !(along && self.wedge.holds(&ball, p, zone)) {
                continue;
            }
            let proofs = cx.settings.proofs;
            match classify_point_under(&body, p, proofs, work.budget, work.stop) {
                Ok(PointClass::On(_)) => {}
                Ok(_) => return Err(BetweenError::InTheWay { face }),
                Err(e) => return Err(BetweenError::clearance(e.into(), face)),
            }
        }
        Ok(Filled {
            body,
            changes,
            made,
            warnings,
        })
    }
}

/// A flat end of a filling, and the heights it reaches over it.
struct EndOver {
    by: Surface,
    over: [f64; 2],
}

/// How far from `p` along the unit `d` the first side of the line through `corners` lies.
fn hit(p: Point2, d: Vec2, corners: &[Point2]) -> Option<f64> {
    let sides = corners.iter().zip(corners.iter().skip(1));
    sides
        .filter_map(|(&a, &b)| {
            let (side, to) = (b - a, a - p);
            let turn = d.cross(side);
            let (far, at) = (to.cross(side) / turn, to.cross(d) / turn);
            (far > 0.0 && (0.0..=1.0).contains(&at)).then_some(far)
        })
        .min_by(f64::total_cmp)
}
