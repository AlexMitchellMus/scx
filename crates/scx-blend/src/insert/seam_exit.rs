// Written for solidcorex. Apache-2.0.
//! Where a support's seam that ends on a blended chain leaves the strip the blend takes (row
//! `PF7074`). The seam's foot is a vertex of the chain where two links run on smoothly
//! ([`JoinKind::Plain`]), so it lies inside the removed strip. The strip's border on the
//! support is the chain's rails, and the seam may leave it across any of them: a rail of its
//! own two links, or one further along (a sphere's seam meeting the junction loop of a box
//! just short of the box's rounded upright edge leaves across that corner's rail).
//!
//! Every rail of the chain on the seam's face is read, on the one reading of a seam
//! ([`scx_brep::seam::SeamPiece::meets`]), before anything is written. The seam is not moved: its one
//! transversal crossing from the strip into the kept face is where it ends from then on.
//!
//! It ends at a rail's own end only where that end stands on the seam, within the zone of it, and
//! the rail between the crossing and the end is proved to stay so. A crossing farther from an
//! end than that is a vertex of its own, however short the edge between them. None, several, or
//! a touch of what is kept of the seam refuses by name.
//!
//! **A seam in pieces** ([`Insert::last_exit`], #2623). A wall pulled up by a part joined onto it has
//! the seams of both, one over the other, and between them what is left of the old rim: one run with a
//! step in it. A blend larger than the pull leaves the wall below the step, across the old wall's seam.
//! Where the border passes over such a run several times or runs along a piece of it, the seam is kept
//! from its far end to the first passage met from there, as [`super::seam_foot`] keeps one; the rest
//! goes. A closed edge has its seam at its own vertex, and its rail is cut there by
//! [`Insert::crossings`], which looks at the seam's first piece alone: past that piece it is read here.

use super::clear::pay;
use super::seam_foot::FootCut;
use super::{
    CornerKind, EdgeId, FaceId, FaceRail, Insert, InsertError, JoinKind, Point3, VertexId, spend,
};
use crate::geom::BlendFace;
use core::cell::OnceCell;
use core::cmp::Ordering;
use scx_brep::seam::{
    Bound, Contacts, Found, Met, OnWall, SeamEdge, Stand, Turn, Unread, seam_edges_paid,
};
use scx_num::budget::Budget;
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_surface::{Aim, GapError, Short, curve_curve_gap};
use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

/// The most pairs of pieces one search for the places where two curves come near each other looks at
/// ([`scx_curve::Curve::proved_places`]): what it is charged.
const PLACES: u64 = 2048;

/// The seams read so far, and the draft's edges by the vertices they end at.
#[derive(Debug, Default)]
struct SeamsOf {
    /// Each face's seam pieces by their edges, read the first time one of its seams is asked for;
    /// `None` for a face whose seams are not read.
    faces: BTreeMap<FaceId, Option<BTreeMap<EdgeId, SeamEdge>>>,
    /// Each vertex's edges in id order, a closed one once.
    stars: Option<BTreeMap<VertexId, Vec<EdgeId>>>,
}

impl SeamsOf {
    /// The edges that end at `v`.
    ///
    /// # Errors
    ///
    /// [`InsertError::Exhausted`] and [`InsertError::Stopped`]: the table is paid for before it is
    /// read.
    // perf: one read of the draft's edge table for all the seams of a blend: a draft finds a
    // vertex's edges by the whole of it. Only where a seam is followed
    fn star(
        &mut self,
        v: VertexId,
        of: &Insert<'_>,
        budget: &mut Budget,
    ) -> Result<&[EdgeId], InsertError> {
        if self.stars.is_none() {
            pay(budget, of.stop, of.draft.edge_slots() as u64)?;
            let mut stars: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
            for e in of.draft.edges() {
                let [a, b] = e.ends();
                stars.entry(a).or_default().push(e.id());
                if b != a {
                    stars.entry(b).or_default().push(e.id());
                }
            }
            self.stars = Some(stars);
        }
        let star = self.stars.as_ref().and_then(|stars| stars.get(&v));
        Ok(star.map_or(&[], Vec::as_slice))
    }

    /// The seam pieces of `face`.
    ///
    /// # Errors
    ///
    /// [`InsertError::Exhausted`] and [`InsertError::Stopped`]: each step is paid for
    /// before it is done ([`seam_edges_paid`]).
    fn on(
        &mut self,
        face: FaceId,
        of: &Insert<'_>,
        budget: &mut Budget,
    ) -> Result<Option<&BTreeMap<EdgeId, SeamEdge>>, InsertError> {
        let slot = match self.faces.entry(face) {
            Entry::Occupied(read) => return Ok(read.into_mut().as_ref()),
            Entry::Vacant(slot) => slot,
        };
        let zone = of.body.resolution().zone().mm();
        let read = seam_edges_paid(of.draft, face, zone, &mut |n| pay(budget, of.stop, n))?.ok();
        let by_edge = |all: Vec<SeamEdge>| all.into_iter().map(|s| (s.edge, s)).collect();
        Ok(slot.insert(read.map(by_edge)).as_ref())
    }
}

/// Where a seam's foot lies.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Foot {
    /// In the strip: it is on the blended chain.
    Taken,
    /// In the strip or outside it: it is on an edge the strip crosses.
    Either,
}

/// Where on a rail a seam leaves the strip.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum At {
    /// Inside its run, at this parameter: the rail is cut there.
    Inside(f64),
    /// At its start (0) or end (1), whose vertex the seam takes.
    End(usize),
}

/// A seam's one exit from the strip of its chain.
#[derive(Debug, Clone)]
pub(super) struct SeamExit {
    /// The seam's edge at the chain, and the chain's vertex it ends at.
    pub(super) foot: (EdgeId, VertexId),
    /// The rail it leaves across: its chain, face and side.
    pub(super) rail: [usize; 3],
    pub(super) at: At,
    /// The piece of the seam that leaves (`foot`'s own unless the seam is split inside the
    /// strip), and that piece's vertex on the strip's side.
    pub(super) leaves: (EdgeId, VertexId),
    /// The pieces wholly inside the strip, each with its far vertex: they go.
    pub(super) gone: Vec<(EdgeId, VertexId)>,
    /// What it owes where a rail read to find it was not decided by proof ([`owes`]).
    pub(super) owed: Option<Owed>,
}

/// What [`Insert::seam_exits`] read before anything is written.
#[derive(Debug, Default)]
pub(super) struct SeamExits {
    /// Each seam read, by its edge and vertex on the chain: no other search looks for it.
    read: Vec<(EdgeId, VertexId)>,
    exits: Vec<SeamExit>,
    /// Those of the seams that end on an edge the strip crosses, at a vertex it takes
    /// ([`Insert::crossed_exits`]): written with that edge.
    crossed: Vec<SeamExit>,
    /// What the reading owes that a closed rim's seam leaves the strip in no piece but its first,
    /// by the rim's vertex: the crossing the rail's own reading finds there rests on it.
    past: BTreeMap<VertexId, Owed>,
}

impl SeamExits {
    /// What is owed for the seams at a closed rim's vertex `v` not to be crossed past their first
    /// piece. `None` where that is proved, or no seam there goes on.
    pub(super) fn owed_past(&self, v: VertexId) -> Option<Owed> {
        self.past.get(&v).copied()
    }

    /// Whether the seam `x` ending at `v` was read here.
    pub(super) fn holds(&self, x: EdgeId, v: VertexId) -> bool {
        self.read.contains(&(x, v))
    }

    /// The exits across one rail.
    pub(super) fn across(&self, rail: [usize; 3]) -> impl Iterator<Item = &SeamExit> {
        self.exits.iter().filter(move |e| e.rail == rail)
    }

    /// The exits of the seams that end on an edge the strip crosses, over every rail.
    pub(super) fn crossed(&self) -> &[SeamExit] {
        &self.crossed
    }

    /// The exit of a seam ending at `v` that `on` holds of.
    pub(super) fn at(&self, v: Option<VertexId>, on: impl Fn(EdgeId) -> bool) -> Option<&SeamExit> {
        self.exits
            .iter()
            .find(|e| Some(e.foot.1) == v && on(e.foot.0))
    }

    /// The exit of seam `x` ending at `v`.
    pub(super) fn of(&self, x: EdgeId, v: VertexId) -> Option<&SeamExit> {
        self.exits.iter().find(|e| e.foot == (x, v))
    }
}

/// What two readings owe together: the first's, unless only the second owes, or the first owes no
/// more than a rail's own gap ([`Owed::RailEnd`]) and the second something else.
fn owes(a: Option<Owed>, b: Option<Owed>) -> Option<Owed> {
    match (a, b) {
        (None | Some(Owed::RailEnd), Some(b)) => Some(b),
        (a, _) => a,
    }
}

/// One rail read against one piece of a seam: what it owes, `None` where it is proved.
struct Reading {
    owed: Option<Owed>,
}

/// A place on the seam, going from its foot: the piece of its run, and how far along that piece in
/// its parameter. The vertex two pieces share is the later one's start.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
struct Along(usize, f64);

/// A place on the seam, and the vertex between two of its pieces where it is that.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Place {
    along: Along,
    joint: Option<VertexId>,
}

/// One end of a rail that stands on the seam.
#[derive(Debug, Clone, Copy)]
struct Standing {
    point: Point3,
    place: Place,
    rail: [usize; 3],
    end: usize,
    /// The chain's vertex the end is made at: the next rail's end there has the same.
    key: VertexId,
    /// Whether the face's loop arrives at the seam by this end, or leaves it.
    arrives: bool,
    /// The side the rail runs on beside the end: positive where the kept face lies ahead.
    side: f64,
}

/// One passage of the strip's border over the seam.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Passage {
    point: Point3,
    place: Place,
    rail: [usize; 3],
    at: At,
    /// The chain's vertex of the rail's end it is at, where it is at one.
    key: Option<VertexId>,
    /// From the strip into the kept face, going along the seam from its foot.
    out: bool,
}

/// One place where the strip's border comes to the seam and goes back to the side it came from.
#[derive(Debug, Clone, Copy)]
struct Touched {
    point: Point3,
    along: Along,
    /// The chain's vertex, where two rails' ends make it.
    key: Option<VertexId>,
}

/// Where the strip's border leaves what was read of a seam for the last time ([`Border::last_exit`]).
#[derive(Debug, Clone, Copy, PartialEq)]
enum Last {
    /// Here, out of the strip.
    Out(Passage),
    /// It does not come to what was read at all.
    Elsewhere,
    /// The seam ends in the strip, or the border comes to it again beside that passage or past it.
    Undecided,
}

/// Where a seam in pieces leaves its strip ([`Insert::last_exit`]).
#[derive(Debug)]
enum Left {
    /// Here.
    At(SeamExit),
    /// In none of the pieces read, and what that owes.
    Nowhere(Option<Owed>),
    /// No rail of the strip lies on its face: the seam is not this reading's.
    OffFace,
}

/// What the rails of a strip do with one seam.
#[derive(Debug, Default)]
struct Border {
    standing: Vec<Standing>,
    passed: Vec<Passage>,
    touched: Vec<Touched>,
}

impl Border {
    /// The one passage out of the strip, points within `reach` being one. `None` where there is
    /// none, or several, or the border touches what is kept of the seam past it, a point neither
    /// would have a vertex at. (What it touches nearer the foot goes.)
    fn one_exit(mut self, reach: f64) -> Option<Passage> {
        self.at_ends(reach)?;
        let mut places: Vec<Passage> = Vec::new();
        for p in self.passed {
            // one passage read on both pieces at the vertex they share
            if !places.iter().any(|q| {
                q.place.joint.is_some()
                    && q.place.joint == p.place.joint
                    && (q.rail, q.key, q.out) == (p.rail, p.key, p.out)
                    && q.point.distance(p.point) <= reach
            }) {
                places.push(p);
            }
        }
        let [p] = places[..] else {
            return None;
        };
        let touches_kept = self.touched.iter().any(|t| {
            !(t.key.is_some() && t.key == p.key)
                && (t.along >= p.place.along || t.point.distance(p.point) <= reach)
        });
        (p.out && !touches_kept).then_some(p)
    }

    /// The passage farthest from the foot, where it goes out of the strip and the border does not come to
    /// the seam again within `reach` of it or past it.
    fn last_exit(mut self, reach: f64) -> Last {
        if self.at_ends(reach).is_none() {
            return Last::Undecided;
        }
        let along = |p: &&Passage| p.place.along;
        let last = (self.passed.iter())
            .max_by(|a, b| along(a).partial_cmp(&along(b)).unwrap_or(Ordering::Equal));
        let Some(&last) = last else {
            return if self.touched.is_empty() {
                Last::Elsewhere
            } else {
                Last::Undecided
            };
        };
        let near = |p: Point3| p.distance(last.point) <= reach;
        let again = (self.passed.iter()).filter(|p| near(p.point)).count() > 1
            || (self.touched.iter()).any(|t| {
                !(t.key.is_some() && t.key == last.key)
                    && (t.along >= last.place.along || near(t.point))
            });
        if last.out && !again {
            Last::Out(last)
        } else {
            Last::Undecided
        }
    }

    /// Whether the seam's foot is outside the strip: the border's first passage over the seam goes
    /// into the strip, or there is none. `None` where a touch lies nearer the foot, or beside that
    /// first passage another that goes the other way: the two are not told apart.
    fn starts_outside(&self) -> Option<bool> {
        let along = |p: &&Passage| p.place.along;
        let first = self
            .passed
            .iter()
            .min_by(|a, b| along(a).partial_cmp(&along(b)).unwrap_or(Ordering::Equal));
        let Some(first) = first else {
            return self.touched.is_empty().then_some(true);
        };
        let nearer = self.touched.iter().any(|t| t.along <= first.place.along);
        let both =
            (self.passed.iter()).any(|p| p.place.along == first.place.along && p.out != first.out);
        (!nearer && !both).then_some(!first.out)
    }

    /// The two rails' ends at one vertex of the chain are one place: a passage where the border
    /// changes sides there, else a touch, which is no exit. `None` where that is not decided:
    /// one of the two is off the seam, they stand apart or on two pieces, or one runs along it.
    fn at_ends(&mut self, reach: f64) -> Option<()> {
        let standing = core::mem::take(&mut self.standing);
        let mut ends: Vec<Standing> = Vec::new();
        for s in standing {
            match ends.iter().find(|e| (e.rail, e.end) == (s.rail, s.end)) {
                None => ends.push(s),
                // read on both pieces at the vertex they share, the side the same
                Some(e)
                    if e.place.joint.is_some()
                        && e.place.joint == s.place.joint
                        && (e.side > 0.0, e.side < 0.0) == (s.side > 0.0, s.side < 0.0) => {}
                Some(_) => return None,
            }
        }
        while let Some(one) = ends.pop() {
            let (here, rest): (Vec<_>, Vec<_>) = ends.into_iter().partition(|e| e.key == one.key);
            ends = rest;
            let (a, b) = match here.as_slice() {
                [other] if one.arrives && !other.arrives => (one, *other),
                [other] if other.arrives && !one.arrives => (*other, one),
                _ => return None,
            };
            if a.side == 0.0
                || b.side == 0.0
                || a.place.along.0 != b.place.along.0
                || a.point.distance(b.point) > reach
            {
                return None;
            }
            if (a.side > 0.0) == (b.side > 0.0) {
                self.touched.extend([a, b].map(|s| Touched {
                    point: s.point,
                    along: s.place.along,
                    key: Some(s.key),
                }));
            } else {
                self.passed.push(Passage {
                    point: a.point,
                    place: a.place,
                    rail: a.rail,
                    at: At::End(a.end),
                    key: Some(a.key),
                    out: b.side > 0.0,
                });
            }
        }
        Some(())
    }
}

/// The pieces of a seam from its foot, each with the vertex it starts from.
struct Run<'a>(&'a [SeamEdge], Vec<VertexId>);

impl<'a> Run<'a> {
    /// `pieces`, the first of them from its end at `foot`.
    fn new(pieces: &'a [SeamEdge], foot: VertexId) -> Self {
        let mut from = Vec::with_capacity(pieces.len());
        let mut at = foot;
        for s in pieces {
            from.push(at);
            at = if s.ends[0] == at {
                s.ends[1]
            } else {
                s.ends[0]
            };
        }
        Self(pieces, from)
    }

    /// The exit at `p` of the seam that ends at `foot`: the pieces before `p`'s go. `None` where the
    /// run has no such piece.
    fn exit(&self, foot: (EdgeId, VertexId), p: &Passage, owed: Option<Owed>) -> Option<SeamExit> {
        let piece = p.place.along.0;
        let (last, &start) = (self.0.get(piece)?, self.1.get(piece)?);
        let gone = (self.0.iter())
            .zip(self.1.iter().skip(1))
            .take(piece)
            .map(|(s, &far)| (s.edge, far))
            .collect();
        Some(SeamExit {
            foot,
            rail: p.rail,
            at: p.at,
            leaves: (last.edge, start),
            gone,
            owed,
        })
    }

    /// Where `stand` on piece `i` is, going from the foot. `None` where the run has no such piece.
    fn place(&self, i: usize, stand: Stand) -> Option<Place> {
        let (s, &start) = (self.0.get(i)?, self.1.get(i)?);
        let its = s.piece.interval();
        let turned = s.ends[0] != start;
        let along = |t: f64| Along(i, if turned { its.max() - t } else { t - its.min() });
        Some(match stand {
            Stand::Inside(t) => Place {
                along: along(t),
                joint: None,
            },
            Stand::End(k) if (k == 1) == turned => Place {
                along: Along(i, 0.0),
                joint: (i > 0).then_some(start),
            },
            // its far end: the next piece's start, where there is one
            Stand::End(_) => match self.1.get(i + 1) {
                Some(&next) => Place {
                    along: Along(i + 1, 0.0),
                    joint: Some(next),
                },
                None => Place {
                    along: Along(i, its.length()),
                    joint: None,
                },
            },
        })
    }
}

impl Insert<'_> {
    /// Each seam's exit from its chain's strip, over every chain of `all`.
    ///
    /// # Errors
    ///
    /// [`InsertError::SeamUndecided`] where a rail's crossings with a seam are not decided, the
    /// seam does not leave the strip exactly once, or the kept seam touches the strip's border.
    pub(super) fn seam_exits(
        &self,
        all: &[Vec<BlendFace>],
        budget: &mut Budget,
    ) -> Result<SeamExits, InsertError> {
        let mut out = SeamExits::default();
        let mut seams = SeamsOf::default();
        // perf: both are made for the first seam that asks, and most blends have none
        let turns = OnceCell::new();
        for (chain, got) in all.iter().enumerate() {
            let strip = OnceCell::new();
            let mut joins: Vec<VertexId> = Vec::new();
            let mut closed = Vec::new();
            for f in got {
                let Some(ends) = self.old_ends(f) else {
                    continue;
                };
                if ends[0] == ends[1] {
                    closed.push(ends[0]);
                }
                joins.extend(self.all_ends(f));
            }
            joins.sort_unstable();
            joins.dedup();
            // a closed edge's rail is split at its own vertex (row BL33); a seam there is read
            // here only where it leaves the strip past its first piece
            closed.sort_unstable();
            closed.dedup();
            joins.retain(|v| !closed.contains(v));
            for v in joins {
                let join =
                    (self.plan.corner(v)).filter(|c| c.kind() == CornerKind::Join(JoinKind::Plain));
                let others = match join {
                    Some(corner) => corner.others().to_vec(),
                    // no corner of the plan, but the vertex a seam parts a pair at (row PF7118)
                    None => self.beside_pair(got, v),
                };
                for x in others {
                    if self.ended_apart(x, v) {
                        continue;
                    }
                    let Some((face, run)) = self.seam_run(x, v, &mut seams, budget)? else {
                        continue;
                    };
                    let strip = strip.get_or_init(|| {
                        self.strip(all, chain, turns.get_or_init(|| self.turns(all)))
                    });
                    let exit = if run.len() > 1 {
                        match self.last_exit(strip, (x, v), face, (&run, 0), budget)? {
                            Left::At(exit) => Some(exit),
                            Left::OffFace => None,
                            // it starts in the strip, and nothing it crosses lets it out
                            Left::Nowhere(_) => {
                                return Err(InsertError::SeamUndecided {
                                    face,
                                    seam: x,
                                    edge: x,
                                });
                            }
                        }
                    } else {
                        self.seam_exit(strip, (x, v), face, &run, budget)?
                    };
                    if let Some(exit) = exit {
                        out.read.push((x, v));
                        out.exits.push(exit);
                    }
                }
            }
            for v in closed {
                for x in self.split_seams(v, budget)? {
                    if out.holds(x, v) || self.ended_apart(x, v) {
                        continue;
                    }
                    let Some((face, run)) = self.seam_run(x, v, &mut seams, budget)? else {
                        continue;
                    };
                    let strip = strip.get_or_init(|| {
                        self.strip(all, chain, turns.get_or_init(|| self.turns(all)))
                    });
                    // in the piece that ends on the rim the rail's own reading finds it
                    // ([`Insert::crossings`]), and says so where nothing is found. That reading sees
                    // no other piece, so it is asked only where none of them is crossed
                    match self.last_exit(strip, (x, v), face, (&run, 1), budget)? {
                        Left::At(exit) => {
                            out.read.push((x, v));
                            out.exits.push(exit);
                        }
                        Left::Nowhere(Some(owed)) => {
                            let both = owes(out.past.get(&v).copied(), Some(owed));
                            out.past.extend(both.map(|o| (v, o)));
                        }
                        Left::Nowhere(None) | Left::OffFace => {}
                    }
                }
            }
            for (x, w) in self.passed_seams(got, budget)? {
                if out.holds(x, w) || self.ended_apart(x, w) {
                    continue;
                }
                let Some((face, run)) = self.seam_run(x, w, &mut seams, budget)? else {
                    continue;
                };
                spend(budget, self.stop)?;
                let strip = strip
                    .get_or_init(|| self.strip(all, chain, turns.get_or_init(|| self.turns(all))));
                if let Some(exit) = self.seam_exit(strip, (x, w), face, &run, budget)? {
                    out.read.push((x, w));
                    out.exits.push(exit);
                }
            }
            self.crossed_exits((chain, got), &mut out, &mut seams, budget)?;
        }
        Ok(out)
    }

    /// The seams at a closed edge's vertex `v` that go on past their other end in another piece of
    /// one face: two walls joined end to end keep each its own seam, and what is left of the edge
    /// between them runs from the one to the other.
    ///
    /// # Errors
    ///
    /// [`InsertError::Exhausted`] and [`InsertError::Stopped`]: each edge at `v` takes a unit.
    // perf: topology alone, so a rim whose seam is one piece reads no face. The body has each
    // vertex's edges at hand; what the draft made of them since is [`Self::seam_run`]'s to say
    fn split_seams(&self, v: VertexId, budget: &mut Budget) -> Result<Vec<EdgeId>, InsertError> {
        let face_of = |x: EdgeId| {
            let e = self.body.edge(x)?;
            let mut fins = e.fins().map(|f| f.face);
            match (fins.next(), fins.next(), fins.next()) {
                (Some(a), Some(b), None) if a == b && e.ends()[0] != e.ends()[1] => Some(a),
                _ => None,
            }
        };
        let goes_on = |x: EdgeId| {
            let face = face_of(x)?;
            let far = self.body.edge(x)?.ends().into_iter().find(|&w| w != v)?;
            let mut on = self.body.vertex(far)?.edges().map(scx_brep::Edge::id);
            let two = (on.next()?, on.next()?, on.next());
            let (a, b, None) = two else { return None };
            let next = if a == x { b } else { a };
            (face_of(next)? == face).then_some(x)
        };
        let mut out = Vec::new();
        for &x in self.plan.corner(v).map_or(&[][..], |c| c.others()) {
            spend(budget, self.stop)?;
            out.extend(goes_on(x));
        }
        Ok(out)
    }

    /// Whether a roll takes the edge `x` or ends it anew at `v`: it has no exit of its own there.
    fn ended_apart(&self, x: EdgeId, v: VertexId) -> bool {
        self.rolls.removes(x)
            || self.rolls.sliver_reend(x, v).is_some()
            || self.back_over(x, v).is_some()
            || self.rolled_past(v, x).is_some()
    }

    /// The seams that end inside the strip of `got` beside a corner, not on the chain: a rail's end
    /// at the corner lies past the seam's vertex on the side edge ([`Insert::seam_steps_to`]), and
    /// the rail does not cross the seam on its way there (row `PF11507`: a post's seam under the
    /// round of a slot's upright, along it). It leaves the strip across a rail further along.
    fn passed_seams(
        &self,
        got: &[BlendFace],
        budget: &mut Budget,
    ) -> Result<Vec<(EdgeId, VertexId)>, InsertError> {
        let mut out = Vec::new();
        for f in got {
            spend(budget, self.stop)?;
            let Some(ends) = self.old_ends(f).filter(|e| e[0] != e[1]) else {
                continue;
            };
            for r in f.rails().iter().filter(|r| !r.is_pole()) {
                for v in ends {
                    for (seam, at, found) in self.steps_crossed(v, r, budget)? {
                        if found.is_none() {
                            out.push((seam, at));
                        }
                    }
                }
            }
        }
        Ok(out)
    }

    /// The exits of the seams that end at a vertex of an edge the closed round `got` rolls over
    /// and back ([`Insert::creased_closed`]), where the strip takes that vertex: a circle has one,
    /// and it may lie anywhere on it, so on the arc the round covers too.
    ///
    /// # Errors
    ///
    /// [`InsertError::SeamUndecided`] as [`Self::seam_exits`] has it.
    fn crossed_exits(
        &self,
        (chain, got): (usize, &[BlendFace]),
        out: &mut SeamExits,
        seams: &mut SeamsOf,
        budget: &mut Budget,
    ) -> Result<(), InsertError> {
        let Some((edge, creases)) = self.creased_closed() else {
            return Ok(());
        };
        if !got.iter().any(|f| f.covers(edge)) {
            return Ok(());
        }
        for crease in creases {
            let Some(mut ends) = self.draft.edge(crease).map(|e| e.ends().to_vec()) else {
                continue;
            };
            ends.dedup();
            for v in ends {
                let mut others: Vec<EdgeId> = Vec::new();
                for x in self.draft.vertex(v).iter().flat_map(|x| x.edges()) {
                    spend(budget, self.stop)?;
                    if x.id() != crease {
                        others.push(x.id());
                    }
                }
                for x in others {
                    let Some((face, run)) = self.seam_run(x, v, seams, budget)? else {
                        continue;
                    };
                    out.crossed.extend(self.seam_exit_of(
                        &[(chain, got)],
                        (x, v),
                        face,
                        (&run, Foot::Either),
                        budget,
                    )?);
                }
            }
        }
        Ok(())
    }

    /// The cuts `feet` for seams whose feet go (row `PF7121`), without those that are the place
    /// a seam's exit was read at already: the same rail, within the zone.
    ///
    /// # Errors
    ///
    /// [`InsertError::SeamUndecided`] where the two readings end one seam at two places.
    pub(super) fn feet_beside_exits(
        &self,
        feet: Vec<FootCut>,
        all: &[Vec<BlendFace>],
    ) -> Result<Vec<FootCut>, InsertError> {
        let zone = self.body.resolution().zone().mm();
        let mut out = Vec::with_capacity(feet.len());
        for c in feet {
            let exit = self.exits.exits.iter().find(|e| {
                e.foot.0 == c.seam || e.leaves.0 == c.seam || e.gone.iter().any(|g| g.0 == c.seam)
            });
            let Some(e) = exit else {
                out.push(c);
                continue;
            };
            let [chain, i, j] = c.rail;
            let link = all.get(chain).and_then(|got| got.get(i));
            let same = e.rail == c.rail
                && link.and_then(|f| f.rails().get(j)).is_some_and(|r| {
                    let t = match e.at {
                        At::Inside(t) => t,
                        At::End(0) => r.over().min(),
                        At::End(_) => r.over().max(),
                    };
                    r.curve().point(t).distance(r.curve().point(c.t)) <= zone
                });
            if !same {
                let face = (self.draft.edge(c.seam)).and_then(|e| e.fins().next().map(|f| f.face));
                let (Some(face), Some(link)) = (face, link) else {
                    return Err(InsertError::Trim {
                        edge: c.seam,
                        vertex: c.foot,
                    });
                };
                return Err(InsertError::SeamUndecided {
                    face,
                    seam: c.seam,
                    edge: link.lead(),
                });
            }
        }
        Ok(out)
    }

    /// The chains whose rails border one strip with those of `chain`: itself, and each chain that
    /// goes on from one of them at a Turn, where the two rounds' rails end at one mitre. A seam
    /// whose foot is within a round of the corner leaves across the next chain's rail.
    fn strip<'b>(
        &self,
        all: &'b [Vec<BlendFace>],
        chain: usize,
        turns: &BTreeMap<VertexId, Vec<usize>>,
    ) -> Vec<(usize, &'b [BlendFace])> {
        let mut on = vec![chain];
        let mut held = BTreeSet::from([chain]);
        let mut next = 0;
        while let Some(got) = on.get(next).and_then(|&k| all.get(k)) {
            next += 1;
            for v in self.ends_of(got) {
                for &k in turns.get(&v).into_iter().flatten() {
                    if held.insert(k) {
                        on.push(k);
                    }
                }
            }
        }
        on.into_iter()
            .filter_map(|k| Some((k, all.get(k)?.as_slice())))
            .collect()
    }

    /// The edges that end at `v` beside a pair of `got`'s that a seam parts there: none where `v`
    /// is no such vertex.
    pub(super) fn beside_pair<'b>(
        &self,
        got: impl IntoIterator<Item = &'b BlendFace>,
        v: VertexId,
    ) -> Vec<EdgeId> {
        // the body's own ends: the draft's edges may be in the blend's hands by now
        let parted = got.into_iter().find(|f| {
            f.edges().single().is_none()
                && (f.edges().ends(self.body)).is_some_and(|ends| !ends.contains(&v))
                && (f.edges().iter().filter_map(|e| self.body.edge(e)))
                    .any(|e| e.ends().contains(&v))
        });
        let Some((f, at)) = parted.zip(self.body.vertex(v)) else {
            return Vec::new();
        };
        (at.edges().map(scx_brep::Edge::id))
            .filter(|&e| !f.covers(e))
            .collect()
    }

    /// The ends of a chain's edges.
    fn ends_of<'b>(&'b self, got: &'b [BlendFace]) -> impl Iterator<Item = VertexId> + 'b {
        got.iter().flat_map(move |f| self.all_ends(f))
    }

    /// The chains that end at each Turn.
    fn turns(&self, all: &[Vec<BlendFace>]) -> BTreeMap<VertexId, Vec<usize>> {
        let mut at: BTreeMap<VertexId, Vec<usize>> = BTreeMap::new();
        for (k, got) in all.iter().enumerate() {
            for v in self.ends_of(got) {
                if (self.plan.corner(v)).is_some_and(|c| c.kind() == CornerKind::Turn) {
                    at.entry(v).or_default().push(k);
                }
            }
        }
        at
    }

    /// The seam from edge `x` at its end `v`, on into the pieces a vertex of the seam alone
    /// splits it in, and its face. `None` where `x` is no seam.
    ///
    /// # Errors
    ///
    /// [`InsertError::Exhausted`] and [`InsertError::Stopped`]: a face's seams are read once
    /// ([`SeamsOf`]), paid for before, and each piece passed takes a unit.
    fn seam_run(
        &self,
        x: EdgeId,
        v: VertexId,
        seams: &mut SeamsOf,
        budget: &mut Budget,
    ) -> Result<Option<(FaceId, Vec<SeamEdge>)>, InsertError> {
        spend(budget, self.stop)?;
        let Some(e) = self.draft.edge(x) else {
            return Ok(None);
        };
        let mut fins = e.fins().map(|f| f.face);
        let (Some(face), Some(twin), None) = (fins.next(), fins.next(), fins.next()) else {
            return Ok(None);
        };
        if face != twin || e.ends()[0] == e.ends()[1] {
            return Ok(None);
        }
        let mut run: Vec<SeamEdge> = Vec::new();
        let mut passed: BTreeSet<EdgeId> = BTreeSet::new();
        let (mut at, mut next) = (v, x);
        loop {
            spend(budget, self.stop)?;
            let read = seams.on(face, self, budget)?;
            let Some(s) = read.and_then(|p| p.get(&next)).filter(|s| !s.slit) else {
                return Ok(None);
            };
            let far = if s.ends[0] == at {
                s.ends[1]
            } else {
                s.ends[0]
            };
            run.push(s.clone());
            passed.insert(next);
            // on through a vertex only the seam's two pieces end at
            let on = match *seams.star(far, self, budget)? {
                [a, b] => Some([a, b]),
                _ => None,
            };
            let Some(pieces) = seams.on(face, self, budget)? else {
                return Ok(None);
            };
            let more =
                (on.into_iter().flatten()).find(|e| pieces.contains_key(e) && !passed.contains(e));
            let Some(more) = more else {
                return Ok(Some((face, run)));
            };
            (at, next) = (far, more);
        }
    }

    /// The one exit of the seam `run` of `face` from the `strip` of its chains. `None` where no
    /// rail of the strip lies on `face`: the seam is not this reading's.
    ///
    /// # Errors
    ///
    /// [`InsertError::SeamUndecided`] where it has none or several: a seam that starts inside the
    /// strip and is found to cross nothing has no place to end.
    fn seam_exit(
        &self,
        strip: &[(usize, &[BlendFace])],
        at: (EdgeId, VertexId),
        face: FaceId,
        run: &[SeamEdge],
        budget: &mut Budget,
    ) -> Result<Option<SeamExit>, InsertError> {
        self.seam_exit_of(strip, at, face, (run, Foot::Taken), budget)
    }

    /// [`Self::seam_exit`] of a seam whose foot is in the strip, or may be. `None` also where the
    /// foot is not: the strip's border does not cross the seam, or first crosses it inwards.
    fn seam_exit_of(
        &self,
        strip: &[(usize, &[BlendFace])],
        (x, v): (EdgeId, VertexId),
        face: FaceId,
        (run, foot): (&[SeamEdge], Foot),
        budget: &mut Budget,
    ) -> Result<Option<SeamExit>, InsertError> {
        let undecided = |edge: EdgeId| InsertError::SeamUndecided {
            face,
            seam: x,
            edge,
        };
        let run = Run::new(run, v);
        let mut border = Border::default();
        let (mut owed, mut any) = (None, false);
        let links = strip
            .iter()
            .flat_map(|&(chain, got)| got.iter().enumerate().map(move |(i, f)| (chain, i, f)));
        for (chain, i, f) in links {
            for (j, r) in f.rails().iter().enumerate() {
                if r.is_pole() || r.face() != face {
                    continue;
                }
                any = true;
                for piece in 0..run.0.len() {
                    let read = self
                        .read_rail(([chain, i, j], f, r), (piece, &run), &mut border, budget)?
                        .ok_or_else(|| undecided(f.lead()))?;
                    owed = owes(owed, read.owed);
                }
            }
        }
        if !any {
            return Ok(None);
        }
        if foot == Foot::Either {
            border.at_ends(self.reach).ok_or_else(|| undecided(x))?;
            if border.starts_outside().ok_or_else(|| undecided(x))? {
                return Ok(None);
            }
        }
        let p = border.one_exit(self.reach).ok_or_else(|| undecided(x))?;
        let exit = run.exit((x, v), &p, owed);
        exit.map(Some).ok_or_else(|| undecided(x))
    }

    /// Where the seam `run` of `face`, whose foot is in the `strip`, leaves the strip for the last
    /// time, read from its far end down to its piece `first`.
    ///
    /// Two walls joined end to end keep each its own seam, and what is left of the edge between them
    /// runs from the one to the other, along the rim: a rail may cross that step several times or run
    /// along it. What is kept, from the far end to the first passage met, lies in the kept face as a
    /// whole. What lies nearer the foot goes, in the strip or not: no other edge ends on it
    /// ([`Self::seam_run`]), so it is a cut in the face's chart alone, and the face needs one.
    ///
    /// # Errors
    ///
    /// [`InsertError::SeamUndecided`] where a piece before that passage is not decided, or the
    /// passage goes into the strip: another nearer the foot would leave the seam in the strip.
    // perf: from the far end, so the pieces before the exit are not read
    fn last_exit(
        &self,
        strip: &[(usize, &[BlendFace])],
        foot: (EdgeId, VertexId),
        face: FaceId,
        (run, first): (&[SeamEdge], usize),
        budget: &mut Budget,
    ) -> Result<Left, InsertError> {
        let undecided = |edge: EdgeId| InsertError::SeamUndecided {
            face,
            seam: foot.0,
            edge,
        };
        let mut rails = Vec::new();
        for &(chain, got) in strip {
            for (i, f) in got.iter().enumerate() {
                spend(budget, self.stop)?;
                let on = (f.rails().iter().enumerate())
                    .filter(|(_, r)| !r.is_pole() && r.face() == face);
                rails.extend(on.map(|(j, r)| ([chain, i, j], f, r)));
            }
        }
        if rails.is_empty() {
            return Ok(Left::OffFace);
        }
        let run = Run::new(run, foot.1);
        // the pieces past the exit are not crossed: it owes that as well
        let mut owed = None;
        for piece in (first..run.0.len()).rev() {
            let mut border = Border::default();
            let (mut owes_here, mut unread) = (None, None);
            for &rail in &rails {
                let Some(read) = self.read_rail(rail, (piece, &run), &mut border, budget)? else {
                    unread = Some(rail.1.lead());
                    break;
                };
                owes_here = owes(owes_here, read.owed);
            }
            let last = if unread.is_none() {
                border.last_exit(self.reach)
            } else {
                Last::Undecided
            };
            // a rail along the piece at the zone's very edge isn't read, but doesn't cross it either
            if last == Last::Undecided && self.clear_of(&rails, run.0.get(piece), budget)? {
                continue;
            }
            owed = owes(owed, owes_here);
            match last {
                Last::Undecided => return Err(undecided(unread.unwrap_or(foot.0))),
                Last::Elsewhere => {}
                Last::Out(p) => {
                    let exit = run.exit(foot, &p, owed);
                    return exit.map(Left::At).ok_or_else(|| undecided(foot.0));
                }
            }
        }
        Ok(Left::Nowhere(owed))
    }

    /// Whether every one of `rails` is proved to stay more than half the zone away from the piece
    /// `s` of a seam: none crosses it, however near the zone's edge it runs.
    // perf: one search a rail, only where the piece's own reading is not decided
    fn clear_of(
        &self,
        rails: &[([usize; 3], &BlendFace, &FaceRail)],
        s: Option<&SeamEdge>,
        budget: &mut Budget,
    ) -> Result<bool, InsertError> {
        let Some(s) = s else {
            return Ok(false);
        };
        let half = 0.5 * self.body.resolution().zone().mm();
        for (_, _, r) in rails {
            pay(budget, self.stop, PLACES)?;
            let (seam, its) = (s.piece.curve(), s.piece.interval());
            let places = (r.curve()).proved_places(r.over(), seam, its, half, self.stop)?;
            if !places.is_some_and(|p| p.is_empty()) {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Whether rail `r` between its parameters `a` and `b` stays within the zone of the piece `s`
    /// of the seam, proved either way; `None` where neither is.
    // perf: one gap search, only for a crossing beside an end that stands on the seam
    fn stays_within(
        &self,
        r: &FaceRail,
        (a, b): (f64, f64),
        s: &SeamEdge,
        budget: &mut Budget,
    ) -> Result<Option<bool>, InsertError> {
        let Some(over) = Extent1d::new(a.min(b), a.max(b)) else {
            return Ok(None);
        };
        let zone = self.body.resolution().zone().mm();
        let (seam, its) = (s.piece.curve(), s.piece.interval());
        let near = Aim::near(zone);
        match curve_curve_gap(r.curve(), &over, seam, &its, near, budget, self.stop) {
            Ok(gap) => Ok(gap.exceeds(zone).map(|past| !past)),
            Err(GapError::Undecided { why, reached }) => match why {
                Short::Stopped => Err(InsertError::Stopped),
                Short::Exhausted(e) => Err(e.into()),
                _ => Ok(reached.exceeds(zone).map(|past| !past)),
            },
            Err(_) => Ok(None),
        }
    }

    /// Reads one rail against one piece of the seam `run`: its passages and touches, and its ends
    /// that stand on the piece. What the reading owes where it is not proved (a rail's own gap
    /// unproved: [`Owed::RailEnd`]); `None` where undecided.
    fn read_rail(
        &self,
        (rail, f, r): ([usize; 3], &BlendFace, &FaceRail),
        (piece, run): (usize, &Run<'_>),
        border: &mut Border,
        budget: &mut Budget,
    ) -> Result<Option<Reading>, InsertError> {
        spend(budget, self.stop)?;
        let (Some(s), Some(&start)) = (run.0.get(piece), run.1.get(piece)) else {
            return Ok(None);
        };
        let Some(keys) = self
            .old_ends(f)
            .map(|[a, b]| super::seam_keys(f, if f.against { [b, a] } else { [a, b] }))
        else {
            return Ok(None);
        };
        let over = r.over();
        let on_wall = OnWall {
            curve: r.curve(),
            pcurve: r.on_support(),
            over,
            gap: match (r.bound(), f.sampled()) {
                (None, _) => Bound::Unknown,
                // a closed form's 0 on a net states no measure ([`FaceRail::bound`])
                (Some(b), None) if b == 0.0 && r.closed_form() && f.exact().is_none() => {
                    Bound::Unknown
                }
                (Some(b), None) => Bound::Proved(b),
                (Some(b), Some(_)) => Bound::Sampled(b),
            },
            // no end of a rail is a vertex of the seam yet
            held: [None; 2],
        };
        let first = s.piece.meets(&on_wall, budget, self.stop);
        // perf: where the rail's gap alone is in doubt (too loose, not known, or measured at
        // samples: main's closed forms on a net state none, a rail traced sampled no proved one)
        // it is measured against its curve, by proof, and the rail read once more
        let near = match &first {
            Ok(Met::Undecided(u))
                if (u.unproved.as_ref()).is_none_or(|u| u.as_pcurve || u.owed.is_none()) =>
            {
                s.piece.gap_of(&on_wall, budget, self.stop)
            }
            _ => Ok(None),
        };
        let read = match near {
            Ok(None) => first,
            Ok(Some(gap)) => {
                let gap = Bound::Proved(gap);
                (s.piece).meets(&OnWall { gap, ..on_wall }, budget, self.stop)
            }
            Err(e) => Err(e),
        };
        let (found, owed) = match read {
            Ok(Met::Miss) => return Ok(Some(Reading { owed: None })),
            Ok(Met::Contacts(c)) => (c, None),
            // taken in either mode, and owed: no proof stands beside it yet
            Ok(Met::Undecided(u)) => {
                let Some(u) = u.unproved else {
                    return Ok(None);
                };
                let owed = Some(u.owed.unwrap_or(Owed::RailEnd));
                match u.found {
                    Found::Miss => return Ok(Some(Reading { owed })),
                    Found::Contacts(c) => (c, owed),
                }
            }
            Err(Unread::Stopped) => return Err(InsertError::Stopped),
            Err(Unread::Exhausted) => {
                // the budget's own refusal
                budget.charge(budget.remaining().saturating_add(1))?;
                return Ok(None);
            }
        };
        let Contacts {
            events,
            ends: on,
            along,
        } = found;
        if !along.is_empty() {
            return Ok(None);
        }
        let Some(back) = self.loop_runs_back(f, r.face()) else {
            return Ok(None);
        };
        let ends = [over.min(), over.max()].map(|t| r.curve().point(t));
        // the piece's sides are told along it, from its start
        let turned = s.ends[0] != start;
        let foot = usize::from(turned);
        for e in &events {
            let point = r.curve().point(e.t);
            let Some(place) = run.place(piece, e.stand) else {
                return Ok(None);
            };
            let Turn::Cross { ahead } = e.turn else {
                border.touched.push(Touched {
                    point,
                    along: place.along,
                    key: None,
                });
                continue;
            };
            // through the foot itself, a vertex the rails go round
            if e.stand == Stand::End(foot) && piece == 0 {
                return Ok(None);
            }
            // where the rail runs on from here to an end that itself stands on the seam, and
            // never leaves the zone of it on the way, what lies between is no face: the seam ends
            // at the rail's end. However near an end is, it is not that end's without both
            let next = [events.first(), events.last()];
            let mut at = At::Inside(e.t);
            for (k, end) in [over.min(), over.max()].into_iter().enumerate() {
                if on.get(k).is_none_or(Option::is_none)
                    || next.get(k).copied().flatten().is_none_or(|n| n.t != e.t)
                {
                    continue;
                }
                match (self.stays_within(r, (end, e.t), s, budget)?, at) {
                    (Some(true), At::Inside(_)) => at = At::End(k),
                    (Some(false), _) => {}
                    // the whole rail is within the zone, or the stretch is not told
                    (Some(true), At::End(_)) | (None, _) => return Ok(None),
                }
            }
            border.passed.push(Passage {
                point,
                place,
                rail,
                at,
                key: match at {
                    At::Inside(_) => None,
                    At::End(k) => keys.get(k).copied(),
                },
                out: (ahead != back) != turned,
            });
        }
        for (end, ((on, point), key)) in on.iter().zip(ends).zip(keys).enumerate() {
            if let Some(on) = on {
                let Some(place) = run.place(piece, on.stand) else {
                    return Ok(None);
                };
                border.standing.push(Standing {
                    point,
                    place,
                    rail,
                    end,
                    key,
                    arrives: (end == 1) != back,
                    side: if turned { -on.side } else { on.side },
                });
            }
        }
        Ok(Some(Reading { owed }))
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::{Along, At, Border, Last, Passage, Place, Point3, Standing, Touched, VertexId};
    use scx_brep::Draft;
    use scx_brep::record::VertexRecord;

    const REACH: f64 = 4e-5;

    fn vertices<const N: usize>() -> [VertexId; N] {
        let mut d = Draft::new();
        [(); N].map(|()| {
            d.add_vertex(VertexRecord::new(Point3::new(0.0, 0.0, 0.0)))
                .unwrap()
        })
    }

    fn at(x: f64) -> Point3 {
        Point3::new(x, 0.0, 0.0)
    }

    /// A passage inside rail `rail`, `along` piece `piece` of the seam (which runs along x).
    fn passage(
        rail: usize,
        (piece, along): (usize, f64),
        joint: Option<VertexId>,
        out: bool,
    ) -> Passage {
        Passage {
            point: at(10.0 * piece as f64 + along),
            place: Place {
                along: Along(piece, along),
                joint,
            },
            rail: [0, rail, 0],
            at: At::Inside(0.5),
            key: None,
            out,
        }
    }

    /// The end of rail `rail` that arrives at (else leaves) chain vertex `key`, `x` along the seam.
    fn end(rail: usize, key: VertexId, x: f64, arrives: bool, side: f64) -> Standing {
        Standing {
            point: at(x),
            place: Place {
                along: Along(0, x),
                joint: None,
            },
            rail: [0, rail, 0],
            end: usize::from(arrives),
            key,
            arrives,
            side,
        }
    }

    fn border(passed: &[Passage], standing: &[Standing]) -> Border {
        Border {
            standing: standing.to_vec(),
            passed: passed.to_vec(),
            touched: Vec::new(),
        }
    }

    #[test]
    fn two_rails_ends_at_one_vertex_are_an_exit_only_where_the_side_changes() {
        let [v, w] = vertices();
        let pair = |a: f64, b: f64| [end(0, v, 1.0, true, a), end(1, v, 1.0, false, b)];
        let p = border(&[], &pair(-1.0, 1.0)).one_exit(REACH).unwrap();
        assert_eq!((p.rail, p.at, p.key), ([0, 0, 0], At::End(1), Some(v)));
        // the same read in the other order
        let [a, b] = pair(-1.0, 1.0);
        assert!(border(&[], &[b, a]).one_exit(REACH).is_some());
        // into the strip; a touch; one end along the seam; one rail's end alone
        assert!(border(&[], &pair(1.0, -1.0)).one_exit(REACH).is_none());
        assert!(border(&[], &pair(1.0, 1.0)).one_exit(REACH).is_none());
        assert!(border(&[], &pair(0.0, 1.0)).one_exit(REACH).is_none());
        assert!(border(&[], &[a]).one_exit(REACH).is_none());
        // two ends that are near but made at two vertices of the chain are not one place
        let other = end(1, w, 1.0, false, 1.0);
        assert!(border(&[], &[a, other]).one_exit(REACH).is_none());
        // nor two at one vertex that stand apart
        let far = end(1, v, 1.0 + 2.0 * REACH, false, 1.0);
        assert!(border(&[], &[a, far]).one_exit(REACH).is_none());
    }

    #[test]
    fn no_passage_is_no_exit() {
        assert!(Border::default().one_exit(REACH).is_none());
    }

    #[test]
    fn a_passage_at_the_vertex_between_two_pieces_is_one_only_in_one_direction() {
        let [j, k] = vertices();
        let here = passage(0, (1, 0.0), Some(j), true);
        assert!(border(&[here, here], &[]).one_exit(REACH).is_some());
        // out and back in, however near, are two; so are two rails', and two with no shared vertex
        let back = Passage { out: false, ..here };
        assert!(border(&[here, back], &[]).one_exit(REACH).is_none());
        let next = Passage {
            rail: [0, 1, 0],
            ..here
        };
        assert!(border(&[here, next], &[]).one_exit(REACH).is_none());
        let elsewhere = Passage {
            place: Place {
                joint: Some(k),
                ..here.place
            },
            ..here
        };
        assert!(border(&[here, elsewhere], &[]).one_exit(REACH).is_none());
        let inside = passage(0, (0, 10.0), None, true);
        assert!(border(&[inside, inside], &[]).one_exit(REACH).is_none());
    }

    #[test]
    fn the_last_passage_out_is_the_exit_of_a_seam_in_pieces() {
        // out, back in over the step, and out for good
        let [first, back, last] = [
            passage(0, (1, 1.0), None, true),
            passage(0, (1, 4.0), None, false),
            passage(0, (1, 8.0), None, true),
        ];
        let all = [last, first, back];
        assert!(border(&all, &[]).one_exit(REACH).is_none());
        let got = border(&all, &[]).last_exit(REACH);
        assert_eq!(got, Last::Out(last));
        // it ends in the strip, or goes back in at the same place: not decided
        assert_eq!(
            border(&[first, back], &[]).last_exit(REACH),
            Last::Undecided
        );
        let beside = passage(0, (1, 8.0 - 0.5 * REACH), None, false);
        assert_eq!(
            border(&[last, beside], &[]).last_exit(REACH),
            Last::Undecided
        );
        // nothing of the border here: the piece before is asked
        assert_eq!(Border::default().last_exit(REACH), Last::Elsewhere);
        // a touch goes with what is nearer the foot, and is not decided past the exit or alone
        let touched = |x: f64, passed: &[Passage]| {
            let mut b = border(passed, &[]);
            b.touched.push(Touched {
                point: at(10.0 + x),
                along: Along(1, x),
                key: None,
            });
            b.last_exit(REACH)
        };
        assert_eq!(touched(3.0, &[last]), Last::Out(last));
        assert_eq!(touched(9.0, &[last]), Last::Undecided);
        assert_eq!(touched(3.0, &[]), Last::Undecided);
    }

    #[test]
    fn a_touch_past_the_exit_is_undecided_and_one_before_it_goes() {
        let exit = passage(0, (0, 5.0), None, true);
        let with = |x: f64| {
            let mut b = border(&[exit], &[]);
            b.touched.push(Touched {
                point: at(x),
                along: Along(0, x),
                key: None,
            });
            b.one_exit(REACH)
        };
        assert!(with(3.0).is_some());
        assert!(with(7.0).is_none());
        assert!(with(5.0 - 0.5 * REACH).is_none());
        assert!(with(5.0 - 2.0 * REACH).is_some());
    }

    #[test]
    fn the_rails_end_an_exit_is_taken_to_is_no_touch_of_its_own() {
        let [v] = vertices();
        // the rail crosses just short of its end, and both rails' ends stand on the seam beyond
        let near = Passage {
            at: At::End(1),
            key: Some(v),
            ..passage(0, (0, 1.0), None, true)
        };
        let ends = [end(0, v, 1.0, true, 1.0), end(1, v, 1.0, false, 1.0)];
        assert_eq!(
            border(&[near], &ends).one_exit(REACH).unwrap().at,
            At::End(1)
        );
        // the same ends beside an exit that is not taken to them
        let inside = passage(0, (0, 1.0), None, true);
        assert!(border(&[inside], &ends).one_exit(REACH).is_none());
    }
}
