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
//! end than that is a vertex of its own, however short the edge between them. A touch of what is
//! kept of the seam refuses by name.
//!
//! A seam may come back into the strip, where its other end is in it too (row `PF12387`: a pin on
//! a ring where the ring's two seams cross, whose foot both seams end on at both ends). It ends
//! where it first leaves, and its other end is read from there; what the strip still crosses of it
//! after that is cut once the blend is in ([`scx_brep::seam::cut_across_holes`]).
//!
//! A seam that does not leave the strip at all ends at a vertex in it where the face's other seams
//! go on (the point where a ring's two seams cross, beside the foot and inside the strip). It goes
//! as a whole ([`Insert::drop_inside`]), and the other seams, which run into the strip there, are
//! cut across it by the same cut, before the body is finished.

use super::clear::pay;
use super::seam_foot::FootCut;
use super::{
    CornerKind, EdgeId, FaceId, FaceRail, Insert, InsertError, JoinKind, Point3, VertexId, ring,
    spend,
};
use crate::geom::BlendFace;
use core::cell::OnceCell;
use core::cmp::Ordering;
use scx_brep::Draft;
use scx_brep::record::LoopRecord;
use scx_brep::seam::{
    Bound, Contacts, Found, Met, OnWall, SeamEdge, Stand, Turn, Unread, seam_edges_paid,
};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_surface::{Aim, GapError, Short, curve_curve_gap};
use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

/// Each face's seam pieces by their edges, read the first time one of its seams is asked for;
/// `None` for a face whose seams are not read. And what a seam that comes back into the strip, or never
/// leaves it, is asked besides, each read the first time it is wanted.
#[derive(Debug, Default)]
struct SeamsOf {
    faces: BTreeMap<FaceId, Option<BTreeMap<EdgeId, SeamEdge>>>,
    stars: Option<Stars>,
    /// The last chain asked for.
    chain: Option<(usize, Links)>,
}

impl SeamsOf {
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

    /// The edges at each vertex of the draft, which does not change while the exits are read.
    fn stars(&mut self, of: &Insert<'_>, budget: &mut Budget) -> Result<&Stars, InsertError> {
        if self.stars.is_none() {
            self.stars = Some(Stars::read(of.draft, budget, of.stop)?);
        }
        Ok(self.stars.get_or_insert_default())
    }

    /// What `got`, the links of `chain`, take.
    fn links(
        &mut self,
        (chain, got): (usize, &[BlendFace]),
        of: &Insert<'_>,
        budget: &mut Budget,
    ) -> Result<&Links, InsertError> {
        if self.chain.as_ref().is_none_or(|c| c.0 != chain) {
            self.chain = Some((chain, of.links_of(got, budget)?));
        }
        Ok(&self.chain.get_or_insert_default().1)
    }
}

/// The edges of a draft by the vertices they end at. A draft keeps no such table: asked for one
/// vertex's edges, it looks through all of them.
#[derive(Debug, Default)]
struct Stars(Vec<(VertexId, EdgeId)>);

impl Stars {
    /// A unit for each place of the edge table, a deleted edge's too, and the stop asked at each.
    fn read(draft: &Draft, budget: &mut Budget, stop: &Stop) -> Result<Self, InsertError> {
        let mut all = Vec::new();
        for slot in (0_u32..).take(draft.edge_slots()) {
            ring::pay(1, budget, stop)?;
            let id = EdgeId::from_raw(slot);
            if let Some([a, b]) = draft.edge(id).map(scx_brep::Edge::ends) {
                all.push((a, id));
                if a != b {
                    all.push((b, id));
                }
            }
        }
        all.sort_unstable();
        Ok(Self(all))
    }

    /// The edges that end at `v`, each once.
    fn at(&self, v: VertexId) -> impl Iterator<Item = EdgeId> + '_ {
        let from = self.0.partition_point(|x| x.0 < v);
        let on = self.0.iter().skip(from).take_while(move |x| x.0 == v);
        on.map(|x| x.1)
    }
}

/// What a chain's links take.
#[derive(Debug, Default)]
struct Links {
    /// Their edges.
    own: BTreeSet<EdgeId>,
    /// Whether every end of theirs is a plain join: the strip runs on all round.
    joined: bool,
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
    /// The seams that do not leave the strip.
    inside: Vec<Inside>,
    /// Their pieces, each with its face.
    dropped: BTreeMap<EdgeId, FaceId>,
}

/// A seam wholly in the strip, from its foot to a vertex other seams of the face go on from.
#[derive(Debug, Clone)]
struct Inside {
    face: FaceId,
    /// Its pieces.
    pieces: Vec<EdgeId>,
    /// The vertices between them.
    between: Vec<VertexId>,
}

/// What a seam that starts in the strip does.
enum Way {
    Out(SeamExit),
    Stays(Inside),
}

impl SeamExits {
    /// The face the seam piece `x` goes from as a whole ([`Insert::drop_inside`]); `None` for any
    /// other.
    pub(super) fn inside_on(&self, x: EdgeId) -> Option<FaceId> {
        self.dropped.get(&x).copied()
    }

    /// The faces a seam went from as a whole, each once.
    pub(super) fn faces_inside(&self) -> Vec<FaceId> {
        let on: BTreeSet<FaceId> = self.dropped.values().copied().collect();
        on.into_iter().collect()
    }

    /// Notes the `way` of the seam from edge `x` at its vertex `v`.
    fn take(&mut self, at: (EdgeId, VertexId), way: Way) {
        self.read.push(at);
        match way {
            Way::Out(exit) => self.exits.push(exit),
            // one whose both ends are feet in the strip is read from each, and is the same pieces
            Way::Stays(i) if self.inside_on(at.0).is_none() => {
                self.dropped.extend(i.pieces.iter().map(|&x| (x, i.face)));
                self.inside.push(i);
            }
            Way::Stays(_) => {}
        }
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

/// What a reading gives and what it owes: `None` proved, else taken in either mode, and owed, as no
/// proof stands beside it yet. `None` where it gives nothing.
fn told(met: Met) -> Option<(Found, Option<Owed>)> {
    Some(match met {
        Met::Miss => (Found::Miss, None),
        Met::Contacts(c) => (Found::Contacts(c), None),
        Met::Undecided(u) => {
            let u = u.unproved?;
            (u.found, Some(u.owed.unwrap_or(Owed::RailEnd)))
        }
    })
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
#[derive(Debug, Clone, Copy)]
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

/// What the rails of a strip do with one seam.
#[derive(Debug, Default)]
struct Border {
    standing: Vec<Standing>,
    passed: Vec<Passage>,
    touched: Vec<Touched>,
}

impl Border {
    /// The first passage out of the strip, points within `reach` being one. `None` where there is
    /// none, or the passages after it do not go in and out by turns, each farther than `reach` from
    /// the next, or the border touches what is kept of the seam, a point neither would have a
    /// vertex at. (What it touches inside the strip goes.) And whether the seam comes back after it.
    ///
    /// # Errors
    ///
    /// The budget's and the stop's: a unit for each passage, and for each touch one for each place it
    /// is measured against.
    fn first_exit(
        &self,
        reach: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Passage, bool)>, InsertError> {
        ring::pay(self.passed.len(), budget, stop)?;
        let along = |p: &Passage| p.place.along;
        let mut sorted: Vec<&Passage> = self.passed.iter().collect();
        sorted.sort_by(|a, b| along(a).partial_cmp(&along(b)).unwrap_or(Ordering::Equal));
        let mut places: Vec<&Passage> = Vec::with_capacity(sorted.len());
        for p in sorted {
            // one passage read on both pieces at the vertex they share, which is one place along the
            // seam: the two stand side by side in the order
            let same = |q: &Passage| {
                q.place.joint.is_some()
                    && q.place.joint == p.place.joint
                    && (q.rail, q.key, q.out) == (p.rail, p.key, p.out)
                    && q.point.distance(p.point) <= reach
            };
            match places.last() {
                Some(q) if same(q) => {}
                Some(q) if !(along(q) < along(p)) || q.point.distance(p.point) <= reach => {
                    return Ok(None);
                }
                _ => places.push(p),
            }
        }
        // out first, and in and out by turns
        if (places.iter().zip([true, false].into_iter().cycle())).any(|(p, out)| p.out != out) {
            return Ok(None);
        }
        let keys: BTreeSet<VertexId> = places.iter().filter_map(|p| p.key).collect();
        for t in &self.touched {
            // perf: each touch against each place, paid for before
            ring::pay(places.len(), budget, stop)?;
            // kept past an odd number of passages: out of the strip and not back in it
            let kept = places.partition_point(|p| t.along >= along(p)) % 2 == 1;
            let own = t.key.is_some_and(|k| keys.contains(&k));
            let beside = |p: &&Passage| {
                !(t.key.is_some() && t.key == p.key) && t.point.distance(p.point) <= reach
            };
            if (kept && !own) || places.iter().any(beside) {
                return Ok(None);
            }
        }
        Ok(places.first().map(|&p| (*p, places.len() > 1)))
    }

    /// Whether the border is proved to neither pass over the seam nor touch it: from its foot in the
    /// strip the seam stays there, and may go. `owed` is what the border's reading owes: what no proof
    /// says takes no seam away.
    fn stays_clear(&self, owed: Option<Owed>) -> bool {
        owed.is_none() && self.passed.is_empty() && self.touched.is_empty()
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
    ///
    /// # Errors
    ///
    /// The budget's and the stop's: a unit for each end that stands on the seam.
    fn at_ends(
        &mut self,
        reach: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<()>, InsertError> {
        ring::pay(self.standing.len(), budget, stop)?;
        Ok(self.join_ends(reach))
    }

    /// [`Self::at_ends`], paid for.
    fn join_ends(&mut self, reach: f64) -> Option<()> {
        let standing = core::mem::take(&mut self.standing);
        let mut ends: BTreeMap<([usize; 3], usize), Standing> = BTreeMap::new();
        for s in standing {
            match ends.entry((s.rail, s.end)) {
                Entry::Vacant(e) => {
                    e.insert(s);
                }
                // read on both pieces at the vertex they share, the side the same
                Entry::Occupied(e)
                    if e.get().place.joint.is_some()
                        && e.get().place.joint == s.place.joint
                        && (e.get().side > 0.0, e.get().side < 0.0)
                            == (s.side > 0.0, s.side < 0.0) => {}
                Entry::Occupied(_) => return None,
            }
        }
        let mut at: BTreeMap<VertexId, Vec<Standing>> = BTreeMap::new();
        for s in ends.into_values() {
            at.entry(s.key).or_default().push(s);
        }
        for here in at.into_values() {
            let (a, b) = match here.as_slice() {
                [a, b] | [b, a] if a.arrives && !b.arrives => (*a, *b),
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

impl Run<'_> {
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

/// The loops `all` of a face without its seam `x`: the uses between the seam's two are a loop each, or the two loops
/// it stood in are one from the seam's one side to the other. `None` where it has not two uses.
fn without_seam(all: &mut Vec<LoopRecord>, x: EdgeId) -> Option<()> {
    let mut at = (all.iter().enumerate())
        .flat_map(|(i, l)| l.uses.iter().enumerate().map(move |(k, u)| (i, k, u.edge)))
        .filter(|&(.., e)| e == x);
    let (Some((i, a, _)), Some((j, b, _)), None) = (at.next(), at.next(), at.next()) else {
        return None;
    };
    // the uses after the first round to it again
    let mut round = core::mem::take(&mut all.get_mut(i)?.uses);
    round.rotate_left(a);
    round.remove(0);
    if i == j {
        let mut on = round.split_off(b - a - 1);
        on.remove(0);
        all.push(LoopRecord::new(on));
    } else {
        let mut on = core::mem::take(&mut all.get_mut(j)?.uses);
        on.rotate_left(b);
        on.remove(0);
        round.append(&mut on);
    }
    all.get_mut(i)?.uses = round;
    all.retain(|l| !l.uses.is_empty());
    Some(())
}

impl Insert<'_> {
    /// Each seam's exit from its chain's strip, over every chain of `all`.
    ///
    /// # Errors
    ///
    /// [`InsertError::SeamUndecided`] where a rail's crossings with a seam are not decided, the
    /// seam neither leaves the strip nor goes with it whole, or the kept seam touches the strip's
    /// border.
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
            // a closed edge's rail is split at its own vertex (row BL33)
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
                    if let Some(way) =
                        self.seam_exit(strip, (x, v), face, (&run, &mut seams), budget)?
                    {
                        out.take((x, v), way);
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
                if let Some(way) =
                    self.seam_exit(strip, (x, w), face, (&run, &mut seams), budget)?
                {
                    out.take((x, w), way);
                }
            }
            self.crossed_exits((chain, got), &mut out, &mut seams, budget)?;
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
                    let way = self.seam_exit_of(
                        &[(chain, got)],
                        (x, v),
                        face,
                        (&run, Foot::Either, &mut *seams),
                        budget,
                    )?;
                    if let Some(Way::Out(exit)) = way {
                        out.crossed.push(exit);
                    }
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
        let Some(pieces) = seams.on(face, self, budget)? else {
            return Ok(None);
        };
        let mut run: Vec<SeamEdge> = Vec::new();
        let mut passed: BTreeSet<EdgeId> = BTreeSet::new();
        let (mut at, mut next) = (v, x);
        loop {
            spend(budget, self.stop)?;
            let Some(s) = pieces.get(&next).filter(|s| !s.slit) else {
                return Ok(None);
            };
            let far = if s.ends[0] == at {
                s.ends[1]
            } else {
                s.ends[0]
            };
            run.push(s.clone());
            passed.insert(next);
            let Some(end) = self.draft.vertex(far) else {
                return Ok(None);
            };
            // on through a vertex only the seam's two pieces end at
            let mut on = end.edges().map(scx_brep::Edge::id);
            let more = match (on.next(), on.next(), on.next()) {
                (Some(a), Some(b), None) if a != b => [a, b]
                    .into_iter()
                    .find(|e| pieces.contains_key(e) && !passed.contains(e)),
                _ => None,
            };
            let Some(more) = more else {
                return Ok(Some((face, run)));
            };
            (at, next) = (far, more);
        }
    }

    /// Where the seam `run` of `face` first leaves the `strip` of its chains, or that it stays in it.
    /// `None` where no rail of the strip lies on `face`: the seam is not this reading's.
    ///
    /// # Errors
    ///
    /// [`InsertError::SeamUndecided`] where that is not told: also of a seam that is found to cross
    /// nothing and may not go whole ([`Self::goes_whole`]).
    fn seam_exit(
        &self,
        strip: &[(usize, &[BlendFace])],
        at: (EdgeId, VertexId),
        face: FaceId,
        (run, seams): (&[SeamEdge], &mut SeamsOf),
        budget: &mut Budget,
    ) -> Result<Option<Way>, InsertError> {
        self.seam_exit_of(strip, at, face, (run, Foot::Taken, seams), budget)
    }

    /// [`Self::seam_exit`] of a seam whose foot is in the strip, or may be. `None` also where the
    /// foot is not: the strip's border does not cross the seam, or first crosses it inwards.
    fn seam_exit_of(
        &self,
        strip: &[(usize, &[BlendFace])],
        (x, v): (EdgeId, VertexId),
        face: FaceId,
        (run, foot, seams): (&[SeamEdge], Foot, &mut SeamsOf),
        budget: &mut Budget,
    ) -> Result<Option<Way>, InsertError> {
        let undecided = |edge: EdgeId| InsertError::SeamUndecided {
            face,
            seam: x,
            edge,
        };
        // the vertex each piece starts from, going from the foot
        let mut from = Vec::with_capacity(run.len());
        let mut at = v;
        for s in run {
            from.push(at);
            at = if s.ends[0] == at {
                s.ends[1]
            } else {
                s.ends[0]
            };
        }
        let run = Run(run, from);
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
        (border.at_ends(self.reach, budget, self.stop)?).ok_or_else(|| undecided(x))?;
        if foot == Foot::Either && border.starts_outside().ok_or_else(|| undecided(x))? {
            return Ok(None);
        }
        if foot == Foot::Taken
            && border.stays_clear(owed)
            && self.goes_whole(strip, face, at, seams, budget)?
            && !self.closed_seam_at(v, face, seams, budget)?
        {
            return Ok(Some(Way::Stays(Inside {
                face,
                pieces: run.0.iter().map(|s| s.edge).collect(),
                between: run.1.iter().skip(1).copied().collect(),
            })));
        }
        let (p, back) =
            (border.first_exit(self.reach, budget, self.stop)?).ok_or_else(|| undecided(x))?;
        if back && self.closed_seam_at(v, face, seams, budget)? {
            return Err(undecided(x));
        }
        let piece = p.place.along.0;
        let (Some(last), Some(&start)) = (run.0.get(piece), run.1.get(piece)) else {
            return Err(undecided(x));
        };
        let gone = run
            .0
            .iter()
            .zip(run.1.iter().skip(1))
            .take(piece)
            .map(|(s, &far)| (s.edge, far))
            .collect();
        Ok(Some(Way::Out(SeamExit {
            foot: (x, v),
            rail: p.rail,
            at: p.at,
            leaves: (last.edge, start),
            gone,
            owed,
        })))
    }

    /// Whether another seam of `face` starts and ends at `v`: a ring's, where the point its two seams
    /// cross at lies on the edge itself. Its two ends have one name here, and are not told apart.
    fn closed_seam_at(
        &self,
        v: VertexId,
        face: FaceId,
        seams: &mut SeamsOf,
        budget: &mut Budget,
    ) -> Result<bool, InsertError> {
        for e in seams.stars(self, budget)?.at(v) {
            spend(budget, self.stop)?;
            if self.draft.edge(e).is_some_and(|e| e.ends() == [v, v]) && self.is_seam_of(e, face) {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Whether `face` alone uses edge `e`, on both its sides.
    fn is_seam_of(&self, e: EdgeId, face: FaceId) -> bool {
        self.draft.edge(e).is_some_and(|e| {
            let mut on = e.fins().map(|f| f.face);
            (on.next(), on.next(), on.next()) == (Some(face), Some(face), None)
        })
    }

    /// The edges of the links `got`, and whether their ends are all plain joins.
    fn links_of(&self, got: &[BlendFace], budget: &mut Budget) -> Result<Links, InsertError> {
        let plain = |v: VertexId| {
            (self.plan.corner(v)).is_some_and(|c| c.kind() == CornerKind::Join(JoinKind::Plain))
        };
        let (mut own, mut joined) = (BTreeSet::new(), true);
        for f in got {
            for e in f.edges().iter() {
                spend(budget, self.stop)?;
                own.insert(e);
            }
            joined &= (f.edges().ends(self.body)).is_some_and(|e| e.into_iter().all(plain));
        }
        Ok(Links { own, joined })
    }

    /// Whether a seam of `face` that starts in the `strip` and does not cross its border may go as a
    /// whole, up to the vertex `far` it runs to: the strip is one chain all round, with no end the
    /// seam could leave it by, and at `far` stand only the chain's own edges and seams of `face`.
    fn goes_whole(
        &self,
        strip: &[(usize, &[BlendFace])],
        face: FaceId,
        far: VertexId,
        seams: &mut SeamsOf,
        budget: &mut Budget,
    ) -> Result<bool, InsertError> {
        let &[one] = strip else {
            return Ok(false);
        };
        if !seams.links(one, self, budget)?.joined || self.draft.vertex(far).is_none() {
            return Ok(false);
        }
        seams.stars(self, budget)?;
        let (Some(stars), Some((_, links))) = (&seams.stars, &seams.chain) else {
            return Ok(false);
        };
        for e in stars.at(far) {
            spend(budget, self.stop)?;
            if !links.own.contains(&e) && !self.is_seam_of(e, face) {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Lets the seam piece `x` in the strip end where the rail on `face` now has the foot `v`, until
    /// it goes ([`Self::drop_inside`]): another rail that crosses the face's seams has its pieces
    /// put in order in the one loop this seam still holds together. Its curve is not asked again.
    ///
    /// # Errors
    ///
    /// [`InsertError::Trim`] where the rail has no vertex there, or `x` no end.
    pub(super) fn hold_inside(
        &mut self,
        x: EdgeId,
        v: VertexId,
        face: FaceId,
        budget: &mut Budget,
    ) -> Result<(), InsertError> {
        let trim = InsertError::Trim { edge: x, vertex: v };
        pay(budget, self.stop, self.verts.len() as u64)?;
        let to = (self.verts.iter()).find(|n| n.at == v && n.faces.contains(&face));
        let to = to.ok_or_else(|| trim.clone())?.id;
        let g = self.draft.edge_mut(x).ok_or_else(|| trim.clone())?;
        *g.ends.iter_mut().find(|e| **e == v).ok_or(trim)? = to;
        Ok(())
    }

    /// Takes the seams that do not leave the strip out of their faces, once the rails are in.
    /// A seam's two uses are one line of the face, a period apart: without it the loop it stood in
    /// twice is two, and two loops it joined are one.
    ///
    /// # Errors
    ///
    /// [`InsertError::Loop`] where a face does not use such a seam twice.
    pub(super) fn drop_inside(&mut self, budget: &mut Budget) -> Result<(), InsertError> {
        for i in core::mem::take(&mut self.exits.inside) {
            let Inside {
                face,
                pieces,
                between,
            } = i;
            let bad = InsertError::Loop { face };
            let rec = self.draft.face(face).ok_or_else(|| bad.clone())?.record();
            ring::pay(rec.loops.len(), budget, self.stop)?;
            // each piece's two uses are looked for in all of them, and the record may be copied once
            let uses: usize = rec.loops.iter().map(|l| l.uses.len()).sum();
            ring::pay(uses.saturating_mul(1 + pieces.len()), budget, self.stop)?;
            let taken = self.draft.edit_face(face, |rec| {
                (pieces.iter()).try_for_each(|&x| without_seam(&mut rec.loops, x))
            });
            taken.flatten().ok_or(bad)?;
            for x in pieces {
                self.draft.remove_edge(x);
            }
            for w in between {
                self.draft.remove_vertex(w);
            }
        }
        Ok(())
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
        let (found, owed) = match read.map(told) {
            Ok(None) => return Ok(None),
            Ok(Some((Found::Miss, owed))) => return Ok(Some(Reading { owed })),
            Ok(Some((Found::Contacts(c), owed))) => (c, owed),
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
    use super::{
        Along, At, Border, Bound, Budget, EdgeId, Extent1d, Found, InsertError, LoopRecord, OnWall,
        Owed, Passage, Place, Point3, SeamEdge, Standing, Stars, Stop, Touched, VertexId, told,
        without_seam,
    };
    use crate::insert::ring::tests::stopped_after;
    use scx_brep::Draft;
    use scx_brep::op::PlainCx;
    use scx_brep::record::{EdgeGeom, EdgeShape, EdgeUse, UseGeom, VertexRecord};
    use scx_brep::seam::seam_edges;
    use scx_brep::{Document, EntityKind};
    use scx_curve::{Circle, Curve};
    use scx_make::torus;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Vec3;
    use scx_surface::pcurve_of;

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

    fn way_out(mut b: Border) -> Option<Passage> {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        b.at_ends(REACH, &mut budget, &stop).unwrap()?;
        (b.first_exit(REACH, &mut budget, &stop).unwrap()).map(|(p, _)| p)
    }

    #[test]
    fn a_seam_that_comes_back_ends_where_it_first_leaves() {
        // read in any order, and on into a later piece
        let out = passage(0, (0, 2.0), None, true);
        let back = passage(1, (0, 6.0), None, false);
        let again = passage(2, (1, 1.0), None, true);
        assert_eq!(way_out(border(&[back, out], &[])).unwrap().rail, [0, 0, 0]);
        assert!(way_out(border(&[again, back, out], &[])).is_some());
        // two ways out with none back in between, or in first
        assert!(way_out(border(&[out, again], &[])).is_none());
        assert!(way_out(border(&[back, again], &[])).is_none());
        // out and back within the reach are not told apart
        let near = passage(1, (0, 2.0 + 0.5 * REACH), None, false);
        assert!(way_out(border(&[out, near], &[])).is_none());
        // a touch counts only on what is kept
        let touched = |x: f64| {
            let mut b = border(&[out, back], &[]);
            b.touched.push(Touched {
                point: at(x),
                along: Along(0, x),
                key: None,
            });
            way_out(b)
        };
        assert!(touched(1.0).is_some());
        assert!(touched(4.0).is_none());
        assert!(touched(8.0).is_some());
    }

    #[test]
    fn a_loop_without_its_seam_is_two_and_two_loops_are_one() {
        let mut d = Draft::new();
        let [v] = [d.add_vertex(VertexRecord::new(at(0.0))).unwrap()];
        let mut edge = || {
            let e = EdgeGeom::new(EdgeShape::Collapsed, [v, v]);
            d.add_edge(e).unwrap()
        };
        let [x, a, b, c] = [edge(), edge(), edge(), edge()];
        let uses = |on: &[EdgeId]| {
            let of = |&e: &EdgeId| EdgeUse::new(e, Sense::Forward, UseGeom::Point(Point2::ORIGIN));
            LoopRecord::new(on.iter().map(of).collect())
        };
        let without = |loops: &[&[EdgeId]]| {
            let mut all: Vec<LoopRecord> = loops.iter().map(|l| uses(l)).collect();
            without_seam(&mut all, x)?;
            let left = |l: &LoopRecord| l.uses.iter().map(|u| u.edge).collect::<Vec<_>>();
            Some(all.iter().map(left).collect::<Vec<_>>())
        };
        let one = without(&[&[a, x, b, x, c]]).unwrap();
        assert_eq!(one, [vec![b], vec![c, a]]);
        assert_eq!(without(&[&[a, x, b], &[c, x]]).unwrap(), [vec![b, a, c]]);
        assert_eq!(without(&[&[x, x, a]]).unwrap(), [vec![a]]);
        assert!(without(&[&[a, x, b]]).is_none());
    }

    #[test]
    fn two_rails_ends_at_one_vertex_are_an_exit_only_where_the_side_changes() {
        let [v, w] = vertices();
        let pair = |a: f64, b: f64| [end(0, v, 1.0, true, a), end(1, v, 1.0, false, b)];
        let p = way_out(border(&[], &pair(-1.0, 1.0))).unwrap();
        assert_eq!((p.rail, p.at, p.key), ([0, 0, 0], At::End(1), Some(v)));
        // the same read in the other order
        let [a, b] = pair(-1.0, 1.0);
        assert!(way_out(border(&[], &[b, a])).is_some());
        // into the strip; a touch; one end along the seam; one rail's end alone
        assert!(way_out(border(&[], &pair(1.0, -1.0))).is_none());
        assert!(way_out(border(&[], &pair(1.0, 1.0))).is_none());
        assert!(way_out(border(&[], &pair(0.0, 1.0))).is_none());
        assert!(way_out(border(&[], &[a])).is_none());
        // two ends that are near but made at two vertices of the chain are not one place
        let other = end(1, w, 1.0, false, 1.0);
        assert!(way_out(border(&[], &[a, other])).is_none());
        // nor two at one vertex that stand apart
        let far = end(1, v, 1.0 + 2.0 * REACH, false, 1.0);
        assert!(way_out(border(&[], &[a, far])).is_none());
    }

    #[test]
    fn no_passage_is_no_exit() {
        assert!(way_out(Border::default()).is_none());
    }

    #[test]
    fn a_passage_at_the_vertex_between_two_pieces_is_one_only_in_one_direction() {
        let [j, k] = vertices();
        let here = passage(0, (1, 0.0), Some(j), true);
        assert!(way_out(border(&[here, here], &[])).is_some());
        // out and back in, however near, are two; so are two rails', and two with no shared vertex
        let back = Passage { out: false, ..here };
        assert!(way_out(border(&[here, back], &[])).is_none());
        let next = Passage {
            rail: [0, 1, 0],
            ..here
        };
        assert!(way_out(border(&[here, next], &[])).is_none());
        let elsewhere = Passage {
            place: Place {
                joint: Some(k),
                ..here.place
            },
            ..here
        };
        assert!(way_out(border(&[here, elsewhere], &[])).is_none());
        let inside = passage(0, (0, 10.0), None, true);
        assert!(way_out(border(&[inside, inside], &[])).is_none());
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
            way_out(b)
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
        assert_eq!(way_out(border(&[near], &ends)).unwrap().at, At::End(1));
        // the same ends beside an exit that is not taken to them
        let inside = passage(0, (0, 1.0), None, true);
        assert!(way_out(border(&[inside], &ends)).is_none());
    }

    /// A reading no proof stands beside takes no seam away, though it says the same: the seam round
    /// a ring's tube and an arc along the tube's top nearly all round the ring, that ends 0.3 rad to each
    /// side of it, told with its gap and with none known. (Their boxes overlap: curves whose boxes stand
    /// apart are proved apart whatever the gap.)
    #[test]
    fn only_a_proved_miss_lets_a_seam_go() {
        let doc = Document::default();
        let ring = torus(
            &Frame::WORLD,
            Length::from_mm(20.0),
            Length::from_mm(6.0),
            &mut PlainCx::new().cx(&doc),
        );
        let draft = ring.unwrap().body.edit();
        let face = draft.faces().next().unwrap().id();
        let zone = doc.resolution().zone().mm();
        let seams = seam_edges(&draft, face, zone).unwrap();
        // the seam round the rim is level, the one round the tube is not
        let level = |s: &&SeamEdge| {
            let its = s.piece.interval();
            let z = |k: f64| s.piece.curve().point(its.min() + k * its.length()).z;
            [0.1, 0.4, 0.8].iter().all(|&k| z(k).abs() < 1e-9)
        };
        let tube = seams.iter().find(|s| !level(s)).unwrap();
        // from the seam's own side of the ring, +x
        let top = Frame::new(Point3::new(0.0, 0.0, 6.0), Vec3::Z, Vec3::X).unwrap();
        let curve = Curve::Circle(Circle::new(top, Length::from_mm(20.0), Sense::Forward).unwrap());
        let over = Extent1d::new(0.3, core::f64::consts::TAU - 0.3).unwrap();
        let surface = draft.face(face).unwrap().record().surface.clone();
        let pcurve = pcurve_of(&curve, &surface, over, doc.resolution()).unwrap();
        let read = |gap: Bound| {
            let rail = OnWall {
                curve: &curve,
                pcurve: &pcurve,
                over,
                gap,
                held: [None; 2],
            };
            let met = tube
                .piece
                .meets(&rail, &mut Budget::unlimited(), &Stop::new());
            told(met.unwrap()).unwrap()
        };
        let (found, owed) = read(Bound::Proved(1e-9));
        assert_eq!((found, owed), (Found::Miss, None));
        assert!(Border::default().stays_clear(owed));
        let (found, owed) = read(Bound::Unknown);
        assert_eq!((found, owed), (Found::Miss, Some(Owed::RailEnd)));
        assert!(!Border::default().stays_clear(owed));
    }

    /// The edges at the vertices are read in one pass over the table, freed places too, each paid for
    /// before; a stop is heard inside them.
    #[test]
    fn the_edges_at_the_vertices_are_read_in_one_paid_pass() {
        const SPARE: u32 = 10_000;
        let doc = Document::default();
        let ring = torus(
            &Frame::WORLD,
            Length::from_mm(20.0),
            Length::from_mm(6.0),
            &mut PlainCx::new().cx(&doc),
        );
        let mut draft = ring.unwrap().body.edit();
        draft.skip(EntityKind::Edge, SPARE).unwrap();
        let slots = draft.edge_slots() as u64;
        assert!(slots >= u64::from(SPARE));
        let mut budget = Budget::new(slots);
        let stars = Stars::read(&draft, &mut budget, &Stop::new()).unwrap();
        assert_eq!(budget.used(), slots);
        for v in draft.vertices() {
            let scan: Vec<EdgeId> = v.edges().map(scx_brep::Edge::id).collect();
            assert_eq!(stars.at(v.id()).collect::<Vec<_>>(), scan);
        }
        let short = Stars::read(&draft, &mut Budget::new(slots - 1), &Stop::new());
        assert!(matches!(short, Err(InsertError::Exhausted(_))));
        let (stop, mut budget) = (Stop::new(), Budget::unlimited());
        let stopped = stopped_after(&stop, 5_000, || Stars::read(&draft, &mut budget, &stop));
        assert!(matches!(stopped, Err(InsertError::Stopped)));
        assert_eq!(budget.used(), 5_001);
    }

    /// Many passages cost a unit each and are compared with the next alone; a touch costs one for each
    /// of them. A short grant and a stop end it.
    #[test]
    fn the_way_out_is_paid_for_by_what_it_compares() {
        let many = |n: usize| {
            let all: Vec<Passage> = (0..n)
                .map(|k| passage(k, (0, 1.0 + k as f64), None, k % 2 == 0))
                .collect();
            border(&all, &[])
        };
        let ask = |b: &Border, grant: u64, stop: &Stop| {
            let mut budget = Budget::new(grant);
            let got = b.first_exit(REACH, &mut budget, stop);
            (got.map(|p| p.is_some()), budget.used())
        };
        for n in [64_usize, 8192] {
            let mut b = many(n);
            let all = n as u64;
            assert_eq!(ask(&b, all, &Stop::new()), (Ok(true), all));
            assert!(matches!(
                ask(&b, all - 1, &Stop::new()).0,
                Err(InsertError::Exhausted(_))
            ));
            // two touches of what goes: after the second passage, and after the fourth
            for x in [2.5, 4.5] {
                b.touched.push(Touched {
                    point: at(x),
                    along: Along(0, x),
                    key: None,
                });
            }
            assert_eq!(ask(&b, 3 * all, &Stop::new()), (Ok(true), 3 * all));
            let stop = Stop::new();
            let (stopped, used) = stopped_after(&stop, 1, || ask(&b, u64::MAX, &stop));
            assert!(matches!(stopped, Err(InsertError::Stopped)));
            assert_eq!(used, 2 * all);
        }
    }
}
