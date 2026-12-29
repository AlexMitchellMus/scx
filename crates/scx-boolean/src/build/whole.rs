// Written for solidcorex. Apache-2.0.
//! The seam of a merged group on a surface closed between two poles: chosen from the group's edges
//! before its loops are walked (PF11801, PF11845).
//!
//! Two halves of a ball, each its own turn, close it. Each turn starts its ball's angle at its
//! own first side, so the pieces share no uv and no twin shows by its places that it lies a
//! period from the other ([`super::Seams::KeptOnNet`] reads that of pieces in one frame).
//! Walked across every edge inside, such a group keeps no loop but its passes of the poles.
//!
//! Half a ball has a seam already, from its pole to its rim. A quarter joined on under the end of
//! that seam leaves it hanging inside the face: the pole's passes and the seam up to it and back
//! close a loop of their own, which bounds nothing, beside the face's boundary. Pieces in one frame
//! come to the same where a seam ends inside the face, or runs on along edges off the seam line.
//!
//! Without its poles a ball is a tube, and a face that comes to both of its ends is written only
//! once it is cut from the one to the other. At either end it holds the pole, or the pole lies on
//! its boundary. A boundary that passes a pole says nothing by its turns: it may be laid round
//! the tube or not, so the walk alone takes two such for loops that close.
//!
//! The pin merges the pieces and puts the surface's own seam back across the face
//! (`complete_merged_face_seam`). Here the seam is made of edges the group already has, which are
//! exact: a run from the pole, or the boundary it lies on, to the other pole or its boundary.
//! A seam the pieces have stays where it is as far as a run can use it, then the shortest way on;
//! edges by the survivor's own seam line go before others where the group has no boundary. That
//! line is a preference alone, read at the middle of each use: it chooses among runs that all
//! serve, and says nothing of where the rest of an edge lies.
//! The walk keeps the run as slits, each used both ways, takes every other
//! edge inside out, a hanging seam too, and the exact writer places a slit's two uses a period
//! apart, wherever round the surface they lie, as it does for [`handles`](super::handles).

use std::collections::{BTreeMap, BTreeSet, VecDeque};

use scx_brep::{EdgeId, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::vector2d::Point2;
use scx_surface::Surface;

use super::frame::Frame;
use super::{SAME_UV, at_period_seam, is_collapsed, use_mid};
use crate::error::BooleanError;
use crate::imprint::Imprint;

/// The steps between two looks at the stop flag.
const POLL: usize = 1024;

/// The looks a unit pays for.
const LOOKS: usize = 64;

/// Pays for a walk a step at a time, each before it is taken, and looks at the stop flag at the
/// first and every [`POLL`] after it.
pub(super) struct Pace<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
    taken: usize,
    looked: usize,
}

impl<'a> Pace<'a> {
    pub(super) const fn new(budget: &'a mut Budget, stop: &'a Stop) -> Self {
        Self {
            budget,
            stop,
            taken: 0,
            looked: 0,
        }
    }

    /// # Errors
    ///
    /// [`BooleanError::Exhausted`]: one unit; [`BooleanError::Cancelled`].
    pub(super) fn step(&mut self) -> Result<(), BooleanError> {
        if self.taken.is_multiple_of(POLL) {
            self.stop.check()?;
        }
        self.budget.charge(1)?;
        self.taken += 1;
        Ok(())
    }

    /// Pays for a bare look at a record, which every merge takes at each of its uses: a unit
    /// before each [`LOOKS`]th, the stop flag looked at then and at the first. So a walk of fewer
    /// is not billed, and none goes on for more than that unpaid.
    ///
    /// # Errors
    ///
    /// [`BooleanError::Exhausted`]; [`BooleanError::Cancelled`].
    pub(super) fn look(&mut self) -> Result<(), BooleanError> {
        if self.looked.is_multiple_of(LOOKS) {
            self.stop.check()?;
        }
        self.looked += 1;
        if self.looked.is_multiple_of(LOOKS) {
            self.budget.charge(1)?;
        }
        Ok(())
    }
}

/// The edges a merged group's faces use, read once for every question [`splice`](super::splice)
/// asks of them.
pub(super) struct Group {
    /// The edges used once each by two faces of the group.
    inside: BTreeSet<EdgeId>,
    /// The edges one face alone uses twice: its seam.
    own: BTreeSet<EdgeId>,
    /// The edges used once.
    bound: Vec<EdgeId>,
    /// The vertices the group passes along a collapsed edge.
    poles: BTreeSet<VertexId>,
    /// Whether a face is not there, or an edge is used more than twice.
    odd: bool,
}

/// Who uses an edge.
#[derive(Clone, Copy)]
enum Users {
    One(FaceId),
    Two,
    /// One face twice.
    Own,
    More,
}

impl Group {
    /// Reads the uses of the group `faces`.
    ///
    /// # Errors
    ///
    /// [`BooleanError::Exhausted`]: a look ([`Pace::look`]) for each face, use and edge and for
    /// the end of each face's uses, before it is read; [`BooleanError::Cancelled`].
    pub(super) fn read(
        m: &Imprint,
        faces: &[FaceId],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, BooleanError> {
        let uses = |f: FaceId| {
            let loops = &m.draft.face(f)?.record().loops;
            Some(loops.iter().flat_map(|l| &l.uses).map(|u| u.edge))
        };
        let pole = |e: EdgeId| {
            is_collapsed(m, e)
                .then(|| m.draft.edge(e).map(|v| v.geometry().ends[0]))
                .flatten()
        };
        Self::of(faces, uses, pole, &mut Pace::new(budget, stop))
    }

    /// The group of `faces`, whose `uses` name their edges (`None` for a face that is not there),
    /// `pole` the vertex of a collapsed one.
    fn of<I: Iterator<Item = EdgeId>>(
        faces: &[FaceId],
        uses: impl Fn(FaceId) -> Option<I>,
        pole: impl Fn(EdgeId) -> Option<VertexId>,
        pace: &mut Pace<'_>,
    ) -> Result<Self, BooleanError> {
        let mut users: BTreeMap<EdgeId, Users> = BTreeMap::new();
        let mut group = Self {
            inside: BTreeSet::new(),
            own: BTreeSet::new(),
            bound: Vec::new(),
            poles: BTreeSet::new(),
            odd: false,
        };
        for &f in faces {
            pace.look()?;
            let Some(mut edges) = uses(f) else {
                group.odd = true;
                continue;
            };
            loop {
                pace.look()?;
                let Some(e) = edges.next() else {
                    break;
                };
                users
                    .entry(e)
                    .and_modify(|by| {
                        *by = match *by {
                            Users::One(g) if g != f => Users::Two,
                            Users::One(_) => Users::Own,
                            _ => Users::More,
                        }
                    })
                    .or_insert(Users::One(f));
            }
        }
        for (e, by) in users {
            pace.look()?;
            if let Some(v) = pole(e) {
                group.poles.insert(v);
                continue;
            }
            match by {
                Users::One(_) => group.bound.push(e),
                Users::Two => {
                    group.inside.insert(e);
                }
                Users::Own => {
                    group.own.insert(e);
                }
                Users::More => group.odd = true,
            }
        }
        Ok(group)
    }

    /// The edges used once each by two faces of the group, a pole's aside: those inside it a
    /// slit may keep ([`splice`](super::splice)).
    pub(super) const fn inside(&self) -> &BTreeSet<EdgeId> {
        &self.inside
    }

    /// Whether every use in the group's loops is of an edge [`inside`](Self::inside) it or of a
    /// collapsed edge (a pole): the group then covers its whole surface.
    pub(super) fn closes(&self) -> bool {
        !self.odd && self.own.is_empty() && self.bound.is_empty()
    }

    /// The seam of this group of `faces` on `survivor`'s surface: the edges its merged face keeps
    /// as slits, all others inside it going (module docs).
    ///
    /// Asked of a group that covers its whole surface and passes two poles, and of one on a ball
    /// that comes to both of its poles, whatever other boundary it has, or to one inside its only
    /// boundary, a single simple loop. `None` for any other, and where no run is found. Where the pieces lie in one `frame` an edge used a period apart is
    /// a seam they have.
    ///
    /// # Errors
    ///
    /// [`BooleanError::Exhausted`]: a look ([`Pace::look`]) for each face, use and edge, a unit for
    /// each step of a search before it is taken; [`BooleanError::Cancelled`].
    #[allow(clippy::too_many_arguments)]
    pub(super) fn seam(
        &self,
        m: &Imprint,
        faces: &[FaceId],
        survivor: FaceId,
        frame: &Frame,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<BTreeSet<EdgeId>>, BooleanError> {
        let mut pace = Pace::new(budget, stop);
        let Some(first) = m.draft.face(survivor).filter(|_| !self.odd) else {
            return Ok(None);
        };
        let surface = first.surface();
        let ends = |e: EdgeId| m.draft.edge(e).map(|v| v.geometry().ends);
        let Some(between) = self.between(m, surface, zone, &mut pace)? else {
            return Ok(None);
        };
        // An edge other faces meet at too bounds the group from both sides.
        let members: BTreeSet<FaceId> = faces.iter().copied().collect();
        let all: BTreeSet<EdgeId> = self.inside.union(&self.own).copied().collect();
        for &e in &all {
            pace.look()?;
            let edge = m.draft.edge(e);
            if edge.is_none_or(|v| v.fins().any(|f| !members.contains(&f.face))) {
                return Ok(None);
            }
        }
        let Between::Cut { from, goals } = between else {
            return Ok(Some(BTreeSet::new()));
        };
        // The edges by the survivor's seam line, as the pieces written in its own uv place their
        // middles: preferred, not proved to lie on it. Not where the face has a boundary: the
        // face beyond keeps the first of its edges for a seam, and the two end at one vertex.
        let mut own = self.own.clone();
        let mut mids: BTreeMap<EdgeId, Point2> = BTreeMap::new();
        let mut line: BTreeSet<EdgeId> = BTreeSet::new();
        for &f in faces {
            pace.look()?;
            let Some(view) = m.draft.face(f).filter(|_| frame.holds(f)) else {
                continue;
            };
            for u in view.record().loops.iter().flat_map(|l| &l.uses) {
                pace.look()?;
                let Some(p) = use_mid(&u.geom).filter(|_| self.inside.contains(&u.edge)) else {
                    continue;
                };
                if self.bound.is_empty() && at_period_seam(surface, p) {
                    line.insert(u.edge);
                }
                if let Some(q) = mids.insert(u.edge, p)
                    && frame.one()
                    && p.distance(q) > SAME_UV
                {
                    own.insert(u.edge);
                }
            }
        }
        let before = own.union(&line).copied().collect();
        let asked = Asked {
            before: &before,
            all: &all,
            own: &own,
        };
        asked.run(ends, &from, &goals, &mut pace)
    }

    /// What the face must be cut between, `None` where that is not read here.
    fn between(
        &self,
        m: &Imprint,
        surface: &Surface,
        zone: f64,
        pace: &mut Pace<'_>,
    ) -> Result<Option<Between>, BooleanError> {
        let one = |v: VertexId| BTreeSet::from([v]);
        if self.bound.is_empty() {
            let mut poles = self.poles.iter().copied();
            return Ok(match (poles.next(), poles.next(), poles.next()) {
                (Some(p), Some(q), None) => Some(Between::Cut {
                    from: one(p),
                    goals: one(q),
                }),
                _ => None,
            });
        }
        // The poles passed are the ball's own, one vertex at each, not those of a piece in a
        // leaning frame.
        let Surface::Sphere(ball) = surface else {
            return Ok(None);
        };
        let up = ball.frame().z().as_vec() * ball.radius().mm();
        let mut at: [Option<VertexId>; 2] = [None; 2];
        for &v in &self.poles {
            pace.look()?;
            let Some(p) = m.draft.vertex(v).map(|v| v.point() - ball.frame().origin()) else {
                return Ok(None);
            };
            let slot = match () {
                () if (p - up).length() <= zone => &mut at[0],
                () if (p + up).length() <= zone => &mut at[1],
                () => return Ok(None),
            };
            if slot.replace(v).is_some() {
                return Ok(None);
            }
        }
        // The boundary, by its vertices.
        let mut rim: BTreeMap<VertexId, Vec<VertexId>> = BTreeMap::new();
        for &e in &self.bound {
            pace.look()?;
            let Some([a, b]) = m.draft.edge(e).map(|v| v.geometry().ends) else {
                return Ok(None);
            };
            rim.entry(a).or_default().push(b);
            rim.entry(b).or_default().push(a);
        }
        let on_rim = |v: Option<VertexId>| v.is_some_and(|v| rim.contains_key(&v));
        match at {
            [Some(n), Some(s)] => {
                let from = beside(&rim, n, pace)?;
                Ok(if !from.contains(&s) {
                    Some(Between::Cut {
                        goals: beside(&rim, s, pace)?,
                        from,
                    })
                } else if self.own.is_empty() {
                    None
                } else {
                    Some(Between::Nothing)
                })
            }
            // The other pole lies past the boundary: past the only one there is.
            [Some(p), None] | [None, Some(p)] if !on_rim(Some(p)) => Ok(lone_loop(&rim, pace)?
                .map(|goals| Between::Cut {
                    from: one(p),
                    goals,
                })),
            _ => Ok(None),
        }
    }
}

/// What a face is cut between to be written.
enum Between {
    /// Two sets of vertices, each a pole inside the face or the boundary a pole lies on.
    Cut {
        from: BTreeSet<VertexId>,
        goals: BTreeSet<VertexId>,
    },
    /// One boundary passes both poles.
    Nothing,
}

/// The vertices of the boundary `rim` where it is one simple loop: connected, two of its edges at
/// each vertex. `None` for two loops, apart or touching at a vertex.
fn lone_loop(
    rim: &BTreeMap<VertexId, Vec<VertexId>>,
    pace: &mut Pace<'_>,
) -> Result<Option<BTreeSet<VertexId>>, BooleanError> {
    for next in rim.values() {
        pace.look()?;
        if next.len() != 2 {
            return Ok(None);
        }
    }
    let Some((&v, _)) = rim.first_key_value() else {
        return Ok(None);
    };
    let met = beside(rim, v, pace)?;
    Ok((met.len() == rim.len()).then_some(met))
}

/// The vertices of the boundary `rim` that `v` lies on, `v` alone where it lies on none.
fn beside(
    rim: &BTreeMap<VertexId, Vec<VertexId>>,
    v: VertexId,
    pace: &mut Pace<'_>,
) -> Result<BTreeSet<VertexId>, BooleanError> {
    let mut met = BTreeSet::from([v]);
    let mut next = vec![v];
    while let Some(v) = next.pop() {
        for &w in rim.get(&v).into_iter().flatten() {
            pace.look()?;
            if met.insert(w) {
                next.push(w);
            }
        }
    }
    Ok(met)
}

/// The edges a run may take.
#[derive(Clone, Copy)]
struct Asked<'a> {
    /// Those a run is looked for among first.
    before: &'a BTreeSet<EdgeId>,
    all: &'a BTreeSet<EdgeId>,
    /// Those that are a seam already: they add nothing to a run's length.
    own: &'a BTreeSet<EdgeId>,
}

impl Asked<'_> {
    /// The shortest run from one of `from` to one of `goals`.
    fn run(
        &self,
        ends: impl Fn(EdgeId) -> Option<[VertexId; 2]>,
        from: &BTreeSet<VertexId>,
        goals: &BTreeSet<VertexId>,
        pace: &mut Pace<'_>,
    ) -> Result<Option<BTreeSet<EdgeId>>, BooleanError> {
        match run(self.before, self.own, &ends, from, goals, pace)? {
            Some(path) => Ok(Some(path)),
            None => run(self.all, self.own, &ends, from, goals, pace),
        }
    }
}

/// The shortest run of `edges` from one of `from` to one of `goals`, those of `own` counting
/// nothing: searched by length, then in the edges' order.
fn run(
    edges: &BTreeSet<EdgeId>,
    own: &BTreeSet<EdgeId>,
    ends: impl Fn(EdgeId) -> Option<[VertexId; 2]>,
    from: &BTreeSet<VertexId>,
    goals: &BTreeSet<VertexId>,
    pace: &mut Pace<'_>,
) -> Result<Option<BTreeSet<EdgeId>>, BooleanError> {
    let mut beside: BTreeMap<VertexId, Vec<(EdgeId, VertexId)>> = BTreeMap::new();
    for &e in edges {
        pace.step()?;
        let Some([a, b]) = ends(e) else {
            continue;
        };
        beside.entry(a).or_default().push((e, b));
        beside.entry(b).or_default().push((e, a));
    }
    // The edge each vertex was reached by, and from where.
    let mut came: BTreeMap<VertexId, Option<(EdgeId, VertexId)>> = BTreeMap::new();
    let mut next: VecDeque<_> = from.iter().map(|&v| (v, None)).collect();
    let mut end = None;
    while let Some((v, by)) = next.pop_front() {
        pace.step()?;
        if came.contains_key(&v) {
            continue;
        }
        came.insert(v, by);
        if goals.contains(&v) {
            end = Some(v);
            break;
        }
        for &(e, w) in beside.get(&v).into_iter().flatten() {
            pace.step()?;
            if came.contains_key(&w) {
                continue;
            }
            if own.contains(&e) {
                next.push_front((w, Some((e, v))));
            } else {
                next.push_back((w, Some((e, v))));
            }
        }
    }
    let Some(mut at) = end else {
        return Ok(None);
    };
    let mut path = BTreeSet::new();
    while let Some(&Some((e, v))) = came.get(&at) {
        pace.step()?;
        path.insert(e);
        at = v;
    }
    Ok(Some(path))
}

#[cfg(test)]
#[path = "whole/tests.rs"]
mod tests;
