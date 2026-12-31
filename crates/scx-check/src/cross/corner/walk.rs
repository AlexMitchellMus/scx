// Written for solidcorex. Apache-2.0.
//! Which uses of a face pass a vertex, read from the edges that end there and paid for.
//!
//! The body keeps the edges at each vertex, and where a large face's uses of an edge are. So a pass
//! is found from the vertex, and neither face's loops are gone through for it: the work is that of
//! the edges at the vertex, however many holes a face has elsewhere.

use super::{Halt, collapsed, past_collapsed};
use crate::cross::seam;
use scx_brep::{Brep, Edge, Face, Use, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;

/// How many edges and fins at vertices one unit of work covers, as for the entries of a rim
/// (`scx_brep`'s body).
const LOOKS: u32 = 256;

/// The reads of the edges about vertices on one budget and stop. One that ended answers nothing
/// more: whoever opened it asks [`Walk::ended`] before an answer is taken.
pub(in crate::cross) struct Walk<'w, 'b> {
    pub(super) body: &'b Brep,
    pub(super) budget: &'w mut Budget,
    pub(super) stop: &'w Stop,
    looks: u32,
    ended: Option<Halt>,
}

impl<'w, 'b> Walk<'w, 'b> {
    pub(in crate::cross) const fn new(
        body: &'b Brep,
        budget: &'w mut Budget,
        stop: &'w Stop,
    ) -> Self {
        Self {
            body,
            budget,
            stop,
            looks: 0,
            ended: None,
        }
    }

    /// Whether every read so far was made.
    ///
    /// # Errors
    ///
    /// Why one was not: the stop, or the budget's end.
    pub(in crate::cross) fn ended(&self) -> Result<(), Halt> {
        self.ended.map_or(Ok(()), Err)
    }

    /// Asks the stop, then for `units`; `None` from the first time either refuses.
    fn pay(&mut self, units: u64) -> Option<()> {
        if self.ended.is_none() {
            if self.stop.check().is_err() {
                self.ended = Some(Halt::Cancelled);
            } else if self.budget.charge(units).is_err() {
                self.ended = Some(Halt::Exhausted);
            }
        }
        self.ended.is_none().then_some(())
    }

    /// Pays for going on past one more vertex.
    pub(super) fn step(&mut self) -> Option<()> {
        self.pay(1)
    }

    /// Pays for one more edge or fin looked at: a unit before each [`LOOKS`]th.
    fn look(&mut self) -> Option<()> {
        self.looks += 1;
        if self.looks < LOOKS {
            return Some(());
        }
        self.looks = 0;
        self.pay(1)
    }

    /// Every pass of face `f` through `vertex`, in the order of its loops, each its out use and in
    /// use: [`pass_uses`](Walk::pass_uses)'s one pass, or where the face touches itself at the vertex,
    /// its two plain passes, neither use a seam (module doc, "A face passing twice", row `PF5356`).
    /// `None` where it passes otherwise. The read ends at the third use that comes in.
    // perf: the edges at the vertex and their fins, once a call.
    pub(super) fn passes(
        &mut self,
        f: Face<'b>,
        vertex: VertexId,
    ) -> Option<Vec<(Use<'b>, Use<'b>)>> {
        self.pay(0)?;
        let mut passes = Vec::new();
        for e in self.body.vertex(vertex)?.edges() {
            self.look()?;
            if collapsed(e.shape()) {
                continue;
            }
            let [start, end] = e.ends();
            for fin in e.fins() {
                self.look()?;
                let into = match fin.sense {
                    Sense::Forward => end,
                    Sense::Reversed => start,
                };
                if fin.face != f.id() || into != vertex {
                    continue;
                }
                let u = (e.uses_on(|x| x.id() == fin.face)).find(|u| u.sense() == fin.sense)?;
                let w = past_collapsed(u.next());
                if w.start().id() != vertex {
                    continue;
                }
                if passes.len() == 2 {
                    return None;
                }
                passes.push((w, u));
            }
        }
        passes.sort_by_key(|(_, u)| (u.lp().index(), u.position()));
        let is_seam = |x: Use<'b>| seam(x.edge(), f);
        if !passes.is_empty() && passes.iter().all(|&(w, u)| !is_seam(w) && !is_seam(u)) {
            return Some(passes);
        }
        let [(w1, u1), (w2, u2)] = *passes.as_slice() else {
            return None;
        };
        // One pass leaves along the seam and the other comes back along it.
        let crossing = |(w1, u1): (Use<'b>, Use<'b>), (w2, u2): (Use<'b>, Use<'b>)| {
            (is_seam(w1)
                && is_seam(u2)
                && w1.edge().id() == u2.edge().id()
                && !is_seam(u1)
                && !is_seam(w2))
            .then_some((w2, u1))
        };
        crossing((w1, u1), (w2, u2))
            .or_else(|| crossing((w2, u2), (w1, u1)))
            .map(|p| vec![p])
    }

    /// The out use and the in use of face `f`'s one pass through `vertex` (module doc, "Each
    /// face's sector"): the pass's own two uses, neither a seam; or, where the face's seam runs
    /// into the vertex (a cylinder's seam line meeting its rim there, row `PF2850`), the loop
    /// passing it twice, in along a use and out along the seam, then back in along the seam's
    /// other use and out along another, the in use of the one pass and the out use of the other:
    /// the seam is no boundary of the face's points, which lie either side of it as one sector.
    /// `None` where the face passes the vertex otherwise ([`passes`](Walk::passes): twice, plainly).
    pub(super) fn pass_uses(
        &mut self,
        f: Face<'b>,
        vertex: VertexId,
    ) -> Option<(Use<'b>, Use<'b>)> {
        match self.passes(f, vertex)?.as_slice() {
            [p] => Some(*p),
            _ => None,
        }
    }

    /// The edge that edge `e` runs on into at its end `vertex` where that is a pass-through vertex
    /// of the joint (module doc, "A pass-through vertex"): each of the two faces `e` bounds passes
    /// `vertex` once ([`pass_uses`](Walk::pass_uses): plainly, or across its own seam), from `e` onto
    /// one other edge, the same for both. `None` otherwise.
    pub(super) fn through(&mut self, e: Edge<'b>, vertex: VertexId) -> Option<Edge<'b>> {
        self.step()?;
        let mut uses = e.uses();
        if uses.len() != 2 {
            return None;
        }
        let (fa, fb) = (uses.next()?.face(), uses.next()?.face());
        if fa.id() == fb.id() {
            return None;
        }
        let mut next = |f: Face<'b>| {
            let (w, u) = self.pass_uses(f, vertex)?;
            let (iu, iw) = (u.edge().id(), w.edge().id());
            if iu == e.id() && iw != e.id() {
                Some(w.edge())
            } else if iw == e.id() && iu != e.id() {
                Some(u.edge())
            } else {
                None
            }
        };
        let (na, nb) = (next(fa)?, next(fb)?);
        (na.id() == nb.id()).then_some(na)
    }

    /// Whether a seam of face `f` ends at `vertex`.
    pub(super) fn seam_ends_at(&mut self, f: Face<'b>, vertex: VertexId) -> bool {
        self.pay(0)
            .and_then(|()| {
                for e in self.body.vertex(vertex)?.edges() {
                    self.look()?;
                    if seam(e, f) {
                        return Some(true);
                    }
                }
                None
            })
            .unwrap_or(false)
    }
}
