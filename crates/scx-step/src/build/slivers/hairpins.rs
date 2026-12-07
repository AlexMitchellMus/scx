// Written for solidcorex. Apache-2.0.
//! Walls no wider than the file's allowance left out (the pin's `Assembly::drop_hairpin_faces`,
//! solidcore#3292, T-24).
//!
//! Some writers leave a wall where an outline runs out and back along itself: a face of one
//! loop whose two open edges are the same curve over the same interval between the same two
//! vertices (its two sides one line), its other edges closed on their vertex with curves that
//! stay within the allowance of it (the wall's ends). Kept, the face runs along one line both
//! ways and the shell cannot be oriented. It is left out: its closed edges drop out of every
//! other loop (a face they alone bound, the wall's cap, goes too; a hole of nothing else goes
//! with them, an outer bound of nothing else stays whole), and its two sides, each then used
//! by one face, are one edge.
//!
//! The pin samples each closed edge at 33 points against its file tolerance; here the whole
//! curve is proved within the allowance of its vertex ([`Curve::stays_within`]), and a curve
//! that proof does not settle keeps the face as written.

use std::collections::BTreeSet;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;

use super::{FileFace, Reading, file_faces};
use crate::ImportedBody;
use crate::import::Note;

/// One wall to leave out: the face, the side kept, the side made it and whether that one runs
/// against it, and the closed edges at its ends.
struct Hairpin {
    face: u64,
    kept: u64,
    gone: u64,
    against: bool,
    ends: Vec<u64>,
}

impl Reading<'_> {
    /// Leaves out each wall of `body` no wider than `allowance` ([`Self::hairpin`]), and each
    /// face its closed ends alone bound, its two sides made one ([`Note::HairpinDropped`]).
    pub(in crate::build) fn hairpins(
        &mut self,
        body: &ImportedBody,
        allowance: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) {
        let faces = file_faces(self.ex, body);
        let mut walls = Vec::new();
        for face in &faces {
            if let Some(h) = self.hairpin(face, allowance, budget, stop) {
                walls.push(h);
            }
        }
        if walls.is_empty() {
            return;
        }
        let cut: BTreeSet<u64> = walls.iter().flat_map(|h| h.ends.iter().copied()).collect();
        let gone: BTreeSet<u64> = walls.iter().map(|h| h.face).collect();
        // A face bounded by the walls' ends alone (the cap inside the outline's excursion) is
        // no wider than the allowance either.
        let caps: Vec<u64> = faces
            .iter()
            .filter(|f| !gone.contains(&f.entity) && !f.points && !f.loops.is_empty())
            .filter(|f| {
                f.loops
                    .iter()
                    .all(|l| l.iter().all(|(e, _)| cut.contains(e)))
            })
            .map(|f| f.entity)
            .collect();
        for h in &walls {
            self.joins.merged.insert(h.gone, (h.kept, h.against));
            self.joins.dropped.insert(h.face);
            self.joins.notes.push(Note::HairpinDropped {
                face: h.face,
                kept: h.kept,
                gone: h.gone,
            });
        }
        for &c in &caps {
            self.joins.dropped.insert(c);
            self.joins.notes.push(Note::HairpinCapDropped { face: c });
        }
        self.joins.cut.extend(cut);
    }

    /// `face` as a wall to leave out: one edge loop, two open uses of two edges on one curve
    /// over one interval between the same two vertices, every other use a closed edge proved
    /// within `allowance` of its vertex, none of them made one with another or collapsed
    /// already. `None` keeps the face as written.
    fn hairpin(
        &mut self,
        face: &FileFace,
        allowance: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<Hairpin> {
        let [es] = face.loops.as_slice() else {
            return None;
        };
        if face.points || self.joins.dropped.contains(&face.entity) {
            return None;
        }
        let (mut open, mut closed) = (Vec::new(), Vec::new());
        for &(e, _) in es {
            if self.joins.collapsed.contains(&e) || self.joins.merged.contains_key(&e) {
                return None;
            }
            let [a, z] = self.ends_of(e)?;
            if a == z {
                closed.push(e);
            } else {
                open.push(e);
            }
        }
        let [x, y] = open.as_slice() else {
            return None;
        };
        let (x, y) = (*x, *y);
        let ([a, b], [c, d]) = (self.ends_of(x)?, self.ends_of(y)?);
        if x == y || !((a == c && b == d) || (a == d && b == c)) {
            return None;
        }
        // The same curve over the same interval: the two sides coincide exactly, and nothing
        // is decided by how near two different curves come.
        let (cx, ix) = self.edge_span(x, budget, stop)?;
        let (cy, iy) = self.edge_span(y, budget, stop)?;
        if cx != cy || ix != iy {
            return None;
        }
        // A bounded curve that closes on itself (a spline circle) gives one interval for both
        // of its arcs between two points, so the same interval does not prove the same piece.
        if let ParamDomain::Bounded(whole) = cx.domain()
            && cx.point(whole.min()).distance(cx.point(whole.max())) <= allowance
        {
            return None;
        }
        for &e in &closed {
            if !self.closed_within(e, allowance, budget, stop) {
                return None;
            }
        }
        Some(Hairpin {
            face: face.entity,
            kept: x,
            gone: y,
            against: a != c,
            ends: closed,
        })
    }

    /// Whether the closed `EDGE_CURVE` `edge` is proved within `allowance` of its vertex over
    /// all of its curve it can run: one period, or the whole of a bounded curve.
    fn closed_within(
        &mut self,
        edge: u64,
        allowance: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> bool {
        let Some(([v, _], (curve, [s, _]))) =
            self.file_ends(edge).zip(self.edge_feet(edge, budget, stop))
        else {
            return false;
        };
        let Some(at) = self.vertex_at(self.joins.find(v)) else {
            return false;
        };
        let (lo, hi) = match curve.domain() {
            ParamDomain::Periodic { period, .. } => (s, s + period),
            ParamDomain::Bounded(whole) => (whole.min(), whole.max()),
            _ => return false,
        };
        !matches!(curve, Curve::Line(_)) && curve.stays_within(lo, hi, at, allowance)
    }
}
