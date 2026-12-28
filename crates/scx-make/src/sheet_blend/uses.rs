// Written for solidcorex. Apache-2.0.
//! The uses of a chain's edges on the faces it may be left by, each face looked through once,
//! and the grant that choosing the chain's support and side is paid from.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, EdgeId, Face, FaceId, Use};
use scx_num::budget::{Budget, Stop};
use scx_surface::SurfaceError;

use super::error::{SheetBlendError, SheetBlendRefusal, refused};
use super::frames::Walk;

/// A budget, and the stop polled with every charge to it: the largest charge is the most work
/// done between two polls.
pub(super) struct Work<'w> {
    pub(super) budget: &'w mut Budget,
    pub(super) stop: &'w Stop,
}

impl Work<'_> {
    /// Pays for `units` of work about to be done.
    pub(super) fn charge(&mut self, units: u64) -> Result<(), SheetBlendError> {
        self.stop.check().map_err(|_| SurfaceError::Stopped)?;
        self.budget.charge(units).map_err(SurfaceError::Exhausted)?;
        Ok(())
    }
}

/// The first use of each of a chain's edges on a face, a face looked through when it is first
/// asked for.
pub(super) struct Uses<'b, 'w> {
    body: &'b Brep,
    chain: BTreeSet<EdgeId>,
    faces: BTreeMap<FaceId, BTreeMap<EdgeId, Use<'b>>>,
    pub(super) work: Work<'w>,
}

impl<'b, 'w> Uses<'b, 'w> {
    /// None looked for yet, those of `walk`'s edges to be paid from `budget`.
    pub(super) fn new(body: &'b Brep, walk: &Walk, budget: &'w mut Budget, stop: &'w Stop) -> Self {
        Self {
            body,
            chain: walk.runs.iter().map(|r| r.edge).collect(),
            faces: BTreeMap::new(),
            work: Work { budget, stop },
        }
    }

    /// `face`, and its first use of `edge` (a seam's in loop order), an edge of the chain. A unit
    /// for the question, whatever its answer, and one for each use of a face not asked for before.
    pub(super) fn on(
        &mut self,
        face: FaceId,
        edge: EdgeId,
    ) -> Result<(Face<'b>, Use<'b>), SheetBlendError> {
        self.work.charge(1)?;
        let none = refused(SheetBlendRefusal::NoFace);
        let Some(f) = self.body.face(face) else {
            return Err(none);
        };
        if !self.faces.contains_key(&face) {
            let mut first = BTreeMap::new();
            for u in f.uses() {
                self.work.charge(1)?;
                let e = u.record().edge;
                if self.chain.contains(&e) {
                    first.entry(e).or_insert(u);
                }
            }
            self.faces.insert(face, first);
        }
        let u = self.faces.get(&face).and_then(|first| first.get(&edge));
        Ok((f, *u.ok_or(none)?))
    }
}
